"""Reconstruct paired RNA and antibody counts on their native axes."""

import csv, gzip, io, re, tarfile, hashlib, json
from collections import Counter
import numpy as np
import h5py
from scipy.sparse import csr_matrix
from fetch import WORK as META, WORK as SCRATCH, ROOT, digest

EARLY = ("CCR7", "TCF7", "LEF1", "SELL")
EXPERIENCED = ("S100A4", "CCL5", "GZMK", "NKG7")
LINEAGE = ("CD3D", "CD3E", "CD8A", "CD8B")
BLOCKS = {"CD8": (EARLY, EXPERIENCED)}
MARKERS = LINEAGE + EARLY + EXPERIENCED
REQUIRED = MARKERS + ("CD7",)
PANEL = {"CD7": "CD7"}


def is_surface(name):
    value = re.sub(r"^(?:PROT|ADT)[-_.: ]+", "", name.upper().strip())
    if re.fullmatch(r"IGG[123](?:[ABC])?(?:[-_. ].*)?", value):
        return False
    return not re.search(
        r"ISOTYPE|^S1PROBE$|^.*IGG[123]?[ABC]?K?ISO$|CONTROL|HASH|(^|[-_.])HTO|(^|[-_. ])S1(?:$|[-_. ])|SARS[-_. ]*COV",
        value,
        re.I,
    )


def has_control_tag(tag):
    return not is_surface(tag) or bool(
        re.search(r"(^|[-_.])(?:[A-Z-]+-)?IGG[123]|HASHTAG|^RAG-IGG|ISOTYPE", tag, re.I)
    )


def exact_tag(tag):
    tag = re.sub(r"^ANTI-HUMAN[-_]", "", tag.upper()).replace("_", "-")
    tag = re.sub(r"-TOTALSEQC$", "", tag)
    value = re.match(r"^(CD\d+[A-Z]?)(?:$|\()", tag)
    if value:
        return value[1]
    value = re.search(r"\((CD\d+[A-Z]?)\)", tag)
    return value[1] if value else tag


def panel_ref():
    with gzip.open(
        META / "GSE314416_TotalSeqC_feature_ref.csv.gz", "rt", encoding="utf-8-sig"
    ) as f:
        return list(csv.DictReader(f))


def require_unique(values, what):
    if len(set(values)) != len(values):
        raise ValueError(f"Duplicate {what}")


def map_features(genes, tags, author):
    rna = {}
    adt = {}
    reference = {}
    if author:
        for row in panel_ref():
            key = row["name"].replace("_", "-")
            if key in reference:
                raise ValueError("Repeated publisher ADT feature")
            reference[key] = row
    for gene in set(MARKERS) | PANEL.keys():
        indices = [i for i, n in enumerate(genes) if n == gene]
        if len(indices) == 1:
            rna[gene] = indices[0]
        if gene not in PANEL or gene not in rna:
            continue
        if author:
            hits = [
                (i, path)
                for i, path in enumerate(tags)
                if path in reference and reference[path]["target_gene_name"] == gene
            ]
        else:
            hits = [
                (i, path)
                for i, path in enumerate(tags)
                if exact_tag(path) == PANEL[gene]
            ]
            alternatives = [
                path
                for path in tags
                if re.fullmatch(re.escape(PANEL[gene]) + r"-\d+", path.upper())
            ]
            if alternatives:
                continue
        if len(hits) == 1:
            i, tag = hits[0]
            adt[gene] = (i, tag, reference.get(tag, {}).get("id"))
    return rna, adt


def project(mat, idxs, chosen, usable=None):
    mat = mat.tocsc(copy=False)
    if (
        mat.data.size
        and (not np.issubdtype(mat.data.dtype, np.integer))
        and (
            not np.isfinite(mat.data).all()
            or not np.equal(np.floor(mat.data), mat.data).all()
        )
    ):
        raise ValueError("Noninteger counts in native assay")
    if mat.data.size and mat.data.min() < 0:
        raise ValueError("Negative counts in native assay")
    m = mat[:, idxs]
    rows = np.array(list(chosen.values()), dtype=int)
    out = m[rows, :].toarray().T.astype(np.int64)
    totals = (m if usable is None else m[usable, :]).sum(axis=0, dtype=np.int64)
    return {g: out[:, i] for i, g in enumerate(chosen)}, np.asarray(totals).ravel()


def choices(phase, genes, tags):
    rna, adt = map_features(genes, tags, author=phase.startswith("GSE314416"))
    chosen = {g: v for g, v in rna.items() if g in MARKERS or g in adt}
    return chosen, adt


def reduced(phase, genes, tags, rf, af, ri, ai):
    chosen, adt = choices(phase, genes, tags)
    r, rd = project(rf, ri, chosen)
    a, ad = project(
        af,
        ai,
        {g: v[0] for g, v in adt.items()},
        [not has_control_tag(v) for v in tags],
    )
    return r, a, rd, ad, adt


def read_repeat_baseline():
    import h5py
    from scipy.sparse import csc_matrix

    with (META / "GSE314416-followup-barcodes.tsv").open(encoding="utf8") as f:
        all_rows = [
            r for r in csv.DictReader(f, delimiter="\t") if r["visit"] == "baseline"
        ]
    require_unique([r["barcode"] for r in all_rows], "repeat baseline barcode")
    metadata = {}
    for row in all_rows:
        metadata.setdefault(row["library"], []).append(row)
    chunks = []
    raw = SCRATCH / "GSE314416_RAW.tar"
    with tarfile.open(raw) as tar:
        files = {
            m.name.split("_")[1] + "_" + m.name.rsplit("_", 1)[1]: m
            for m in tar
            if m.isfile()
        }
        for lib, rows in sorted(metadata.items()):
            keys = [r["barcode"] for r in rows]
            donor = [r["sample"].split("-")[1] for r in rows]
            with (
                h5py.File(
                    io.BytesIO(tar.extractfile(files[lib + "_GEX.h5"]).read())
                ) as rna,
                h5py.File(
                    io.BytesIO(tar.extractfile(files[lib + "_ADT.h5"]).read())
                ) as adt,
            ):
                index = []
                features = []
                matrices = []
                for f in (rna, adt):
                    m = f["matrix"]
                    bars = m["barcodes"].asstr()[:].tolist()
                    require_unique(bars, "native library barcode")
                    lookup = {b: i for i, b in enumerate(bars)}
                    index.append([lookup[k] for k in keys])
                    features.append(m["features/name"].asstr()[:].tolist())
                    matrices.append(
                        csc_matrix(
                            (m["data"][:], m["indices"][:], m["indptr"][:]),
                            tuple(m["shape"][:]),
                        )
                    )
                reduced_data = reduced("GSE314416-GEO", *features, *matrices, *index)
                chunks.append((*reduced_data, np.array(donor)))
    assert len(all_rows) == 85045 and len(chunks) == 26
    first = chunks[0]
    if any(x[0].keys() != first[0].keys() or x[4] != first[4] for x in chunks):
        raise ValueError("Inconsistent repeat baseline feature panels")
    assert first[4]["CD7"][2] == "C0066"
    return [
        {g: np.concatenate([x[i][g] for x in chunks]) for g in first[i]} for i in (0, 1)
    ] + [
        np.concatenate([x[2] for x in chunks]),
        np.concatenate([x[3] for x in chunks]),
        first[4],
        np.concatenate([x[5] for x in chunks]),
        {
            "raw_sha256": digest(raw),
            "linked_cells": len(all_rows),
            "baseline_repeat_libraries": sorted(metadata),
            "metadata_sha256": digest(META / "GSE314416-followup-barcodes.tsv"),
        },
    ]


def read_mule():
    import h5py
    from scipy.sparse import csc_matrix

    native = SCRATCH / "mule.h5seurat"
    zip_tail = (SCRATCH / "mule-zip-tail.bin").read_bytes()
    import struct
    import zlib

    entry = (
        b"flu_single_cell_data_2023_11_05/data/flu_vacc_CITEseq_combinedassay.h5Seurat"
    )
    header = struct.unpack_from("<4s6H3I5H2I", zip_tail, zip_tail.index(entry) - 46)
    crc = 0
    with native.open("rb") as f:
        while payload := f.read(2**20):
            crc = zlib.crc32(payload, crc)
        if (crc, f.tell()) != (header[7], header[9]):
            raise ValueError("Source ZIP central-directory checksum mismatch")
    with h5py.File(native) as f:
        obs = f["meta.data"]
        cells = f["cell.names"].asstr()[:]
        require_unique(cells, "Mulè raw cell")
        if not np.array_equal(cells, obs["_index"].asstr()[:]):
            raise ValueError("Mulè count metadata not aligned")
        sample = obs["sample"].asstr()[:]
        donors = obs["sampleid"].asstr()[:]
        cohort = obs["cohort"].asstr()[:]
        keep = np.flatnonzero(
            (obs["timepoint"].asstr()[:] == "d0") & (obs["age"][:] >= 18)
        )
        if any(sample[i] != donors[i] + "_d0" for i in keep):
            raise ValueError("Mulè donor and baseline metadata disagree")
        a = f["assays/RNA_and_ADT"]
        ftrs = a["features"].asstr()[:]
        ab = np.array([x.endswith("_PROT") for x in ftrs])
        counts = a["counts"]
        mat = csc_matrix(
            (counts["data"][:], counts["indices"][:], counts["indptr"][:]),
            tuple(counts.attrs["dims"]),
        )
        chosen = reduced(
            "Mule2024",
            ftrs[~ab].tolist(),
            [n.removesuffix("_PROT").strip() for n in ftrs[ab]],
            mat[~ab, :],
            mat[ab, :],
            keep,
            keep,
        )
        assert chosen[4]["CD7"][1] == "CD7" and len(keep) == 75181
        return [
            *chosen,
            donors[keep],
            {
                "linked_cells": len(keep),
                "native_file_sha256": digest(native),
                "source_zip_crc32": crc,
                "donor_recruitment_groups": {
                    d: c for d, c in zip(donors[keep], cohort[keep])
                },
            },
        ]


def labels_for(block, rna, depth, focal):
    required = set(BLOCKS[block][0] + BLOCKS[block][1])
    if focal in required or focal in LINEAGE or not required <= rna.keys():
        return None
    mask = lambda g: rna[g] > 0 if g in rna else np.zeros(len(depth), dtype=bool)
    cd3 = mask("CD3D") & mask("CD3E")
    if block == "CD8":
        lineage = cd3 & (mask("CD8A") | mask("CD8B"))
    else:
        raise ValueError(block)
    # Comparing sums of logs is equivalent to comparing products. The
    # denominators and signature sizes match. Use arbitrary precision integers
    # so permutations of the same counts cannot acquire different labels.
    take = np.flatnonzero(lineage)
    d = np.maximum(depth[take], 1)
    assert np.array_equal(d, d.astype(np.int64))
    d = d.astype(np.int64).astype(object)
    scores = []
    for signature in BLOCKS[block]:
        m = np.column_stack([rna[g][take] for g in signature])
        assert len(signature) == 4 and np.array_equal(m, m.astype(np.int64))
        factors = d[:, None] + 10000 * m.astype(np.int64).astype(object)
        scores.append(np.where((m > 0).sum(1) >= 2, factors.prod(1), 0))
    a, b = scores
    labels = np.full(len(depth), -1, dtype=np.int8)
    labels[take[a > b]] = 0
    labels[take[b > a]] = 1
    return labels


def read_category(group, name):
    codes = group[name][:]
    categories = group["__categories"][name].asstr()[:]
    if codes.min() < -1 or codes.max() >= len(categories):
        raise ValueError(f"Invalid annotation category codes for {name}")
    return np.array([*categories, "<missing>"], dtype=object)[codes]


def feature_map(handle):
    axes = handle["var"]
    names = axes["_index"].asstr()[:]
    tags = read_category(axes, "feature_types")
    if Counter(tags) != {"Gene Expression": 24737, "Antibody Capture": 192}:
        raise ValueError("Unexpected RNA and ADT feature counts")
    mapping = {}
    for gene in REQUIRED + ("AB_CD7",):
        mode = "Antibody Capture" if gene.startswith("AB_") else "Gene Expression"
        found = np.flatnonzero((names == gene) & (tags == mode))
        if len(found) != 1:
            raise ValueError(f"Unresolved {mode} feature {gene}")
        mapping[gene] = int(found[0])
    rna = np.flatnonzero(tags == "Gene Expression")
    adt = np.array(
        [
            i
            for i in np.flatnonzero(tags == "Antibody Capture")
            if not has_control_tag(names[i].removeprefix("AB_"))
        ]
    )
    if mapping["AB_CD7"] not in adt:
        raise ValueError("CD7 surface feature is excluded from ADT depth")
    controls = sorted(set(names[tags == "Antibody Capture"]) - set(names[adt]))
    return mapping, rna, adt, controls


def crosswalk(obs, candidates):
    sample = read_category(obs, "sample_id")
    indices = np.flatnonzero(np.isin(sample, list(candidates)))
    if len(indices) != sum(row["n_annotated"] for row in candidates.values()):
        raise ValueError("Raw source candidate row count differs from public metadata")
    fields = {
        field: read_category(obs, field)
        for field in (
            "patient_id",
            "Site",
            "Status",
            "Collection_Day",
            "Resample",
            "time_after_LPS",
            "initial_clustering",
        )
    }
    cells = obs["covid_index"].asstr()[:]
    require_unique(cells[indices], "candidate cell identifier")
    for key, item in candidates.items():
        mask = sample == key
        if mask.sum() != item["n_annotated"]:
            raise ValueError(f"Cell count differs for public sample {key}")
        expected = fields["patient_id"][mask][0]
        assert hashid(expected) == item["patient"]
        checks = {
            "patient_id": expected,
            "Site": item["site"],
            "Status": "Healthy",
            "Collection_Day": "D0",
            "Resample": "Initial",
        }
        for field, value in checks.items():
            if (fields[field][mask] != value).any():
                raise ValueError(
                    f"Canonical sample metadata conflict for {key}, field {field}"
                )
        if not np.isin(
            fields["time_after_LPS"][mask], ["NA", "nan", "<missing>", ""]
        ).all():
            raise ValueError(f"Unexpected challenge annotation for {key}")
    doublets = (
        np.char.lower(fields["initial_clustering"][indices].astype(str)) == "doublet"
    )
    keep = indices[~doublets]
    return keep, sample[keep], len(indices), int(doublets.sum())


def project_atlas(group, rows, mapping, rna_axis, adt_axis):
    dims = tuple(group.attrs["shape"])
    if dims != (647366, 24929) or group.attrs["encoding-type"] != "csr_matrix":
        raise ValueError("Raw layer does not have the registered shared CSR axes")
    ptr = group["indptr"][:]
    values, columns = group["data"], group["indices"]
    feats = list(mapping)
    block = 2048
    dna, tags, projected = [], [], []
    for indices in np.split(rows, np.flatnonzero(np.diff(rows // block)) + 1):
        start, end = int(indices[0]), int(indices[-1]) + 1
        first, last = int(ptr[start]), int(ptr[end])
        sparse = csr_matrix(
            (values[first:last], columns[first:last], ptr[start : end + 1] - first),
            shape=(end - start, dims[1]),
        )[indices - start, :]
        measured = sparse.data
        if (
            not np.isfinite(measured).all()
            or (measured < 0).any()
            or not np.equal(measured, np.floor(measured)).all()
        ):
            raise ValueError(
                "Raw matrix is not nonnegative integer UMI counts for the candidate cells"
            )
        projected.append(sparse[:, list(mapping.values())].toarray().astype("int64"))
        dna.append(np.asarray(sparse[:, rna_axis].sum(axis=1, dtype="int64")).ravel())
        tags.append(np.asarray(sparse[:, adt_axis].sum(axis=1, dtype="int64")).ravel())
    return (
        dict(zip(feats, np.concatenate(projected).T)),
        np.concatenate(dna),
        np.concatenate(tags),
    )


def hashid(s):
    return hashlib.sha256(s.encode()).hexdigest()


def atlas():
    roster = json.loads((ROOT / "atlas.json").read_text())
    with h5py.File(SCRATCH / "stephenson-verified-source.h5ad", "r") as handle:
        obs = handle["obs"]
        samples = set(read_category(obs, "sample_id"))
        candidates = {s: roster[hashid(s)] for s in samples if hashid(s) in roster}
        assert len(candidates) == len(roster) == 22
        mapping, rna_axis, adt_axis, controls = feature_map(handle)
        selected, sample_ids, linked, excluded = crosswalk(obs, candidates)
        assert linked == 93753 and excluded == 0 and len(controls) == 3
        annotations = read_category(obs, "full_clustering")[selected]
        values, rd, at = project_atlas(
            handle["layers/raw"], selected, mapping, rna_axis, adt_axis
        )
    donor = np.array([candidates[s]["donor"] for s in sample_ids])
    assert len(set(donor)) == 21
    return (
        values,
        {"CD7": values["AB_CD7"]},
        rd,
        at,
        None,
        donor,
        {
            "site": {x["donor"]: x["site"] for x in candidates.values()},
            "atlas": annotations,
        },
    )
