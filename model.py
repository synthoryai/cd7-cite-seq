"""Fit the cell-level model separately for each eligible donor."""

from counts import read_repeat_baseline, read_mule, atlas, labels_for
from fetch import WORK
import numpy as np
import json
import tarfile, io, h5py


def calculate_cell_rows(state_labels, rna, adt, rt, at, donor_mask):
    bin_number = np.digitize(rna, [1, 2, 3, 5])
    eligible = donor_mask & (state_labels >= 0) & (rt >= 500) & (at >= 30)
    counts = np.stack(
        [
            np.bincount(bin_number[eligible & (state_labels == g)], minlength=5)
            for g in (0, 1)
        ]
    )
    shared = np.flatnonzero((counts[:, 1:] >= 5).all(axis=0)) + 1
    rows = eligible & np.isin(bin_number, shared)
    per_state = [int(np.count_nonzero(rows & (state_labels == g))) for g in (0, 1)]
    usable = (
        min(counts.sum(1)) >= 20
        and len(shared) > 0
        and min(per_state) >= 15
        and all(
            np.count_nonzero(rows & (state_labels == g) & (adt > 0)) >= 5
            for g in (0, 1)
        )
    )
    return (rows, bin_number, shared, per_state) if usable else None


def estimate(states, rna_depth, adt_depth, adt, bins=None):
    cols = [np.ones(len(states)), np.log2(1 + rna_depth), np.log2(1 + adt_depth)]
    if bins is not None:
        cols.extend(bins == k for k in sorted(set(bins))[1:])
    nuisance = np.column_stack(cols)
    design = np.column_stack([nuisance, states])
    if np.linalg.matrix_rank(design) <= np.linalg.matrix_rank(nuisance):
        return None
    y = np.log2(1 + adt)
    a = float(np.linalg.lstsq(design, y, rcond=None)[0][-1])
    u, s, _ = np.linalg.svd(nuisance, full_matrices=False)
    u = u[:, s > max(nuisance.shape) * s.max() * np.finfo(float).eps]
    res = states - u @ (u.T @ states)
    b = float(res @ y / (res @ res))
    if not np.isclose(a, b, rtol=1e-8, atol=1e-9):
        raise ValueError("Independent effect calculation disagrees")
    return a


def audit_baseline():
    expected = set((WORK / "baseline-libraries.txt").read_text().splitlines())
    seen = set()
    with tarfile.open(WORK / "GSE314416_RAW.tar") as tar:
        for m in tar:
            if (
                m.isfile()
                and m.name.endswith("_ADT.h5")
                and m.name.split("_")[1] in expected
            ):
                seen.add(m.name.split("_")[1])
                with h5py.File(io.BytesIO(tar.extractfile(m).read())) as handle:
                    assert handle["matrix/data"].size == 0
    assert expected == seen and len(expected) == 28
    return len(seen)


def measure(cohort, raw, on_donor=None):
    genes, tags, total_rna, total_tag, _, donors, info = raw
    r, a = genes["CD7"], tags["CD7"]
    rt, at = total_rna - r, total_tag - a
    assert (rt >= 0).all() and (at >= 0).all()
    state = labels_for("CD8", genes, rt, "CD7")
    label = info.get("atlas")
    groups = info.get("site", info.get("donor_recruitment_groups", {}))
    records = []
    for i, person in enumerate(sorted(set(donors)), 1):
        base = donors == person
        overlap = calculate_cell_rows(state, r, a, rt, at, base)
        if overlap is None:
            if on_donor:
                on_donor(i)
            continue
        mask, bins, shared, n = overlap
        args = state[mask].astype(float), rt[mask], at[mask], a[mask]
        adj = estimate(*args, bins[mask])
        row = dict(
            cells=n,
            adjusted=adj,
            depth=estimate(*args),
            group=groups.get(person, "GEO"),
        )
        assert adj is not None and row["depth"] is not None
        if label is not None:
            if 1 in shared:
                row["one"] = estimate(*(x[bins[mask] == 1] for x in args))
            for k in (0, 1):
                subset = mask & (state == k)
                lineage = base & (state == k) & (rt >= 500) & (at >= 30)
                row["positiveRNA" + str(k)] = float(np.mean(r[lineage] > 0))
                row["zeroADT" + str(k)] = float(np.mean(a[subset] == 0))
                row["atlasCD8_" + str(k)] = float(
                    np.mean(np.char.startswith(label[subset].astype(str), "CD8."))
                )
            row["atlasEffector"] = float(
                np.mean(np.isin(label[mask & (state == 1)], ["CD8.EM", "CD8.TE"]))
            )
            for tag in ("CD8.EM", "CD8.TE"):
                eligible = base & (
                    ((state == 0) & (label == "CD8.Naive"))
                    | ((state == 1) & (label == tag))
                )
                check = calculate_cell_rows(state, r, a, rt, at, eligible)
                if check:
                    keep, b, _, _ = check
                    row[tag] = estimate(
                        state[keep].astype(float), rt[keep], at[keep], a[keep], b[keep]
                    )
        records.append(row)
        if on_donor:
            on_donor(i)
    if not on_donor:
        print(cohort, len(set(donors)), len(records),
              sum(sum(x["cells"]) for x in records), flush=True)
    return dict(candidates=len(set(donors)), observations=len(donors), rows=records)


def fit(progress=None):
    out = {"empty_baseline_libraries": audit_baseline()}
    processed = 0
    for k, f in [
        ("GSE314416", read_repeat_baseline),
        ("Mule", read_mule),
        ("Stephenson", atlas),
    ]:
        if progress:
            progress(processed, k)
        on_donor = (lambda i: progress(processed + i, k)) if progress else None
        out[k] = measure(k, f(), on_donor)
        processed += out[k]["candidates"]
        (WORK / "coefficients.json").write_text(json.dumps(out, allow_nan=False))
    return out


if __name__ == "__main__":
    fit()
