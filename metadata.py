"""Read the two verified GEO metadata tables directly in Python."""

import pyreadr


def read_table(path):
    tables = pyreadr.read_r(path, output_format="pandas")
    if list(tables) != [None]:
        raise ValueError(f"Expected a single unnamed data frame in {path.name}")
    frame = tables[None]
    if frame.index.inferred_type != "string" or not frame.index.is_unique or frame.index.hasnans:
        raise ValueError(f"Missing or duplicate cell barcodes in {path.name}")
    columns = ["orig.ident", "sample", "timepoint"]
    if not set(columns) <= set(frame) or frame[columns].isna().any().any():
        raise ValueError(f"Missing sample metadata in {path.name}")
    return frame[columns]


def extract(work):
    baseline = read_table(work / "GSE314416_cell_metadata_baseline.rds")
    libraries = baseline["orig.ident"].unique().tolist()
    if len(libraries) != 28:
        raise ValueError("Expected 28 baseline libraries")
    followup = read_table(work / "GSE314416_cell_metadata_followup.rds")
    if (followup["timepoint"] == "baseline").sum() != 85045:
        raise ValueError("Expected 85,045 baseline cells in the follow-up release")

    # Keep the original row order and cell names, which join to both count matrices.
    (work / "baseline-libraries.txt").write_text(
        "\n".join(libraries) + "\n", encoding="utf8", newline="\n"
    )
    followup.to_csv(
        work / "GSE314416-followup-barcodes.tsv",
        sep="\t", index_label="barcode", header=["library", "sample", "visit"],
        encoding="utf8", lineterminator="\n",
    )
