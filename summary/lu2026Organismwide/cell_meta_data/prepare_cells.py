"""Join the GEO cell annotations to the authors' Drive annotations by tissue and barcode."""

import argparse
from contextlib import contextmanager
import gzip
import io
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
import pyarrow.parquet as pq


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "tools"))
from download_inputs import acquire, records
GEO = "GSE288730_250204_cell_metadata.csv.gz"
DRIVE = "cell_annotation.parquet"
MUSCLE = {"Muscle(gastrocnemius)": "Muscle", "Muscle(quadriceps)": "Muscle"}
DRIVE_PATTERN = r"^(EXP[0-9]+)_DAPI_[0-9]+\.([ACGTN]{32})$"
GEO_COLUMNS = {
    "Cell_barcode": "cell",
    "Tissue": "geo_tissue",
    "Sample": "sample_id",
    "Age": "geo_age",
    "Sex": "geo_sex",
    "experiment": "geo_experiment",
    "Main_cell_type": "geo_main_cell_type",
    "Main_UMAP1": "geo_main_umap1",
    "Main_UMAP2": "geo_main_umap2",
}
DRIVE_COLUMNS = {
    "index": "drive_index",
    "Tissue": "drive_tissue",
    "Sample": "drive_sample",
    "Age": "drive_age",
    "Gender": "drive_gender",
    "Main_cell_type": "drive_main_cell_type",
    "Main_UMAP1": "drive_main_umap1",
    "Main_UMAP2": "drive_main_umap2",
    "Subcluster_id": "drive_subcluster_id",
    "Subcluster_name": "drive_subcluster_name",
    "Subcluster_UMAP1": "drive_subcluster_umap1",
    "Subcluster_UMAP2": "drive_subcluster_umap2",
}
AGES = {"Young": "1-month", "Adult": "5-month", "Aged": "21-month"}


def partition(batches, columns, scratch, prefix):
    tables = {}
    for batch in batches:
        batch = batch[list(columns)].rename(columns=columns)
        tissue_column = f"{prefix}_tissue"
        batch.insert(0, "tissue", batch[tissue_column].astype(str).replace(MUSCLE))
        for tissue, tissue_rows in batch.groupby("tissue", sort=False):
            if not tissue.isalnum() or tissue == "nan":
                raise ValueError(f"Unexpected {prefix} tissue label {tissue!r}")
            existing = tissue in tables
            path = tables.setdefault(tissue, scratch / f"{prefix}_{tissue}.tsv")
            tissue_rows.to_csv(
                path, sep="\t", mode="a" if existing else "w", index=False,
                header=not existing, lineterminator="\n",
            )
    return tables


def join_tissue(geo, drive):
    if geo["cell"].eq("").any() or geo["cell"].duplicated().any():
        raise ValueError("Expected one GEO row per nucleus within a tissue")
    if drive["drive_index"].duplicated().any():
        raise ValueError("Repeated published Drive barcode")
    alias = drive["drive_index"].str.extract(DRIVE_PATTERN)
    if alias.isna().any().any():
        raise ValueError("Unexpected published Drive barcode format")
    drive.insert(1, "cell", alias[0] + "." + alias[1])
    counts = drive["cell"].value_counts()
    if len(counts.index.difference(pd.Index(geo["cell"]))) != 0:
        raise ValueError("Drive candidate barcode is absent from GEO for this tissue")
    drive["drive_match_count"] = drive["cell"].map(counts)
    crosswalk = drive.merge(
        geo[["cell", "sample_id", "geo_age", "geo_sex", "geo_main_cell_type"]],
        on="cell", how="left", validate="many_to_one",
    )
    for name, left, right in (
        ("sample", crosswalk["sample_id"], crosswalk["drive_sample"]),
        ("age", crosswalk["geo_age"], crosswalk["drive_age"].map(AGES)),
        ("sex", crosswalk["geo_sex"], crosswalk["drive_gender"]),
    ):
        crosswalk[f"{name}_agrees"] = left.eq(right).fillna(False)
    crosswalk["main_cell_type_agrees"] = crosswalk["geo_main_cell_type"].eq(
        crosswalk["drive_main_cell_type"]
    )
    single = crosswalk["drive_match_count"].eq(1)
    if not crosswalk.loc[single, ["sample_agrees", "age_agrees", "sex_agrees"]].all().all():
        raise ValueError("A one-to-one alias disagrees on sample, age, or sex")
    joined = geo.merge(
        drive.loc[drive["drive_match_count"].eq(1), ["cell", *DRIVE_COLUMNS.values()]],
        on="cell", how="left", validate="one_to_one",
    )
    joined["drive_match_count"] = joined["cell"].map(counts).fillna(0).astype("int64")
    joined["drive_match_status"] = "missing"
    joined.loc[joined["drive_match_count"].eq(1), "drive_match_status"] = "single"
    joined.loc[joined["drive_match_count"].gt(1), "drive_match_status"] = "multiple"
    report = {
        "geo_nuclei": len(geo),
        "geo_main_labels": int(geo["geo_main_cell_type"].ne("").sum()),
        "drive_rows": len(drive),
        "unique_geo_ids_with_drive_candidate": len(counts),
        "geo_ids_without_drive_candidate": int(joined["drive_match_count"].eq(0).sum()),
        "geo_ids_with_multiple_drive_candidates": int(counts.gt(1).sum()),
        "geo_ids_with_single_drive_candidate": int(single.sum()),
        "drive_rows_without_geo_candidate": 0,
        "single_matches_with_usable_drive_label": int(
            (single & crosswalk["drive_main_cell_type"].ne("")).sum()
        ),
        "single_matches_with_different_main_label": int(
            (single & ~crosswalk["main_cell_type_agrees"]).sum()
        ),
        "multiple_candidate_rows_with_different_sample": int(
            (~single & ~crosswalk["sample_agrees"]).sum()
        ),
        "multiple_candidate_rows_with_different_age": int(
            (~single & ~crosswalk["age_agrees"]).sum()
        ),
        "multiple_candidate_rows_with_different_sex": int(
            (~single & ~crosswalk["sex_agrees"]).sum()
        ),
    }
    return joined, crosswalk, report


@contextmanager
def gzip_table(path):
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=5) as archive:
            with io.TextIOWrapper(archive, encoding="utf-8", newline="") as text:
                yield text


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT)
    parser.add_argument("--scratch", type=Path)
    parser.add_argument("--input-dir", type=Path, help="Optional directory of previously downloaded originals")
    args = parser.parse_args()
    with TemporaryDirectory(dir=args.scratch) as work, TemporaryDirectory(dir=args.output_dir) as out:
        scratch = Path(work)
        inputs = {record['filename']: acquire(record, scratch, args.input_dir) for record in records(ROOT)}
        output = Path(out)
        geo_tables = partition(
            pd.read_csv(
                inputs[GEO], dtype=str, keep_default_na=False, chunksize=350_000
            ),
            GEO_COLUMNS, scratch, "geo",
        )
        drive_file = pq.ParquetFile(inputs[DRIVE])
        drive_tables = partition(
            (batch.to_pandas() for batch in drive_file.iter_batches(batch_size=350_000)),
            DRIVE_COLUMNS, scratch, "drive",
        )
        if set(geo_tables) != set(drive_tables):
            raise ValueError("The two releases have different tissue groups")
        checks = {}
        with (
            gzip_table(output / "cells.tsv.gz") as cells,
            gzip_table(output / "drive_barcode_crosswalk.tsv.gz") as crosswalk,
        ):
            for tissue in sorted(geo_tables):
                geo = pd.read_csv(geo_tables[tissue], sep="\t", dtype=str, keep_default_na=False)
                drive = pd.read_csv(drive_tables[tissue], sep="\t", dtype=str, keep_default_na=False)
                joined, aliases, counts = join_tissue(geo, drive)
                joined.to_csv(cells, sep="\t", index=False, header=not checks, lineterminator="\n")
                aliases.to_csv(crosswalk, sep="\t", index=False, header=not checks, lineterminator="\n")
                checks[tissue] = counts
                print(tissue, counts["geo_nuclei"], counts["drive_rows"], flush=True)
        totals = {field: sum(row[field] for row in checks.values()) for field in next(iter(checks.values()))}
        (output / "join_qc.json").write_text(
            json.dumps({"all_tissues": totals, "tissues": checks}, indent=2) + "\n"
        )
        for path in output.iterdir():
            path.replace(args.output_dir / path.name)
    print(json.dumps(totals, indent=2))


if __name__ == "__main__":
    main()
