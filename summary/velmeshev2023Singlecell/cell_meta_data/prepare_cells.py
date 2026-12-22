"""Build the combined RNA and ATAC nucleus annotations from retained UCSC tables."""

import argparse
import csv
import gzip
from hashlib import file_digest
import io
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd


RESOURCE_DIR = Path(__file__).resolve().parent
INPUT_DIR = RESOURCE_DIR / "inputs"
FULL_ATLAS = {
    "RNA": "ucsc/all/rna/meta.tsv",
    "ATAC": "ucsc/all/atac/meta.tsv",
}
LINEAGE_VIEWS = {
    "RNA": {
        "excitatory_neurons": "ucsc/ex-neu/rna/meta.tsv",
        "glia": "ucsc/glia/rna/meta.tsv",
        "interneurons": "ucsc/in/rna/meta.tsv",
        "microglia": "ucsc/mg/meta.tsv",
        "endothelial": "ucsc/end/meta.tsv",
        "pericytes": "ucsc/per/meta.tsv",
    },
    "ATAC": {
        "excitatory_neurons": "ucsc/ex-neu/ga/meta.tsv",
        "glia": "ucsc/glia/ga/meta.tsv",
        "interneurons": "ucsc/in/ga/meta.tsv",
    },
}
ATLAS_COLUMNS = {
    "Cell_ID": "source_cell_id",
    "Dataset": "source_dataset",
    "Sample": "source_sample_id",
    "Individual": "source_donor_id",
    "Age": "age",
    "Age_Range": "age_range",
    "Region": "brain_region",
    "Region_Broad": "brain_region_broad",
    "PMI": "postmortem_interval",
    "Chemistry": "chemistry",
    "Lineage": "lineage",
}
RNA_COLUMNS = {
    "Age_(days)": "age_days",
    "Sex": "sex",
    "Sex_Original": "sex_original",
    "Seurat_clusters": "atlas_cluster",
}
LINEAGE_COLUMNS = {
    "Cell_ID": "source_cell_id",
    "cellId": "source_cell_id",
    "Dataset": "source_dataset",
    "Sample": "source_sample_id",
    "Pseudotime": "pseudotime",
    "Cell_Type": "lineage_cell_type",
    "Seurat_Clusters": "lineage_cluster",
    "Cluster": "lineage_cluster",
}
LINEAGE_FIELDS = ["lineage_view", "lineage_cell_type", "lineage_cluster", "pseudotime"]
OUTPUT_COLUMNS = [
    "cell_id", "modality", "source_cell_id", "sample_id", "source_dataset",
    "source_sample_id", "source_donor_id", "brain_region", "brain_region_broad",
    "age", "age_range", "age_days", "sex", "sex_original", "postmortem_interval",
    "chemistry", "lineage", "atlas_cluster", *LINEAGE_FIELDS,
]


def verify_sources():
    with (INPUT_DIR / "source_manifest.tsv").open(newline="") as handle:
        entries = list(csv.DictReader(handle, delimiter="\t"))
    expected = set(FULL_ATLAS.values())
    for views in LINEAGE_VIEWS.values():
        expected.update(views.values())
    if len(entries) != len(expected) or {entry["path"] for entry in entries} != expected:
        raise ValueError("Source manifest does not list each required UCSC table exactly once")

    for entry in entries:
        path = INPUT_DIR / entry["path"]
        with path.open("rb") as handle:
            checksum = file_digest(handle, "sha256").hexdigest()
        if checksum != entry["sha256"] or path.stat().st_size != int(entry["bytes"]):
            raise ValueError(f"Source checksum or size mismatch for {path}")


def read_indexed_metadata(relative_path, columns, *, allow_missing_columns=False):
    # Each lineage view supplies its own cell-ID spelling and annotation fields.
    path = INPUT_DIR / relative_path
    usecols = (lambda name: name in columns) if allow_missing_columns else list(columns)
    frame = pd.read_csv(
        path, sep="\t", usecols=usecols, dtype=str, keep_default_na=False,
    ).rename(columns=columns)
    if not frame.columns.is_unique:
        raise ValueError(f"Duplicate annotation fields in {relative_path}")
    frame = frame.set_index("source_cell_id")
    if not frame.index.is_unique or "" in frame.index:
        raise ValueError(f"Duplicate or missing cell IDs in {relative_path}")
    return frame


def load_lineage_views(modality, atlas):
    annotations = []
    for view, path in LINEAGE_VIEWS[modality].items():
        extra = read_indexed_metadata(path, LINEAGE_COLUMNS, allow_missing_columns=True)
        if not extra.index.isin(atlas.index).all():
            raise ValueError(f"{path} contains cell IDs outside the {modality} atlas")

        source = atlas.loc[extra.index, ["source_dataset", "source_sample_id"]]
        extra_dataset = extra["source_dataset"]
        if modality == "RNA":
            # The RNA lineage views call the Velmeshev cohort U01.
            extra_dataset = extra_dataset.replace({"U01": "Velmeshev"})
        if not (
            extra["source_sample_id"].eq(source["source_sample_id"]).all()
            and extra_dataset.eq(source["source_dataset"]).all()
        ):
            raise ValueError(f"Sample or source study mismatch in {path}")
        pd.to_numeric(extra["pseudotime"], errors="raise")
        extra["lineage_view"] = view
        annotations.append(extra.reindex(columns=LINEAGE_FIELDS, fill_value=""))

    overlay = pd.concat(annotations, verify_integrity=True)
    return overlay


def build_cell_table(modality):
    columns = ATLAS_COLUMNS | RNA_COLUMNS if modality == "RNA" else ATLAS_COLUMNS
    atlas = read_indexed_metadata(FULL_ATLAS[modality], columns)
    if atlas[["source_dataset", "source_sample_id", "source_donor_id"]].eq("").to_numpy().any():
        raise ValueError(f"Missing sample, dataset, or donor ID in {modality} atlas")
    overlay = load_lineage_views(modality, atlas)
    result = atlas.join(overlay, how="left", validate="one_to_one")
    if not result.index.equals(atlas.index):
        raise ValueError(f"Cell order changed while joining {modality} metadata")

    result["modality"] = modality
    result["cell_id"] = modality + ":" + result.index.to_series()
    result["sample_id"] = modality + ":" + result["source_sample_id"]
    result[LINEAGE_FIELDS] = result[LINEAGE_FIELDS].fillna("")
    print(f"{modality}: {len(result):,} nuclei, {len(overlay):,} with a lineage view")
    return result.reset_index().reindex(columns=OUTPUT_COLUMNS, fill_value="")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESOURCE_DIR / "cell_metadata.tsv.gz")
    args = parser.parse_args()
    if os.path.lexists(args.output):
        parser.error(f"Output already exists: {args.output}")
    verify_sources()
    with TemporaryDirectory(dir=args.output.parent, prefix=".cells-") as directory:
        temporary = Path(directory) / args.output.name
        with temporary.open("wb") as file, gzip.GzipFile(
            filename="", mode="wb", fileobj=file, compresslevel=5, mtime=0,
        ) as compressed, io.TextIOWrapper(compressed, encoding="utf-8", newline="") as table:
            for modality in FULL_ATLAS:
                cells = build_cell_table(modality)
                cells.to_csv(table, sep="\t", index=False, header=modality == "RNA")
                del cells
        os.link(temporary, args.output)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
