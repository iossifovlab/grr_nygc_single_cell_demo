"""Build the atlas nucleus table and verify the published cross-release identifiers."""

from __future__ import annotations

import argparse
import gzip
import io
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata
import h5py
import pandas as pd

ROOT = Path(__file__).resolve().parent
TOOLS = ROOT.parent / "tools"
sys.path.insert(0, str(TOOLS))
from download_inputs import acquire, expand_loom, verify_file
from fragment_tools import compile_htslib
ATAC_FIELDS = (
    "CellID", "Name", "Id", "Donor", "Shortname", "Method", "Class", "ClusterName",
    "Clusters", "Clusters_main", "Age", "Tissue", "regions", "SEX", "Chemistry",
    "barcode", "passed_filters", "Transcriptome", "NPeaks", "FRIP", "FRtss",
)
RNA_FIELDS = (
    "ClusterName", "Clusters", "Shortname", "donor_id", "cell_type", "cell_type_ontology_term_id",
    "tissue", "tissue_ontology_term_id", "development_stage", "development_stage_ontology_term_id",
    "sex", "assay", "TotalUMI", "observation_joinid",
)


def write_table(frame, path):
    stage = path.with_suffix(path.suffix + ".tmp")
    with stage.open("wb") as raw, gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0) as zipped:
        with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as text:
            frame.to_csv(text, sep="\t", index=False, lineterminator="\n")
    stage.replace(path)


def extract(atac, rna, work):
    # Read only the columns needed by the final cell table.
    with h5py.File(atac, "r") as loom:
        fields = loom["col_attrs"]
        atlas = pd.DataFrame({
            name: (fields[name].asstr()[:] if h5py.check_string_dtype(fields[name].dtype) else fields[name][:])
            for name in ATAC_FIELDS
        })
    write_table(atlas, work / "atac_obs.tsv.gz")
    expression = anndata.read_h5ad(rna, backed="r")
    try:
        obs = expression.obs[list(RNA_FIELDS)].reset_index()
        if obs.columns[0] != "CellID":
            raise ValueError("Unexpected published RNA observation index")
        write_table(obs, work / "rna_obs.tsv.gz")
    finally:
        expression.file.close()


def keyed(frame, column, count):
    index = pd.Index(frame[column])
    if len(index) != count or not index.is_unique or index.isna().any() or "" in index:
        raise ValueError(f"Unexpected count or uniqueness for {column}")
    return frame.set_index(column, drop=False)


def build(work, output):
    atlas = keyed(pd.read_csv(work / "atac_obs.tsv.gz", sep="\t", keep_default_na=False), "CellID", 526094)
    rna = keyed(pd.read_csv(work / "rna_obs.tsv.gz", sep="\t", keep_default_na=False), "CellID", 166785)
    sample = keyed(pd.read_csv(work / "samples.tsv.gz", sep="\t", keep_default_na=False), "sample_id", 147)
    cluster = keyed(pd.read_excel(work / "41586_2024_7234_MOESM4_ESM.xlsx", sheet_name="Sheet1"), "Cluster", 135)
    fragments = keyed(pd.read_csv(work / "fragment_counts.tsv", sep="\t"), "CellID", 166785)

    ids = atlas["CellID"].str.extract(r"^(10X(\d+_\d+)):([ACGT]+)$")
    if not ids[0].eq(atlas["Name"]).all() or not atlas["barcode"].eq(ids[2] + "-1").all():
        raise ValueError("Published ATAC barcode fields disagree")
    if set(ids[1]) != set(sample.loc[sample["included"], "sample_id"]):
        raise ValueError("Included sample IDs differ from the ATAC namespace")
    if not rna.index.isin(atlas.index).all() or set(fragments.index) != set(rna.index):
        raise ValueError("RNA or fragment barcodes disagree with the ATAC namespace")
    if not atlas.index[atlas.index.isin(rna.index)].equals(rna.index):
        raise ValueError("Shared nucleus order differs from the RNA source")
    if not atlas["Method"].eq("rnaXatac").eq(atlas.index.isin(rna.index)).all():
        raise ValueError("Assay metadata disagrees with observed RNA membership")
    if set(atlas["Clusters"]) != set(cluster.index):
        raise ValueError("Cluster IDs differ from the S2 namespace")
    if not atlas["ClusterName"].eq(atlas["Clusters"].map(cluster["Cluster name"])).all():
        raise ValueError("Cluster labels differ from S2")
    if not atlas["Class"].eq(atlas["Clusters"].map(cluster["Class"])).all():
        raise ValueError("Class labels differ from S2")
    for column in ("ClusterName", "Clusters", "Shortname"):
        left = atlas.loc[rna.index, column]
        if not left.eq(rna[column]).all():
            raise ValueError(f"RNA and atlas {column} disagree on shared IDs")

    out = atlas.rename(columns={"barcode": "atac_barcode"}).copy()
    out.insert(1, "barcode", out["CellID"])
    out.insert(2, "sample_id", ids[1])
    out.insert(3, "class", out["Class"])
    for name in ("Source_ID", "Region", "Age_PCW", "TYPE"):
        out[f"S1_{name}"] = out["sample_id"].map(sample[name])
    for name in ("Full Name", "AutoAnnotation", "MostCommonRegion"):
        out[f"S2_{name.replace(' ', '_')}"] = out["Clusters"].map(cluster[name])
    out["has_measured_rna"] = out.index.isin(rna.index)
    out["has_indexed_fragments"] = out.index.isin(fragments.index)
    out["fragment_rows"] = fragments["fragment_rows"].reindex(out.index).astype("Int64")
    for name in RNA_FIELDS:
        out[f"rna_{name}"] = rna[name].reindex(out.index)
    if len(out) != 526094 or int(out["fragment_rows"].sum()) != 4567047077:
        raise ValueError("Unexpected output coverage")
    write_table(out, output)
    print(f"{len(out):,} nuclei, {out['has_measured_rna'].sum():,} with measured RNA and fragments")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path)
    parser.add_argument("--input-dir", type=Path, help="Optional verified downloads in their original staging layout")
    parser.add_argument("--output", type=Path, default=ROOT / "cells.tsv.gz")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    manifest = json.loads((ROOT / "source_manifest.json").read_text())
    inputs = {Path(entry["filename"]).name: entry for entry in manifest}
    loom_manifest = json.loads((ROOT.parent / "atac_matrix/source_manifest.json").read_text())
    if loom_manifest["gzip"]["sha256"] != inputs["atac_obs.tsv.gz"]["upstream"]["sha256"]:
        raise ValueError("The recorded atlas source checksums disagree")

    with tempfile.TemporaryDirectory(prefix="mannens-cells-", dir=args.scratch) as temporary:
        work = Path(temporary)
        compressed = acquire(inputs["atac_obs.tsv.gz"]["upstream"], work, args.input_dir)
        loom = expand_loom(compressed, work / "Pool_peaks.loom", loom_manifest["loom"])
        rna = acquire(inputs["rna_obs.tsv.gz"]["upstream"], work, args.input_dir)
        extract(loom, rna, work)
        loom.unlink()
        compressed.unlink()
        rna.unlink()

        # Rebuild the sample table from its original download records.
        command = [
            sys.executable, str(ROOT.parent / "samples_meta_data/prepare_samples.py"),
            "--scratch", str(work), "--output", str(work / "samples.tsv.gz"),
        ]
        if args.input_dir is not None:
            command.extend(["--input-dir", str(args.input_dir.resolve())])
        subprocess.run(command, check=True)
        workbook = acquire(inputs["41586_2024_7234_MOESM4_ESM.xlsx"]["upstream"], work, args.input_dir)

        fragments = acquire(inputs["fragment_counts.tsv.gz"]["upstream"], work, args.input_dir)
        counter = compile_htslib(TOOLS / "count_fragment_cells.cc", work / "count_fragment_cells")
        with (work / "fragment_counts.tsv").open("w") as output:
            subprocess.run([str(counter), str(fragments)], stdout=output, check=True)
        for name in ("atac_obs.tsv.gz", "rna_obs.tsv.gz", "samples.tsv.gz", workbook.name):
            verify_file(work / name, inputs[name])
        with tempfile.TemporaryDirectory(prefix=".prepare-cells-", dir=args.output.parent) as stage:
            staged = Path(stage) / args.output.name
            build(work, staged)
            staged.rename(args.output)


if __name__ == "__main__":
    main()
