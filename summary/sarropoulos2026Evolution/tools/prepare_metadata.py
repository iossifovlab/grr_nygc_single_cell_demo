"""Reconstruct the study's cell and sample metadata from matrix annotations and Table S1."""

import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from anndata.io import read_elem
import h5py
import pandas as pd

STUDY = Path(__file__).resolve().parents[1]
SPECIES = ("bonobo", "human", "macaque", "marmoset", "mouse", "opossum")
PAIRED = {"bonobo", "macaque", "marmoset"}
WORKBOOK = "EMS212840-supplement-table_S1.xlsx"
WORKBOOK_URL = "https://pmc.ncbi.nlm.nih.gov/articles/instance/7618896/bin/" + WORKBOOK
WORKBOOK_SHA256 = "f25759f3c262677daf04c877e53c06bd995c0e9d7799fdf2fc9f0d33703f68b6"
WORKBOOK_BYTES = 1951052
SHEET = "S1_single_cell_sample_metadata"

TABLE_FIELDS = (
    "Data_source", "Sample_source", "IndividualID", "Sex", "Stage_precise",
    "Stage_group", "Stage_corresponding", "Tissue", "Tissue_fragment",
    "RQN_total", "RQN_cytoplasm", "Nuclei_preparation", "Chromium_version",
    "Input_nuclei", "cDNA_conc (ng/ul)", "Sample_index", "Seq_platform",
    "Matched_libraries", "Match_level", "Comments",
)
MATRIX_FIELDS = {
    "Stage_group": "stage_group",
    "Stage_precise": "stage_precise",
    "IndividualID": "individual_id",
    "Species": "species",
    "Tissue": "tissue",
}
CELL_COLUMNS = (
    "cell_id", "species", "source_cell_id", "barcode", "sample_id", "has_rna", "has_atac",
    "rna_library_id", "rna_source_library_name", "rna_cell_type",
    "rna_developmental_state", "rna_precise_label",
    "atac_library_id", "atac_source_library_name", "atac_cell_type",
    "atac_developmental_state", "atac_precise_label", "rna_subtype",
    "rna_stage_group", "rna_stage_precise", "rna_annotation_source",
    "atac_stage_group", "atac_cell_type_prediction_score",
    "atac_developmental_state_prediction_score", "atac_precise_label_prediction_score",
    "atac_subtype", "atac_stage_precise", "atac_annotation_source",
)


def source_matrix(species, modality, work, use_grr_inputs):
    group = "rna_expression_matrix" if modality == "rna" else "atac_matrix"
    resource = STUDY / group / species
    suffix = "annotated_with_gene_ids.h5ad" if modality == "rna" else "annotated.h5ad"
    name = f"{species}_{modality}_sce.{suffix}"
    if use_grr_inputs:
        path = resource / name
        if not path.is_file():
            raise FileNotFoundError(path)
        return path
    path = work / name
    subprocess.run(
        [sys.executable, str(resource / "data_prep.py"), "--output", str(path),
         "--scratch-dir", str(work)], check=True
    )
    return path


def workbook(work, use_grr_inputs):
    path = STUDY / "supplementary_table" / "S1" / WORKBOOK
    if not use_grr_inputs:
        path = work / WORKBOOK
        with urlopen(WORKBOOK_URL, timeout=120) as response, path.open("xb") as handle:
            shutil.copyfileobj(response, handle, length=1024 * 1024)
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if path.stat().st_size != WORKBOOK_BYTES or digest != WORKBOOK_SHA256:
        raise ValueError(f"Unexpected Table S1 workbook bytes: {path}")
    return pd.read_excel(path, sheet_name=SHEET)


def observations(species, modality, work, use_grr_inputs):
    path = source_matrix(species, modality, work, use_grr_inputs)
    with h5py.File(path, "r") as handle:
        obs = read_elem(handle["obs"])
    if not obs.index.is_unique or obs.index.hasnans:
        raise ValueError(f"Invalid observation IDs in {path}")
    if "cell" in obs and not (obs["cell"].astype(str).to_numpy() == obs.index.to_numpy()).all():
        raise ValueError(f"Observation ID and cell metadata disagree in {path}")
    source_ids = obs.index.to_series()
    split = source_ids.str.rsplit("#", n=1, expand=True)
    if split.shape[1] != 2 or split.isna().any().any():
        raise ValueError(f"Expected source library and barcode in {path}")
    capture = split[0].str.split("_", n=1).str[0]
    if species in PAIRED:
        numbers = capture.str.extract(r"^sm(\d+)$", expand=False)
        if numbers.isna().any():
            raise ValueError(f"Unexpected multiome capture in {path}")
        library = ("MSN" if modality == "rna" else "msa") + numbers
    else:
        library = capture
    obs["source_cell_id"] = source_ids
    obs["barcode"] = split[1]
    obs["source_library_name"] = split[0]
    obs["library_id"] = library
    obs["sample_id"] = species + ":" + capture
    return obs


def table_fields(name):
    return re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")


def sample_records(species, modality, obs, lookup):
    for sample_id, group in obs.groupby("sample_id", sort=False):
        library_ids = group["library_id"].unique()
        names = group["source_library_name"].unique()
        if len(library_ids) != 1 or len(names) != 1:
            raise ValueError(f"Inconsistent source libraries for {sample_id}")
        key = (species, modality.upper(), library_ids[0])
        data = lookup.get(key)
        record = {"sample_id": sample_id, "species": species,
                  f"{modality}_library_id": key[2],
                  f"{modality}_source_library_name": names[0]}
        for field in TABLE_FIELDS:
            value = data[field] if data is not None else None
            if field == "RQN_cytoplasm" and pd.notna(value):
                value = str(value)
            record[f"{modality}_{table_fields(field)}"] = value
        record[f"{modality}_in_table_s1"] = data is not None
        for field, suffix in MATRIX_FIELDS.items():
            if field not in group:
                continue
            values = group[field].dropna().unique()
            if len(values) > 1:
                raise ValueError(f"Multiple {field} values for {sample_id}: {values}")
            if len(values):
                record[f"{modality}_matrix_{suffix}"] = values[0]
        yield record


def cell_records(species, modality, obs):
    output = obs[["source_cell_id", "barcode", "sample_id"]].copy()
    output["species"] = species
    output["cell_id"] = species + ":" + obs["source_cell_id"]
    output[f"has_{modality}"] = True
    output[f"{modality}_library_id"] = obs["library_id"]
    output[f"{modality}_source_library_name"] = obs["source_library_name"]
    if modality == "atac" and species not in PAIRED:
        fields = {"rna_cell_type": "cell_type", "rna_dev_state": "developmental_state",
                  "rna_precisest_label": "precise_label",
                  "rna_cell_type_predScore": "cell_type_prediction_score",
                  "rna_dev_state_predScore": "developmental_state_prediction_score",
                  "rna_precisest_label_predScore": "precise_label_prediction_score",
                  "Stage_group": "stage_group"}
    else:
        fields = {"cell_type": "cell_type", "dev_state": "developmental_state",
                  ("precisest_label" if "precisest_label" in obs else "precLab"): "precise_label",
                  "subtype": "subtype", "Stage_group": "stage_group",
                  "Stage_precise": "stage_precise", "annotation_source": "annotation_source"}
    for field, suffix in fields.items():
        if field in obs:
            output[f"{modality}_{suffix}"] = obs[field]
    return output.reset_index(drop=True)


def make_samples(frames, lookup):
    groups = {}
    for (species, modality), obs in frames.items():
        for record in sample_records(species, modality, obs, lookup):
            groups.setdefault(record["sample_id"], {}).update(record)
    table = pd.DataFrame(groups.values()).sort_values("sample_id").reset_index(drop=True)
    for name, suffix in (("individual_id", "individualid"), ("sex", "sex"),
                         ("stage_group", "stage_group"), ("stage_precise", "stage_precise"),
                         ("tissue", "tissue")):
        values = table[f"rna_{suffix}"].combine_first(table[f"atac_{suffix}"])
        if name == "stage_group":
            values = values.combine_first(table["rna_matrix_stage_group"]).combine_first(table["atac_matrix_stage_group"])
        table[name] = values
    columns = ["sample_id", "species"]
    for modality in ("rna", "atac"):
        columns.extend(f"{modality}_{suffix}" for suffix in
                       ("library_id", "source_library_name", *(table_fields(f) for f in TABLE_FIELDS), "in_table_s1"))
    columns.extend(("individual_id", "sex", "stage_group", "stage_precise", "tissue"))
    for modality in ("rna", "atac"):
        columns.extend(f"{modality}_matrix_{suffix}" for suffix in MATRIX_FIELDS.values()
                       if f"{modality}_matrix_{suffix}" in table)
    return table.reindex(columns=columns)


def make_cells(frames):
    by_modality = {modality: pd.concat([cell_records(species, modality, obs)
                                      for (species, mode), obs in frames.items() if mode == modality],
                                     ignore_index=True) for modality in ("rna", "atac")}
    keys = ["cell_id", "species", "source_cell_id", "barcode", "sample_id"]
    table = by_modality["rna"].merge(by_modality["atac"], how="outer", on=keys, validate="one_to_one")
    for field in ("has_rna", "has_atac"):
        table[field] = table[field].eq(True)
    if not table["cell_id"].is_unique:
        raise ValueError("Nucleus IDs collide between captures")
    return table.reindex(columns=CELL_COLUMNS).sort_values("cell_id").reset_index(drop=True)


def main(kind):
    parser = argparse.ArgumentParser(description=__doc__)
    default = STUDY / ("cell_meta_data/cell_metadata.csv.gz" if kind == "cells"
                       else "samples_meta_data/sample_metadata.csv.gz")
    parser.add_argument("--output", type=Path, default=default)
    parser.add_argument("--scratch-dir", type=Path)
    parser.add_argument("--use-grr-inputs", action="store_true",
                        help="Use the study's final annotated matrices and Table S1 already in the GRR")
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.scratch_dir) as scratch:
        work = Path(scratch)
        frames = {(species, modality): observations(species, modality, work, args.use_grr_inputs)
                  for species in SPECIES for modality in ("rna", "atac")}
        if kind == "samples":
            source = workbook(work, args.use_grr_inputs)
            lookup = {}
            for row in source.to_dict("records"):
                key = (row["Species"].lower(), row["Data_modality"], row["LibraryID"])
                if key in lookup:
                    raise ValueError(f"Duplicate Table S1 key: {key}")
                lookup[key] = row
            table = make_samples(frames, lookup)
        else:
            table = make_cells(frames)
        with TemporaryDirectory(dir=output.parent) as staging:
            pending = Path(staging) / output.name
            table.to_csv(pending, index=False, compression="gzip")
            os.link(pending, output)
    print(f"Wrote {len(table):,} rows to {output}")


if __name__ == "__main__":
    raise SystemExit("Use cell_meta_data/data_prep.py or samples_meta_data/data_prep.py")
