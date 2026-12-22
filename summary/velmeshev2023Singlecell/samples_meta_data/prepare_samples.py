"""Build the assay-specific sample table from the retained UCSC and Data S1 files."""

import argparse
from hashlib import file_digest
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd


RESOURCE_DIR = Path(__file__).resolve().parent
INPUT_DIR = RESOURCE_DIR / "inputs"
S1_FILE = "NIHMS1972877-supplement-Data_S1.xlsx"
SOURCE_SHA256 = {
    "rna_meta.tsv": "dae25e8fd27c327707eae88a7d4c4aae54d704cd3a8ee13d07c356e89978c18b",
    "atac_meta.tsv": "afa786c96f24014e77b17052d2294375601f5517ce9449258509c7b027b2396a",
    S1_FILE: "72edad3894eac42fe64da8f746eb181549d144341d0ed7a7ead06953a1139c39",
}
SAMPLE_KEY = ["source_dataset", "source_sample_id"]
UCSC_COLUMNS = {
    "Dataset": "source_dataset",
    "Sample": "source_sample_id",
    "Individual": "source_donor_id",
    "Age": "age",
    "Age_Range": "age_range",
    "Region": "brain_region",
    "Region_Broad": "brain_region_broad",
    "PMI": "postmortem_interval",
    "Chemistry": "chemistry",
}
UCSC_RNA_COLUMNS = {
    "Age_(days)": "age_days",
    "Sex": "sex",
    "Sex_Original": "sex_original",
}
S1_COLUMNS = {
    "dataset": "source_dataset",
    "sample": "source_sample_id",
    "chemistry": "s1_chemistry",
    "Nemo sample name": "nemo_sample_name",
}
OUTPUT_COLUMNS = [
    "sample_id",
    "modality",
    *SAMPLE_KEY,
    "source_donor_id",
    "n_nuclei",
    "brain_region",
    "brain_region_broad",
    "age",
    "age_range",
    "age_days",
    "sex",
    "sex_original",
    "postmortem_interval",
    "chemistry",
    "s1_chemistry",
    "nemo_sample_name",
]


def verify_sources():
    for name, expected in SOURCE_SHA256.items():
        with (INPUT_DIR / name).open("rb") as handle:
            actual = file_digest(handle, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"SHA-256 mismatch for {name}: {actual}")


def sample_rows(path, modality, columns):
    nuclei = pd.read_csv(
        path, sep="\t", usecols=list(columns), dtype=str, keep_default_na=False,
    ).rename(columns=columns)
    if nuclei[[*SAMPLE_KEY, "source_donor_id"]].eq("").to_numpy().any():
        raise ValueError(f"{path.name} contains a missing sample, dataset, or donor ID")
    samples = nuclei.drop_duplicates()
    conflicts = samples.loc[samples.duplicated(SAMPLE_KEY, keep=False), SAMPLE_KEY]
    if not conflicts.empty:
        raise ValueError(
            f"Inconsistent sample metadata in {path.name}: "
            f"{conflicts.drop_duplicates().head().to_dict(orient='records')}"
        )

    counts = nuclei.groupby(SAMPLE_KEY).size().rename("n_nuclei")
    samples = samples.join(counts, on=SAMPLE_KEY, validate="one_to_one")
    if int(samples["n_nuclei"].sum()) != len(nuclei):
        raise ValueError(f"Sample counts do not account for every nucleus in {path.name}")
    samples["modality"] = modality
    samples["sample_id"] = modality + ":" + samples["source_sample_id"]
    return samples.sort_values(SAMPLE_KEY)


def add_s1_fields(rna):
    s1 = pd.read_excel(
        INPUT_DIR / S1_FILE, sheet_name="sample_metadata", usecols=list(S1_COLUMNS),
        dtype=str, keep_default_na=False,
    ).rename(columns=S1_COLUMNS)
    s1["nemo_sample_name"] = s1["nemo_sample_name"].replace("NA", "")
    joined = rna.merge(s1, on=SAMPLE_KEY, how="outer", validate="one_to_one", indicator=True)
    unmatched = joined.loc[joined["_merge"] != "both", [*SAMPLE_KEY, "_merge"]]
    if not unmatched.empty:
        raise ValueError(f"Unmatched Data S1 keys: {unmatched.head().to_dict(orient='records')}")
    return joined.drop(columns="_merge")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESOURCE_DIR / "sample_metadata.tsv")
    args = parser.parse_args()
    if os.path.lexists(args.output):
        parser.error(f"Output already exists: {args.output}")

    verify_sources()
    rna = sample_rows(INPUT_DIR / "rna_meta.tsv", "RNA", UCSC_COLUMNS | UCSC_RNA_COLUMNS)
    rna = add_s1_fields(rna)
    atac = sample_rows(INPUT_DIR / "atac_meta.tsv", "ATAC", UCSC_COLUMNS)
    for column in OUTPUT_COLUMNS:
        if column not in atac:
            atac[column] = ""

    table = pd.concat([rna, atac], ignore_index=True)[OUTPUT_COLUMNS]
    if not table["sample_id"].is_unique:
        raise ValueError("Sample IDs are not unique")
    with TemporaryDirectory(dir=args.output.parent, prefix=".samples-") as directory:
        temporary = Path(directory) / args.output.name
        table.to_csv(temporary, sep="\t", index=False)
        os.link(temporary, args.output)

    for modality, rows in table.groupby("modality", sort=False):
        print(
            f"{modality}: {len(rows):,} samples, {rows['source_donor_id'].nunique():,} donors, "
            f"{rows['n_nuclei'].sum():,} nuclei"
        )
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
