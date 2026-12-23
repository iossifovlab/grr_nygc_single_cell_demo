"""Summarize the published GEO sample labels and their tissue memberships."""

import argparse
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory

import pandas as pd


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "tools"))
from download_inputs import acquire, records

GEO = "GSE288730_250204_cell_metadata.csv.gz"
WORKBOOK = "NIHMS2215099-supplement-Table_S1.xlsx"
AGES = {"1-month": 1, "5-month": 5, "21-month": 21}
TABLE_AGES = {"Young": "1-month", "Adult": "5-month", "Aged": "21-month"}
MUSCLE = {"Muscle(gastrocnemius)": "Muscle", "Muscle(quadriceps)": "Muscle"}


def join_animals(samples, workbook_path):
    workbook = pd.read_excel(workbook_path, sheet_name="S1", header=1, usecols="A:G")
    workbook = workbook.rename(
        columns={
            "Mouse ID": "mouse_id",
            "Sample name": "s1_sample_name",
            "Aged group": "s1_age_group",
            "Sex": "s1_sex",
            "Date of birth": "date_of_birth",
            "Date of death": "date_of_death",
            "Age (Days)": "age_days",
        }
    )
    if workbook.isna().any().any() or not workbook["mouse_id"].is_unique:
        raise ValueError("Unexpected missing fields or repeated mouse IDs in Table S1")
    if set(workbook["s1_sample_name"]) - set(samples["sample_id"]):
        raise ValueError("A Table S1 sample label is absent from the GEO metadata")
    table = samples.merge(
        workbook, left_on="sample_id", right_on="s1_sample_name",
        how="left", validate="one_to_one", indicator="s1_join",
    )
    matched = table["s1_join"].eq("both")
    paired = table.loc[matched]
    if not paired["s1_age_group"].map(TABLE_AGES).eq(paired["geo_age"]).all():
        raise ValueError("Table S1 and GEO age groups differ")
    if not paired["s1_sex"].eq(paired["geo_sex"]).all():
        raise ValueError("Table S1 and GEO sex labels differ")
    table["s1_matched"] = matched
    del table["s1_join"]
    for col in ("mouse_id", "age_days"):
        table[col] = table[col].astype("Int64")
    for col in ("date_of_birth", "date_of_death"):
        table[col] = table[col].dt.strftime("%Y-%m-%d")
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "samples.tsv")
    parser.add_argument("--input-dir", type=Path, help="Optional directory of previously downloaded originals")
    parser.add_argument("--scratch", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(dir=args.scratch) as work:
        inputs = {record["filename"]: acquire(record, work, args.input_dir) for record in records(ROOT)}
        prepare(args.output, inputs[GEO], inputs[WORKBOOK])


def prepare(output, geo_path, workbook_path):
    cols = ["Sample", "Age", "Sex", "Tissue", "experiment"]
    parts = []
    for chunk in pd.read_csv(
        geo_path, usecols=cols, dtype=str, keep_default_na=False, chunksize=350_000
    ):
        if chunk[cols].eq("").any().any():
            raise ValueError("Empty required sample metadata")
        parts.append(chunk.groupby(cols, sort=False).size().rename("n_nuclei").reset_index())
    rows = pd.concat(parts, ignore_index=True)
    rows["tissue_group"] = rows["Tissue"].replace(MUSCLE)
    samples = []
    for sample_id, data in rows.groupby("Sample", sort=True):
        if data["Age"].nunique() != 1 or data["Sex"].nunique() != 1:
            raise ValueError(f"Conflicting age or sex for {sample_id}")
        age = data["Age"].iloc[0]
        samples.append(
            {
                "sample_id": sample_id,
                "geo_age": age,
                "age_months": AGES[age],
                "geo_sex": data["Sex"].iloc[0],
                "n_nuclei": data["n_nuclei"].sum(),
                "n_tissue_groups": data["tissue_group"].nunique(),
                "geo_tissues": "|".join(sorted(data["Tissue"].unique())),
                "geo_experiments": "|".join(sorted(data["experiment"].unique())),
            }
        )
    table = join_animals(pd.DataFrame(samples), workbook_path)
    with NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=output.parent, delete=False
    ) as stream:
        table.to_csv(stream, sep="\t", index=False, lineterminator="\n")
        temp_path = Path(stream.name)
    temp_path.replace(output)
    output.chmod(0o644)
    print(
        f"{len(table):,} sample labels, {table['n_nuclei'].sum():,} nuclei, "
        f"{table['s1_matched'].sum():,} Table S1 mouse records"
    )


if __name__ == "__main__":
    main()
