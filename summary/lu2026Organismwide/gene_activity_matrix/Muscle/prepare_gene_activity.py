"""Download the published gene-count H5AD and add gene symbols in a standalone file."""

import argparse
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

from anndata.io import write_elem
import h5py

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1] / "tools"))
from download_inputs import acquire, records, verify


def annotate(path):
    with h5py.File(path, "r+") as result:
        var = result["var"]
        symbols = var[var.attrs["_index"]].asstr()[:]
        columns = list(var.attrs.get("column-order", []))
        if "gene_symbol" in columns:
            if (var["gene_symbol"].asstr()[:] != symbols).any():
                raise ValueError("Published gene_symbol differs from var_names")
        else:
            write_elem(var, "gene_symbol", symbols)
            var.attrs["column-order"] = columns + ["gene_symbol"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--input-dir", type=Path, help="Optional directory of previously downloaded originals")
    args = parser.parse_args()
    record = records(ROOT)[0]
    output = (args.output or ROOT / record["filename"].replace("_gene_count", "_gene_activity")).absolute()
    with TemporaryDirectory(prefix=".building.", dir=output.parent) as directory:
        origin = acquire(record, directory, args.input_dir)
        temp = Path(directory) / record["filename"]
        if origin != temp:
            if origin.resolve() == output.resolve():
                raise ValueError("The published input and annotated output must differ")
            shutil.copyfile(origin, temp)
            verify(temp, record)
        annotate(temp)
        temp.chmod(0o644)
        temp.replace(output)
    print(output)


if __name__ == "__main__":
    main()
