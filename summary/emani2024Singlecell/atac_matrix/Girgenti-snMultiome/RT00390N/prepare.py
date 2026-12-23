"""Download and convert the published GEO ATAC matrix, barcodes, and peak BED to H5AD."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import sys


sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from prepare_sources import source_downloads, geo_inputs

import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import _fast_matrix_market, mmread


ROOT = Path(__file__).resolve().parent
BLOCK_SIZE = 2_000_000


def axis_digest(values):
    return hashlib.sha256("\n".join(values).encode()).hexdigest()


def read_annotations(paths, manifest):
    sample = manifest["sample_id"]
    with gzip.open(paths["barcodes"], "rt", encoding="ascii") as stream:
        barcodes = pd.Index(stream.read().splitlines(), dtype=object, name="barcode")
    if not barcodes.is_unique or not barcodes.str.startswith(f"{sample}#").all():
        raise ValueError("Expected unique barcodes with the published sample prefix")
    if axis_digest(barcodes) != manifest["barcode_order_sha256"]:
        raise ValueError("Barcode order differs from the verified GEO data")
    obs = pd.DataFrame(
        {"sample_id": pd.Categorical([sample] * len(barcodes)),
         "source_matrix_column": np.arange(1, len(barcodes) + 1)},
        index=barcodes,
    )

    columns = ["chromosome", "start", "end", "bed_name", "bed_score", "bed_strand"]
    var = pd.read_csv(
        paths["peaks"], sep="\t", header=None, names=columns,
        dtype={"chromosome": str, "start": np.int64, "end": np.int64,
               "bed_name": str, "bed_score": np.float64, "bed_strand": str},
        keep_default_na=False,
    )
    var.index = pd.Index(
        var["chromosome"] + ":" + var["start"].astype(str) + "-" + var["end"].astype(str),
        dtype=object,
        name="peak_id",
    )
    if not var.index.is_unique or not ((var["start"] >= 0) & (var["end"] > var["start"])).all():
        raise ValueError("Expected unique, valid BED intervals")
    if axis_digest(var.index) != manifest["feature_order_sha256"]:
        raise ValueError("Peak order differs from the verified GEO data")
    var["assembly"] = manifest["reference_assembly"]
    var["source_peak_row"] = np.arange(1, len(var) + 1)
    return obs, var


def read_counts(path, shape, expected_entries):
    with gzip.open(path, "rt", encoding="ascii") as stream:
        header = stream.readline().split()
    if header != ["%%MatrixMarket", "matrix", "coordinate", "real", "general"]:
        raise ValueError("Expected a general real Matrix Market coordinate file")
    # The default worker count can exceed the number of CPUs allocated to a job.
    _fast_matrix_market.PARALLELISM = 2
    source = mmread(path, spmatrix=False)
    if source.shape != shape or source.nnz != expected_entries:
        raise ValueError("Matrix dimensions or entry count differ from the GEO evidence")
    for start in range(0, source.nnz, BLOCK_SIZE):
        values = source.data[start:start + BLOCK_SIZE]
        if (
            not np.isfinite(values).all()
            or (values <= 0).any()
            or (values > np.iinfo(np.int32).max).any()
            or (values != np.trunc(values)).any()
        ):
            raise ValueError("Expected positive integral ATAC counts")
    matrix = source.astype(np.int32).transpose().tocsr()
    if matrix.nnz != source.nnz:
        raise ValueError("Source contains repeated matrix coordinates")
    return matrix


def main(argv=None, downloads=None):
    manifest = json.loads((ROOT / "source_manifest.json").read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / f'{manifest["sample_id"]}.h5ad')
    args = parser.parse_args(argv)
    with source_downloads(downloads) as sources, TemporaryDirectory(prefix="emani-members-") as directory:
        paths = geo_inputs(manifest, sources, Path(directory))
        obs, var = read_annotations(paths, manifest)
        matrix = read_counts(paths["matrix"], (len(var), len(obs)), manifest["matrix_entries"])
        data = ad.AnnData(X=matrix, obs=obs, var=var)
        with TemporaryDirectory(prefix=".prepare-", dir=args.output.parent) as directory:
            staged = Path(directory) / args.output.name
            data.write_h5ad(staged, compression="gzip")
            staged.replace(args.output)
        print(f"Wrote {data.n_obs:,} nuclei × {data.n_vars:,} peaks with {matrix.nnz:,} counts to {args.output}")


if __name__ == "__main__":
    main()
