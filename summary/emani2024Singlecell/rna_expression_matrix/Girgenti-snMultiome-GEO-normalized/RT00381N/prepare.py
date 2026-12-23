"""Download and convert the published GEO normalized RNA matrix and axes to H5AD."""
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


def read_axis(path, digest, name):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        values = stream.read().splitlines()
    index = pd.Index(values, dtype=object, name=name)
    if not len(index) or not index.is_unique or "" in index:
        raise ValueError(f"Expected nonempty, unique {name} identifiers")
    if hashlib.sha256("\n".join(values).encode()).hexdigest() != digest:
        raise ValueError(f"{name} identifier order differs from the verified GEO file")
    return index


def read_expression(path, shape, entries):
    with gzip.open(path, "rt", encoding="ascii") as stream:
        header = stream.readline().split()
    if header != ["%%MatrixMarket", "matrix", "coordinate", "real", "general"]:
        raise ValueError("Expected a general real Matrix Market coordinate file")
    # Bound the parser's worker count when running multiple resource builds.
    _fast_matrix_market.PARALLELISM = 2
    source = mmread(path, spmatrix=False)
    if source.shape != shape or source.nnz != entries or source.dtype != np.dtype("float64"):
        raise ValueError("Matrix dimensions, entry count, or dtype differ from the GEO source")
    if not np.isfinite(source.data).all():
        raise ValueError("Expected finite normalized expression values")
    matrix = source.transpose().tocsr()
    if matrix.nnz != source.nnz:
        raise ValueError("Source contains repeated matrix coordinates")
    return matrix


def main(argv=None, downloads=None):
    manifest = json.loads((ROOT / "source_manifest.json").read_text())
    sample = manifest["sample_id"]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / f"{sample}.h5ad")
    args = parser.parse_args(argv)
    with source_downloads(downloads) as sources, TemporaryDirectory(prefix="emani-members-") as directory:
        paths = geo_inputs(manifest, sources, Path(directory))
        barcodes = read_axis(paths["barcodes"], manifest["barcode_order_sha256"], "barcode")
        genes = read_axis(paths["genes"], manifest["feature_order_sha256"], "gene_label")
        if not barcodes.str.startswith(f"{sample}#").all():
            raise ValueError("Unexpected barcode sample prefix")
        obs = pd.DataFrame(
            {"sample_id": pd.Categorical([sample] * len(barcodes)),
             "source_matrix_column": np.arange(1, len(barcodes) + 1)},
            index=barcodes,
        )
        var = pd.DataFrame(
            {"published_gene_label": genes.tolist(), "source_gene_row": np.arange(1, len(genes) + 1)},
            index=genes,
        )
        matrix = read_expression(paths["matrix"], (len(genes), len(barcodes)), manifest["matrix_entries"])
        data = ad.AnnData(X=matrix, obs=obs, var=var)
        with TemporaryDirectory(prefix=".prepare-", dir=args.output.parent) as root:
            target = Path(root) / args.output.name
            data.write_h5ad(target, compression="gzip")
            target.replace(args.output)
        print(f"Wrote {data.n_obs:,} nuclei × {data.n_vars:,} genes with {matrix.nnz:,} stored entries to {args.output}")


if __name__ == "__main__":
    main()
