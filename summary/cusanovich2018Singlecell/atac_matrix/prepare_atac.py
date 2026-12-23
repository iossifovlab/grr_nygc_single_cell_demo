"""Convert the published atlas MTX and annotation files to a cell-by-peak H5AD."""

import gzip
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import csr_matrix


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "tools"))
from download_inputs import acquire_inputs, preparation_arguments

PREFIX = "atac_matrix.binary.qc_filtered"
BLOCK_SIZE = 4_000_000


def read_annotations(source_dir):
    cell_ids = pd.Index(
        (source_dir / f"{PREFIX}.cells.txt").read_text().splitlines(),
        dtype=object,
        name="cell",
    )
    peak_ids = pd.Index(
        (source_dir / f"{PREFIX}.peaks.txt").read_text().splitlines(),
        dtype=object,
        name="peak_id",
    )
    if not cell_ids.is_unique or not peak_ids.is_unique:
        raise ValueError("Matrix axis IDs must be unique")

    obs = pd.read_csv(
        source_dir / "cell_metadata.txt",
        sep="\t",
        dtype={
            "cell": object,
            "tissue": object,
            "tissue.replicate": object,
            "id": object,
            "cell_label": object,
        },
    ).set_index("cell")
    if not obs.index.is_unique:
        raise ValueError("Cell metadata barcodes must be unique")
    if not cell_ids.difference(obs.index).empty or not obs.index.difference(cell_ids).empty:
        raise ValueError("Matrix cells and metadata cells do not match")
    obs = obs.loc[cell_ids]
    obs["sample_id"] = obs["tissue.replicate"]

    coordinates = peak_ids.to_series().str.extract(
        r"^(?P<chromosome>chr[^_]+)_(?P<start>\d+)_(?P<end>\d+)$"
    )
    if coordinates.isna().any().any():
        raise ValueError("Unexpected peak identifier format")
    var = coordinates.astype({"chromosome": object, "start": "int64", "end": "int64"})
    if (var["start"] >= var["end"]).any():
        raise ValueError("Peak coordinates must have start < end")
    var["assembly"] = "mm9"
    return obs, var


def read_binary_matrix(source_dir, shape):
    path = source_dir / f"{PREFIX}.mtx.gz"
    with gzip.open(path, "rt") as stream:
        header = stream.readline().split()
    if header != ["%%MatrixMarket", "matrix", "coordinate", "pattern", "general"]:
        raise ValueError("Expected a general Matrix Market pattern matrix")

    # The source uses features as rows and stores entries in column-major
    # order. Its zero-based COO arrays directly encode cell-major CSR.
    coo = mmread(path, spmatrix=False)
    if coo.shape != shape[::-1]:
        raise ValueError(f"Matrix dimensions {coo.shape} do not match its axes")
    peaks, cells = coo.row, coo.col
    del coo
    for start in range(0, len(cells), BLOCK_SIZE):
        stop = min(start + BLOCK_SIZE, len(cells) - 1)
        column_delta = cells[start + 1:stop + 1] - cells[start:stop]
        same_cell = column_delta == 0
        if np.any(column_delta < 0) or np.any(
            same_cell & (peaks[start + 1:stop + 1] <= peaks[start:stop])
        ):
            raise ValueError("Matrix entries are out of order or repeat a coordinate")
    indptr = np.searchsorted(cells, np.arange(shape[0] + 1)).astype(np.int32)
    return csr_matrix(
        (np.ones(len(peaks), dtype=np.uint8), peaks, indptr),
        shape=shape,
    )


def verify_output(path, matrix, obs, var):
    backed = ad.read_h5ad(path, backed="r")
    try:
        if backed.shape != matrix.shape or backed.raw is not None or backed.layers:
            raise ValueError("Unexpected shape, raw matrix, or layers in the H5AD")
        pd.testing.assert_frame_equal(
            backed.obs, obs, check_dtype=False, check_categorical=False, check_index_type=False,
        )
        pd.testing.assert_frame_equal(
            backed.var, var, check_dtype=False, check_categorical=False, check_index_type=False,
        )
    finally:
        backed.file.close()

    with h5py.File(path, "r") as handle:
        group = handle["X"]
        if group.attrs["encoding-type"] != "csr_matrix":
            raise ValueError("H5AD X is not encoded as CSR")
        for name in ("indptr", "indices", "data"):
            values = getattr(matrix, name)
            actual = group[name]
            if actual.shape != values.shape or actual.dtype != values.dtype:
                raise ValueError(f"H5AD X/{name} changed shape or dtype")
            for start in range(0, len(values), BLOCK_SIZE):
                stop = start + BLOCK_SIZE
                np.testing.assert_array_equal(actual[start:stop], values[start:stop])


def prepare(source_dir, output_dir):
    obs, var = read_annotations(source_dir)
    print(f"Reading sparse matrix for {len(obs):,} cells and {len(var):,} peaks", flush=True)
    matrix = read_binary_matrix(source_dir, (len(obs), len(var)))
    data = ad.AnnData(X=matrix, obs=obs, var=var)
    output = output_dir / "atac_binary.h5ad"
    with TemporaryDirectory(prefix=".prepare-", dir=output_dir) as tmp:
        staging = Path(tmp) / output.name
        print(f"Writing {matrix.nnz:,} binary accessibility entries", flush=True)
        data.write_h5ad(staging, compression="gzip")
        verify_output(staging, matrix, obs, var)
        staging.replace(output)
    print(f"Verified and wrote {output.name} ({output.stat().st_size:,} bytes)")


def main():
    args = preparation_arguments(ROOT)
    with TemporaryDirectory(prefix="cusanovich-inputs-") as directory:
        source_dir = Path(directory)
        acquire_inputs(ROOT / "source_manifest.json", source_dir, args.input_dir)
        prepare(source_dir, args.output_dir)


if __name__ == "__main__":
    main()
