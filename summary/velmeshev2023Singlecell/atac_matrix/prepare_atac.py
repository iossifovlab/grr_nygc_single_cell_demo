"""Convert the retained UCSC ATAC peak counts to a backed H5AD."""

import argparse
import gzip
import hashlib
import io
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import anndata
import h5py
import numpy as np
import pandas as pd
from anndata.io import write_elem


RESOURCE_DIR = Path(__file__).resolve().parent
SOURCE_DIR = RESOURCE_DIR / "inputs"
DEFAULT_OUTPUT = RESOURCE_DIR / "atac_peak_counts.h5ad"
SOURCE_SHA256 = {
    "matrix.mtx.gz": "f24b44ebf02bc4c6d9b014697c94158bc49b572b1c0c9d337601c0d22079f6c9",
    "barcodes.tsv.gz": "6abebb455162ce1b5d6ea3a0f9441d8c4388ddb62dcd0ad102e822c0365d12f0",
    "features.tsv.gz": "5e919a28ddcf93f05eaacecb6b0300f44e5be86ceb7330cf4dac552ae3d8c69c",
    "meta.tsv": "afa786c96f24014e77b17052d2294375601f5517ce9449258509c7b027b2396a",
}
BLOCK_SIZE = 32 << 20
STORED_INT = np.dtype("<i4")
POINTER_INT = np.dtype("<i8")


def verify_sources():
    for name, expected in SOURCE_SHA256.items():
        path = SOURCE_DIR / name
        with path.open("rb") as source:
            actual = hashlib.file_digest(source, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"SHA-256 mismatch for {path}: {actual}")
        print(f"Verified SHA-256 for {name}", flush=True)


def read_annotations():
    with gzip.open(SOURCE_DIR / "barcodes.tsv.gz", "rt") as source:
        barcodes = pd.Index(
            [line.rstrip("\r\n") for line in source], name="Cell_ID", dtype=object,
        )
    obs = pd.read_csv(
        SOURCE_DIR / "meta.tsv", sep="\t", dtype=object, keep_default_na=False,
    ).set_index("Cell_ID")
    if not barcodes.is_unique or "" in barcodes or not obs.index.equals(barcodes):
        raise ValueError("ATAC metadata must match all unique matrix barcodes in order")

    with gzip.open(SOURCE_DIR / "features.tsv.gz", "rt") as source:
        peaks = pd.Index(
            [line.rstrip("\r\n") for line in source], name="peak_id", dtype=object,
        )
    coordinates = peaks.str.extract(r"^(chr[^-\t\s]+)-([0-9]+)-([0-9]+)$")
    if not peaks.is_unique or coordinates.isna().to_numpy().any():
        raise ValueError("Expected one unique chromosome-start-end ID per ATAC feature")
    var = pd.DataFrame(
        {
            "chromosome": coordinates[0].to_numpy(dtype=object),
            "start": coordinates[1].to_numpy(dtype=POINTER_INT),
            "end": coordinates[2].to_numpy(dtype=POINTER_INT),
            "assembly": "hg38",
        },
        index=peaks,
    )
    var["assembly"] = var["assembly"].astype(object)
    if (var["start"] >= var["end"]).any():
        raise ValueError("ATAC peak starts must precede their ends")
    return obs, var


def matrix_blocks(source):
    """Parse complete Matrix Market lines from bounded decompressed blocks."""
    trailing = b""
    while block := source.read(BLOCK_SIZE):
        block = trailing + block
        end = block.rfind(b"\n") + 1
        if end == 0:
            raise ValueError("Matrix Market record exceeds the read buffer")
        trailing = block[end:]
        yield np.loadtxt(io.BytesIO(block[:end]), dtype=np.int64, comments=None, ndmin=2)
    if trailing:
        yield np.loadtxt(io.BytesIO(trailing), dtype=np.int64, comments=None, ndmin=2)


def write_atac_matrix(source_path, h5ad_path, obs, var):
    """Transpose cell-ordered Matrix Market entries directly into CSR datasets."""
    n_cells, n_peaks = len(obs), len(var)
    with gzip.open(source_path, "rb") as source, h5py.File(h5ad_path, "w") as target:
        if source.readline().strip() != b"%%MatrixMarket matrix coordinate integer general":
            raise ValueError("Expected coordinate integer general Matrix Market data")
        dimensions = source.readline()
        while dimensions.startswith(b"%"):
            dimensions = source.readline()
        shape = tuple(map(int, dimensions.split()))
        if len(shape) != 3 or shape[:2] != (n_peaks, n_cells) or shape[2] <= 0:
            raise ValueError(f"Matrix Market dimensions do not match the annotations: {shape}")
        nnz = shape[2]
        if n_peaks > np.iinfo(STORED_INT).max:
            raise ValueError("ATAC feature index does not fit in the output index dtype")

        target.attrs.update({"encoding-type": "anndata", "encoding-version": "0.1.0"})
        write_elem(target, "obs", obs)
        write_elem(target, "var", var)
        matrix = target.create_group("X")
        matrix.attrs.update(
            {"encoding-type": "csr_matrix", "encoding-version": "0.1.0",
             "shape": (n_cells, n_peaks)},
        )
        chunk_length = min(1 << 20, nnz)
        indices = matrix.create_dataset(
            "indices", shape=(nnz,), dtype=STORED_INT, chunks=(chunk_length,),
            compression="gzip", compression_opts=1, shuffle=True,
        )
        data = matrix.create_dataset(
            "data", shape=(nnz,), dtype=STORED_INT, chunks=(chunk_length,),
            compression="gzip", compression_opts=1, shuffle=True,
        )
        cell_sizes = np.zeros(n_cells + 1, dtype=POINTER_INT)
        index_hash, count_hash = hashlib.sha256(), hashlib.sha256()
        written = 0
        total_counts = 0
        explicit_zeros = 0
        last_cell, last_peak = 0, 0
        next_report = 100_000_000
        for entries in matrix_blocks(source):
            if entries.shape[1] != 3:
                raise ValueError("Expected three fields per Matrix Market entry")
            peaks, cells, counts = entries.T
            if (
                peaks.min() < 1 or peaks.max() > n_peaks
                or cells.min() < 1 or cells.max() > n_cells
                or counts.min() < 0 or counts.max() > np.iinfo(STORED_INT).max
            ):
                raise ValueError(f"Invalid coordinate or count after entry {written:,}")
            if (
                (cells[0], peaks[0]) <= (last_cell, last_peak)
                or (cells[1:] < cells[:-1]).any()
                or ((cells[1:] == cells[:-1]) & (peaks[1:] <= peaks[:-1])).any()
            ):
                raise ValueError("Expected entries sorted by cell and then by unique peak")
            end = written + len(entries)
            if end > nnz:
                raise ValueError(f"More entries than the Matrix Market header declares ({nnz})")
            peak_indices = (peaks - 1).astype(STORED_INT)
            peak_counts = counts.astype(STORED_INT)
            indices[written:end], data[written:end] = peak_indices, peak_counts
            index_hash.update(peak_indices)
            count_hash.update(peak_counts)
            cell_sizes += np.bincount(cells, minlength=n_cells + 1)
            total_counts += int(counts.sum())
            explicit_zeros += len(counts) - np.count_nonzero(counts)
            last_cell, last_peak = cells[-1], peaks[-1]
            written = end
            if written >= next_report:
                print(f"Converted {written:,} of {nnz:,} entries", flush=True)
                next_report += 100_000_000

        if written != nnz:
            raise ValueError(f"Expected {nnz:,} entries, read {written:,}")
        indptr = np.cumsum(cell_sizes, dtype=POINTER_INT)
        matrix.create_dataset("indptr", data=indptr)
        print(
            f"Converted {written:,} stored entries, including {explicit_zeros:,} explicit zeros,"
            f" with {total_counts:,} total counts",
            flush=True,
        )
    return index_hash.hexdigest(), count_hash.hexdigest(), indptr


def verify_output(path, obs, var, matrix_checks):
    expected_indices, expected_counts, expected_indptr = matrix_checks
    with h5py.File(path, "r") as source:
        for name, expected in (("indices", expected_indices), ("data", expected_counts)):
            dataset = source["X"][name]
            checksum = hashlib.sha256()
            for selection in dataset.iter_chunks():
                checksum.update(dataset[selection])
            if checksum.hexdigest() != expected:
                raise ValueError(f"Round-trip mismatch for the ATAC matrix {name}")
        if not np.array_equal(source["X"]["indptr"][:], expected_indptr):
            raise ValueError("Round-trip mismatch for the ATAC matrix row pointers")

    result = anndata.read_h5ad(path, backed="r")
    try:
        if result.shape != (len(obs), len(var)):
            raise ValueError(f"Unexpected H5AD shape: {result.shape}")
        # AnnData may read a string column or index as pandas string dtype.
        pd.testing.assert_frame_equal(
            result.obs, obs, check_dtype=False, check_index_type=False, check_exact=True,
        )
        pd.testing.assert_frame_equal(
            result.var, var, check_dtype=False, check_index_type=False, check_exact=True,
        )
    finally:
        result.file.close()
    print("Verified all matrix entries and both annotation tables in the H5AD", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    output = args.output
    if os.path.lexists(output):
        parser.error(f"Output already exists: {output}")
    verify_sources()
    obs, var = read_annotations()
    with NamedTemporaryFile(
        prefix=f".{output.name}.", suffix=".h5ad", dir=output.parent, delete=False,
    ) as temporary:
        pending = Path(temporary.name)
    try:
        checks = write_atac_matrix(SOURCE_DIR / "matrix.mtx.gz", pending, obs, var)
        verify_output(pending, obs, var, checks)
        pending.chmod(0o644)
        # Linking on the same filesystem publishes atomically and refuses to clobber.
        os.link(pending, output)
    finally:
        pending.unlink()
    print(f"Wrote {output}", flush=True)


if __name__ == "__main__":
    main()
