"""Download and convert the published brainSCOPE 5144_PFC_Nova count table to AnnData."""

import argparse
from array import array
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import sys


sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from prepare_sources import source_downloads, zip_member

import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix


SAMPLE = "5144_PFC_Nova"
ROOT = Path(__file__).resolve().parent


def prepare(source: Path) -> ad.AnnData:
    symbols = []
    cell_indices = array("i")
    count_values = array("i")
    indptr = [0]
    with gzip.open(source, "rt", encoding="utf-8") as table:
        feature_header, *cell_types = next(table).rstrip("\r\n").split("\t")
        if feature_header != "featurekey" or not cell_types:
            raise ValueError("Expected featurekey followed by published cell-type labels")

        for line_number, line in enumerate(table, start=2):
            symbol, _, fields = line.partition("\t")
            counts = np.fromstring(fields, dtype=np.float64, sep="\t")
            if (
                not symbol
                or counts.size != len(cell_types)
                or not np.isfinite(counts).all()
                or (counts < 0).any()
                or (counts > np.iinfo(np.int32).max).any()
                or (counts != np.trunc(counts)).any()
            ):
                raise ValueError(f"Invalid count row at line {line_number}")
            nonzero = np.flatnonzero(counts)
            cell_indices.frombytes(nonzero.astype(np.int32).tobytes())
            count_values.frombytes(counts[nonzero].astype(np.int32).tobytes())
            indptr.append(len(count_values))
            symbols.append(symbol)

    if len(symbols) != len(set(symbols)):
        raise ValueError("The published gene symbols must be unique for this resource")

    positions = np.arange(1, len(cell_types) + 1)
    obs = pd.DataFrame(
        {
            "sample_id": pd.Categorical([SAMPLE] * len(cell_types)),
            "source_column": positions,
            "published_cell_type": pd.Categorical(cell_types),
        },
        index=pd.Index([f"{SAMPLE}_column_{position:05d}" for position in positions], name="cell_id"),
    )
    var = pd.DataFrame(
        {"featurekey": symbols, "source_feature_row": np.arange(1, len(symbols) + 1)},
        index=pd.Index(symbols, name="gene_symbol"),
    )
    matrix = csc_matrix(
        (
            np.frombuffer(count_values, dtype=np.int32),
            np.frombuffer(cell_indices, dtype=np.int32),
            indptr,
        ),
        shape=(len(obs), len(var)),
    )
    return ad.AnnData(X=matrix.tocsr(), obs=obs, var=var)


def main(argv=None, downloads=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / f"{SAMPLE}.h5ad")
    args = parser.parse_args(argv)
    manifest = json.loads((ROOT / "source_manifest.json").read_text())
    with source_downloads(downloads) as sources, TemporaryDirectory(prefix="emani-member-") as directory:
        archive = sources.fetch(manifest["archive"])
        entry, = manifest["files"]
        data = prepare(zip_member(archive, entry, Path(directory)))
    with TemporaryDirectory(dir=args.output.parent) as staging:
        output = Path(staging) / args.output.name
        data.write_h5ad(output, compression="gzip")
        output.replace(args.output)
    print(f"Wrote {data.n_obs:,} nuclei × {data.n_vars:,} genes to {args.output}")


if __name__ == "__main__":
    main()
