"""Download the Zoonomia archive and index marmoset BED intervals by human CRE."""

import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import tarfile
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import pysam

RESOURCE = Path(__file__).resolve().parent
ARCHIVE_URL = 'https://apps.kaessmannlab.org/cerebellum_genreg_evodevo_app/downloads/all_species_bed.tar.gz'
ARCHIVE_BYTES = 1589496461
ARCHIVE_SHA256 = '85bb206b75fee4f7af48e28237a359a3b59d11d8abcf2ad3b06a73e815e53b6b'
MEMBER = './bed/Callithrix_jacchus.bed'
MEMBER_BYTES = 28617033
MEMBER_SHA256 = 'ea1299cdc7a0015603603b9e6eebe9f5b702f8578734608f78b4e9050e20915a'


def verify_file(path, size, digest):
    with path.open("rb") as source:
        observed = hashlib.file_digest(source, "sha256").hexdigest()
    if path.stat().st_size != size or observed != digest:
        raise ValueError(f"Unexpected size or SHA-256 for {path}")


def read_mappings(source):
    with Path(source).open() as bed:
        for number, line in enumerate(bed, 1):
            target, begin, end, region = line.split()
            match = re.fullmatch(r"(chr[^:]+):([0-9]+)-([0-9]+)", region)
            if not match:
                raise ValueError(f"Invalid human CRE on line {number}: {region}")
            chrom, start, stop = match.groups()
            if int(stop) <= int(start) or not 0 <= int(begin) < int(end):
                raise ValueError(f"Invalid BED coordinates on line {number}")
            yield chrom, int(start), int(stop), f"{target}:{begin}-{end}"


def prepare(args):
    output = args.output.resolve()
    index = Path(str(output) + ".tbi")
    if output.exists() or index.exists():
        raise FileExistsError(f"Output or its index already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.scratch_dir) as scratch:
        work = Path(scratch)
        archive = args.archive
        if archive is None:
            archive = work / "all_species_bed.tar.gz"
            with urlopen(ARCHIVE_URL, timeout=120) as response, archive.open("xb") as handle:
                shutil.copyfileobj(response, handle, length=1024 * 1024)
        verify_file(archive, ARCHIVE_BYTES, ARCHIVE_SHA256)
        source = work / Path(MEMBER).name
        with tarfile.open(archive, "r:gz") as bundle:
            entry = bundle.getmember(MEMBER)
            if not entry.isfile():
                raise ValueError(f"Expected a regular BED member: {MEMBER}")
            with bundle.extractfile(entry) as stream, source.open("xb") as handle:
                shutil.copyfileobj(stream, handle)
        verify_file(source, MEMBER_BYTES, MEMBER_SHA256)
        # Prepare both output files before publishing them on the destination filesystem.
        with TemporaryDirectory(dir=output.parent) as staging:
            bed = Path(staging) / "hg38_orthologs.bed"
            with bed.open("w") as stream:
                for chrom, start, end, target in sorted(read_mappings(source)):
                    stream.write(f"{chrom}\t{start}\t{end}\t{target}\n")
            compressed = Path(pysam.tabix_index(str(bed), preset="bed"))
            os.link(compressed, output)
            try:
                os.link(Path(str(compressed) + ".tbi"), index)
            except Exception:
                output.unlink()
                raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESOURCE / "hg38_orthologs.bed.gz")
    parser.add_argument("--archive", type=Path, help="Use an existing checksum-verified author archive")
    parser.add_argument("--scratch-dir", type=Path, help="Directory for temporary downloads")
    prepare(parser.parse_args())
