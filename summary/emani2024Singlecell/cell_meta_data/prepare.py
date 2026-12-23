"""Combine the published brainSCOPE annotation tables in archive order."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile
from tempfile import TemporaryDirectory
import sys


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from prepare_sources import source_downloads


ROOT = Path(__file__).resolve().parent


def build(destination: Path, downloads) -> None:
    manifest = json.loads((ROOT / "source_manifest.json").read_text())
    original, = manifest["files"]
    source = downloads.fetch(original)

    expected = {record["member"]: record for record in manifest["members"]}
    written = set()
    columns = manifest["columns"]
    with TemporaryDirectory(prefix=".prepare-", dir=destination.parent) as temporary:
        result = Path(temporary) / destination.name
        with (
            tarfile.open(source, "r|gz") as archive,
            result.open("wb") as binary,
            gzip.GzipFile(filename="", fileobj=binary, mode="wb", mtime=0, compresslevel=5) as compressed,
            io.TextIOWrapper(compressed, encoding="utf-8", newline="") as output,
        ):
            writer = csv.writer(output, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            for member in archive:
                if member.isdir():
                    continue
                if not member.isfile() or member.name not in expected or member.name in written:
                    raise ValueError(f"Unexpected archive member: {member.name}")
                evidence = expected[member.name]
                with archive.extractfile(member) as stream:
                    content = stream.read()
                if len(content) != evidence["bytes"] or hashlib.sha256(content).hexdigest() != evidence["sha256"]:
                    raise ValueError(f"Archive member differs from the source manifest: {member.name}")
                with io.TextIOWrapper(io.BytesIO(content), encoding="utf-8", newline="") as table:
                    reader = csv.reader(table, delimiter="\t")
                    headers = next(reader)
                    if headers != evidence["columns"]:
                        raise ValueError(f"Unexpected header: {member.name}")
                    positions = {name: i for i, name in enumerate(headers)}
                    order = [positions.get(name) for name in columns[1:]]
                    count = 0
                    for row in reader:
                        if len(row) != len(headers):
                            raise ValueError(f"Unexpected field count in {member.name}, line {reader.line_num}")
                        writer.writerow([evidence["cohort"], *(row[i] if i is not None else "" for i in order)])
                        count += 1
                if count != evidence["rows"]:
                    raise ValueError(f"Unexpected row count in {member.name}: {count}")
                written.add(member.name)
        if written != expected.keys():
            raise ValueError(f"Archive members missing: {sorted(expected.keys() - written)}")
        result.replace(destination)


def main(argv=None, downloads=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "cell_metadata.tsv.gz")
    args = parser.parse_args(argv)
    with source_downloads(downloads) as sources:
        build(args.output, sources)


if __name__ == "__main__":
    main()
