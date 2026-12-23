"""Inventory the author-supplied Zoonomia CRE BED archive."""

import csv
import re
import sys
import tarfile
from pathlib import PurePosixPath


ARCHIVE = "all_species_bed.tar.gz"
CHUNK_SIZE = 2**22
HUMAN_CRE = re.compile(rb"(?:hg38_)?[^:\s]+:[0-9]+-[0-9]+")


def inventory(archive_path):
    """Yield one catalog row per BED member without extracting the archive."""
    with tarfile.open(archive_path, mode="r|gz") as archive:
        for member in archive:
            if member.isdir():
                continue
            path = PurePosixPath(member.name)
            if not member.isfile():
                raise ValueError(f"Unexpected archive member {member.name!r}")
            if member.size == 0 and path.suffix != ".bed":
                yield "", member.name, "empty", 0, 0, 0, "", ""
                continue
            if path.suffix != ".bed":
                raise ValueError(f"Expected BED in {member.name!r}")
            alternate = path.parent.name == "panPan1"
            species = "Pan_paniscus" if alternate else path.stem
            role = "bonobo_alternate" if alternate else "zoonomia"

            with archive.extractfile(member) as bed:
                comment_count = 0
                first = bed.readline(65536)
                while first and (first.startswith(b"#") or not first.strip()):
                    comment_count += first.startswith(b"#")
                    first = bed.readline(65536)
                if not first:
                    yield species, member.name, role, 0, comment_count, member.size, "", ""
                    continue
                fields = first.split()
                if len(fields) != 4:
                    raise ValueError(f"Expected four fields in {member.name!r}, got {first[:100]!r}")
                chrom, start, end, human_cre = fields
                if int(start) < 0 or int(end) <= int(start) or not HUMAN_CRE.fullmatch(human_cre):
                    raise ValueError(f"Unexpected first BED record in {member.name!r}")

                line_count = 1
                for chunk in iter(lambda: bed.read(CHUNK_SIZE), b""):
                    if not chunk.endswith(b"\n"):
                        chunk += bed.readline()
                    comments = chunk.count(b"\n#") + chunk.startswith(b"#")
                    lines = chunk.count(b"\n") + (not chunk.endswith(b"\n"))
                    if chunk.startswith((b"\n", b"\r\n")) or b"\n\n" in chunk or b"\n\r\n" in chunk:
                        lines -= sum(not line.strip() for line in chunk.splitlines())
                    line_count += lines - comments
                    comment_count += comments
                interval = f"{chrom.decode()}:{int(start)}-{int(end)}"
                yield (species, member.name, role, line_count, comment_count, member.size,
                       interval, human_cre.decode())


def main():
    archive = sys.argv[1] if len(sys.argv) > 1 else ARCHIVE
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["species", "archive_member", "member_role", "bed_records", "comment_lines", "uncompressed_bytes",
                     "example_target_interval", "example_hg38_cre"])
    writer.writerows(sorted(inventory(archive)))


if __name__ == "__main__":
    main()
