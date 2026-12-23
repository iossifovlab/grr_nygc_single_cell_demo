"""Retrieve recorded study inputs into a temporary preparation directory."""

import gzip
import hashlib
from pathlib import Path
import shutil
import subprocess
from urllib.parse import urlsplit


def verify_file(path, record):
    if path.stat().st_size != int(record["bytes"]):
        raise ValueError(f"Input byte count differs from the recorded size: {path}")
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if digest != record["sha256"]:
        raise ValueError(f"Input SHA-256 differs from the recorded checksum: {path}")
    return path


def acquire(record, directory, input_dir=None, relative_path=None):
    """Download an original file, or use a caller-supplied checksum-verified copy."""
    name = Path(relative_path or Path(record["filename"]).name)
    url = record.get("url") or record["download_url"]
    if name.is_absolute() or ".." in name.parts or urlsplit(url).scheme != "https":
        raise ValueError(f"Invalid source record: {name}")
    path = Path(directory) / name
    path.parent.mkdir(parents=True, exist_ok=True)

    if input_dir is not None:
        source = (Path(input_dir) / name).resolve()
        verify_file(source, record)
        path.symlink_to(source)
        return path

    print(f"Downloading {name} from {url}", flush=True)
    subprocess.run(
        ["curl", "--fail", "--location", "--silent", "--show-error",
         "--retry", "3", "--connect-timeout", "20", "--speed-time", "120",
         "--speed-limit", "1024", "--proto", "=https", "--proto-redir", "=https",
         "--output", str(path), url],
        check=True,
    )
    return verify_file(path, record)


def expand_loom(compressed, output, record):
    """Expand the published gzip file and check the exact uncompressed Loom."""
    with output.open("wb") as handle:
        pigz = shutil.which("pigz")
        if pigz:
            subprocess.run([pigz, "-p", "4", "-dc", str(compressed)], stdout=handle, check=True)
        else:
            with gzip.open(compressed, "rb") as source:
                shutil.copyfileobj(source, handle, 8 * 1024 * 1024)
    return verify_file(output, record)
