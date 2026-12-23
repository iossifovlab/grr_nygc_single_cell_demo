"""Retrieve the recorded study inputs for a temporary preparation run."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import urlsplit


def preparation_arguments(resource_directory):
    parser = argparse.ArgumentParser(
        description="Download and verify the published inputs, then rebuild the GRR data."
    )
    parser.add_argument(
        "--input-dir", type=Path,
        help="Use existing originals from this directory after verifying their checksums.",
    )
    parser.add_argument(
        "--output-dir", type=Path, default=resource_directory,
        help="Write the final data to this directory (default: the resource directory).",
    )
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    return args


def verify_file(path, record):
    if path.stat().st_size != int(record["bytes"]):
        raise ValueError(f"Input byte count differs from the recorded size: {path}")
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if digest != record["sha256"]:
        raise ValueError(f"Input SHA-256 differs from the recorded checksum: {path}")


def acquire_inputs(manifest_path, directory, input_dir=None):
    """Download each original, or link a verified caller-supplied copy."""
    records = json.loads(manifest_path.read_text())["files"]
    for record in records:
        name = record["filename"]
        url = record["source_url"]
        if not name or Path(name).name != name or name in {".", ".."}:
            raise ValueError(f"Invalid input filename: {name}")
        if urlsplit(url).scheme != "https":
            raise ValueError(f"Expected an HTTPS source URL: {url}")
        destination = directory / name
        if destination.exists() or destination.is_symlink():
            raise ValueError(f"Duplicate input filename: {name}")
        if input_dir is not None:
            source = (input_dir / name).resolve(strict=True)
            verify_file(source, record)
            destination.symlink_to(source)
        else:
            print(f"Downloading {name} from {url}", flush=True)
            subprocess.run(
                ["curl", "--fail", "--location", "--silent", "--show-error",
                 "--retry", "3", "--connect-timeout", "20", "--speed-time", "120",
                 "--speed-limit", "1024", "--proto", "=https", "--proto-redir", "=https",
                 "--user-agent", "curl/8.0", "--output", str(destination), url],
                check=True,
            )
            verify_file(destination, record)
