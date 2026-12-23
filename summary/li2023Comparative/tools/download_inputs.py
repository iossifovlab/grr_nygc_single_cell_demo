"""Download exact published inputs into a preparation run's temporary directory."""

import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import urlsplit


def read_manifest(resource):
    return json.loads((resource / "source_manifest.json").read_text(encoding="utf-8"))


def download_file(entry, scratch):
    """Fetch one original file and verify its recorded size and SHA-256."""
    name = entry["filename"]
    url = entry["source_url"]
    if Path(name).name != name or urlsplit(url).scheme != "https":
        raise ValueError(f"Invalid download record for {name}")
    path = Path(scratch) / name
    print(f"Downloading {name} from {url}", flush=True)
    subprocess.run(
        ["curl", "--fail", "--location", "--silent", "--show-error",
         "--retry", "3", "--connect-timeout", "20", "--speed-time", "120",
         "--speed-limit", "1024", "--proto", "=https", "--proto-redir", "=https",
         "--output", str(path), url],
        check=True,
    )
    if path.stat().st_size != int(entry["bytes"]):
        raise ValueError(f"Downloaded size differs from the recorded input: {name}")
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != entry["sha256"]:
        raise ValueError(f"Downloaded SHA-256 differs from the recorded input: {name}")
    return path


def download_sources(manifest, scratch):
    """Fetch the inputs used by a preparation script."""
    return {entry["role"]: download_file(entry, scratch) for entry in manifest["files"]}
