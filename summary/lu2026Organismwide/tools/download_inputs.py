"""Download and verify original files using a resource's source manifest."""

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from urllib.parse import urlsplit
from zipfile import ZipFile


def verify(path, record):
    if path.stat().st_size != record["size_bytes"]:
        raise ValueError(f"Unexpected byte count: {path.name}")
    sha = hashlib.sha256()
    md5 = hashlib.md5(usedforsecurity=False) if record.get("published_md5") else None
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            sha.update(chunk)
            if md5 is not None:
                md5.update(chunk)
    if sha.hexdigest() != record["sha256"]:
        raise ValueError(f"SHA-256 mismatch: {path.name}")
    if md5 is not None and md5.hexdigest() != record["published_md5"]:
        raise ValueError(f"Published MD5 mismatch: {path.name}")


def fetch(record, directory):
    """Download one file, verifying it before returning the temporary path."""
    directory = Path(directory)
    path = directory / record["filename"]
    url = record["source_url"]
    parts = urlsplit(url)
    if parts.netloc == "drive.google.com" and parts.path.startswith("/file/d/"):
        file_id = parts.path.split("/")[3]
        url = f"https://drive.usercontent.google.com/download?id={file_id}&export=download&confirm=t"
    print(f"Downloading {record['filename']} from {url}", flush=True)
    subprocess.run(
        ["curl", "--fail", "--location", "--show-error", "--retry", "2",
         "--output", str(path), url],
        check=True,
    )
    verify(path, record)
    return path


def acquire(record, directory, input_dir=None):
    """Use a verified local input when supplied, otherwise fetch the published file."""
    if input_dir is not None:
        path = Path(input_dir) / record["filename"]
        verify(path, record)
        return path
    try:
        return fetch(record, directory)
    except (subprocess.CalledProcessError, ValueError) as error:
        archive = record.get("publisher_archive")
        if archive is None:
            raise
        print(f"Primary download failed ({error}); trying the publisher archive", flush=True)
        zip_path = fetch(archive, directory)
        path = Path(directory) / record["filename"]
        with ZipFile(zip_path) as bundle, bundle.open(archive["member"]) as source, path.open("wb") as output:
            shutil.copyfileobj(source, output)
        verify(path, record)
        return path


def records(resource):
    return json.loads((Path(resource) / "source_manifest.json").read_text())["files"]
