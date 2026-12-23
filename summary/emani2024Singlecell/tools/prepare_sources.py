"""Download and verify brainSCOPE/GEO preparation inputs in temporary storage."""

from contextlib import contextmanager
import hashlib
from pathlib import Path
import shutil
import subprocess
import tarfile
from tempfile import TemporaryDirectory
from zipfile import ZipFile


def verify(path, entry):
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if path.stat().st_size != entry["bytes"] or digest != entry["sha256"]:
        raise ValueError(f"Source size or SHA-256 differs from the manifest: {path}")


class SourceDownloads:
    """Reuse verified downloads only within the lifetime of a preparation run."""

    def __init__(self, directory):
        self.directory = Path(directory)
        self.verified = {}

    def fetch(self, entry):
        name = entry["filename"]
        if Path(name).name != name:
            raise ValueError(f"Invalid download filename: {name}")
        identity = (entry["source_url"], entry["bytes"], entry["sha256"])
        path = self.directory / name
        if name in self.verified:
            if self.verified[name] != identity:
                raise ValueError(f"Conflicting download records for {name}")
            return path
        if not path.exists():
            partial = path.with_name(name + ".part")
            try:
                subprocess.run(
                    ["curl", "--fail", "--location", "--silent", "--show-error",
                     "--retry", "2", "--output", str(partial), entry["source_url"]],
                    check=True,
                )
                verify(partial, entry)
                partial.replace(path)
            finally:
                partial.unlink(missing_ok=True)
        else:
            verify(path, entry)
        self.verified[name] = identity
        return path


@contextmanager
def source_downloads(existing=None):
    if existing is not None:
        yield existing
    else:
        with TemporaryDirectory(prefix="emani-sources-") as directory:
            yield SourceDownloads(directory)


def zip_member(archive, entry, directory):
    path = directory / entry["filename"]
    with ZipFile(archive) as bundle, bundle.open(entry["zip_member"]) as source:
        with path.open("wb") as target:
            shutil.copyfileobj(source, target)
    verify(path, entry)
    return path


def geo_inputs(manifest, downloads, directory):
    archive = downloads.fetch(manifest["archive"])
    paths = {}
    with tarfile.open(archive, "r:") as bundle:
        for entry in manifest["files"]:
            if "tar_member" in entry:
                path = directory / entry["filename"]
                member = bundle.getmember(entry["tar_member"])
                if not member.isfile() or member.size != entry["bytes"]:
                    raise ValueError(f"Unexpected TAR member: {member.name}")
                with bundle.extractfile(member) as source, path.open("wb") as target:
                    shutil.copyfileobj(source, target)
                verify(path, entry)
            else:
                path = downloads.fetch(entry)
            paths[entry["role"]] = path
    return paths
