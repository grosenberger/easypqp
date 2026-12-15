"""Reject untagged, mismatched, or incomplete distributions before publishing."""

import argparse
from email.parser import BytesParser
import hashlib
import json
from pathlib import Path
import shutil
import tarfile
import time
from urllib.error import HTTPError, URLError
from urllib.request import urlopen
import zipfile

from packaging.version import InvalidVersion, Version


def release_version(tag):
    raw_version = tag.removeprefix("v")
    try:
        version = Version(raw_version)
    except InvalidVersion as exc:
        raise ValueError(f"Invalid release tag: {tag!r}") from exc
    if str(version) != raw_version or version.local is not None or version.is_devrelease:
        raise ValueError(f"Release tag must be a canonical public version: {tag!r}")
    return version


def check_release(tag, dist_dir):
    version = release_version(tag)
    raw_version = str(version)
    paths = sorted(Path(dist_dir).iterdir())
    wheels = [p for p in paths if p.name.endswith(".whl")]
    sdists = [p for p in paths if p.name.endswith(".tar.gz")]
    if len(paths) != 2 or len(wheels) != 1 or len(sdists) != 1:
        raise ValueError("Expected exactly one wheel and one source distribution")

    with zipfile.ZipFile(wheels[0]) as wheel:
        metadata = [n for n in wheel.namelist() if n.endswith(".dist-info/METADATA")]
        if len(metadata) != 1 or "easypqp/data/unimod.xml" not in wheel.namelist():
            raise ValueError("Wheel is missing metadata or the packaged UniMod database")
        wheel_metadata = BytesParser().parsebytes(wheel.read(metadata[0]))

    with tarfile.open(sdists[0], "r:gz") as sdist:
        metadata = [
            m for m in sdist.getmembers()
            if m.name.count("/") == 1 and m.name.endswith("/PKG-INFO")
        ]
        if len(metadata) != 1:
            raise ValueError("Source distribution is missing package metadata")
        sdist_metadata = BytesParser().parsebytes(sdist.extractfile(metadata[0]).read())

    for metadata in (wheel_metadata, sdist_metadata):
        if metadata["Name"] != "easypqp" or metadata["Version"] != raw_version:
            raise ValueError(
                f"Tag {tag!r} does not match distribution "
                f"{metadata['Name']} {metadata['Version']}"
            )
    print(f"Validated wheel and source distribution for easypqp {version}")


def pypi_files(version):
    """Only a genuine 404 means an unpublished version; fail closed otherwise."""
    try:
        with urlopen(f"https://pypi.org/pypi/easypqp/{version}/json", timeout=30) as response:
            data = json.load(response)
    except HTTPError as exc:
        if exc.code == 404:
            return {}
        raise
    files = {}
    for file in data["urls"]:
        if file["yanked"]:
            raise ValueError(f"Refusing to release yanked PyPI file: {file['filename']}")
        files[file["filename"]] = file["digests"]["sha256"]
    return files


def missing_pypi_files(dist_dir, remote):
    """Existing files are reusable only when their names AND bytes match."""
    local = {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in Path(dist_dir).iterdir()
    }
    if remote.keys() - local.keys():
        raise ValueError("PyPI has unexpected files for this version; do not overwrite it")
    for name, digest in remote.items():
        if local[name] != digest:
            raise ValueError(f"PyPI SHA256 mismatch for {name}; use the original artifacts")
    return sorted(local.keys() - remote.keys())


def prepare_upload(tag, dist_dir, upload_dir):
    check_release(tag, dist_dir)
    missing = missing_pypi_files(dist_dir, pypi_files(release_version(tag)))
    Path(upload_dir).mkdir()  # Refuse a stale staging directory.
    for name in missing:
        shutil.copyfile(Path(dist_dir) / name, Path(upload_dir) / name)
    print(f"{len(missing)} distribution(s) still need uploading to PyPI")


def verify_pypi(tag, dist_dir, attempts=12, delay=10):
    check_release(tag, dist_dir)
    version = release_version(tag)
    for attempt in range(attempts):
        try:
            missing = missing_pypi_files(dist_dir, pypi_files(version))
            if not missing:
                print(f"PyPI filenames and SHA256 hashes match easypqp {version}")
                return
        except HTTPError as exc:
            if exc.code < 500:
                raise
        except (URLError, TimeoutError):
            pass
        if attempt + 1 < attempts:
            time.sleep(delay)
    raise ValueError("PyPI distributions not visible; GitHub release must remain a draft")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag")
    parser.add_argument("dist_dir", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--prepare-upload", type=Path, metavar="DIRECTORY")
    mode.add_argument("--verify-pypi", action="store_true")
    args = parser.parse_args()
    try:
        if args.prepare_upload:
            prepare_upload(args.tag, args.dist_dir, args.prepare_upload)
        elif args.verify_pypi:
            verify_pypi(args.tag, args.dist_dir)
        else:
            check_release(args.tag, args.dist_dir)
    except ValueError as exc:
        parser.exit(1, f"{exc}\n")
