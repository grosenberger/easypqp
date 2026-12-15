"""Release validation tests do not require the scientific runtime dependencies."""

import io
import hashlib
import json
from pathlib import Path
import runpy
import tarfile
from urllib.error import HTTPError, URLError
import zipfile

import pytest


release = runpy.run_path(
    str(Path(__file__).resolve().parents[1] / "scripts" / "check_release.py")
)
check_release = release["check_release"]


def make_distributions(tmp_path, version="0.1.62", *, database=True, sdist_version=None):
    metadata = f"Name: easypqp\nVersion: {version}\n".encode()
    with zipfile.ZipFile(tmp_path / "easypqp.whl", "w") as wheel:
        wheel.writestr("easypqp.dist-info/METADATA", metadata)
        if database:
            wheel.writestr("easypqp/data/unimod.xml", "<unimod/>")
    with tarfile.open(tmp_path / "easypqp.tar.gz", "w:gz") as sdist:
        metadata = f"Name: easypqp\nVersion: {sdist_version or version}\n".encode()
        info = tarfile.TarInfo("easypqp/PKG-INFO")
        info.size = len(metadata)
        sdist.addfile(info, io.BytesIO(metadata))


@pytest.mark.parametrize("tag", ["0.1.62", "v0.1.62", "0.1.62rc1"])
def test_matching_release(tmp_path, tag):
    make_distributions(tmp_path, tag.removeprefix("v"))
    check_release(tag, tmp_path)


@pytest.mark.parametrize("tag", [
    "", "master", "refs/heads/master", "0.1.062", "0.1.62+local", "0.1.62.dev1",
    "$(touch /tmp/should-not-execute)",
])
def test_invalid_release_tag(tmp_path, tag):
    with pytest.raises(ValueError, match="release tag|Release tag"):
        check_release(tag, tmp_path)


@pytest.mark.parametrize("wheel_version,sdist_version", [
    ("0.1.60", "0.1.60"),
    ("0.1.62", "0.1.60"),
    ("0.1.62.dev1+g123", "0.1.62.dev1+g123"),
])
def test_mismatched_release(tmp_path, wheel_version, sdist_version):
    make_distributions(tmp_path, wheel_version, sdist_version=sdist_version)
    with pytest.raises(ValueError, match="does not match"):
        check_release("0.1.62", tmp_path)


def test_missing_database(tmp_path):
    make_distributions(tmp_path, database=False)
    with pytest.raises(ValueError, match="UniMod"):
        check_release("0.1.62", tmp_path)


def test_extra_artifacts(tmp_path):
    make_distributions(tmp_path)
    (tmp_path / "old-release.whl").touch()
    with pytest.raises(ValueError, match="exactly one"):
        check_release("0.1.62", tmp_path)


def test_missing_artifacts(tmp_path):
    with pytest.raises(ValueError, match="exactly one"):
        check_release("0.1.62", tmp_path)


def distribution_hashes(path):
    return {
        file.name: hashlib.sha256(file.read_bytes()).hexdigest()
        for file in path.iterdir()
    }


def patch_pypi(monkeypatch, files):
    monkeypatch.setitem(release["prepare_upload"].__globals__, "pypi_files", lambda _: files)


def test_prepare_new_upload(tmp_path, monkeypatch):
    dist = tmp_path / "dist"
    dist.mkdir()
    make_distributions(dist)
    patch_pypi(monkeypatch, {})
    upload = tmp_path / "upload"
    release["prepare_upload"]("0.1.62", dist, upload)
    assert distribution_hashes(upload) == distribution_hashes(dist)


@pytest.mark.parametrize("existing", [1, 2])
def test_resume_matching_upload(tmp_path, monkeypatch, existing):
    dist = tmp_path / "dist"
    dist.mkdir()
    make_distributions(dist)
    remote = dict(list(distribution_hashes(dist).items())[:existing])
    patch_pypi(monkeypatch, remote)
    upload = tmp_path / "upload"
    release["prepare_upload"]("0.1.62", dist, upload)
    assert set(distribution_hashes(upload)) == set(distribution_hashes(dist)) - remote.keys()


@pytest.mark.parametrize("remote", [
    {"easypqp.whl": "wrong-hash"},
    {"unexpected.whl": "any-hash"},
])
def test_refuse_conflicting_pypi_files(tmp_path, remote):
    make_distributions(tmp_path)
    with pytest.raises(ValueError, match="mismatch|unexpected"):
        release["missing_pypi_files"](tmp_path, remote)


def test_refuse_stale_upload_directory(tmp_path, monkeypatch):
    dist = tmp_path / "dist"
    dist.mkdir()
    make_distributions(dist)
    patch_pypi(monkeypatch, {})
    with pytest.raises(FileExistsError):
        release["prepare_upload"]("0.1.62", dist, dist)


def test_verify_eventual_pypi_visibility(tmp_path, monkeypatch):
    make_distributions(tmp_path)
    responses = iter([{}, distribution_hashes(tmp_path)])
    monkeypatch.setitem(
        release["verify_pypi"].__globals__, "pypi_files", lambda _: next(responses)
    )
    release["verify_pypi"]("0.1.62", tmp_path, attempts=2, delay=0)


def test_verify_incomplete_pypi_release(tmp_path, monkeypatch):
    make_distributions(tmp_path)
    patch_pypi(monkeypatch, {})
    with pytest.raises(ValueError, match="remain a draft"):
        release["verify_pypi"]("0.1.62", tmp_path, attempts=2, delay=0)


def test_verify_does_not_retry_conflicts(tmp_path, monkeypatch):
    make_distributions(tmp_path)
    patch_pypi(monkeypatch, {"easypqp.whl": "wrong-hash"})
    with pytest.raises(ValueError, match="SHA256 mismatch"):
        release["verify_pypi"]("0.1.62", tmp_path, attempts=2, delay=0)


@pytest.mark.parametrize("error", [
    HTTPError("https://pypi.org", 503, "Unavailable", {}, None),
    URLError("offline"),
    TimeoutError(),
])
def test_verify_retries_transient_errors(tmp_path, monkeypatch, error):
    make_distributions(tmp_path)
    calls = []

    def query(_):
        calls.append(True)
        if len(calls) == 1:
            raise error
        return distribution_hashes(tmp_path)

    monkeypatch.setitem(release["verify_pypi"].__globals__, "pypi_files", query)
    release["verify_pypi"]("0.1.62", tmp_path, attempts=2, delay=0)
    assert len(calls) == 2


@pytest.mark.parametrize("code", [403, 404, 503])
def test_pypi_only_404_means_missing(monkeypatch, code):
    def query(*args, **kwargs):
        raise HTTPError(args[0], code, "error", {}, None)

    monkeypatch.setitem(release["pypi_files"].__globals__, "urlopen", query)
    if code == 404:
        assert release["pypi_files"]("0.1.62") == {}
    else:
        with pytest.raises(HTTPError):
            release["pypi_files"]("0.1.62")


@pytest.mark.parametrize("yanked", [False, True])
def test_pypi_file_metadata(monkeypatch, yanked):
    payload = json.dumps({"urls": [{
        "filename": "easypqp.whl", "digests": {"sha256": "digest"}, "yanked": yanked,
    }]}).encode()
    monkeypatch.setitem(
        release["pypi_files"].__globals__, "urlopen",
        lambda *args, **kwargs: io.BytesIO(payload),
    )
    if yanked:
        with pytest.raises(ValueError, match="yanked"):
            release["pypi_files"]("0.1.62")
    else:
        assert release["pypi_files"]("0.1.62") == {"easypqp.whl": "digest"}
