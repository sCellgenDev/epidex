"""The pipeline image: automatic download with checksum, and the preflight of
`epidex run`. A fake release in a temporary directory stands in for GitHub."""
import hashlib
import os
import stat
from pathlib import Path

import pytest

from epidex import image, launcher


def _release(tmp_path: Path, version: str, payload: bytes, checksum: str | None = None) -> Path:
    rel = tmp_path / "release"
    rel.mkdir(exist_ok=True)
    name = f"epidex-{version}.sif"
    (rel / name).write_bytes(payload)
    digest = checksum or hashlib.sha256(payload).hexdigest()
    (rel / f"{name}.sha256").write_text(f"{digest}  {name}\n")
    return rel


def _pipeline(tmp_path: Path, version: str = "9.8.7") -> Path:
    pdir = tmp_path / "pipeline"
    pdir.mkdir()
    (pdir / "nextflow.config").write_text(
        f"manifest {{\n    name = 'epidex'\n    version = '{version}'   // comment\n}}\n")
    return pdir


@pytest.fixture
def release(tmp_path, monkeypatch):
    rel = _release(tmp_path, "9.8.7", b"not really an image" * 1000)
    monkeypatch.setenv("EPIDEX_RELEASE_URL", rel.as_uri())
    return rel


def test_download_checks_and_installs(tmp_path, release):
    dest = tmp_path / "out" / "epidex-9.8.7.sif"
    image.download("9.8.7", dest)
    assert dest.read_bytes() == (release / "epidex-9.8.7.sif").read_bytes()
    assert dest.stat().st_mode & stat.S_IXUSR
    assert not dest.with_name(dest.name + ".part").exists()


def test_checksum_mismatch_installs_nothing(tmp_path, monkeypatch):
    rel = _release(tmp_path, "9.8.7", b"payload", checksum="0" * 64)
    monkeypatch.setenv("EPIDEX_RELEASE_URL", rel.as_uri())
    dest = tmp_path / "epidex-9.8.7.sif"
    with pytest.raises(image.ImageError, match="checksum mismatch"):
        image.download("9.8.7", dest)
    assert not dest.exists()
    assert not dest.with_name(dest.name + ".part").exists()


def test_missing_release_is_explained(tmp_path, monkeypatch):
    monkeypatch.setenv("EPIDEX_RELEASE_URL", (tmp_path / "nowhere").as_uri())
    with pytest.raises(image.ImageError, match="checksum"):
        image.download("9.8.7", tmp_path / "x.sif")


def test_a_running_download_is_not_started_twice(tmp_path, release):
    dest = tmp_path / "epidex-9.8.7.sif"
    dest.with_name(dest.name + ".part").write_bytes(b"half")
    with pytest.raises(image.ImageError, match="another download"):
        image.download("9.8.7", dest)
    # left over from long ago: replaced
    old = os.path.getmtime(dest.with_name(dest.name + ".part")) - image.STALE_SECONDS - 10
    os.utime(dest.with_name(dest.name + ".part"), (old, old))
    image.download("9.8.7", dest)
    assert dest.exists()


def test_ensure_image_downloads_the_default_once(tmp_path, release):
    pdir = _pipeline(tmp_path)
    path, note = image.ensure_image(pdir, dry_run=True)
    assert path == pdir / "epidex-9.8.7.sif" and not path.exists() and "will download" in note
    path, note = image.ensure_image(pdir)
    assert path.exists() and "downloaded" in note
    assert image.ensure_image(pdir) == (path, None)


def test_ensure_image_never_downloads_a_configured_image(tmp_path, release):
    pdir = _pipeline(tmp_path)
    with pytest.raises(image.ImageError, match="does not exist"):
        image.ensure_image(pdir, str(tmp_path / "elsewhere.sif"))
    assert image.ensure_image(pdir, "oras://ghcr.io/x/y:1") == (None, None)
    assert not (pdir / "epidex-9.8.7.sif").exists()


def test_preflight_reports_errors_and_skips_docker(tmp_path, monkeypatch, capsys):
    pdir = _pipeline(tmp_path)
    monkeypatch.delenv("EPIDEX_IMAGE", raising=False)
    monkeypatch.setenv("EPIDEX_RELEASE_URL", (tmp_path / "nowhere").as_uri())
    assert launcher.preflight_image(pdir, None, "docker", dry_run=False)
    assert not launcher.preflight_image(pdir, None, "apptainer", dry_run=False)
    assert "ERROR" in capsys.readouterr().err
    assert launcher.preflight_image(pdir, None, "apptainer", dry_run=True)
    assert "will download" in capsys.readouterr().err


def test_option_value():
    assert launcher._option_value(["-resume", "--container_image", "/a.sif"], "--container_image") == "/a.sif"
    assert launcher._option_value(["--container_image=/b.sif"], "--container_image") == "/b.sif"
    assert launcher._option_value(["-resume"], "--container_image") is None
