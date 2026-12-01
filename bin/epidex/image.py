"""The pipeline image: find it, and download it from the epidex GitHub release.

`epidex run` calls `ensure_image` once, on the machine that starts the run
and before Nextflow does: when the image of this pipeline version is not in
the pipeline directory yet, it is downloaded there and checked against the
release's SHA-256. Every task then runs from that local .sif, so no job ever
pulls or unpacks an image.

Standard library only: this also runs with a bare `python3` on a host that
has none of the pipeline's packages (containers/download_image.sh, and the
`epidex` wrapper before it can use the image).

    python3 -m epidex.image [--version V] [--dest FILE] [--force]
"""
from __future__ import annotations

import argparse
import hashlib
import os
import platform
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

REPO = os.environ.get("EPIDEX_REPO", "scellgendev/epidex")
#: Where releases are downloaded from; EPIDEX_RELEASE_URL overrides it
#: (a mirror, or a file:// directory in tests).
RELEASE_URL = "https://github.com/{repo}/releases/download/v{version}"
#: A .part file younger than this is another download still running.
STALE_SECONDS = 2 * 3600
CHUNK = 1 << 20


class ImageError(RuntimeError):
    """The image could not be provided; the message says what to do."""


def pipeline_version(pipeline_dir: Path) -> str:
    """manifest.version from nextflow.config."""
    text = (Path(pipeline_dir) / "nextflow.config").read_text(encoding="utf-8")
    m = re.search(r"(?m)^\s*version\s*=\s*'([0-9][0-9A-Za-z.\-]*)'", text)
    if not m:
        raise ImageError(f"no manifest version in {pipeline_dir}/nextflow.config")
    return m.group(1)


def image_name(version: str) -> str:
    return f"epidex-{version}.sif"


def default_image(pipeline_dir: Path, version: str | None = None) -> Path:
    """Where the pipeline looks for its image when none is configured."""
    return Path(pipeline_dir) / image_name(version or pipeline_version(pipeline_dir))


def docker_image(version: str) -> str:
    """The Docker image published with a release (the docker profile's default)."""
    return f"ghcr.io/{REPO.lower()}:{version}"


def release_url(version: str) -> str:
    base = os.environ.get("EPIDEX_RELEASE_URL") or RELEASE_URL.format(repo=REPO, version=version)
    return f"{base.rstrip('/')}/{image_name(version)}"


def _log(message: str, end: str = "\n") -> None:
    print(message, file=sys.stderr, end=end, flush=True)


def _open(url: str):
    request = urllib.request.Request(url, headers={"User-Agent": "epidex-image-download"})
    return urllib.request.urlopen(request, timeout=60)


def _expected_sha256(url: str) -> str:
    try:
        with _open(url + ".sha256") as response:
            text = response.read().decode("utf-8", "replace")
    except (urllib.error.URLError, OSError) as err:
        raise ImageError(f"could not read the checksum {url}.sha256 ({err})") from err
    digest = text.split()[0].lower() if text.split() else ""
    if not re.fullmatch(r"[0-9a-f]{64}", digest):
        raise ImageError(f"{url}.sha256 holds no SHA-256 checksum")
    return digest


def download(version: str, dest: Path, force: bool = False, check_arch: bool = True) -> Path:
    """Download epidex-<version>.sif to dest, check its SHA-256, and only
    then give it its name, so an interrupted or corrupt download never looks
    like an image. Raises ImageError with what to do instead."""
    dest = Path(dest)
    if dest.exists() and not force:
        return dest
    machine = platform.machine().lower()
    if check_arch and machine not in ("x86_64", "amd64"):
        raise ImageError(f"this machine is {machine}; the published image is x86_64 only. "
                         f"Build one here instead: containers/build_image.sh")
    url = release_url(version)
    expected = _expected_sha256(url)

    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    # O_EXCL: two runs started at once must not both write the same file.
    if part.exists() and time.time() - part.stat().st_mtime < STALE_SECONDS:
        raise ImageError(f"another download of the image seems to be running ({part}). "
                         f"Wait for it to finish, or delete that file if it is left over.")
    part.unlink(missing_ok=True)
    try:
        fd = os.open(part, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    except FileExistsError as err:
        raise ImageError(f"another download of the image started at the same moment ({part}); "
                         f"wait for it to finish.") from err
    except PermissionError as err:
        raise ImageError(f"cannot write the image to {dest.parent} ({err.strerror}). Download it "
                         f"somewhere writable with containers/download_image.sh --dest FILE, "
                         f"and point EPIDEX_IMAGE or the Site sheet's container_image at it.") from err

    _log(f"Downloading the pipeline image (once): {url}")
    digest = hashlib.sha256()
    done = 0
    try:
        with os.fdopen(fd, "wb") as out, _open(url) as response:
            total = int(response.headers.get("Content-Length") or 0)
            shown = -1
            while True:
                chunk = response.read(CHUNK)
                if not chunk:
                    break
                out.write(chunk)
                digest.update(chunk)
                done += len(chunk)
                if total:
                    percent = done * 100 // total
                    if percent // 5 != shown:
                        shown = percent // 5
                        _log(f"\r  {done / 1e6:6.0f} of {total / 1e6:.0f} MB ({percent}%)",
                             end="" if sys.stderr.isatty() and percent < 100 else "\n")
            out.flush()
            os.fsync(out.fileno())
    except (urllib.error.URLError, OSError) as err:
        part.unlink(missing_ok=True)
        hint = (f"Is there a release v{version} with {image_name(version)}? "
                f"https://github.com/{REPO}/releases")
        raise ImageError(f"download failed ({err}). {hint}") from err

    actual = digest.hexdigest()
    if actual != expected:
        part.unlink(missing_ok=True)
        raise ImageError(f"checksum mismatch for {image_name(version)}: expected {expected}, "
                         f"got {actual}. Nothing was installed; try again.")
    os.chmod(part, 0o755)
    os.replace(part, dest)
    _log(f"  checksum OK: {dest} ({done / 1e6:.0f} MB)")
    return dest


def ensure_image(pipeline_dir: Path, configured: str | None = None,
                 dry_run: bool = False) -> tuple[Path | None, str | None]:
    """The preflight step of `epidex run`.

    configured: the image the run names (Site sheet, --container_image or
    EPIDEX_IMAGE), or None for the pipeline's own default. A configured image
    is never downloaded: a missing local one is an error, a docker://,
    oras:// or https:// address is left to Nextflow. The default image is
    downloaded when missing (not in a dry run). Returns the image path, if
    local, and a note for the user (None when there is nothing to say)."""
    if configured:
        if re.match(r"^[a-z]+://", configured):
            return None, None
        path = Path(configured).expanduser()
        if not path.exists():
            raise ImageError(f"the configured image {path} does not exist. Fix container_image "
                             f"(Site sheet) or EPIDEX_IMAGE, or leave both empty to use "
                             f"the pipeline's own image, downloaded automatically.")
        return path, None
    version = pipeline_version(pipeline_dir)
    path = default_image(pipeline_dir, version)
    if path.exists():
        return path, None
    if dry_run:
        return path, (f"the pipeline image {path.name} is not in {path.parent} yet: "
                      f"`epidex run` will download it once (about 450 MB) before starting")
    download(version, path)
    return path, f"pipeline image downloaded to {path}"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="download_image.sh",
        description="Download the pipeline image of an epidex version from its GitHub release "
                    "and check its SHA-256. `epidex run` does this by itself the first time.")
    parser.add_argument("--pipeline-dir", default=Path(__file__).resolve().parents[2], type=Path,
                        help="the epidex checkout (default: the one this module is in)")
    parser.add_argument("--version", help="default: this checkout's version (nextflow.config)")
    parser.add_argument("--dest", type=Path,
                        help="where to write it (default: epidex-<version>.sif in the pipeline "
                             "directory, where the pipeline looks for it)")
    parser.add_argument("--force", action="store_true", help="replace an existing image")
    args = parser.parse_args(argv)
    try:
        version = args.version or pipeline_version(args.pipeline_dir)
        dest = args.dest or default_image(args.pipeline_dir, version)
        if dest.exists() and not args.force:
            _log(f"{dest} already exists (--force replaces it).")
            return 0
        download(version, dest, force=args.force)
    except ImageError as err:
        _log(f"ERROR: {err}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
