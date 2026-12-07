"""Tools backing the ChromaPlex Nextflow pipeline."""


def _version() -> str:
    """The pipeline version, set in one place: pyproject.toml.

    In a checkout (bin/epidex/ run from the repository) it is read from the
    repository's pyproject.toml; in the image, where the package is installed,
    from the installed package's metadata, which pip took from that same file.
    """
    import re
    from importlib.metadata import PackageNotFoundError, version
    from pathlib import Path

    pyproject = Path(__file__).resolve().parents[2] / "pyproject.toml"
    if pyproject.is_file():
        match = re.search(r'^version\s*=\s*"([^"]+)"', pyproject.read_text(encoding="utf-8"),
                          re.MULTILINE)
        if match:
            return match.group(1)
    try:
        return version("epidex")
    except PackageNotFoundError:
        return "unknown"


__version__ = _version()
