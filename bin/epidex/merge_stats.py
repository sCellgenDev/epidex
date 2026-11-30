"""Sum the per-chunk YAML statistics into one file per library.

Several steps run once per read chunk and write a counter file each: the
demultiplexer, and the split by reference genome. Thirty-seven files that have
to be added up before they mean anything is a chore pushed onto whoever reads
them, and the numbers are pure counts -- there is nothing to weigh or
reconcile, only to add.

Counts add; anything else has to agree between the parts, and is kept once. A
disagreement is an error rather than a silent pick, because two chunks
reporting different values for something that is not a count means they were
not produced by the same configuration.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import yaml


def merge(documents: list[dict]) -> dict:
    """Recursively add the numeric leaves of several documents."""
    total: dict = {}
    for document in documents:
        _accumulate(total, document, path="")
    return total


def _accumulate(into: dict, source: dict, path: str) -> None:
    for key, value in source.items():
        where = f"{path}/{key}" if path else str(key)
        if isinstance(value, dict):
            nested = into.setdefault(key, {})
            if not isinstance(nested, dict):
                raise ValueError(f"{where}: a mapping in one part, a value in another")
            _accumulate(nested, value, where)
        elif isinstance(value, bool):
            _agree(into, key, value, where)
        elif isinstance(value, (int, float)):
            into[key] = into.get(key, 0) + value
        else:
            _agree(into, key, value, where)


def _agree(into: dict, key, value, where: str) -> None:
    if key in into and into[key] != value:
        raise ValueError(
            f"{where}: parts disagree ({into[key]!r} and {value!r}). Only counts "
            f"are summed; anything else must be the same in every part."
        )
    into[key] = value


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-mergestats",
        description="Add up per-chunk YAML statistics into one document.",
    )
    parser.add_argument("inputs", nargs="+", help="Per-chunk YAML files")
    parser.add_argument("--out", required=True, help="Where to write the total")
    parser.add_argument("--parts-key", default="parts",
                        help="Key recording how many files were added up. Empty to omit.")
    args = parser.parse_args(argv)

    documents = []
    for path in args.inputs:
        loaded = yaml.safe_load(Path(path).read_text())
        if loaded is None:
            continue
        if not isinstance(loaded, dict):
            parser.error(f"{path}: expected a mapping, found {type(loaded).__name__}")
        documents.append(loaded)

    total = merge(documents)
    if args.parts_key:
        total[args.parts_key] = len(documents)
    Path(args.out).write_text(yaml.safe_dump(total, default_flow_style=False, sort_keys=True))
    print(f"{len(documents)} parts -> {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
