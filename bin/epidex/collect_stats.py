"""One table per library from the per-output statistics files.

Every fragment file and every matrix the pipeline writes leaves a small YAML
beside it holding a handful of counters. One file per output means a run with
four samples, six epitopes and three ligation modes publishes 72 files of three
numbers each -- and none of them names the reference it belongs to, because the
genome lives in the process metadata rather than in the filename. A reader then
has to infer the reference from which samples happen to have outputs under
which ``outs/<genome>/``.

This collects them into one CSV per (experiment, modality, genome): one row per
output, one column per counter, the reference named in both the filename and a
column of its own.

Counters missing from a file are written as the zero they stand for: a
``Counter`` omits a key it never incremented (``fragments`` in a single-end
read mode), and the table must not depend on the read mode.

This is a pure reshape: no counter is summed, renamed or dropped. For counters
that *should* be summed across chunks of one library, use
``epidex-mergestats`` instead.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import yaml

#: Key columns, in the order they are written. `name` is the output's stem, kept
#: verbatim so a row can still be traced back when the stem does not parse.
KEY_COLUMNS = ("experiment", "modality", "genome", "sample", "epitope",
               "ligation_mode", "name")


def parse_name(path: str | Path, suffix: str | None = None) -> dict[str, str]:
    """Split an output stem into its sample, epitope and ligation mode.

    Stems are ``<experiment>__<sample>__<epitope>__<ligation>``, or for the
    matrices, which hold every sample, ``<experiment>__<epitope>__<ligation>``. Counted from
    the end, because the experiment prefix contains separators of its own, and
    with `str.split('__')` rather than a character class -- splitting on single
    underscores would cut every epitope pair in half.
    """
    stem = Path(path).name
    for tail in ([f".{suffix}.yaml", f".{suffix}.yml"] if suffix else []) + [".yaml", ".yml"]:
        if stem.endswith(tail):
            stem = stem[: -len(tail)]
            break

    fields = stem.split("__")
    parsed = {"name": stem}
    if len(fields) >= 4:
        parsed["ligation_mode"] = fields[-1]
        parsed["epitope"] = fields[-2]
        parsed["sample"] = fields[-3]
    elif len(fields) == 3:
        # A matrix holds every sample of its epitope, so its stem has no
        # sample field: <experiment>__<epitope>__<ligation>.
        parsed["ligation_mode"] = fields[-1]
        parsed["epitope"] = fields[-2]
    return parsed


def counter_body(document: object, section: str | None, path: str | Path) -> dict:
    """The mapping of counters inside one statistics document.

    Every writer wraps its counters in a single top-level key naming what was
    measured (``fragments:``, ``tiles:``), so that key is the default section.
    """
    if not isinstance(document, dict):
        raise SystemExit(f"{path}: expected a YAML mapping, got "
                         f"{type(document).__name__}")
    if section is not None:
        if section not in document:
            raise SystemExit(f"{path}: no '{section}' section")
        body = document[section]
    elif len(document) == 1:
        body = next(iter(document.values()))
    else:
        body = document
    if not isinstance(body, dict):
        raise SystemExit(f"{path}: expected a mapping of counters, got "
                         f"{type(body).__name__}")
    return body


def render(value: object) -> object:
    """A YAML value as one CSV cell.

    Lists are joined rather than dropped: the loom statistics carry an epitope
    list beside their counters, and losing it silently would be worse than a
    semicolon-separated cell.
    """
    if isinstance(value, (list, tuple)):
        return ";".join(str(item) for item in value)
    if isinstance(value, dict):
        return ";".join(f"{k}={v}" for k, v in sorted(value.items()))
    if value is None:
        return ""
    return value


def collect(paths: list[str], section: str | None = None,
            counters: tuple[str, ...] = (), labels: dict[str, str] | None = None,
            suffix: str | None = None) -> tuple[list[str], list[dict]]:
    labels = labels or {}
    rows: list[dict] = []
    # Declared counters first, then whatever else the files turn out to carry,
    # so the column order is stable across runs that differ in read mode.
    seen: list[str] = [c for c in counters]

    for path in paths:
        with open(path) as handle:
            body = counter_body(yaml.safe_load(handle) or {}, section, path)
        row = {key: labels.get(key, "") for key in KEY_COLUMNS}
        row.update(parse_name(path, suffix))
        for key, value in body.items():
            if key not in seen:
                seen.append(key)
            row[key] = render(value)
        rows.append(row)

    columns = list(KEY_COLUMNS) + seen
    for row in rows:
        for key in seen:
            row.setdefault(key, 0)

    rows.sort(key=lambda r: (str(r.get("sample", "")), str(r.get("epitope", "")),
                             str(r.get("ligation_mode", "")), str(r.get("name", ""))))
    return columns, rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-collectstats",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("yaml", nargs="+", help="Per-output statistics files")
    parser.add_argument("--out", required=True, help="Output CSV")
    parser.add_argument("--section", help="Top-level key holding the counters "
                                         "(default: the file's only top-level key)")
    parser.add_argument("--suffix", help="Name suffix to strip, e.g. 'fragments' "
                                        "for <stem>.fragments.yaml")
    parser.add_argument("--counters", default="",
                        help="Comma-separated counters to write even when no "
                             "input file carries them, in this column order")
    parser.add_argument("--experiment", default="")
    parser.add_argument("--modality", default="")
    parser.add_argument("--genome", default="")
    args = parser.parse_args(argv)

    counters = tuple(c for c in args.counters.split(",") if c)
    columns, rows = collect(
        args.yaml,
        section=args.section,
        counters=counters,
        labels={"experiment": args.experiment, "modality": args.modality,
                "genome": args.genome},
        suffix=args.suffix,
    )

    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    print(f"{len(rows)} rows from {len(args.yaml)} files -> {args.out}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
