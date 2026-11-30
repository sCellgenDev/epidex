#!/usr/bin/env python3
"""Present a results directory under another experiment name, for one report.

    python3 relabel_run.py --old OLD-NAME --new NEW-NAME \\
        --out <project>/report_run <project>/results

The report takes the experiment name from the file names (and a few small
summaries), so a run whose experiment was renamed after it ran -- or whose
project folder moved, leaving the FASTQ paths in params.json stale -- is shown
under the new name without touching the run. Every file is symlinked with the
old name replaced by the new one; small text files that mention the old name
(params.json, tagstats and loomstats YAMLs, adapter configs) are copied with
the name replaced, which also repoints the recorded FASTQ paths when the
project folder carries the experiment name.

The BAMs are linked as they are: bulk BAMs carry the experiment only in their
LB tag, which the report does not read. A single-cell run's CB tags start with
the experiment; for those, use combine_runs.py, which records the mapping.
"""

import argparse
import os
from pathlib import Path

TOPS = ("outs", "statistics", "reference", "pipeline_info")
TEXT = {".json", ".yaml", ".yml", ".csv", ".tsv", ".txt"}
MAX_TEXT = 5 * 2**20   # larger files are linked, never rewritten


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--old", required=True, help="experiment name in the run")
    ap.add_argument("--new", required=True, help="experiment name to show")
    ap.add_argument("--out", required=True, type=Path, help="relabelled results directory")
    ap.add_argument("run", type=Path, help="results directory")
    args = ap.parse_args()

    run, out = args.run.resolve(), args.out
    if out.resolve() == run:
        raise SystemExit("--out must differ from the run directory")
    linked = rewritten = 0
    for top in TOPS:
        for src in sorted((run / top).rglob("*")):
            if src.is_dir():
                continue
            rel = src.relative_to(run)
            dst = out / rel.parent / src.name.replace(args.old, args.new)
            dst.parent.mkdir(parents=True, exist_ok=True)
            if dst.is_symlink() or dst.exists():
                dst.unlink()
            if src.suffix in TEXT and src.stat().st_size <= MAX_TEXT:
                text = src.read_text(errors="surrogateescape")
                if args.old in text:
                    dst.write_text(text.replace(args.old, args.new), errors="surrogateescape")
                    rewritten += 1
                    continue
            dst.symlink_to(src)
            linked += 1
    # The data files are linked, so their indexes keep their own (later) mtimes.
    print(f"{out}: {args.old} -> {args.new}, {linked} linked, {rewritten} rewritten")


if __name__ == "__main__":
    os.umask(0o022)
    main()
