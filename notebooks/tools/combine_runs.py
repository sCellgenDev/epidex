#!/usr/bin/env python3
"""Assemble one results directory from several single-cell runs, for one report.

    python3 combine_runs.py --name EXP-combined --out <dir>/results \\
        <run1>/results <run2>/results

The report covers one experiment, and an experiment with several libraries is
already a thing it draws (a bulk experiment has one library per sample). So the
runs are symlinked into a new directory with their files renamed as libraries
of one experiment `<name>`; nothing is copied except a few small summaries that
the report reads once per experiment and that are summed here.

Two layouts, picked from the runs:

* Each run holds one sample, and the samples differ: each
  run becomes library `<name>__<sample>` and every name is kept.
* A run holds several samples, or the runs share sample names (separate
  libraries of the same plate design): each
  run becomes library `<name>__<run>` and every sample is renamed
  `<sample>-<run>`, so the libraries stay apart in every section of the report.
  The few small tables that carry sample names inside them (read, fate, split,
  fragment, chemistry and cell statistics, and the cell whitelist) are
  rewritten with the new names; BAMs, bigWigs and fragment files are linked.

The `CB` barcodes inside the BAMs and fragment files keep their own run's
experiment and sample, so the mapping is written to
pipeline_info/combined_from.tsv (sample, experiment, results, and source_sample
when samples were renamed) for the report to rebuild them.
"""

import argparse
import csv
import gzip
import io
import json
import sys
from pathlib import Path

# Large per-library outputs the report never reads.
SKIP_OUTS = {"h5ad", "h5mu", "loom"}
# Text tables that carry sample names or `CB` barcodes inside them.
TABLE_SUFFIXES = (".csv", ".tsv", ".tsv.gz", ".cells.txt")
SEP = "|"


def library_of(run):
    """The run's one library and the samples in it."""
    # statistics/<library>__<modality>__<genome>.tagstats.yaml exists for every
    # library, whether or not its tagged BAM was published.
    stats = sorted((run / "statistics").glob("*.tagstats.yaml"))
    libs = {"__".join(p.name[: -len(".tagstats.yaml")].split("__")[:-2]) for p in stats}
    libs.discard("")
    if len(libs) != 1:
        sys.exit(f"{run}: expected one library, found {sorted(libs) or 'none'}")
    lib = libs.pop()
    samples = {p.name.split("__")[1] for p in (run / "outs").glob(f"*/bam/split/{lib}__*.bam")}
    if not samples:
        sys.exit(f"{run}: no split BAMs for {lib}")
    return lib, sorted(samples)


class Library:
    """One run as a library of the combined experiment."""

    def __init__(self, run, lib, samples, combo, rename):
        self.run, self.lib, self.combo = run, lib, combo
        if rename:
            self.tag = lib
            self.names = {s: f"{s}-{lib}" for s in samples}
        else:
            (sample,) = samples
            self.tag = sample
            self.names = {sample: sample}
        self.rename = rename

    def renamed(self, name):
        """A file's name in the combined run, or None to leave it out."""
        lib, combo = self.lib, self.combo
        for s, new in self.names.items():
            if name.startswith(f"{lib}__{s}__"):        # per sample/epitope/ligation
                return f"{combo}__{new}__" + name[len(f"{lib}__{s}__"):]
        if name.startswith(f"{lib}__"):                 # library statistics
            return f"{combo}__{self.tag}" + name[len(lib):]
        if name.startswith(f"{lib}."):                  # merged BAM and its index
            return f"{combo}__{self.tag}" + name[len(lib):]
        if name.startswith(f"{lib}_"):                  # adapter configs, rescue chunks
            return f"{combo}_{self.tag}" + name[len(lib):]
        return None

    def value(self, v):
        """One table field with this library's names replaced."""
        lib, combo = self.lib, self.combo
        if v == lib:
            return combo
        for s, new in self.names.items():
            if v == s:
                return new
            if v.startswith(f"{lib}{SEP}{s}{SEP}"):        # a CB barcode
                return f"{combo}{SEP}{new}{SEP}" + v[len(f"{lib}{SEP}{s}{SEP}"):]
            if v.startswith(f"{lib}__{s}__"):              # an output name
                return f"{combo}__{new}__" + v[len(f"{lib}__{s}__"):]
        if v.startswith(f"{lib}__"):                       # a per-library output name
            return f"{combo}__{self.tag}" + v[len(lib):]
        return v

    def rewrite_table(self, text):
        """Every field of a table (comment lines kept) through `value`."""
        out = io.StringIO()
        delim = "\t" if "\t" in text.split("\n", 1)[0] or not text.strip() else ","
        for line in text.splitlines():
            if line.startswith("#") or not line:
                out.write(line + "\n")
                continue
            row = next(csv.reader([line], delimiter=delim))
            w = csv.writer(out, delimiter=delim, lineterminator="\n")
            w.writerow([self.value(v) for v in row])
        return out.getvalue()


def is_table(path):
    return path.name.endswith(TABLE_SUFFIXES) and "fragments.tsv" not in path.name


def read_text(path):
    return gzip.open(path, "rt").read() if path.name.endswith(".gz") else path.read_text()


def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.is_symlink() or path.exists():
        path.unlink()
    if path.name.endswith(".gz"):
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)


def link(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.is_symlink() or dst.exists():
        dst.unlink()
    dst.symlink_to(src)


def read_flat_yaml(path):
    """`key: number` lines under a single top-level key, as the pipeline writes them."""
    out = {}
    for line in path.read_text().splitlines()[1:]:
        key, _, value = line.strip().partition(": ")
        out[key] = value
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--name", required=True, help="experiment name for the combined report")
    ap.add_argument("--out", required=True, type=Path, help="combined results directory")
    ap.add_argument("runs", nargs="+", type=Path, help="results directories")
    args = ap.parse_args()

    runs = [r.resolve() for r in args.runs]
    found = [library_of(r) for r in runs]
    all_samples = [s for _, ss in found for s in ss]
    rename = any(len(ss) > 1 for _, ss in found) or len(set(all_samples)) != len(all_samples)
    if len({lib for lib, _ in found}) != len(found):
        sys.exit("two runs have the same library name; they cannot be told apart")
    out, combo = args.out, args.name
    out.mkdir(parents=True, exist_ok=True)
    libraries = [Library(r, lib, ss, combo, rename) for r, (lib, ss) in zip(runs, found)]

    cells, cell_stats, loom_stats = {}, {}, {}
    for L in libraries:
        for top in ("outs", "statistics", "pipeline_info/adapter_configs"):
            for src in sorted((L.run / top).rglob("*")):
                rel = src.relative_to(L.run)
                if src.is_dir() or (top == "outs" and rel.parts[2] in SKIP_OUTS):
                    continue
                summaries = {".cells.txt": cells, ".cells.yaml": cell_stats,
                             ".loomstats.yaml": loom_stats}
                group = next((g for ext, g in summaries.items() if src.name.endswith(ext)), None)
                if group is not None:
                    group.setdefault(rel.parent / src.name.replace(L.lib, combo, 1), []).append((L, src))
                    continue
                new = L.renamed(src.name)
                if new is None:
                    continue
                if rename and is_table(src):
                    write_text(out / rel.parent / new, L.rewrite_table(read_text(src)))
                else:
                    link(src, out / rel.parent / new)
    # The reference digest and software versions are the same for every run.
    for rel in ("reference", "pipeline_info/software_versions.yml"):
        if (runs[0] / rel).is_dir():
            for src in (runs[0] / rel).iterdir():
                link(src, out / rel / src.name)
        elif (runs[0] / rel).exists():
            link(runs[0] / rel, out / rel)

    # Summed summaries: the report reads one per experiment.
    (out / "pipeline_info").mkdir(exist_ok=True)
    for dst, srcs in cells.items():
        write_text(out / dst, "".join(L.rewrite_table(s.read_text()) if rename else s.read_text()
                                      for L, s in srcs))
    for dst, srcs in cell_stats.items():
        blocks = [read_flat_yaml(s) for _, s in srcs]
        lines = ["cell_whitelist:"]
        for key, value in blocks[0].items():
            if key in ("min_count", "modality"):
                lines.append(f"  {key}: {value}")
            else:
                lines.append(f"  {key}: {sum(int(b[key]) for b in blocks)}")
        write_text(out / dst, "\n".join(lines) + "\n")
    for dst, srcs in loom_stats.items():
        if ".per_sample." in dst.name:
            continue
        # Only the bin count and the total are read: the bins are the same
        # genome-wide grid in every run.
        blocks = [read_flat_yaml(s) for _, s in srcs]
        first = srcs[0][1].read_text().splitlines()
        lines = [f"{dst.name.replace('.loomstats.yaml', '.loom')}:"]
        lines += [l for l in first[1:] if not l.strip().startswith(("n_cells:", "total_counts:"))]
        lines.append(f"  n_cells: {sum(int(b['n_cells']) for b in blocks)}")
        lines.append(f"  total_counts: {sum(int(b['total_counts']) for b in blocks)}")
        write_text(out / dst, "\n".join(lines) + "\n")

    # params.json from the first run, with every run's FASTQs labelled by library.
    params = json.loads((runs[0] / "pipeline_info" / "params.json").read_text())
    params["inputs"] = []
    for L in libraries:
        for row in json.loads((L.run / "pipeline_info" / "params.json").read_text()).get("inputs", []):
            params["inputs"].append({**row, "sample": L.tag})
    params["combined_from"] = [str(r) for r in runs]
    write_text(out / "pipeline_info" / "params.json", json.dumps(params, indent=2))
    header = "sample\texperiment\tresults" + ("\tsource_sample" if rename else "") + "\n"
    rows = "".join(f"{new}\t{L.lib}\t{L.run}" + (f"\t{s}" if rename else "") + "\n"
                   for L in libraries for s, new in L.names.items())
    write_text(out / "pipeline_info" / "combined_from.tsv", header + rows)
    print(f"{out}: {combo} from " + "; ".join(
        f"{L.lib} ({', '.join(L.names.values())})" for L in libraries))


if __name__ == "__main__":
    main()
