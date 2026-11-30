"""Convert a multi-sheet MAbID workbook to the single-sheet configuration format.

The old workbook carried both the experiment (which wells hold which sample,
which DPM reports which antibody) and the kit (read layout, tag sequences,
plate map). The kit half now lives in the tag libraries under ``assets/tags``,
so a workbook only has to describe the experiment, and a sequence set is edited
in one place instead of in every workbook that uses it.

What is carried over:  Description, Experiment, Sample, the Well-to-* plates
                       and the DPM-to-target table.
What is dropped:       Tags, adapter configuration, Well -- all kit properties,
                       now selected by the Kit field.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

#: Old sheet name -> label used for the block in the new sheet.
PLATE_SHEETS = ("Well to sample", "Well to target", "Well to genome")

SHEET_NAME = "ChromaPlex configuration"


def _plate(worksheet) -> tuple[list[str], dict[str, dict[str, str]]]:
    """Read a plate sheet into (column headers, {row: {column: value}})."""
    rows = [list(r) for r in worksheet.iter_rows(values_only=True)]
    header = next(
        (r for r in rows if r and r[0] is None and any(c is not None for c in r[1:])),
        None,
    )
    if header is None:
        return [], {}
    columns = [str(c) for c in header[1:] if c is not None]
    grid: dict[str, dict[str, str]] = {}
    for row in rows:
        name = str(row[0]).strip() if row and row[0] else ""
        if len(name) != 1 or not name.isalpha():
            continue
        grid[name] = {
            column: ("" if value is None else str(value).strip())
            for column, value in zip(columns, row[1:])
        }
    return columns, grid


def migrate(source: str | Path, destination: str | Path, kit: str) -> None:
    import openpyxl

    book = openpyxl.load_workbook(source, data_only=True)
    out = openpyxl.Workbook()
    sheet = out.active
    sheet.title = SHEET_NAME

    summary = {}
    if "Summary" in book.sheetnames:
        for row in book["Summary"].iter_rows(values_only=True):
            if row and row[0] and len(row) > 1 and row[1] is not None:
                summary[str(row[0]).strip()] = str(row[1]).strip()

    sheet.append(["ChromaPlex sample configuration"])
    sheet.append(["Description", summary.get("Description", ""),
                  "Description of the experiment"])
    sheet.append(["Experiment", summary.get("Experiment", ""),
                  "Name of the experiment/library"])
    # Carried only when it says something the experiment name does not.
    if summary.get("Sample") and summary["Sample"] != summary.get("Experiment"):
        sheet.append(["Sample", summary["Sample"], "Name of the library"])
    sheet.append(["Kit", kit, "Kit configuration (dropdown menu)"])

    for name in PLATE_SHEETS:
        if name not in book.sheetnames:
            continue
        columns, grid = _plate(book[name])
        if not any(value for row in grid.values() for value in row.values()):
            continue                       # an empty plate says nothing
        sheet.append([])
        sheet.append([name, _plate_description(name)])
        sheet.append([None] + columns)
        for row_name in sorted(grid):
            sheet.append([row_name] + [grid[row_name].get(c, "") for c in columns])

    if "DPM to target" in book.sheetnames:
        sheet.append([])
        sheet.append(["DPM tag", "Target"])
        for row in book["DPM to target"].iter_rows(values_only=True):
            if not row or not row[0]:
                continue
            tag = str(row[0]).strip()
            if tag in ("Title", "Description", "DPM tag"):
                continue
            target = str(row[1]).strip() if len(row) > 1 and row[1] else ""
            if target:
                sheet.append([tag, target])

    out.save(destination)


def _plate_description(name: str) -> str:
    return {
        "Well to sample": "This table encodes the (sub)sample of each well, "
                          "leave empty to only use the library name as sample",
        "Well to target": "This table encodes the target of each well, leave "
                          "empty to base the target on the DPM",
        "Well to genome": "This table encodes the genome of each well, leave "
                          "empty if using only one reference genome",
    }[name]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-migrate-config",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("workbook")
    parser.add_argument("--out", required=True)
    parser.add_argument("--kit", required=True,
                        help="Kit configuration, e.g. ChromaPlex or bulkMAbID")
    args = parser.parse_args(argv)

    migrate(args.workbook, args.out, args.kit)
    print(f"{Path(args.workbook).name} -> {args.out} (kit {args.kit})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
