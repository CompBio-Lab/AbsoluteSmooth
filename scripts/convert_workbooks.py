from __future__ import annotations

import argparse
import csv
from pathlib import Path

import openpyxl


parser = argparse.ArgumentParser()
parser.add_argument("--root", type=Path, required=True)
arguments = parser.parse_args()

root = arguments.root.resolve()
raw = root / "data" / "raw" / "supplementary"
output = root / "data" / "processed" / "workbook_csv"
output.mkdir(parents=True, exist_ok=True)


def first_nonempty_sheet(workbook: openpyxl.Workbook):
    for sheet_name in workbook.sheetnames:
        sheet = workbook[sheet_name]
        if sheet.max_row > 1 and sheet.max_column > 1:
            return sheet
    raise ValueError("Workbook has no nonempty tabular sheet")


manifest_rows: list[dict[str, object]] = []
for workbook_path in sorted(raw.glob("*/*.xlsx")):
    accession = workbook_path.parent.name
    workbook = openpyxl.load_workbook(workbook_path, read_only=True, data_only=True)
    sheet = first_nonempty_sheet(workbook)
    output_path = output / f"{accession}_{workbook_path.stem}.csv"
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        for row in sheet.iter_rows(values_only=True):
            writer.writerow(row)
    manifest_rows.append(
        {
            "accession": accession,
            "source_workbook": str(workbook_path),
            "sheet": sheet.title,
            "rows": sheet.max_row,
            "columns": sheet.max_column,
            "output_csv": str(output_path),
        }
    )
    workbook.close()

if not manifest_rows:
    raise RuntimeError(f"No Excel workbooks found under {raw}")

manifest_path = output / "workbook_conversion_manifest.csv"
with manifest_path.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(manifest_rows[0]))
    writer.writeheader()
    writer.writerows(manifest_rows)

print(f"Converted {len(manifest_rows)} workbooks")
