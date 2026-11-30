#!/usr/bin/env python3
"""Write a long supplementary table as an Excel workbook with one sheet per
value of a grouping column (e.g. one sheet per LeafCutter comparison).

Sheet "README" holds the title, an overview row per sheet (counts per value of
an optional role column) and the column descriptions (two-column TSV:
column<TAB>description). Each data sheet: bold frozen header, auto-sized
columns, the grouping column dropped (it is the sheet name). Needs openpyxl.

    python3 write_xlsx_multi.py table.tsv comparison columns.tsv "Title" out.xlsx \\
        [--sheet-names map.tsv] [--role-col role]
"""
import argparse
import csv

from openpyxl import Workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter


def as_number(v):
    if v in ("", "NA"):
        return "" if v == "" else None
    try:
        f = float(v)
    except ValueError:
        return v
    return int(f) if f.is_integer() and "." not in v and "e" not in v.lower() else f


def autosize(ws, rows):
    for j in range(1, len(rows[0]) + 1):
        width = max(len(str(r[j - 1])) if j - 1 < len(r) else 0 for r in rows[:200])
        ws.column_dimensions[get_column_letter(j)].width = min(max(10, width + 2), 60)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table"); ap.add_argument("group_col"); ap.add_argument("columns")
    ap.add_argument("title"); ap.add_argument("out")
    ap.add_argument("--sheet-names", help="TSV: group value<TAB>sheet name (<= 31 chars)")
    ap.add_argument("--role-col")
    a = ap.parse_args()

    with open(a.table, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    header, body = rows[0], rows[1:]
    gi = header.index(a.group_col)
    ri = header.index(a.role_col) if a.role_col else None
    names = {}
    if a.sheet_names:
        with open(a.sheet_names, newline="") as fh:
            names = {r[0]: r[1] for r in csv.reader(fh, delimiter="\t") if r}
    groups = []
    for r in body:
        if r[gi] not in groups:
            groups.append(r[gi])

    wb = Workbook()
    rd = wb.active
    rd.title = "README"
    rd.append([a.title]); rd["A1"].font = Font(bold=True)
    rd.append([])
    roles = sorted({r[ri] for r in body}, reverse=True) if ri is not None else []
    rd.append(["Sheet"] + [f"n {x}" for x in roles])
    for c in rd[rd.max_row]:
        c.font = Font(bold=True)
    for g in groups:
        sub = [r for r in body if r[gi] == g]
        rd.append([names.get(g, g)[:31]] + [sum(r[ri] == x for r in sub) for x in roles])
    rd.append([])
    rd.append(["Column", "Description"])
    for c in rd[rd.max_row]:
        c.font = Font(bold=True)
    with open(a.columns, newline="") as fh:
        for r in csv.reader(fh, delimiter="\t"):
            if r and r[0] != a.group_col:
                rd.append(r)
    rd.column_dimensions["A"].width = 30
    rd.column_dimensions["B"].width = 110

    keep = [j for j in range(len(header)) if j != gi]
    for g in groups:
        ws = wb.create_sheet(names.get(g, g)[:31])
        out = [[header[j] for j in keep]]
        out += [[r[j] for j in keep] for r in body if r[gi] == g]
        ws.append(out[0])
        for r in out[1:]:
            ws.append([as_number(v) for v in r])
        for c in ws[1]:
            c.font = Font(bold=True)
        ws.freeze_panes = "A2"
        autosize(ws, out)
    wb.save(a.out)
    print("wrote", a.out, f"({len(groups)} sheets + README)")


if __name__ == "__main__":
    main()
