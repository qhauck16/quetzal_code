# write_xlsx_multi.py

## Purpose & context
Writes a long supplementary-table TSV as an Excel workbook with one sheet per value of a grouping
column. Built for Supplementary Table 4 (one sheet per LeafCutter run, 2026-11-30); the single-sheet
tables use write_xlsx.py.

## Decision rationale
- One long TSV stays the source of truth (diffable, easy to read in R); the sheet split happens only
  at Excel time.
- README sheet = title + an overview row per sheet (counts per role) + column descriptions, so the
  workbook is self-describing.

## Gotchas & warnings
- Excel sheet names max 31 chars; names are truncated, so keep grouping values short (the R builder
  makes a `sheet` column like "NKAP 20v60 null").
- The grouping column is dropped from each data sheet (it is the sheet name).
- Empty cells stay empty; "NA" becomes a blank cell.

## User preferences
- Quinn wanted "one page per comparison run" for the differential-splicing sample table.

## Input/output
    python3 write_xlsx_multi.py table.tsv <group_col> columns.tsv "Title" out.xlsx [--role-col role] [--sheet-names map.tsv]

## File flow schematic
```
out/tables/STable_diff_splicing_samples.tsv ──┐
tables/STable_diff_splicing_samples_columns.tsv ┴► write_xlsx_multi.py ──► out/tables/Supplementary_Table_4.xlsx
```
