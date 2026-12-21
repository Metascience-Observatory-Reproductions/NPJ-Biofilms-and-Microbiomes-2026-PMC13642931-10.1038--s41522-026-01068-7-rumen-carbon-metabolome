"""Transcribe sheet "Normalized peak intensity" of Supplementary Data 17 into
supplementary_data_17_normalized_peak_intensity.csv.

Reads sources/supplementary_data_17.xlsx (the file "Supplementary Data 17.  Peak intensity in
targeted carbon metabolome.xlsx" from the article's Supplementary Data 1-17 zip; not committed).
Every cell of rows 2-57 is written as stored. The columns CON(mean), GSP(mean), FC and log2FC are
Excel formulas in the workbook (=AVERAGE(B2:I2), =AVERAGE(J2:Q2), =S2/R2, =LOG(T2,2)); their
values cached by Excel are written. Needs openpyxl (not in requirements.txt: only this script uses it).
"""
import csv

import openpyxl

wb = openpyxl.load_workbook("sources/supplementary_data_17.xlsx", data_only=True)
ws = wb["Normalized peak intensity"]
rows = list(ws.iter_rows(min_row=1, max_row=57, values_only=True))
header = list(rows[0][:23])
with open("supplementary_data_17_normalized_peak_intensity.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["sheet_row"] + header)
    for k, r in enumerate(rows[1:], start=2):
        w.writerow([k] + [repr(v) if isinstance(v, float) else v for v in r[:23]])
print(f"wrote {len(rows) - 1} rows")
