"""Regenerate the 896 per-sample cells of Supplementary Data 17 ("Normalized peak intensity",
B2:Q57) with NumPy's legacy generator and compare every cell with the published sheet.

Recipe: np.random.seed(42); np.random.uniform(4, 6, size=(16, 56)). Row s of the draws is sample s
(CON_1..CON_8, GSP_1..GSP_8), column c is compound c in sheet order, so the cell of compound c and
sample s is stream position 56*s + c.

In 109 cells of 12 compounds the published value equals the generated value plus a whole number
(-2 to +5). Those whole numbers are not drawn from any generator: they are listed in ADDED below,
as read off the sheet (round(published - generated)). The check for those cells is that the other
14 digits agree.

The sheet holds each value to 15 significant digits: the double's shortest decimal form cut (not
rounded) to 15 digits, which is what Excel keeps of a longer number pasted or imported into it.
A cell counts as reproduced only if that 15-digit cut of the generated value equals the published
value exactly.

Writes compare.csv; exits 1 on any mismatch.
"""
import csv
import sys
from decimal import ROUND_DOWN, Decimal

import numpy as np

SAMPLES = ["CON_1", "CON_2", "CON_3", "CON_4", "CON_5", "CON_6", "CON_7", "CON_8",
           "GSP_1", "GSP_2", "GSP_3", "GSP_4", "GSP_5", "GSP_6", "GSP_7", "GSP_8"]
COLUMNS = "BCDEFGHIJKLMNOPQ"          # sheet columns of the 16 samples

# whole numbers by which published cells differ from the generated ones (0 = no difference)
ADDED = {
    "Phosphoenolpyruvic acid": [0, 0, 0, 0, 0, 0, 0, 0, 3, 1, 4, 1, 1, 1, 3, 1],
    "Pyruvic acid":            [0, 0, 0, 0, 0, 0, 0, 0, 3, 1, 4, 1, 3, 1, 1, 3],
    "Adenosine diphosphate":   [0, 0, 0, 0, 0, 0, 0, 0, -1, -1, -1, -1, -1, -1, -1, -1],
    "Adenosine triphosphate":  [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1],
    "Erythrose 4-phosphate":   [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1],
    "Ribose 5-phosphate":      [0, 0, 0, 0, 0, 0, 0, 0, 3, 1, 1, 1, 3, 1, 1, 1],
    "alpha-Ketoglutaric acid": [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 1, 3],
    "Citric acid":             [0, 0, 0, 0, 0, 0, 0, 0, -1, -1, -1, -1, -1, -1, -1, -1],
    "Isocitric acid":          [1, 1, 2, 1, 0, 2, 0, 1, -1, -1, -1, -1, -1, -1, -1, -1],
    "Succinic acid":           [0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 2, 4, 3, 1, 1, 1],
    "Fumaric acid":            [2, 0, 2, 2, 0, 0, 2, 1, -1, -1, -1, -1, -1, -1, -1, -1],
    "Hippuric acid":           [0, 0, 0, 0, -2, -2, 0, 0, 3, 4, 2, 3, 5, 4, 3, 2],
}


def cut15(x):
    """The double's shortest decimal form, cut to 15 significant digits."""
    d = Decimal(repr(float(x)))
    return float(d.quantize(Decimal(1).scaleb(d.adjusted() - 14), rounding=ROUND_DOWN))


def fmt_diff(d):
    return "0" if d == 0 else f"{d:.2e}"


with open("supplementary_data_17_normalized_peak_intensity.csv", newline="") as fh:
    sheet = list(csv.DictReader(fh))
compounds = [r["Compound"] for r in sheet]
assert len(compounds) == 56

np.random.seed(42)
draws = np.random.uniform(4, 6, size=(16, 56))     # 896 draws, one row per sample

out, n_plain, ok_plain, n_added, ok_added = [], 0, 0, 0, 0
for c, row in enumerate(sheet):
    added = ADDED.get(row["Compound"], [0] * 16)
    for s, sample in enumerate(SAMPLES):
        published = float(row[sample])
        generated = float(draws[s, c])
        k = added[s]
        expected = cut15(generated + k)
        good = expected == published
        if k == 0:
            n_plain += 1
            ok_plain += good
        else:
            n_added += 1
            ok_added += good
        out.append({
            "sheet_row": row["sheet_row"], "cell": f"{COLUMNS[s]}{row['sheet_row']}",
            "compound": row["Compound"], "sample": sample, "stream_position": 56 * s + c,
            "published": row[sample], "generated": repr(generated),
            "diff": fmt_diff(published - generated),
            "whole_number_added": k,
            "diff_after_whole_number": fmt_diff(published - (generated + k)),
        })

with open("compare.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)

print("Supplementary Data 17, sheet 'Normalized peak intensity', cells B2:Q57 (56 compounds x 16 samples)")
print("np.random.seed(42); np.random.uniform(4, 6, size=(16, 56)); cell (compound c, sample s) = draw 56*s + c")
print(f"cells equal to the generated value:                     {ok_plain} of {n_plain} reproduced")
print(f"cells equal to the generated value plus a whole number: {ok_added} of {n_added} reproduced (14 decimals)")
print(f"{ok_plain + ok_added} of {n_plain + n_added} cells reproduced at the published 15 significant digits "
      f"({ok_plain} as generated, {ok_added} as generated plus a whole number).")
sys.exit(0 if ok_plain == n_plain and ok_added == n_added else 1)
