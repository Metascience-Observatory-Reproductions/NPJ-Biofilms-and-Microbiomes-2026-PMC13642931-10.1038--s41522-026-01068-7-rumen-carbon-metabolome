"""Consistency checks on Supplementary Data 17 that need no generator, plus the comparison of the
sheet with Fig. 9D. Reads supplementary_data_17_normalized_peak_intensity.csv, compare.csv
(written by replay.py) and figure_9d_bars.csv (written by make_overlays.py)."""
import csv

import numpy as np
from scipy import stats

SAMPLES = ["CON_1", "CON_2", "CON_3", "CON_4", "CON_5", "CON_6", "CON_7", "CON_8",
           "GSP_1", "GSP_2", "GSP_3", "GSP_4", "GSP_5", "GSP_6", "GSP_7", "GSP_8"]

sheet = list(csv.DictReader(open("supplementary_data_17_normalized_peak_intensity.csv")))
names = [r["Compound"] for r in sheet]
X = np.array([[float(r[s]) for s in SAMPLES] for r in sheet])
P = np.array([float(r["Pvalue"]) for r in sheet])
label = [r["Difference"] for r in sheet]
cmp_rows = list(csv.DictReader(open("compare.csv")))
G = np.zeros((56, 16))
K = np.zeros((56, 16), int)
for r in cmp_rows:
    c, s = names.index(r["compound"]), SAMPLES.index(r["sample"])
    G[c, s] = float(r["generated"])
    K[c, s] = int(r["whole_number_added"])
changed = K != 0
rows_changed = [i for i in range(56) if changed[i].any()]
n_obs = 0


def obs(title):
    global n_obs
    n_obs += 1
    print(f"\n{n_obs}. {title}")


def ttest(a, b):
    return stats.ttest_ind(a, b).pvalue          # Student's t-test, equal variances, two-sided


obs("Range of the values")
plain = X[~changed]
print(f"   {plain.size} cells with no whole number added: min {plain.min():.4f}, max {plain.max():.4f} (all in [4, 6))")
inside = ((X[changed] >= 4) & (X[changed] < 6)).sum()
print(f"   {changed.sum()} cells with a whole number added: min {X[changed].min():.4f}, max {X[changed].max():.4f};"
      f" {inside} of them in [4, 6), {changed.sum() - inside} outside")
vals, counts = np.unique(K[changed], return_counts=True)
print("   whole numbers added: " + ", ".join(f"{v:+d} in {n} cells" for v, n in zip(vals, counts)))

obs("Which rows and columns carry the whole numbers")
for lab in ("Upregulated", "Downregulated", "Normal"):
    idx = [i for i in range(56) if label[i] == lab]
    ch = [names[i] for i in idx if changed[i].any()]
    no = [names[i] for i in idx if not changed[i].any()]
    print(f"   rows marked {lab}: {len(idx)}; with whole numbers added: {len(ch)}"
          + (f" ({', '.join(ch)})" if lab == "Normal" else f" (without: {', '.join(no) or 'none'})"))
for i in rows_changed:
    con, gsp = K[i, :8], K[i, 8:]
    print(f"   {names[i]:<24} {label[i]:<13} CON: {' '.join(f'{v:+d}' if v else ' .' for v in con)}"
          f" | GSP: {' '.join(f'{v:+d}' if v else ' .' for v in gsp)}")
up = [i for i in rows_changed if label[i] == "Upregulated"]
down = [i for i in rows_changed if label[i] != "Upregulated"]
print(f"   GSP cells: every added number is positive in the {len(up)} Upregulated rows "
      f"({bool((K[up, 8:] > 0).all())}) and negative in the {len(down)} Downregulated and Citric acid rows "
      f"({bool((K[down, 8:] < 0).all())})")

obs("The summary columns R-U are the sheet's own formulas on the published cells")
con_m, gsp_m = X[:, :8].mean(1), X[:, 8:].mean(1)
for col, val in (("CON(mean)", con_m), ("GSP(mean)", gsp_m), ("FC", gsp_m / con_m), ("log2FC", np.log2(gsp_m / con_m))):
    d = np.abs(np.array([float(r[col]) for r in sheet]) - val).max()
    print(f"   {col:<10} max |cached - recomputed| = {d:.1e}")

obs("Pvalue column against Student's t-test (two-sided, equal variances) on each row's 8 + 8 cells")
p_pub = np.array([ttest(X[i, :8], X[i, 8:]) for i in range(56)])
p_gen = np.array([ttest(G[i, :8], G[i, 8:]) for i in range(56)])
same = np.abs(p_pub - P) / P < 1e-9
print(f"   published P equals the t-test on the published cells (relative difference < 1e-9) in {same.sum()} of 56 rows:")
print(f"     {sum(same[i] for i in range(56) if i not in rows_changed)} of {56 - len(rows_changed)} rows without whole numbers, "
      f"and {sum(same[i] for i in rows_changed)} of {len(rows_changed)} rows with them "
      f"({', '.join(names[i] for i in rows_changed if same[i])})")
print("   the other rows (P printed / t-test on published cells / t-test on generated cells):")
for i in rows_changed:
    if not same[i]:
        print(f"     {names[i]:<24} {P[i]:.15g}  {p_pub[i]:.6g}  {p_gen[i]:.15g}")
for i in rows_changed:
    if abs(P[i] / p_pub[i] - 10) < 1e-9:
        print(f"   {names[i]}: printed P = 10 x the t-test on the published cells "
              f"({P[i]:.15g} vs {p_pub[i]:.15g})")
i = names.index("Hippuric acid")
print(f"   Hippuric acid: printed P {P[i]:.15g}; t-test on the generated cells (no whole numbers) {p_gen[i]:.15g}:"
      f" the last 12 digits agree ({f'{P[i]:.15f}'[-12:]} vs {f'{p_gen[i]:.15f}'[-12:]})")

obs("Difference column: 'Upregulated' / 'Downregulated' exactly when P < 0.05, by the sign of log2FC")
rule = ["Normal" if P[i] >= 0.05 else ("Upregulated" if gsp_m[i] > con_m[i] else "Downregulated") for i in range(56)]
print(f"   rule holds in {sum(a == b for a, b in zip(rule, label))} of 56 rows")
print(f"   rows with P < 0.05: {sum(P < 0.05)}; their smallest |log2FC| = {np.abs(np.log2(gsp_m / con_m))[P < 0.05].min():.3f}")

obs("The generated cells alone, without the whole numbers")
print(f"   t-test P < 0.05 in {sum(p_gen < 0.05)} of 56 rows: "
      + ", ".join(f"{names[i]} (P = {p_gen[i]:.3f})" for i in range(56) if p_gen[i] < 0.05))
print(f"   in the 12 rows with whole numbers, the generated cells give P = {p_gen[rows_changed].min():.3f} to {p_gen[rows_changed].max():.3f}")

obs("Fig. 9D bar heights against log2FC from the sheet (bars measured by make_overlays.py)")
bars = list(csv.DictReader(open("figure_9d_bars.csv")))
d = np.array([float(b["diff"]) for b in bars])
tol = float(bars[0]["tolerance"])
print(f"   {sum(np.abs(d) <= tol)} of {len(bars)} bars within ±{tol} of the sheet's log2FC (calibration: 0.0048 per pixel)")
print(f"   rows without whole numbers: {sum(np.abs(d[i]) <= tol for i in range(56) if i not in rows_changed)} of {56 - len(rows_changed)}; "
      f"rows with them: {sum(np.abs(d[i]) <= tol for i in rows_changed)} of {len(rows_changed)}")
for b in bars:
    if abs(float(b["diff"])) > tol:
        print(f"   {b['compound']}: bar {float(b['bar_measured']):.3f}, sheet log2FC {float(b['log2FC_sheet']):.3f}, "
              f"difference {float(b['diff']):+.3f}")
i = names.index("Hippuric acid")
for s in (4, 5):
    con = X[i, :8].copy()
    con[s] = G[i, s]
    print(f"   Hippuric acid with {SAMPLES[s]} at its generated value {G[i, s]:.4f} (not {X[i, s]:.4f}): "
          f"log2FC {np.log2(gsp_m[i] / con.mean()):.3f}")

obs("Fig. 9D asterisks against the Pvalue column")
# asterisks below the metabolite names in Fig. 9D, read from the published figure
FIG9D_STARS = {"Phosphoenolpyruvic acid": 2, "Fructose 1,6-bisphosphate": 1, "Pyruvic acid": 2,
               "Adenosine diphosphate": 2, "Adenosine triphosphate": 2, "Erythrose 4-phosphate": 2,
               "Ribose 5-phosphate": 1, "alpha-Ketoglutaric acid": 1, "Isocitric acid": 1,
               "Succinic acid": 2, "Fumaric acid": 2, "Hippuric acid": 3}
def stars(p):
    return 3 if p < 0.001 else 2 if p < 0.01 else 1 if p < 0.05 else 0
agree_pub = sum(stars(P[i]) == FIG9D_STARS.get(names[i], 0) for i in range(56))
agree_t = sum(stars(p_pub[i]) == FIG9D_STARS.get(names[i], 0) for i in range(56))
print(f"   asterisk count (* < 0.05, ** < 0.01, *** < 0.001) agrees with the printed P in {agree_pub} of 56 rows,"
      f" with the t-test on the published cells in {agree_t} of 56")
