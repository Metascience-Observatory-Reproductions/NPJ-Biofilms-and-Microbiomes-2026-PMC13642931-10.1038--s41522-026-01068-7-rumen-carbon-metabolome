"""Compare Fig. 9D (bar plot of log2FC for the 56 targeted carbon metabolites) with log2FC
computed from Supplementary Data 17.

Input: sources/41522_2026_1068_Fig9_HTML.webp, the publisher's full-size Fig. 9 image (raster,
1600 x 2246 px; not committed), supplementary_data_17_normalized_peak_intensity.csv and
compare.csv (from replay.py).

Writes:
- figure_9d_bars.csv: each bar's height read off the image, next to log2(GSP mean / CON mean)
  from the sheet;
- figure_comparison.csv: the panel's counts;
- overlays/figure_9d_replot.png (committed): the measured bar heights and the sheet's log2FC,
  replotted without any published pixels (the article is CC BY-NC-ND 4.0, so the published panel
  is not redistributed with markers added);
- sources/overlays_local/figure_9d_overlay.png (not committed): the published panel and the same
  panel with the sheet's values drawn on it.

Axis calibration uses the panel's own labelled ticks only (pixel rows measured on the image).
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from PIL import Image  # noqa: E402

FIG = "sources/41522_2026_1068_Fig9_HTML.webp"
# y calibration: centre rows of the tick marks labelled "0.5" and "-0.5" on the left axis of panel D
Y_TICK_PLUS_HALF = 1783.5     # tick "0.5"
Y_TICK_MINUS_HALF = 1991.5    # tick "-0.5"   (the tick "0.0" sits at 1887.5, half way)
X_TICK_ROW = 2076             # pixel row through the 56 x-axis tick marks under the bars
X_AXIS_LEFT, X_AXIS_RIGHT = 127, 1494
PLOT_TOP, PLOT_BOTTOM = 1697, 2072   # frame of panel D
TOLERANCE = 0.01              # about 2 pixels (1 pixel = 0.0048 in log2FC)
CROP = (0, 1655, 1600, 2246)  # panel D in the image
CHECK_CALIBRATION = False     # True draws a mark at each labelled tick value (used once to check)


def to_value(y):
    return 0.5 - (y - Y_TICK_PLUS_HALF) / (Y_TICK_MINUS_HALF - Y_TICK_PLUS_HALF)


def to_pixel(v):
    return Y_TICK_PLUS_HALF + (0.5 - v) * (Y_TICK_MINUS_HALF - Y_TICK_PLUS_HALF)


im = np.asarray(Image.open(FIG).convert("RGB")).astype(int)
gray = im.mean(2)
y0 = to_pixel(0.0)

# bar centres: the x-axis tick marks
xs = [x for x in range(X_AXIS_LEFT, X_AXIS_RIGHT) if gray[X_TICK_ROW, x] < 120]
groups = []
for x in xs:
    if groups and x - groups[-1][-1] <= 1:
        groups[-1].append(x)
    else:
        groups.append([x])
centres = [float(np.mean(g)) for g in groups]
assert len(centres) == 56, len(centres)

# bar ends: coloured (non-white) pixels in a 7-pixel strip through each bar centre
coloured = (im.min(2) < 200) | (im.max(2) - im.min(2) > 40)
measured = []
for x in centres:
    xi = int(round(x))
    strip = coloured[PLOT_TOP + 2:PLOT_BOTTOM - 1, xi - 3:xi + 4].all(1)
    ys = np.where(strip)[0] + PLOT_TOP + 2
    if len(ys) == 0:                      # bar thinner than a pixel
        measured.append(0.0)
    elif ys.min() < y0 - 2:               # bar above zero: its top edge
        measured.append(to_value(ys.min() - 0.5))
    elif ys.max() > y0 + 2:               # bar below zero: its bottom edge
        measured.append(to_value(ys.max() + 0.5))
    else:                                 # within 2 pixels of zero
        measured.append(0.0)

SAMPLES = ["CON_1", "CON_2", "CON_3", "CON_4", "CON_5", "CON_6", "CON_7", "CON_8",
           "GSP_1", "GSP_2", "GSP_3", "GSP_4", "GSP_5", "GSP_6", "GSP_7", "GSP_8"]
sheet = list(csv.DictReader(open("supplementary_data_17_normalized_peak_intensity.csv")))
names = [r["Compound"] for r in sheet]
X = np.array([[float(r[s]) for s in SAMPLES] for r in sheet])
lfc = np.log2(X[:, 8:].mean(1) / X[:, :8].mean(1))
added = {r["compound"] for r in csv.DictReader(open("compare.csv")) if r["whole_number_added"] != "0"}
plain = np.array([n not in added for n in names])
diff = np.array(measured) - lfc
within = np.abs(diff) <= TOLERANCE

with open("figure_9d_bars.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["bar", "compound", "bar_centre_px", "log2FC_sheet", "bar_measured", "diff", "tolerance",
                "all_cells_generated"])
    for i in range(56):
        w.writerow([i + 1, names[i], f"{centres[i]:.1f}", f"{lfc[i]:.4f}", f"{measured[i]:.4f}",
                    f"{diff[i]:+.4f}", TOLERANCE, "yes" if plain[i] else "no"])
with open("figure_comparison.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["panel", "plotted", "bars", "file_rows", "bars_within_tolerance",
                "of_rows_all_generated", "of_rows_with_whole_numbers", "tolerance"])
    w.writerow(["Fig. 9D", "log2FC = log2(GSP mean / CON mean)", 56, 56, int(within.sum()),
                f"{int(within[plain].sum())} of {int(plain.sum())}",
                f"{int(within[~plain].sum())} of {int((~plain).sum())}", f"±{TOLERANCE} (log2FC)"])

title = (f"Fig. 9D: {int(within.sum())} of 56 bar heights equal log2FC from Supplementary Data 17 "
         f"(±{TOLERANCE})")
red, blue = "#d62728", "#1f77b4"

# committed replot: measured bar heights (grey) and the sheet's log2FC (dashes); no published pixels
fig, ax = plt.subplots(figsize=(14, 5.2), dpi=130)
pos = np.arange(56)
ax.bar(pos, measured, width=0.75, color="0.78", label="bar height read off the published Fig. 9D")
for i in range(56):
    ax.plot([i - 0.42, i + 0.42], [lfc[i]] * 2, color=red if plain[i] else blue, lw=2)
ax.plot([], [], color=red, lw=2, label="log2FC from the sheet: all 16 cells equal generated values")
ax.plot([], [], color=blue, lw=2, label="log2FC from the sheet: row with whole numbers added to cells")
ax.axhline(0, color="k", lw=0.6)
ax.set_xlim(-0.6, 55.6)
ax.set_ylim(to_value(PLOT_BOTTOM), max(to_value(PLOT_TOP), lfc.max() + 0.08))   # published limits, raised to show every sheet value
ax.axhline(to_value(PLOT_TOP), color="0.5", lw=0.6, ls=":")   # top of the published axis
ax.set_yticks([-0.5, 0.0, 0.5])
ax.set_ylabel("log2(FC)")
ax.set_xticks(pos)
ax.set_xticklabels(names, rotation=60, ha="right", fontsize=6.5)
for i in np.where(~within)[0]:
    ax.annotate(f"bar {measured[i]:.3f}\nsheet {lfc[i]:.3f}", (i, measured[i]), xytext=(-80, -4),
                textcoords="offset points", fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.6))
ax.legend(fontsize=7.5, loc="lower left", frameon=False)
ax.set_title(title + "; replotted from the sheet and the measured bar heights", fontsize=9.5)
fig.tight_layout()
os.makedirs("overlays", exist_ok=True)
fig.savefig("overlays/figure_9d_replot.png")
plt.close(fig)

# local overlay on the published panel (not committed: CC BY-NC-ND)
crop = im[CROP[1]:CROP[3], CROP[0]:CROP[2]].astype(np.uint8)
h, wpx = crop.shape[:2]
fig, axes = plt.subplots(1, 2, figsize=(2 * wpx / 150, h / 150 + 0.5), dpi=150)
for ax in axes:
    ax.imshow(crop, extent=(CROP[0], CROP[2], CROP[3], CROP[1]))
    ax.set_axis_off()
axes[0].set_title("Fig. 9D as published", fontsize=9)
ax = axes[1]
for i in range(56):
    yv = to_pixel(lfc[i])
    c = red if plain[i] else blue
    ax.plot([centres[i] - 9, centres[i] + 9], [yv, yv], color=c, lw=1.4)
    ax.plot(centres[i], yv, "o", mfc="none", mec=c, ms=4, mew=0.9)
if CHECK_CALIBRATION:
    for v in (0.5, 0.0, -0.5):
        ax.plot([X_AXIS_LEFT - 12, X_AXIS_LEFT], [to_pixel(v)] * 2, color="lime", lw=1)
ax.plot([], [], "o-", mfc="none", color=red, label="sheet log2FC, all cells generated")
ax.plot([], [], "o-", mfc="none", color=blue, label="sheet log2FC, whole numbers added")
ax.legend(fontsize=6, loc="upper left")
ax.set_title(title, fontsize=8)
fig.tight_layout()
os.makedirs("sources/overlays_local", exist_ok=True)
fig.savefig("sources/overlays_local/figure_9d_overlay.png")
plt.close(fig)
print(title)
print(f"rows all generated: {int(within[plain].sum())} of {int(plain.sum())}; "
      f"rows with whole numbers: {int(within[~plain].sum())} of {int((~plain).sum())}")
