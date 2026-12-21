# Reproducing data in "Reprogramming hydrogen metabolism for methane mitigation in dairy cows: mechanistic insights from polyphenols using meta-omics approaches" with a random number generator

**Summary**

- All 896 per-sample values of Supplementary Data 17 ("Peak intensity in targeted carbon
  metabolome", 56 compounds × 16 cows, cells B2:Q57) are reproduced at the sheet's 15 significant
  digits from NumPy's legacy generator after `np.random.seed(42)`: one call,
  `np.random.uniform(4, 6, size=(16, 56))`, read one sample per row.
- 787 cells equal the generated value. The other 109, in 12 compounds, equal the generated value
  plus a whole number (−2 to +5); all their decimals agree.
- Those 12 compounds are 11 of the 12 that the sheet marks "Upregulated" or "Downregulated" (all
  but Fructose 1,6-bisphosphate), plus Citric acid. In the GSP columns the added numbers are
  positive in every "Upregulated" row and negative in every "Downregulated" row.
- The paper presents the values as UHPLC–MS measurements of rumen fluid from "eight biological
  replicates per treatment". It does not say that any values were simulated.
- Fig. 9D plots log2FC from this sheet: 55 of 56 bar heights equal the sheet's values within
  ±0.01. The 56th, Hippuric acid, is drawn at 0.889 against 0.975 in the sheet.

**Paper.** Zhao Y., Wang Y., Bai S., Tan J., Niu H., Zhang A., Guo G., Fang L., Jiang L.
"Reprogramming hydrogen metabolism for methane mitigation in dairy cows: mechanistic insights from
polyphenols using meta-omics approaches." *NPJ Biofilms and Microbiomes* 2026; 12: 193.
[doi:10.1038/s41522-026-01068-7](https://doi.org/10.1038/s41522-026-01068-7) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC13642931).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the article's "Supplementary Data 1-17" zip,
   `41522_2026_1068_MOESM2_ESM.zip`, from the article page
   (https://doi.org/10.1038/s41522-026-01068-7) or from the PMC Open Access copy:
   https://pmc-oa-opendata.s3.amazonaws.com/PMC13642931.1/41522_2026_1068_MOESM2_ESM.zip. Open
   `Supplementary Data 17.  Peak intensity in targeted carbon metabolome.xlsx`, sheet
   `Normalized peak intensity`. The values are cells B2:Q57: rows 2–57 are the 56 compounds,
   columns B–I are CON_1–CON_8 and J–Q are GSP_1–GSP_8. Columns R–W hold CON(mean), GSP(mean),
   FC, log2FC, Pvalue and Difference. `supplementary_data_17_normalized_peak_intensity.csv` in
   this repository is a transcription of the whole sheet (rows 2–57, columns A–W).
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/NPJ-Biofilms-and-Microbiomes-2026-PMC13642931-10.1038--s41522-026-01068-7-rumen-carbon-metabolome.git
   cd NPJ-Biofilms-and-Microbiomes-2026-PMC13642931-10.1038--s41522-026-01068-7-rumen-carbon-metabolome
   ```
3. **Install** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (`np.random.seed`), whose stream has not changed
   between NumPy versions.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Supplementary Data 17, sheet 'Normalized peak intensity', cells B2:Q57 (56 compounds x 16 samples)
   np.random.seed(42); np.random.uniform(4, 6, size=(16, 56)); cell (compound c, sample s) = draw 56*s + c
   cells equal to the generated value:                     787 of 787 reproduced
   cells equal to the generated value plus a whole number: 109 of 109 reproduced (14 decimals)
   896 of 896 cells reproduced at the published 15 significant digits (787 as generated, 109 as generated plus a whole number).
   ```
   Success is the last line `896 of 896 ...` and exit status 0. It writes `compare.csv`, with
   the published value, the generated value, the diff and the whole number added for every cell.
5. **Check it by hand, without this repository's code.** In a plain Python session:
   ```python
   import numpy as np
   np.random.seed(42)
   draws = np.random.uniform(4, 6, size=(16, 56))   # row = sample, column = compound
   print(draws[0, 0], draws[0, 1], draws[0, 2])     # CON_1: 3-Phosphoglyceric acid, Glycerol 3-phosphate, L-lactic acid
   print(draws[1, 0], draws[15, 55])                # CON_2 of 3-Phosphoglyceric acid; GSP_8 of Mevalonic acid
   print(draws[8, 3])                               # GSP_1 of Phosphoenolpyruvic acid
   ```
   prints
   ```
   4.749080237694725 5.901428612819832 5.46398788362281
   4.176985004103839 4.409968590831642
   5.11680849947161
   ```
   | printed | published cell | published value |
   |---|---|---|
   | 4.749080237694725 | B2 (3-Phosphoglyceric acid, CON_1) | 4.74908023769472 |
   | 5.901428612819832 | B3 (Glycerol 3-phosphate, CON_1) | 5.90142861281983 |
   | 5.46398788362281 | B4 (L-lactic acid, CON_1) | 5.46398788362281 |
   | 4.176985004103839 | C2 (3-Phosphoglyceric acid, CON_2) | 4.17698500410383 |
   | 4.409968590831642 | Q57 (Mevalonic acid, GSP_8) | 4.40996859083164 |
   | 5.11680849947161 | J5 (Phosphoenolpyruvic acid, GSP_1) | 8.11680849947161 (3 more) |

   The sheet keeps 15 significant digits, cut rather than rounded (see Technical notes).

## Dataset

Supplementary Data 17 is one of the files the Results cite for the metabolomics: "Metabolomic
profiling revealed that GSP supplementation markedly reshaped the rumen metabolic landscape
(Supplementary Data 14–S17 and Fig. 9 )". Its sheet is titled "Normalized peak intensity".

- **Methods**, "Targeted rumen carbon metabolome": "analyses were carried out using a UHPLC system
  (1290, Agilent Technologies, Santa Clara, CA, USA) equipped with a UPLC HSS T3 column (2.1 × 100
  mm, 1.8 μm; Waters), coupled to a Q Exactive Orbitrap mass spectrometer (Thermo Scientific,
  USA)", with "multiple reaction monitoring (MRM) employed for quantification of 56 selected
  metabolites". The Supplementary Information names a different instrument for this assay:
  "Mass spectrometry conditions: SCIEX QTRAP 6500+".
- **Fig. 9 legend**: "For untargeted and targeted metabolomics, eight biological replicates per
  treatment were utilized ( n = 8 per treatment)." Panel D: "Targeted analysis of central carbon
  metabolism-related metabolites in rumen fluid. The bar plot shows the log2|FC| of the identified
  metabolites between the GSP and CON groups."
- **Results**: "targeted metabolomics of central carbon metabolism showed that GSP shifted the
  intracellular redox landscape (Fig. 9D )".
- **Data availability**: "All other data supporting the results of this study are available in
  the article or Supplementary information." **Code availability**: "No custom code was used to
  generate or analyze the data in this study."
- The words simulated, synthetic, seed (other than "grape seed") and random (other than the
  randomized block design and random effects) do not describe any of these values anywhere in the
  article.

## Finding

```python
import numpy as np

# Rows of the sheet "Normalized peak intensity", in sheet order (rows 2-57)
COMPOUNDS = [
    "3-Phosphoglyceric acid", "Glycerol 3-phosphate", "L-lactic acid", "Phosphoenolpyruvic acid",
    "Dihydroxyacetone phosphate", "Fructose 1,6-bisphosphate", "Fructose 6-phosphate",
    "Glucose 1-phosphate", "Glucose 6-phosphate", "Pyruvic acid", "Adenosine diphosphate",
    "Adenosine triphosphate", "6-Phosphogluconic acid", "Erythrose 4-phosphate", "Glyceric acid",
    "Gluconic acid", "Sedoheptulose 7-phosphate", "Ribose 5-phosphate", "cis-Aconitic acid",
    "alpha-Ketoglutaric acid", "Citric acid", "Isocitric acid", "Malic acid", "Succinic acid",
    "Fumaric acid", "Guanosine diphosphate", "Guanosine triphosphate",
    "Flavine-adenine dinucleotide", "Flavin mononucleotide", "Glycolic acid", "Glyoxylic acid",
    "Ribulose 1,5-bisphosphate", "Mannose 6-phosphate", "Galacturonic acid", "Glucuronic acid",
    "Glucaric acid", "2-Isopropylmalic acid", "2-Ketobutyric acid", "alpha-Ketoisovaleric acid",
    "2-Hydroxyglutaric acid", "Cysteic acid", "Hippuric acid", "Indoleacetic acid",
    "Picolinic acid", "2-Aminobenzoic acid", "Oxoadipic acid", "Quinolinic acid",
    "4-Hydroxyphenylpyruvic acid", "Homogentisic acid", "Maleic acid", "Vanillylmandelic acid",
    "Methylmalonic acid", "Cyclic 3',5'-AMP", "Orotic acid", "Ureidopropionic acid",
    "Mevalonic acid",
]
# Columns B-Q of the sheet
SAMPLES = ["CON_1", "CON_2", "CON_3", "CON_4", "CON_5", "CON_6", "CON_7", "CON_8",
           "GSP_1", "GSP_2", "GSP_3", "GSP_4", "GSP_5", "GSP_6", "GSP_7", "GSP_8"]

# Whole numbers that the published cells add to the generated ones, one per sample
# (not drawn from the generator; read off the sheet as published minus generated)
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

np.random.seed(42)

# 896 uniform values between 4 and 6: one row per sample, one column per compound
draws = np.random.uniform(4, 6, size=(16, 56))

# The sheet: one row per compound, one column per sample
print("Compound," + ",".join(SAMPLES))
for c in range(56):
    name = COMPOUNDS[c]
    added = ADDED.get(name, [0] * 16)
    values = []
    for s in range(16):
        value = draws[s, c] + added[s]
        values.append(repr(float(value)))
    print('"' + name + '",' + ",".join(values))
```

- **Distribution.** Every value comes from one uniform call between 4 and 6. The 787 cells with
  nothing added lie between 4.0093 and 5.9994.
- **Stream positions.** One block, draws 0–895 in order. The draws fill the table one sample at a
  time: CON_1 takes draws 0–55 (all 56 compounds), CON_2 draws 56–111, and so on to GSP_8, draws
  840–895. In pandas this layout is `DataFrame(draws, index=samples, columns=compounds).T`.
- **Whole numbers added.** 109 cells in 12 rows differ from the generated value by a whole number:
  +1 in 46 cells, −1 in 32, +3 in 13, +2 in 10, +4 in 5, −2 in 2 and +5 in 1. The decimals are
  unchanged. The numbers themselves follow no generator; they are listed in the program as data.
- **Derived columns.** CON(mean), GSP(mean), FC and log2FC are Excel formulas over the published
  cells, including the 109 changed ones.
- The paper does not say that any of these values were simulated.

How to run and check the program: see "How to reproduce".

## Published vs generated values

The first and last two compounds and two compounds with whole numbers added; the generated values
are cut to the sheet's 15 digits, with the added whole number shown after them. All 896 cells are
in `compare.csv`.

<table>
<tr><th rowspan="2">Compound (sheet row)</th><th colspan="2">CON_1</th><th colspan="2">CON_2</th><th colspan="2">GSP_1</th><th colspan="2">GSP_8</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>3-Phosphoglyceric acid (2)</td><td>4.74908023769472</td><td>4.74908023769472</td><td>4.17698500410383</td><td>4.17698500410383</td><td>4.75251917106183</td><td>4.75251917106183</td><td>4.02618891317666</td><td>4.02618891317666</td></tr>
<tr><td>Glycerol 3-phosphate (3)</td><td>5.90142861281983</td><td>5.90142861281983</td><td>4.39196572483829</td><td>4.39196572483829</td><td>4.16700143339733</td><td>4.16700143339733</td><td>5.32707474403342</td><td>5.32707474403342</td></tr>
<tr><td>Phosphoenolpyruvic acid (5)</td><td>5.19731696839407</td><td>5.19731696839407</td><td>4.65066066152652</td><td>4.65066066152652</td><td>8.11680849947161</td><td>5.11680849947161 +3</td><td>6.92214063493891</td><td>5.92214063493891 +1</td></tr>
<tr><td>Hippuric acid (43)</td><td>4.99035382022254</td><td>4.99035382022254</td><td>4.85508203671709</td><td>4.85508203671709</td><td>8.78052756778183</td><td>5.78052756778183 +3</td><td>7.34378548719745</td><td>5.34378548719745 +2</td></tr>
<tr><td>Ureidopropionic acid (56)</td><td>5.19579995762217</td><td>5.19579995762217</td><td>4.57950290582753</td><td>4.57950290582753</td><td>4.61905523257265</td><td>4.61905523257265</td><td>5.33617027314129</td><td>5.33617027314129</td></tr>
<tr><td>Mevalonic acid (57)</td><td>5.84374847004623</td><td>5.84374847004623</td><td>4.322442574508</td><td>4.322442574508</td><td>5.62759003941389</td><td>5.62759003941389</td><td>4.40996859083164</td><td>4.40996859083164</td></tr>
</table>

## Figure 9D compared with Supplementary Data 17

`make_overlays.py` reads each bar of Fig. 9D off the publisher's full-size figure image (raster,
calibrated on the panel's ticks 0.5 and −0.5; 1 pixel = 0.0048) and compares it with
log2(GSP mean / CON mean) from the sheet (`figure_9d_bars.csv`, `figure_comparison.csv`).

| panel | bars | sheet rows | bars within ±0.01 | rows with all cells generated | rows with whole numbers added |
|---|---|---|---|---|---|
| Fig. 9D | 56 | 56 | 55 | 44 of 44 | 11 of 12 |

- Fig. 9D plots this sheet's log2FC, including the 11 changed rows whose bars equal the sheet
  (Phosphoenolpyruvic acid 0.576, Fumaric acid −0.819).
- Hippuric acid is the exception: the bar ends at 0.889, the sheet gives 0.975 (−0.086). Putting
  either CON_5 or CON_6 back to its generated value (5.48 or 5.43, where the sheet has 3.48 and
  3.43) gives 0.893, within the reading tolerance.
- The asterisks under the compound names follow the sheet's Pvalue column in all 56 rows
  (checks.py, observation 8).

## Figure overlays

The article is licensed CC BY-NC-ND 4.0, so the published panel is not redistributed with markers
added. The image below is a replot: grey bars are the bar heights read off the published Fig. 9D;
dashes are log2FC from the sheet, red for rows whose 16 cells all equal generated values, blue for
rows with whole numbers added. The dotted line is the top of the published axis.

![Fig. 9D: published bar heights, and the Supplementary Data 17 values drawn on top](overlays/figure_9d_replot.png)

Bar heights measured from Fig. 9D of Zhao et al. 2026 (CC BY-NC-ND 4.0), replotted with the
Supplementary Data 17 values drawn on top; no published pixels are reproduced.

## Supporting observations (`python checks.py`)

1. **Ranges.** The 787 unchanged cells lie in [4, 6). Of the 109 changed cells, 80 lie outside
   it (3.04 to 9.82).
2. **Where the whole numbers are.** All 3 "Downregulated" rows and 8 of 9 "Upregulated" rows
   carry them (not Fructose 1,6-bisphosphate); of the 44 "Normal" rows, only Citric acid. In the
   GSP columns they are positive in every Upregulated row and negative in every Downregulated row
   and in Citric acid. CON cells are changed in three rows: Isocitric acid (+1 or +2 in 6 cells)
   and Fumaric acid (+1 or +2 in 5 cells), both Downregulated, and Hippuric acid (−2 in CON_5
   and CON_6), Upregulated.
3. **Summary columns.** CON(mean), GSP(mean), FC and log2FC equal the formulas on the published
   cells (differences ≤ 1.8e-15).
4. **P values.** Student's t-test (two-sided, equal variances) on each row's 8 + 8 published
   cells gives the printed P in 46 of 56 rows: all 44 unchanged rows, plus Adenosine triphosphate
   and Citric acid. For Adenosine diphosphate and Erythrose 4-phosphate the printed P is exactly
   10 times the t-test (0.00427 vs 0.000427; 0.00829 vs 0.000829). For Hippuric acid the printed
   P, 0.000804120332617, shares its last 12 digits with the t-test on the generated cells before
   any change, 0.168804120332617. The other 7 changed rows print P between 0.0015 and 0.033;
   their t-tests on the published cells give 1.5e-06 to 0.0013 and on the generated cells 0.024
   to 0.994.
5. **Difference column.** "Upregulated"/"Downregulated" is assigned exactly when the printed P
   is below 0.05, by the sign of log2FC (56 of 56 rows).
6. **Without the whole numbers.** The generated cells alone give P < 0.05 in 2 of 56 rows:
   Fructose 1,6-bisphosphate (0.024, marked Upregulated in the sheet) and Fumaric acid (0.024).
7. **Fig. 9D bars**: 55 of 56 within ±0.01 of the sheet; Hippuric acid differs by −0.086 (see
   above).
8. **Fig. 9D asterisks** agree with the printed P in 56 of 56 rows, and with the t-test on the
   published cells in 47.

## Not explained

- **The whole numbers.** No generator reproduces the 109 added whole numbers; they are taken from
  the sheet. Their signs follow the "Upregulated"/"Downregulated" labels (observation 2).
- **Seven printed P values** (Phosphoenolpyruvic acid, Pyruvic acid, Ribose 5-phosphate,
  alpha-Ketoglutaric acid, Isocitric acid, Succinic acid, Fumaric acid) match neither a t-test on
  the published cells nor on the generated cells. Two others are 10 times the t-test, and
  Hippuric acid's shares 12 digits with the t-test on the unchanged generated cells.
- **Hippuric acid in Fig. 9D** is drawn at 0.889, not the sheet's 0.975.
- **The instrument.** The Methods name a Q Exactive Orbitrap; the Supplementary Information
  describes a SCIEX QTRAP 6500+ for the 56 MRM analytes.

## Open checks

- The screen that found this match read all 17 Supplementary Data files and reported only
  Supplementary Data 17. A separate CPU screen of Supplementary Data 16 (the targeted polyphenol
  metabolites of Fig. 9B, stored at 16–17 digits) did not finish within 10 minutes and was
  stopped, so that file has not been checked beyond the original screen.
- The raw metabolomics data are said to be in OMIX (OMIX010907); whether that deposit includes the
  targeted carbon metabolome, and whether its values match the sheet, was not checked.
- No earlier version (preprint or thesis) of this work was found or checked.

## Technical notes

- `np.random.uniform(4, 6, size)` is `4 + 2 * random_sample()`, 53-bit doubles from the Mersenne
  Twister seeded with `init_genrand(42)`.
- Each cell holds the generated double's shortest decimal form cut (not rounded) to 15 significant
  digits, which is what Excel keeps of a longer number pasted or imported into it. `replay.py`
  compares that cut, which equals the published value in 896 of 896 cells.
- The layout is also what MATLAB gives directly: `rng(42); 4 + 2 * rand(56, 16)` fills a
  56 × 16 matrix column by column from the same Mersenne Twister doubles (the kit's `replay.m`
  replays this stream in GNU Octave). The generator alone does not say which language was used.
- The screen's replay kit (below) claims 676 cells in 24 blocks of the same stream; reading the
  draws one sample per row covers all 787 unchanged cells in one block.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the
  values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as
data or results exactly from a standard random-number generator with a well-known seed. The
scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that
language), so you do not need to trust any detection tool: run them and compare the output with
the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this
write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every cell
it reports as reproduced equals the published value, and any published cell that does not
reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output.
It does not show how they got there. There can be innocent explanations, such as a placeholder
table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The
sections above state what the paper says about the values and what is still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(280)` | `rng(42)`, then `4 + 2 * rand(280, 1)` | 224–279 | 55 of 55 |
| F1B2 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(392)` | `rng(42)`, then `4 + 2 * rand(392, 1)` | 336–391 | 55 of 55 |
| F1B3 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(336)` | `rng(42)`, then `4 + 2 * rand(336, 1)` | 280–335 | 54 of 54 |
| F1B4 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(112)` | `rng(42)`, then `4 + 2 * rand(112, 1)` | 78–111 | 34 of 34 |
| F1B5 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(56)` | `rng(42)`, then `4 + 2 * rand(56, 1)` | 22–55 | 33 of 33 |
| F1B6 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(168)` | `rng(42)`, then `4 + 2 * rand(168, 1)` | 134–167 | 33 of 33 |
| F1B7 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(224)` | `rng(42)`, then `4 + 2 * rand(224, 1)` | 190–223 | 33 of 33 |
| F1B8 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(448)` | `rng(42)`, then `4 + 2 * rand(448, 1)` | 417–447 | 31 of 31 |
| F1B9 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(504)` | `rng(42)`, then `4 + 2 * rand(504, 1)` | 473–503 | 30 of 30 |
| F1B10 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(560)` | `rng(42)`, then `4 + 2 * rand(560, 1)` | 529–559 | 30 of 30 |
| F1B11 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(728)` | `rng(42)`, then `4 + 2 * rand(728, 1)` | 697–727 | 30 of 30 |
| F1B12 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(784)` | `rng(42)`, then `4 + 2 * rand(784, 1)` | 753–783 | 30 of 30 |
| F1B13 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(840)` | `rng(42)`, then `4 + 2 * rand(840, 1)` | 809–839 | 30 of 30 |
| F1B14 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(416)` | `rng(42)`, then `4 + 2 * rand(416, 1)` | 392–415 | 23 of 23 |
| F1B15 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(21)` | `rng(42)`, then `4 + 2 * rand(21, 1)` | 0–20 | 21 of 21 |
| F1B16 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(77)` | `rng(42)`, then `4 + 2 * rand(77, 1)` | 56–76 | 21 of 21 |
| F1B17 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(133)` | `rng(42)`, then `4 + 2 * rand(133, 1)` | 112–132 | 21 of 21 |
| F1B18 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(189)` | `rng(42)`, then `4 + 2 * rand(189, 1)` | 168–188 | 21 of 21 |
| F1B19 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(657)` | `rng(42)`, then `4 + 2 * rand(657, 1)` | 638–656 | 17 of 17 |
| F1B20 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(601)` | `rng(42)`, then `4 + 2 * rand(601, 1)` | 585–600 | 16 of 16 |
| F1B21 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(881)` | `rng(42)`, then `4 + 2 * rand(881, 1)` | 865–880 | 16 of 16 |
| F1B22 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(616)` | `rng(42)`, then `4 + 2 * rand(616, 1)` | 602–615 | 14 of 14 |
| F1B23 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(672)` | `rng(42)`, then `4 + 2 * rand(672, 1)` | 658–671 | 14 of 14 |
| F1B24 | Supplementary Data 17 [Normalized peak intensity] | `np.random.seed(42)`, then `4 + 2 * np.random.random_sample(896)` | `rng(42)`, then `4 + 2 * rand(896, 1)` | 882–895 | 14 of 14 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `supplementary_data_17_normalized_peak_intensity.csv` | the sheet "Normalized peak intensity", transcribed (rows 2–57, columns A–W) |
| `transcribe_sheet.py` | writes that CSV from the workbook in `sources/` |
| `replay.py` | regenerates the 896 cells with NumPy and compares each one; writes `compare.csv`; exits non-zero on any mismatch |
| `compare.csv` | per cell: sheet cell, compound, sample, stream position, published, generated, diff, whole number added, diff after it |
| `checks.py` | summary columns, P values, labels and Fig. 9D checks |
| `make_overlays.py` | reads the Fig. 9D bars off the figure image; writes `figure_9d_bars.csv`, `figure_comparison.csv`, `overlays/figure_9d_replot.png` |
| `figure_9d_bars.csv`, `figure_comparison.csv` | bar heights against the sheet's log2FC, and the panel's counts |
| `overlays/figure_9d_replot.png` | replot of Fig. 9D with the sheet's values |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Acknowledgements). "This study was supported by National Key R&D Program of China (2023YFD1301801, 2023YFD1301805), Beijing High-Level Innovation and Entrepreneurship Talent Program-Basic Research Talent Project (JR25027), and Beijing Livestock Industry Innovation Team (BAIC05-2025)."
