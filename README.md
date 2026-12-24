# Reproducing data in "Modified frailty index predicts programmed cell death activation and sepsis risk after total hip arthroplasty: a retrospective cohort study" with a random number generator

**Summary**

- 116 cells of Supplementary Table S1 equal the output of NumPy's legacy generator seeded with 101, rounded as printed: 57 of the 60 phospho-MLKL cells (positivity and MFI), all 30 "Total CD45+ Cells Gated" cells and 29 of the 30 SOFA scores.
- One program, seeded once, makes them column by column, in row order within each column: four `normal()` blocks for the phospho-MLKL columns (mild and moderate-to-severe frailty groups separately; the moderate-to-severe positivity is capped at 94.8), then `randint(9500, 12500)` for the CD45+ column, then `randint(4, 10)` and `randint(7, 14)` for the two groups' SOFA scores.
- The supplement presents the table as "Individual patient-level phospho-MLKL flow cytometry data in post-THA sepsis patients", and the Results cite it as "detailed data in Supplementary Table S1". No statement that the values were generated was found.
- The reported SD of moderate-to-severe phospho-MLKL positivity (18.6) equals the generator's scale constant (18.6), not the SD of the printed values (16.17, or 15.42 dividing by n). The reported mild-group SD (14.2) fits both the scale constant (14.21) and the SD of the printed values when dividing by n (14.15; 14.56 dividing by n - 1).
- Not reproduced: the single non-frail patient THA-S01 (positivity, MFI, SOFA), THA-S02's positivity (printed 84.5; the generator gives 93.5, and 84.5 is a value that makes the mild-group mean equal the reported 58.6), and the age, mFI score, sex, sepsis source and outcome columns.

## Paper

Yue Wei, Sai Xu, Minjie Yang. "Modified frailty index predicts programmed cell death activation and sepsis risk after total hip arthroplasty: a retrospective cohort study". *Frontiers in Cell and Developmental Biology* 14 (2026). DOI: [10.3389/fcell.2026.1888879](https://doi.org/10.3389/fcell.2026.1888879). Europe PMC: [PMC13541678](https://europepmc.org/article/PMC/PMC13541678).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article at <https://doi.org/10.3389/fcell.2026.1888879> (or [Europe PMC PMC13541678](https://europepmc.org/article/PMC/PMC13541678)) and download its Supplementary Material, `Supplementaryfile1.docx`. Its first table is "Supplementary Table S1" (30 rows, THA-S01 to THA-S30). The reproduced values are in the columns `Phospho-MLKL Positivity (%)`, `Phospho-MLKL MFI (AU)`, `Total CD45+ Cells Gated` and `SOFA (72 h)`. `supplementary_table_s1.csv` in this repository is a transcription of the whole table (all 30 rows and 11 columns, as printed), so you can check it against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Frontiers-in-Cell-and-Developmental-Biology-2026-PMC13541678-10.3389--fcell.2026.1888879-mlkl-table.git
   cd Frontiers-in-Cell-and-Developmental-Biology-2026-PMC13541678-10.3389--fcell.2026.1888879-mlkl-table
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState`, whose stream has not changed between NumPy versions. The R replay (step 6) needs only base R.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Phospho-MLKL Positivity (%), THA-S02 to THA-S19 (normal 55.05 + 14.21 z, draws 0-17): 17 of 17 reproduced
   Phospho-MLKL Positivity (%), THA-S20 to THA-S30 (normal 75.71 + 18.6 z capped at 94.8, draws 18-28): 11 of 11 reproduced (2 at the cap)
   Phospho-MLKL MFI (AU), THA-S02 to THA-S19 (normal 3150 + 560 z, draws 29-46): 18 of 18 reproduced
   Phospho-MLKL MFI (AU), THA-S20 to THA-S30 (normal 4820 + 740 z, draws 47-57): 11 of 11 reproduced
   Total CD45+ Cells Gated, THA-S01 to THA-S30 (randint(9500, 12500), after the normals): 30 of 30 reproduced
   SOFA (72 h), THA-S02 to THA-S19 (randint(4, 10), after CD45+): 18 of 18 reproduced
   SOFA (72 h), THA-S20 to THA-S30 (randint(7, 14), after mild SOFA): 11 of 11 reproduced
   not reproduced (not claimed): THA-S02 Phospho-MLKL Positivity (%): published 84.5, generated 93.5

   116 of 116 claimed cells reproduced.
   ```
   Success is the last line `116 of 116 claimed cells reproduced.` and exit status 0. It writes `compare.csv` with the published value, the generated value and their difference for every cell it compares (117 cells: the 116 claimed and THA-S02's positivity).
5. **Check it by hand, without this repository's code.** Paste into a Python session with NumPy:
   ```python
   import numpy as np
   rs = np.random.RandomState(101)
   z = rs.standard_normal(58).tolist()
   print([round(55.05 + 14.21 * v, 1) for v in z[1:5]])   # positivity, THA-S03 to S06
   print([round(3150 + 560 * v) for v in z[29:32]])       # MFI, THA-S02 to S04
   print(min(75.71 + 18.6 * z[18], 94.8), round(75.71 + 18.6 * z[19], 1))  # THA-S20, S21
   print(rs.randint(9500, 12500, 30)[:3].tolist())        # CD45+, THA-S01 to S03
   ```
   It prints:
   ```
   [64.0, 68.0, 62.2, 64.3]
   [3191, 3508, 3335]
   94.8 88.4
   [9951, 11374, 10985]
   ```
   | printed | published cells (Supplementary Table S1) |
   |---|---|
   | 64.0, 68.0, 62.2, 64.3 | Phospho-MLKL Positivity (%), THA-S03, THA-S04, THA-S05, THA-S06 |
   | 3191, 3508, 3335 | Phospho-MLKL MFI (AU), THA-S02, THA-S03, THA-S04 (printed 3,191, 3,508, 3,335) |
   | 94.8, 88.4 | Phospho-MLKL Positivity (%), THA-S20, THA-S21 |
   | 9951, 11374, 10985 | Total CD45+ Cells Gated, THA-S01, THA-S02, THA-S03 (printed 9,951, 11,374, 10,985) |
6. **The other language.** The paper says "SPSS 26.0 and R 4.3.0 were used" (Statistical analysis). `Rscript replay.R` rebuilds the same NumPy stream in base R (R's own Mersenne Twister loaded with NumPy's seeding of 101) and prints `116 of 116 claimed cells reproduced.`

## Table

Supplementary Table S1 lists 30 patients (THA-S01 to THA-S30) with mFI group and score, age, sex, sepsis source, SOFA score at 72 h, phospho-MLKL positivity, phospho-MLKL MFI, total CD45+ cells gated and 30-day outcome. The supplement says:

- Caption: "Supplementary Table S1 | Individual patient-level phospho-MLKL flow cytometry data in post-THA sepsis patients stratified by Modified Frailty Index (mFI). n = 30 (all patients who developed infection-related sepsis within 30 days of THA)." (Supplementaryfile1.docx)
- Notes: "Phospho-MLKL positivity (%) = percentage of CD45+ peripheral blood mononuclear cells with detectable phospho-MLKL signal above isotype control threshold (~1.5%), measured by intracellular flow cytometry (Cell Signaling Technology #37705, Alexa Fluor 647 secondary antibody) at 48 h post-sepsis onset. MFI values are normalized to the isotype control median." and "Group summary — Non-frail: 34.2% (n=1); Mild frailty: 58.6 ± 14.2% (mean ± SD, n=18); Moderate-to-severe frailty: 78.4 ± 18.6% (n=11); trend P = 0.003 (Jonckheere–Terpstra test)." (Supplementaryfile1.docx)

The article says:

- Methods: "Necroptosis: RIPK3 (ELISA; R&D Systems, DRK300) and phospho-MLKL (flow cytometry; Cell Signaling Technology #37705)."
- Results: "Phospho-MLKL positivity, assessed by flow cytometry, was detectable in all 30 sepsis patients and showed a progressive increase across mFI strata (non-frail: 34.2%; mild frailty: 58.6% ± 14.2%; moderate-to-severe frailty: 78.4% ± 18.6%; P = 0.003; detailed data in Supplementary Table S1 )."
- Data availability: "The datasets for this article are not publicly available due to concerns regarding participant privacy."

The only hypothetical wording in the article, "A literature-based hypothetical framework illustrating these associations is presented in Figure 3.", is about the Figure 3 schematic. A search of the article for "simulat", "synthetic", "seed", "random", "hypothetical", "illustrat" and "example" found no statement about Table S1's values.

## Finding

The complete program (NumPy):

```python
import numpy as np

rs = np.random.RandomState(101)

# Phospho-MLKL positivity (%), mild frailty, THA-S02 to THA-S19 (normal draws 0-17).
# THA-S02 is printed as 84.5, not the generated 93.5.
pos_mild = rs.normal(55.05, 14.21, 18)

# Phospho-MLKL positivity (%), moderate-to-severe frailty, THA-S20 to THA-S30
# (normal draws 18-28), with values above 94.8 set to 94.8.
pos_modsev = rs.normal(75.71, 18.6, 11)
pos_modsev = np.minimum(pos_modsev, 94.8)

# Phospho-MLKL MFI (AU), mild frailty, THA-S02 to THA-S19 (normal draws 29-46)
mfi_mild = rs.normal(3150, 560, 18)

# Phospho-MLKL MFI (AU), moderate-to-severe frailty, THA-S20 to THA-S30 (normal draws 47-57)
mfi_modsev = rs.normal(4820, 740, 11)

# Total CD45+ cells gated, all 30 patients THA-S01 to THA-S30 (integers 9500 to 12499)
cd45 = rs.randint(9500, 12500, 30)

# SOFA (72 h), mild frailty, THA-S02 to THA-S19 (integers 4 to 9)
sofa_mild = rs.randint(4, 10, 18)

# SOFA (72 h), moderate-to-severe frailty, THA-S20 to THA-S30 (integers 7 to 13)
sofa_modsev = rs.randint(7, 14, 11)

# As printed: positivity to one decimal, MFI to whole units
print("THA-S01", "CD45+", cd45[0])
for k in range(18):
    print(f"THA-S{k + 2:02d}", round(pos_mild[k], 1), round(mfi_mild[k]), cd45[k + 1], sofa_mild[k])
for k in range(11):
    print(f"THA-S{k + 20:02d}", round(pos_modsev[k], 1), round(mfi_modsev[k]), cd45[k + 19], sofa_modsev[k])
```

- **Distributions.** Phospho-MLKL positivity: normal, mean 55.05 and SD 14.21 for the 18 mild-frailty patients; mean 75.71 and SD 18.6 for the 11 moderate-to-severe patients, with values above 94.8 set to 94.8. Phospho-MLKL MFI: normal, 3150 ± 560 (mild) and 4820 ± 740 (moderate-to-severe). Total CD45+ cells: uniform integers 9,500 to 12,499 for all 30 patients. SOFA: uniform integers 4 to 9 (mild) and 7 to 13 (moderate-to-severe). Positivity is printed to one decimal, MFI to whole units.
- **Order.** The draws follow each other without a gap: normal draws 0-57 for the four phospho-MLKL blocks, then the 30 CD45+ integers, then the 18 and 11 SOFA integers.
- **The cap.** Two moderate-to-severe positivity values exceed 94.8 before the cap (THA-S20: 124.2, THA-S23: 107.2) and are printed as 94.8, the largest value in the table.
- **Not from the program.** THA-S01's positivity (34.2), MFI (1,842) and SOFA (6), and THA-S02's positivity (84.5). THA-S01's CD45+ count is the first value of the CD45+ draw.
- **Constants.** 55.05 + 14.21 z and 3150 + 560 z are the roundest constants that reproduce every cell. For the moderate-to-severe positivity several pairs work (means 75.70-75.72 with SDs 18.56-18.60); 75.71 + 18.6 z is the one whose SD equals the reported 18.6. The CD45+ upper bound can be anything from 12,444 to 12,501 and the moderate-to-severe SOFA bound 14 or 15; the program uses the roundest.
- The paper does not say these values were simulated.

Run and check it as described in "How to reproduce".

## Published vs generated values

Built from `compare.csv` (THA-S01's unreproduced cells from `supplementary_table_s1.csv`). Published cells that differ from the program are in bold; "—" means the program makes no value for that cell; "cap" gives the value before the 94.8 cap.

<table>
<tr><th rowspan="2">Patient ID</th><th colspan="2">Phospho-MLKL Positivity (%)</th><th colspan="2">Phospho-MLKL MFI (AU)</th><th colspan="2">Total CD45+ Cells Gated</th><th colspan="2">SOFA (72 h)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>THA-S01</td><td><b>34.2</b></td><td>—</td><td><b>1,842</b></td><td>—</td><td>9,951</td><td>9,951</td><td><b>6</b></td><td>—</td></tr>
<tr><td>THA-S02</td><td><b>84.5</b></td><td>93.5</td><td>3,191</td><td>3,191</td><td>11,374</td><td>11,374</td><td>5</td><td>5</td></tr>
<tr><td>THA-S03</td><td>64.0</td><td>64.0</td><td>3,508</td><td>3,508</td><td>10,985</td><td>10,985</td><td>8</td><td>8</td></tr>
<tr><td>THA-S04</td><td>68.0</td><td>68.0</td><td>3,335</td><td>3,335</td><td>9,546</td><td>9,546</td><td>9</td><td>9</td></tr>
<tr><td>THA-S05</td><td>62.2</td><td>62.2</td><td>2,872</td><td>2,872</td><td>11,167</td><td>11,167</td><td>9</td><td>9</td></tr>
<tr><td>THA-S06</td><td>64.3</td><td>64.3</td><td>2,728</td><td>2,728</td><td>11,082</td><td>11,082</td><td>5</td><td>5</td></tr>
<tr><td>THA-S07</td><td>50.5</td><td>50.5</td><td>2,622</td><td>2,622</td><td>12,056</td><td>12,056</td><td>4</td><td>4</td></tr>
<tr><td>THA-S08</td><td>43.0</td><td>43.0</td><td>3,421</td><td>3,421</td><td>11,521</td><td>11,521</td><td>8</td><td>8</td></tr>
<tr><td>THA-S09</td><td>63.7</td><td>63.7</td><td>3,085</td><td>3,085</td><td>11,538</td><td>11,538</td><td>4</td><td>4</td></tr>
<tr><td>THA-S10</td><td>26.4</td><td>26.4</td><td>4,215</td><td>4,215</td><td>10,297</td><td>10,297</td><td>8</td><td>8</td></tr>
<tr><td>THA-S11</td><td>65.6</td><td>65.6</td><td>3,283</td><td>3,283</td><td>9,878</td><td>9,878</td><td>8</td><td>8</td></tr>
<tr><td>THA-S12</td><td>62.6</td><td>62.6</td><td>4,268</td><td>4,268</td><td>11,569</td><td>11,569</td><td>6</td><td>6</td></tr>
<tr><td>THA-S13</td><td>46.7</td><td>46.7</td><td>2,594</td><td>2,594</td><td>9,965</td><td>9,965</td><td>9</td><td>9</td></tr>
<tr><td>THA-S14</td><td>57.7</td><td>57.7</td><td>3,260</td><td>3,260</td><td>12,083</td><td>12,083</td><td>8</td><td>8</td></tr>
<tr><td>THA-S15</td><td>44.3</td><td>44.3</td><td>2,513</td><td>2,513</td><td>10,778</td><td>10,778</td><td>9</td><td>9</td></tr>
<tr><td>THA-S16</td><td>41.8</td><td>41.8</td><td>3,150</td><td>3,150</td><td>10,618</td><td>10,618</td><td>7</td><td>7</td></tr>
<tr><td>THA-S17</td><td>68.6</td><td>68.6</td><td>3,725</td><td>3,725</td><td>11,904</td><td>11,904</td><td>4</td><td>4</td></tr>
<tr><td>THA-S18</td><td>57.8</td><td>57.8</td><td>3,062</td><td>3,062</td><td>10,211</td><td>10,211</td><td>7</td><td>7</td></tr>
<tr><td>THA-S19</td><td>83.2</td><td>83.2</td><td>3,132</td><td>3,132</td><td>10,288</td><td>10,288</td><td>9</td><td>9</td></tr>
<tr><td>THA-S20</td><td>94.8</td><td>94.8 (cap; 124.2)</td><td>5,301</td><td>5,301</td><td>12,087</td><td>12,087</td><td>8</td><td>8</td></tr>
<tr><td>THA-S21</td><td>88.4</td><td>88.4</td><td>6,415</td><td>6,415</td><td>11,553</td><td>11,553</td><td>7</td><td>7</td></tr>
<tr><td>THA-S22</td><td>81.3</td><td>81.3</td><td>4,368</td><td>4,368</td><td>11,853</td><td>11,853</td><td>11</td><td>11</td></tr>
<tr><td>THA-S23</td><td>94.8</td><td>94.8 (cap; 107.2)</td><td>4,261</td><td>4,261</td><td>11,765</td><td>11,765</td><td>13</td><td>13</td></tr>
<tr><td>THA-S24</td><td>44.0</td><td>44.0</td><td>4,564</td><td>4,564</td><td>12,251</td><td>12,251</td><td>13</td><td>13</td></tr>
<tr><td>THA-S25</td><td>54.2</td><td>54.2</td><td>4,929</td><td>4,929</td><td>9,582</td><td>9,582</td><td>8</td><td>8</td></tr>
<tr><td>THA-S26</td><td>73.2</td><td>73.2</td><td>4,465</td><td>4,465</td><td>12,137</td><td>12,137</td><td>12</td><td>12</td></tr>
<tr><td>THA-S27</td><td>83.0</td><td>83.0</td><td>5,233</td><td>5,233</td><td>10,882</td><td>10,882</td><td>11</td><td>11</td></tr>
<tr><td>THA-S28</td><td>78.8</td><td>78.8</td><td>5,578</td><td>5,578</td><td>11,167</td><td>11,167</td><td>10</td><td>10</td></tr>
<tr><td>THA-S29</td><td>79.1</td><td>79.1</td><td>4,135</td><td>4,135</td><td>12,244</td><td>12,244</td><td>10</td><td>10</td></tr>
<tr><td>THA-S30</td><td>90.7</td><td>90.7</td><td>6,199</td><td>6,199</td><td>12,443</td><td>12,443</td><td>8</td><td>8</td></tr>
</table>

## Supporting observations

`python checks.py` prints:

```
1. Rows: 30 patients; group sizes Non-frail 1, Mild frailty 18, Mod-severe frailty 11 (paper: n = 1, 18, 11).
2. Mild frailty positivity, 18 rows: mean 58.61, SD 14.56 (dividing by n: 14.15) (paper: 58.6 +/- 14.2). The generator scale for this block is 14.21.
3. Mild frailty positivity without THA-S02 (17 generated rows): mean 57.08, SD 13.45.
4. Moderate-to-severe positivity, 11 rows: mean 78.39, SD 16.17 (dividing by n: 15.42) (paper: 78.4 +/- 18.6). The generator scale for this block is 18.6.
5. Non-frail positivity: 34.2 (paper: 34.2).
6. Jonckheere-Terpstra trend test on the 30 positivity values: J = 189.0, z = 3.16, two-sided P = 0.0016, one-sided P = 0.00078 (paper: P = 0.003).
7. Mild frailty MFI (AU), 18 rows: mean 3220.2, SD 494.4 (the paper reports no MFI summary; generator constants 3150 + 560 z).
8. Mod-severe frailty MFI (AU), 11 rows: mean 5040.7, SD 779.5 (the paper reports no MFI summary; generator constants 4820 + 740 z).
9. Row order: mFI score ascending over all 30 rows: True; age ascending within each mFI score: True
10. Total CD45+ cells gated: range 9546 to 12443, mean 11159 (generator recipe: integers 9500 to 12499).
11. Rows with positivity >= 70% (printed bold red per the notes): 11: THA-S02, THA-S19, THA-S20, THA-S21, THA-S22, THA-S23, THA-S26, THA-S27, THA-S28, THA-S29, THA-S30.
12. Positivity printed as 94.8, the highest value in the table: THA-S20, THA-S23; their generator values before the cap are above 100 (see compare.csv, uncapped_value).
13. THA-S02 positivity values that make the 18-row mild mean round to 58.6: 83.50 to 85.30 (published 84.5; the generator value at stream position 0, 93.51, would give a mean of 59.11).
14. Moderate-to-severe positivity with the two capped cells at their uncapped generator values: mean 82.19, SD 22.01; with both at 94.8 (as printed): mean 78.39.
15. Surgical site infection (non-frail, mild, moderate-to-severe): Table S1 (1, 1, 3), article Table 2 (0, 3, 2) (differ)
16. Pneumonia (non-frail, mild, moderate-to-severe): Table S1 (0, 3, 5), article Table 2 (1, 5, 2) (differ)
17. Urinary tract infection (non-frail, mild, moderate-to-severe): Table S1 (0, 10, 0), article Table 2 (1, 6, 3) (differ)
18. Bacteraemia (non-frail, mild, moderate-to-severe): Table S1 (0, 4, 3), article Table 2 (0, 4, 4) (differ)
19. Sepsis 30-day mortality (non-frail, mild, moderate-to-severe): Table S1 (0, 0, 5), article Table 2 (0, 2, 3) (differ)
20. Sepsis ICU admission (Table S1: rows not "Survived (ward)") (non-frail, mild, moderate-to-severe): Table S1 (0, 12, 11), article Table 2 (1, 10, 9) (differ)
21. Unadjusted least-squares slope of SOFA (72 h) on mFI score over the 30 rows: 0.74 points per mFI point (paper, adjusted for age and other covariates: 1.8).
```

In short:

- The reported mild-group positivity mean (58.6) matches the 18 printed values (58.61), and the reported SD (14.2) fits both the generator's scale 14.21 and the SD of the printed values dividing by n (14.15), though not dividing by n - 1 (14.56) (observation 2). The reported moderate-to-severe mean (78.4) matches the printed values (78.39), but the reported SD (18.6) does not (16.17, or 15.42 dividing by n); 18.6 is the generator's scale (observation 4).
- Only a THA-S02 positivity between 83.50 and 85.30 gives the reported mild mean of 58.6; the printed 84.5 is in that range and the generated 93.51 is not (observation 13).
- The Jonckheere-Terpstra test on the printed positivity values gives two-sided P = 0.0016 (normal approximation with tie correction), against the reported P = 0.003 (observation 6).
- The table's counts of sepsis source, 30-day deaths and ICU outcomes per frailty group differ from the article's Table 2 for the same 30 patients in every row compared; for example Table S1 has 10 urinary tract infections in the mild group and none in the moderate-to-severe group, Table 2 has 6 and 3 (observations 15-20).
- The unadjusted slope of SOFA on mFI score in the table is 0.74 points per mFI point; the Results report an adjusted 1.8 (observation 21).
- The rows are sorted by mFI score and then by age (observation 9).

## Not explained

- **THA-S01** (the single non-frail patient): positivity 34.2, MFI 1,842 and SOFA 6 are not reproduced. Its row comes before each mild-group block, and the blocks leave no unused draw for it. Its CD45+ count is reproduced.
- **THA-S02 positivity** (84.5): the draw at its place (normal draw 0) gives 93.5, while THA-S02's MFI, CD45+ and SOFA cells are reproduced. The printed 84.5 lies in the narrow range that makes the mild-group mean equal the reported 58.6 (observation 13).
- **Age, mFI score, sex, sepsis source and 30-day outcome** are not reproduced. Age and mFI score are sorted within each group (observation 9), which a screen in row order cannot test. The detector's screen of the age, SOFA and CD45+ columns found nothing: the standard screen finished clean, and the deep screen stopped at its 600-second limit without a hit (`screen/`). Neither screen models NumPy's `randint`, which is why they also miss the CD45+ and SOFA columns that `replay.py` reproduces.
- **The reported P = 0.003** is not reproduced by the normal-approximation Jonckheere-Terpstra test on the printed values (P = 0.0016 two-sided); an exact or permutation version was not tried.

## Open checks

- No earlier version of this work (preprint, thesis, conference abstract) was searched for beyond the article and its supplement.
- The main-text summaries in Tables 3 and 4 (gasdermin D, RIPK3, HMGB1 and others, as mean ± SD) cannot be checked: no per-patient values are published for them.
- Supplementary Figure S1 (calibration plot) was not examined.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- NumPy's legacy `normal()` uses the polar method and returns normals in pairs; 58 draws use 29 pairs and leave nothing cached. Legacy `randint(low, high)` takes one 32-bit word per attempt, masks it to the smallest power of two above `high - low - 1`, and rejects values above that range. `replay.R` rebuilds both from R's Mersenne Twister, whose `runif()` returns each 32-bit word divided by 2^32.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Supplementaryfile1.docx [table 1], column | `np.random.seed(101)`, then `np.random.normal(55.05, 14.21, 18)` | — | 1–17 | 17 of 17 |
| F1B2 | Supplementaryfile1.docx [table 1], column | `np.random.seed(101)`, then `np.random.normal(3150, 560, 42)` | — | 29–41 | 13 of 13 |
| F1B3 | Supplementaryfile1.docx [table 1], column | `np.random.seed(101)`, then `np.random.normal(4820, 740, 57)` | — | 47–56 | 10 of 10 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this file |
| `supplementary_table_s1.csv` | Supplementary Table S1, transcribed from `Supplementaryfile1.docx` (all rows and columns, as printed) |
| `replay.py` | regenerates the reproduced cells with NumPy and compares them with the table; writes `compare.csv` |
| `replay.R` | the same in base R |
| `compare.csv` | published, generated and difference for each compared cell |
| `checks.py` | group summaries, trend test, row order, and comparison with the article's Table 2, recomputed from the table |
| `screen/` | `rngdetect screen` input and output for the table's numeric columns |
| `requirements.txt` | Python requirements |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "The author(s) declared that financial support was not received for this work and/or its publication."
