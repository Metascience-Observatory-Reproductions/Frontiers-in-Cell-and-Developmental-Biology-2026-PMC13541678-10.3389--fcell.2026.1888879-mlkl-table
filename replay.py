"""Regenerate Supplementary Table S1's phospho-MLKL, CD45+ and SOFA columns with NumPy and
compare them with the published table (supplementary_table_s1.csv).

One program, seeded once with np.random.RandomState(101), draws in this order:
  1. phospho-MLKL positivity (%), mild frailty:            normal(55.05, 14.21), 18 values
  2. phospho-MLKL positivity (%), moderate-to-severe:      normal(75.71, 18.6), 11 values, capped at 94.8
  3. phospho-MLKL MFI (AU), mild frailty:                  normal(3150, 560), 18 values
  4. phospho-MLKL MFI (AU), moderate-to-severe:            normal(4820, 740), 11 values
  5. total CD45+ cells gated, all 30 patients:             randint(9500, 12500), 30 values
  6. SOFA (72 h), mild frailty:                            randint(4, 10), 18 values
  7. SOFA (72 h), moderate-to-severe:                      randint(7, 14), 11 values
Writes compare.csv and exits non-zero unless every claimed cell equals the generated value
rounded as printed.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POS, MFI = 'Phospho-MLKL Positivity (%)', 'Phospho-MLKL MFI (AU)'
CD45, SOFA = 'Total CD45+ Cells Gated', 'SOFA (72 h)'

# ---- the generating program -------------------------------------------------------------
rs = np.random.RandomState(101)
z = rs.standard_normal(58)                 # normal(loc, scale) = loc + scale * z; draws 0-57
cd45 = rs.randint(9500, 12500, 30)         # THA-S01 to THA-S30
sofa_mild = rs.randint(4, 10, 18)          # THA-S02 to THA-S19
sofa_modsev = rs.randint(7, 14, 11)        # THA-S20 to THA-S30

# (column, first patient, last patient, generated values, description, decimals)
blocks = [
    (POS, 2, 19, [55.05 + 14.21 * v for v in z[0:18]], 'normal 55.05 + 14.21 z, draws 0-17', 1),
    (POS, 20, 30, [min(75.71 + 18.6 * v, 94.8) for v in z[18:29]],
     'normal 75.71 + 18.6 z capped at 94.8, draws 18-28', 1),
    (MFI, 2, 19, [3150 + 560 * v for v in z[29:47]], 'normal 3150 + 560 z, draws 29-46', 0),
    (MFI, 20, 30, [4820 + 740 * v for v in z[47:58]], 'normal 4820 + 740 z, draws 47-57', 0),
    (CD45, 1, 30, list(cd45), 'randint(9500, 12500), after the normals', 0),
    (SOFA, 2, 19, list(sofa_mild), 'randint(4, 10), after CD45+', 0),
    (SOFA, 20, 30, list(sofa_modsev), 'randint(7, 14), after mild SOFA', 0),
]
uncapped = {20 + k: 75.71 + 18.6 * v for k, v in enumerate(z[18:29])}
NOT_CLAIMED = {('THA-S02', POS)}           # printed 84.5; the draw at its place gives 93.5

# ---- compare with the published table ---------------------------------------------------
table = list(csv.DictReader(open(HERE / 'supplementary_table_s1.csv', encoding='utf-8')))
by_id = {r['Patient ID']: r for r in table}

out, summary, not_repr, n_ok, n_claimed = [], [], [], 0, 0
for col, p0, p1, gen_values, desc, dec in blocks:
    b_ok = b_n = b_cap = 0
    for k, p in enumerate(range(p0, p1 + 1)):
        pid = f'THA-S{p:02d}'
        g = gen_values[k]
        g = int(g) if isinstance(g, np.integer) else float(g)
        pub_text = by_id[pid][col]
        pub = float(pub_text.replace(',', ''))
        ok = abs(round(g, dec) - pub) < 1e-9
        d = pub - g
        uncap = ''
        if col == POS and p >= 20 and uncapped[p] != g:
            uncap = repr(float(uncapped[p]))
            b_cap += 1
        if (pid, col) in NOT_CLAIMED:
            if not ok:
                not_repr.append(f'{pid} {col}: published {pub_text}, generated {round(g, dec)}')
        else:
            b_n += 1
            b_ok += ok
        out.append({'patient_id': pid, 'column': col, 'recipe': desc, 'uncapped_value': uncap,
                    'published': pub_text, 'generated': repr(g),
                    'diff': '0' if d == 0 else f'{d:.2e}'})
    n_ok += b_ok
    n_claimed += b_n
    summary.append(f'{col}, THA-S{p0:02d} to THA-S{p1:02d} ({desc}): {b_ok} of {b_n} reproduced'
                   + (f' ({b_cap} at the cap)' if b_cap else ''))

with open(HERE / 'compare.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

for s in summary:
    print(s)
for s in not_repr:
    print('not reproduced (not claimed):', s)
print(f'\n{n_ok} of {n_claimed} claimed cells reproduced.')
sys.exit(0 if n_ok == n_claimed else 1)
