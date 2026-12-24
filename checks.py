"""Consistency checks on Supplementary Table S1 that need no random-number generator.

Recomputes the phospho-MLKL group summaries the paper reports and the Jonckheere-Terpstra trend
test, looks at the row order, and compares the table with the article's Table 2 and SOFA slope.
"""

import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / 'supplementary_table_s1.csv', encoding='utf-8')))


def num(s):
    return float(s.replace(',', ''))


def mean_sd(x):
    m = sum(x) / len(x)
    sd = math.sqrt(sum((v - m) ** 2 for v in x) / (len(x) - 1))
    return m, sd


def pop_sd(x):
    m = sum(x) / len(x)
    return math.sqrt(sum((v - m) ** 2 for v in x) / len(x))


POS, MFI = 'Phospho-MLKL Positivity (%)', 'Phospho-MLKL MFI (AU)'
groups = ['Non-frail', 'Mild frailty', 'Mod-severe frailty']
pos = {g: [num(r[POS]) for r in rows if r['mFI Frailty Group'] == g] for g in groups}
mfi = {g: [num(r[MFI]) for r in rows if r['mFI Frailty Group'] == g] for g in groups}

k = 0


def obs(text):
    global k
    k += 1
    print(f'{k}. {text}')


obs(f'Rows: {len(rows)} patients; group sizes ' + ', '.join(f'{g} {len(pos[g])}' for g in groups)
    + ' (paper: n = 1, 18, 11).')

# 2-3. reported group summaries ("mild frailty: 58.6% +/- 14.2%; moderate-to-severe frailty: 78.4% +/- 18.6%")
m, s = mean_sd(pos['Mild frailty'])
obs(f'Mild frailty positivity, 18 rows: mean {m:.2f}, SD {s:.2f} (dividing by n: {pop_sd(pos["Mild frailty"]):.2f}) (paper: 58.6 +/- 14.2). '
    f'The generator scale for this block is 14.21.')
m2, s2 = mean_sd(pos['Mild frailty'][1:])
obs(f'Mild frailty positivity without THA-S02 (17 generated rows): mean {m2:.2f}, SD {s2:.2f}.')
m, s = mean_sd(pos['Mod-severe frailty'])
obs(f'Moderate-to-severe positivity, 11 rows: mean {m:.2f}, SD {s:.2f} (dividing by n: {pop_sd(pos["Mod-severe frailty"]):.2f}) (paper: 78.4 +/- 18.6). '
    f'The generator scale for this block is 18.6.')
obs(f'Non-frail positivity: {pos["Non-frail"][0]} (paper: 34.2).')

# 6. Jonckheere-Terpstra trend test across the three ordered groups (normal approximation, ties
# counted as 1/2, variance with the tie correction)
def jt(samples):
    J = 0.0
    for i in range(len(samples)):
        for j in range(i + 1, len(samples)):
            for a in samples[i]:
                for b in samples[j]:
                    J += 1.0 if b > a else 0.5 if b == a else 0.0
    n = [len(x) for x in samples]
    N = sum(n)
    allv = [v for x in samples for v in x]
    ties = [allv.count(v) for v in set(allv)]
    EJ = (N ** 2 - sum(x ** 2 for x in n)) / 4
    var = (N * (N - 1) * (2 * N + 5) - sum(x * (x - 1) * (2 * x + 5) for x in n)
           - sum(t * (t - 1) * (2 * t + 5) for t in ties)) / 72
    var += (sum(x * (x - 1) * (x - 2) for x in n) * sum(t * (t - 1) * (t - 2) for t in ties)) / (36 * N * (N - 1) * (N - 2))
    var += (sum(x * (x - 1) for x in n) * sum(t * (t - 1) for t in ties)) / (8 * N * (N - 1))
    zz = (J - EJ) / math.sqrt(var)
    p2 = math.erfc(abs(zz) / math.sqrt(2))
    return J, zz, p2


J, zz, p2 = jt([pos[g] for g in groups])
obs(f'Jonckheere-Terpstra trend test on the 30 positivity values: J = {J:.1f}, z = {zz:.2f}, '
    f'two-sided P = {p2:.2g}, one-sided P = {p2 / 2:.2g} (paper: P = 0.003).')

for g in groups[1:]:
    m, s = mean_sd(mfi[g])
    obs(f'{g} MFI (AU), {len(mfi[g])} rows: mean {m:.1f}, SD {s:.1f} (the paper reports no MFI summary; '
        f'generator constants {"3150 + 560 z" if g == "Mild frailty" else "4820 + 740 z"}).')

# row order
def ascending(col, g=None):
    v = [num(r[col]) for r in rows if g is None or r['mFI Frailty Group'] == g]
    return all(a <= b for a, b in zip(v, v[1:]))


obs('Row order: mFI score ascending over all 30 rows: ' + str(ascending('mFI Score')) + '; age ascending '
    'within each mFI score: ' + str(all(
        all(a <= b for a, b in zip(v, v[1:]))
        for v in [[num(r['Age (years)']) for r in rows if r['mFI Score'] == sc] for sc in sorted({r['mFI Score'] for r in rows})])))

c = [num(r['Total CD45+ Cells Gated']) for r in rows]
obs(f'Total CD45+ cells gated: range {min(c):.0f} to {max(c):.0f}, mean {sum(c) / len(c):.0f} '
    f'(generator recipe: integers 9500 to 12499).')

hi = [r['Patient ID'] for r in rows if num(r[POS]) >= 70]
obs(f'Rows with positivity >= 70% (printed bold red per the notes): {len(hi)}: ' + ', '.join(hi) + '.')
top = [r['Patient ID'] for r in rows if r[POS] == '94.8']
obs(f'Positivity printed as 94.8, the highest value in the table: {", ".join(top)}; '
    f'their generator values before the cap are above 100 (see compare.csv, uncapped_value).')

# what single THA-S02 value gives the reported mild mean of 58.6 (to one decimal)?
rest = sum(pos['Mild frailty'][1:])
lo, hi_ = 58.55 * 18 - rest, 58.65 * 18 - rest
obs(f'THA-S02 positivity values that make the 18-row mild mean round to 58.6: {lo:.2f} to {hi_:.2f} '
    f'(published 84.5; the generator value at stream position 0, 93.51, would give a mean of '
    f'{(rest + 93.51) / 18:.2f}).')
unc = [float(r['uncapped_value']) for r in csv.DictReader(open(HERE / 'compare.csv', encoding='utf-8'))
       if r['uncapped_value'] and r['published'] == '94.8']   # written by replay.py
ms = [v for v in pos['Mod-severe frailty'] if v != 94.8]
m_unc, s_unc = mean_sd(ms + unc)
obs(f'Moderate-to-severe positivity with the two capped cells at their uncapped generator values: '
    f'mean {m_unc:.2f}, SD {s_unc:.2f}; with both at 94.8 (as printed): mean {(sum(ms) + 2 * 94.8) / 11:.2f}.')

# Table 2 of the article counts the same 30 sepsis patients by group
from collections import Counter
src_map = {'SSI': 'Surgical site infection', 'Pneumonia': 'Pneumonia', 'UTI': 'Urinary tract infection',
           'Bacteraemia': 'Bacteraemia'}
table2 = {   # Table 2 (article): (non-frail, mild, moderate-to-severe)
    'Surgical site infection': (0, 3, 2), 'Pneumonia': (1, 5, 2), 'Urinary tract infection': (1, 6, 3),
    'Bacteraemia': (0, 4, 4), 'Sepsis 30-day mortality': (0, 2, 3), 'Sepsis ICU admission (Table S1: rows not "Survived (ward)")': (1, 10, 9)}
s1 = {}
for g_i, g in enumerate(groups):
    rr = [r for r in rows if r['mFI Frailty Group'] == g]
    c = Counter(src_map[r['Sepsis Source']] for r in rr)
    for k_ in src_map.values():
        s1.setdefault(k_, [0, 0, 0])[g_i] = c[k_]
    s1.setdefault('Sepsis 30-day mortality', [0, 0, 0])[g_i] = sum(r['30-day Outcome'] == 'Died (30-day)' for r in rr)
    s1.setdefault('Sepsis ICU admission (Table S1: rows not "Survived (ward)")', [0, 0, 0])[g_i] = sum(r['30-day Outcome'] != 'Survived (ward)' for r in rr)
for k_, t2 in table2.items():
    obs(f'{k_} (non-frail, mild, moderate-to-severe): Table S1 {tuple(s1[k_])}, article Table 2 {t2}'
        + (' (agree)' if tuple(s1[k_]) == t2 else ' (differ)'))

# Results: "for each 1-point increase in mFI, SOFA score at 72 h post-sepsis increased by 1.8 points"
x = [num(r['mFI Score']) for r in rows]
y = [num(r['SOFA (72 h)']) for r in rows]
mx, my = sum(x) / len(x), sum(y) / len(y)
slope = sum((a - mx) * (b - my) for a, b in zip(x, y)) / sum((a - mx) ** 2 for a in x)
obs(f'Unadjusted least-squares slope of SOFA (72 h) on mFI score over the 30 rows: {slope:.2f} points per mFI point '
    f'(paper, adjusted for age and other covariates: 1.8).')
