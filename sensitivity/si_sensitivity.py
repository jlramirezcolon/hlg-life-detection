"""Sensitivity analyses reported in the Supplementary Information (Section 2.5, Suppl. Discussion, Suppl. Tables S2-S3).

Everything is recomputed from the released data: the abundance database (sheet MATLAB) and the per-amino-acid and
per-conformer values in quantum_chemistry/. The abundance-weighted variance (wvar) of a descriptor in a sample is the
abundance-weighted mean of (x - weighted mean)^2 over the AAs detected in that sample, as in addFeature.m; it is
checked against the MATLAB output (out/features_per_sample.csv) before anything else is computed.

Writes si_sensitivity.csv (one row per test) and uv_comparison.csv (Suppl. Table S2), and prints both.
Run from this folder:  python si_sensitivity.py      (needs numpy, openpyxl, scikit-learn)
"""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
import openpyxl
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
QC = REPO / 'quantum_chemistry'

# ------------------------------------------------------------------ data
wb = openpyxl.load_workbook(next((REPO / 'data').glob('Amino.Acid.Database.Release.*.xlsx')), read_only=True, data_only=True)
rows = list(wb['MATLAB'].iter_rows(values_only=True))
S0 = 8                                                        # first sample column
lab = np.array([float(x) if x not in (None, 'NaN') else np.nan for x in rows[1][S0:]])
keep = ~np.isnan(lab)
cls = lab[keep].astype(bool)                                  # True = biotic
body = [r for r in rows[3:] if r[5] is not None]


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


A = np.nan_to_num(np.array([[num(v) for v in r[S0:]] for r in body])[:, keep])   # AA x sample abundances
props = {r[1]: r for i, r in enumerate(wb['Properties'].iter_rows(values_only=True)) if i >= 3 and r[0]}
aa_rows = list(csv.DictReader(open(QC / 'amino_acids.csv')))
by_name = {n.strip().lower(): r for r in aa_rows for n in r['database_names'].split(';')}
rowqc = [by_name[props[r[5]][0].strip().lower()] for r in body]   # database row -> amino_acids.csv row
names = np.array([q['amino_acid'] for q in rowqc])

DESC = {'HLG': 'hlg_wB97XD3_TZVP_boltzmann_eV', 'HLG_3c': 'hlg_wB97X3c_boltzmann_eV',
        'S1': 's1_wB97X_TZVPD_eV', 'S1_3c': 's1_wB97X3c_eV', 'S1_bright': 's1_bright_wB97X_TZVPD_eV'}


PROP_HDR = list(wb['Properties'].iter_rows(min_row=3, max_row=3, values_only=True))[0]
FROM_SHEET = {'hlg_wB97XD3_TZVP_boltzmann_eV': 'HLG_wB97XD_TZVP_pH_7_eV', 's1_wB97X_TZVPD_eV': 'S1_TDDFT_eV'}


def values(col):
    """HLG and S1 as MATLAB reads them (sheet Properties, rounded to 3 decimals); other descriptors from amino_acids.csv."""
    if col in FROM_SHEET:
        j = PROP_HDR.index(FROM_SHEET[col])
        return np.array([num(props[r[5]][j]) for r in body])
    return np.array([num(q[col]) for q in rowqc])


def wvar(v, ab=A, drop=None):
    m = ~np.isnan(v) if drop is None else ~np.isnan(v) & ~drop
    a, x = ab[m], v[m][:, None]
    t = a.sum(0)
    mu = (a * x).sum(0) / t
    return (a * (x - mu) ** 2).sum(0) / t


def auc(w):
    return roc_auc_score(cls, w)


def operating(w):
    """overlap = fewest samples misclassified by any single threshold; TPR at 0% and 2% false-positive rate."""
    cuts = np.unique(w)
    overlap = len(w) - max(((w > c) == cls).sum() for c in np.r_[cuts, cuts.min() - 1])
    ab = np.sort(w[~cls])[::-1]
    tpr0 = (w[cls] > ab[0]).mean()
    tpr2 = (w[cls] > ab[int(np.floor(0.02 * len(ab)))]).mean()
    return overlap, tpr0, tpr2


# sanity check against the MATLAB features
mat = np.array([float(r['HLG_wB97XD_TZVP_pH_7_eV_wvar']) for r in csv.DictReader(open(REPO / 'out' / 'features_per_sample.csv'))])
base = {k: wvar(values(c)) for k, c in DESC.items()}
assert np.abs(mat - base['HLG']).max() < 1e-6, 'wvar does not match out/features_per_sample.csv'

out = []


def add(test, descriptor, w, note=''):
    out.append(dict(test=test, descriptor=descriptor, auc=round(auc(w), 3), note=note))


# 1. baseline and second functional (Section 2.5, Suppl. Fig. S7c)
for k in DESC:
    add('all AAs', k, base[k])
for k in ('HLG', 'S1'):
    ov, t0, t2 = operating(base[k])
    out.append(dict(test='operating points (Suppl. Table S3)', descriptor=k, auc=round(auc(base[k]), 3),
                    note=f'overlap {ov} ({100 * ov / len(cls):.1f}%), TPR at 0% FPR {t0:.3f}, at 2% FPR {t2:.3f}'))

# 2. epsilon-aminocaproic acid removed from every sample (Section 2.5, Suppl. Discussion 7.3.3)
eaca = names == 'aminocaproic-acid'
for k in ('HLG', 'HLG_3c', 'S1', 'S1_3c'):
    add('epsilon-aminocaproic acid removed', k, wvar(values(DESC[k]), drop=eaca))

# 3. glycine removed (Suppl. Discussion 7.3.2)
gly = names == 'glycine'
for k in ('HLG', 'S1'):
    add('glycine removed', k, wvar(values(DESC[k]), drop=gly))

# 4. no His, Phe, Tyr, Trp (response to reviewers, point 2.6)
arom4 = np.isin(names, ['histidine', 'phenylalanine', 'tyrosine', 'tryptophan'])
for k in ('HLG', 'S1'):
    add('histidine, phenylalanine, tyrosine and tryptophan removed', k, wvar(values(DESC[k]), drop=arom4))

# 5. unreported aromatic AAs: Phe, Tyr and Trp added to every abiotic sample (Suppl. Discussion 7.3.2)
spike_rows = {aa: int(np.flatnonzero(names == aa)[0]) for aa in ('phenylalanine', 'tyrosine', 'tryptophan')}
for pct in (0.5, 1.0, 2.0):
    ab = A.copy()
    tot = A.sum(0)
    for i in spike_rows.values():
        ab[i, ~cls] += pct / 100 * tot[~cls] / 3       # the three together make up pct % of the original total
    for k in ('HLG', 'S1'):
        add(f'phenylalanine, tyrosine and tryptophan added to abiotic samples at {pct:g}% of total abundance', k,
            wvar(values(DESC[k]), ab=ab))

# 6. conformers (Suppl. Discussion 7.3.3): highest-weight conformer only, and one random conformer per AA
confs = defaultdict(list)                                     # the 55 AAs of the abundance database, in file order
for r in csv.DictReader(open(QC / 'conformers.csv')):
    if r['amino_acid'] in set(names):
        confs[r['amino_acid']].append((float(r['boltzmann_weight']), float(r['hlg_wB97XD3_TZVP_eV'])))
top = np.array([max(confs[n])[1] for n in names])
add('highest-weight conformer only', 'HLG', wvar(top))
rng = np.random.default_rng(0)
draws = []
for _ in range(2000):
    pick = {a: c[rng.integers(len(c))][1] for a, c in confs.items()}
    draws.append(auc(wvar(np.array([pick[n] for n in names]))))
lo, med, hi = np.percentile(draws, [2.5, 50, 97.5])
out.append(dict(test='one random conformer per AA (2,000 draws)', descriptor='HLG', auc=round(med, 3),
                note=f'median; 95% range {lo:.3f}-{hi:.3f}'))

# 7. diffuse functions (Suppl. Discussion 7.3.4): gas-phase def2-TZVPD minus def2-TZVP HLG for 14 AAs, minus its
#    median over the 14 (a common shift cannot change wvar; the other AAs are assumed to take the median shift)
shift = {r['amino_acid']: float(r['shift_eV']) for r in csv.DictReader(open(QC / 'diffuse_basis' / 'diffuse_basis.csv'))}
med_shift = float(np.median(list(shift.values())))
hlg_d = values(DESC['HLG']) + np.array([shift.get(n, med_shift) - med_shift for n in names])
lo_s, hi_s = sorted(shift.values())[0], sorted(shift.values())[-1]
add('diffuse functions (gas-phase def2-TZVPD shift, 14 AAs)', 'HLG', wvar(hlg_d),
    f'shifts {lo_s:.2f} to {hi_s:.2f} eV, median {med_shift:.2f} eV; the other AAs take the median shift')

# 8. MNDO/COSMO HLG recomputed on the corrected conformer ensembles (response to reviewers, point 2.4; MNDO was removed)
mndo = {r['amino_acid']: r for r in csv.DictReader(open(QC / 'mndo' / 'mndo_amino_acids.csv'))}
add('MNDO HLG, corrected conformer ensembles (Boltzmann average)', 'HLG_MNDO',
    wvar(np.array([float(mndo[n]['hlg_MNDO_boltzmann_eV']) for n in names])), 'removed from the manuscript')
add('MNDO HLG, corrected structures, highest-weight conformer only', 'HLG_MNDO',
    wvar(np.array([float(mndo[n]['hlg_MNDO_top_conformer_eV']) for n in names])), 'removed from the manuscript')

# 9. S1 against the HLG (Section 2.5, Suppl. Fig. S7a): the AAs of the abundance database
ab_aa = [r for r in aa_rows if r['in_abundance_database'] == 'True']
r_s1 = np.corrcoef([float(r['hlg_wB97XD3_TZVP_boltzmann_eV']) for r in ab_aa], [float(r['s1_wB97X_TZVPD_eV']) for r in ab_aa])[0, 1]
r_fn = np.corrcoef([float(r['hlg_wB97XD3_TZVP_boltzmann_eV']) for r in ab_aa], [float(r['hlg_wB97X3c_boltzmann_eV']) for r in ab_aa])[0, 1]
out.append(dict(test='Pearson r, HLG vs S1 (55 AAs)', descriptor='', auc='', note=f'{r_s1:.2f}'))
out.append(dict(test='Pearson r, HLG wB97X-D3 vs wB97X-3c (55 AAs)', descriptor='', auc='', note=f'{r_fn:.3f}'))

with open(HERE / 'si_sensitivity.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['test', 'descriptor', 'auc', 'note'])
    w.writeheader()
    w.writerows(out)
for o in out:
    print(f"{o['test']:<95} {o['descriptor']:<10} {o['auc']!s:<6} {o['note']}")

# ------------------------------------------------------------------ Suppl. Table S2: S1 against measured UV bands
# lowest absorption band maximum in neutral water, Wetlaufer, Adv. Protein Chem. 17, 303-390 (1962)
UV_NM = {'tryptophan': 280, 'tyrosine': 275, 'phenylalanine': 257}
HC = 1239.84198                                               # eV nm
s1 = {r['amino_acid']: float(r['s1_wB97X_TZVPD_eV']) for r in aa_rows}
uv = [dict(amino_acid=a, s1_computed_eV=round(s1[a], 2), measured_nm=nm, measured_eV=round(HC / nm, 2),
           difference_eV=round(s1[a] - HC / nm, 2)) for a, nm in UV_NM.items()]
with open(HERE / 'uv_comparison.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(uv[0]))
    w.writeheader()
    w.writerows(uv)
print()
for u in uv:
    print(u)
