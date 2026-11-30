"""MNDO/COSMO HOMO-LUMO gaps on the released conformers (response to reviewers, point 2.4).

The earlier submissions used an MNDO HLG as a second descriptor. Following Reviewer 2, MNDO was removed from the
manuscript. This script recomputes it on the corrected structures and conformer ensembles of this release, with the
MOPAC keywords of the original submission ("MNDO 1SCF EPS=78.4 CHARGE=<q>", fixed geometry), so that the reason for
the removal can be checked. The charge is taken from the SMILES in conformers.csv.

Writes mndo_conformers.csv (one row per conformer) and mndo_amino_acids.csv (Boltzmann average and highest-weight
conformer per amino acid, with the Boltzmann weights of conformers.csv).
Needs MOPAC (https://github.com/openmopac/mopac). Run from this folder:  python run_mndo.py [path/to/mopac]
"""
import csv
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
QC = HERE.parent
MOPAC = sys.argv[1] if len(sys.argv) > 1 else 'mopac'
HOMO_LUMO = re.compile(r'HOMO LUMO ENERGIES \(EV\)\s*=\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)')


def formal_charge(smiles):
    return sum(int(n or 1) * (1 if s == '+' else -1) for s, n in re.findall(r'([+-])(\d?)\]', smiles))


def run(row, tmp):
    lines = (QC / row['xyz']).read_text(encoding='utf-8').strip().splitlines()
    atoms = [l.split()[:4] for l in lines[2:2 + int(lines[0])]]
    stem = Path(row['xyz']).stem
    q = formal_charge(row['smiles'])
    (tmp / f'{stem}.mop').write_text('\n'.join(
        [f'MNDO 1SCF EPS=78.4 CHARGE={q}', f'MNDO/COSMO single point: {stem}', ''] +
        [f'{e:<2s}  {float(x):14.8f} 0  {float(y):14.8f} 0  {float(z):14.8f} 0' for e, x, y, z in atoms]) + '\n')
    env = dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    subprocess.run([MOPAC, f'{stem}.mop'], cwd=tmp, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL, timeout=600, env=env)
    out = (tmp / f'{stem}.out').read_text(errors='replace')
    m = HOMO_LUMO.search(out)
    if not (m and 'JOB ENDED NORMALLY' in out and 'COSMO AREA' in out):
        raise RuntimeError(f'MOPAC failed for {stem}')
    return q, float(m.group(1)), float(m.group(2))


rows = list(csv.DictReader(open(QC / 'conformers.csv')))
with tempfile.TemporaryDirectory() as t, ThreadPoolExecutor(6) as ex:
    res = list(ex.map(lambda r: run(r, Path(t)), rows))

per = defaultdict(list)
with open(HERE / 'mndo_conformers.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['amino_acid', 'state', 'conformer', 'boltzmann_weight', 'charge', 'homo_MNDO_eV', 'lumo_MNDO_eV',
                'hlg_MNDO_eV'])
    for r, (q, h, l) in zip(rows, res):
        w.writerow([r['amino_acid'], r['state'], r['conformer'], r['boltzmann_weight'], q, h, l, round(l - h, 3)])
        per[r['amino_acid']].append((float(r['boltzmann_weight']), l - h))
with open(HERE / 'mndo_amino_acids.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['amino_acid', 'n_conformers', 'hlg_MNDO_boltzmann_eV', 'hlg_MNDO_top_conformer_eV'])
    for aa, c in per.items():
        tw = sum(wt for wt, _ in c)
        w.writerow([aa, len(c), round(sum(wt * g for wt, g in c) / tw, 4), round(max(c)[1], 4)])
print(f'{len(rows)} conformers, {len(per)} amino acids')
