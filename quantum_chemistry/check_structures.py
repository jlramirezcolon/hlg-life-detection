"""Check every conformer geometry against its amino acid's identity, protonation state and configuration.

For each of the conformers in conformers.csv, the bonds are perceived from the 3D coordinates (with the net charge
of the conformer's SMILES), stereochemistry is assigned from the 3D structure, and four checks are made:

  1. identity      the skeleton matches the amino acid's name (reference_structures.csv), ignoring charge,
                   protonation and stereochemistry (first block of the InChIKey);
  2. smiles        the full molecule, including protonation and stereochemistry, matches the conformer's SMILES;
  3. charge        the net charge matches the stated protonation state (amino_acids.csv, column `state`);
  4. configuration the configuration read from the geometry matches amino_acids.csv, column `configuration`.

Writes structure_check.csv (one row per conformer) and prints a summary. Exit code 1 if any check fails.
Run from this folder:  python check_structures.py      (needs RDKit >= 2022.09)
With --labels, prints the configuration label of every amino acid computed from its SMILES (used to fill the
`configuration` column) instead of running the checks.
"""
import csv
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdCIPLabeler, rdDetermineBonds

RDLogger.DisableLog('rdApp.*')
HERE = Path(__file__).resolve().parent
CARBOXYL = Chem.MolFromSmarts('[CX3](=O)[OX1H0-,OX2H1]')
L_ALANINE = 'N[C@@H](C)C(=O)O'


def skeleton_key(mol):
    """Connectivity only: first block of the InChIKey (standard InChI ignores protonation and charge separation)."""
    m = Chem.Mol(mol)
    Chem.RemoveStereochemistry(m)
    return Chem.MolToInchiKey(Chem.RemoveHs(m)).split('-')[0]


def _signed_volume(conf, c, a, b, d):
    p = [conf.GetAtomPosition(i) - conf.GetAtomPosition(c) for i in (a, b, d)]
    return p[0].DotProduct(p[1].CrossProduct(p[2]))


def _l_reference_sign():
    m = Chem.AddHs(Chem.MolFromSmiles(L_ALANINE))
    AllChem.EmbedMolecule(m, randomSeed=1)
    ca = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == 'C' and any(n.GetSymbol() == 'N' for n in a.GetNeighbors())][0]
    return _alpha_sign(m, ca)


def _alpha_sign(mol, ca):
    """Sign of the volume spanned by N, carboxyl C and side-chain heavy atom around the alpha carbon (3D mol)."""
    atom = mol.GetAtomWithIdx(ca)
    n = [x.GetIdx() for x in atom.GetNeighbors() if x.GetSymbol() == 'N'][0]
    carbs = {m[0] for m in mol.GetSubstructMatches(CARBOXYL)}
    cooh = [x.GetIdx() for x in atom.GetNeighbors() if x.GetIdx() in carbs][0]
    side = [x.GetIdx() for x in atom.GetNeighbors() if x.GetIdx() not in (n, cooh) and x.GetSymbol() != 'H']
    if len(side) != 1:
        return None
    return 1 if _signed_volume(mol.GetConformer(), ca, n, cooh, side[0]) > 0 else -1


L_SIGN = None


def configuration(mol3d):
    """Label such as 'achiral', 'L (2S)', 'D (2R,3R)' or '(2S,3R)', from a 3D molecule with explicit H and stereo.
    Locants count along the shortest path from carboxyl carbon C1 (the one nearest the amino N), as in the names."""
    global L_SIGN
    if L_SIGN is None:
        L_SIGN = _l_reference_sign()
    m = Chem.Mol(mol3d)
    Chem.AssignStereochemistryFrom3D(m)
    rdCIPLabeler.AssignCIPLabels(m)
    centres = [a for a in m.GetAtoms() if a.HasProp('_CIPCode')]
    if not centres:
        return 'achiral'
    carbs = [x[0] for x in m.GetSubstructMatches(CARBOXYL)]
    ns = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == 'N']
    dist = Chem.GetDistanceMatrix(m)
    c1 = min(carbs, key=lambda c: (min(dist[c][n] for n in ns), c)) if carbs and ns else None
    parts = []
    for a in sorted(centres, key=lambda a: dist[c1][a.GetIdx()] if c1 is not None else a.GetIdx()):
        if a.GetSymbol() == 'C' and c1 is not None:
            parts.append(f'{int(dist[c1][a.GetIdx()]) + 1}{a.GetProp("_CIPCode")}')
        else:
            parts.append(f'{"sulfoxide " if a.GetSymbol() == "S" else a.GetSymbol()}{a.GetProp("_CIPCode")}')
    label = '(' + ','.join(parts) + ')'
    # alpha carbon: bonded to N and to C1, with a single heavy side chain -> L/D (Fischer convention)
    if c1 is not None:
        for a in m.GetAtomWithIdx(c1).GetNeighbors():
            if a.HasProp('_CIPCode') and any(x.GetSymbol() == 'N' for x in a.GetNeighbors()):
                s = _alpha_sign(m, a.GetIdx())
                if s is not None:
                    label = ('L ' if s == L_SIGN else 'D ') + label
    return label


def from_smiles(smiles):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=7)
    return m


def from_xyz(path, charge):
    m = Chem.MolFromXYZFile(str(path))
    rdDetermineBonds.DetermineBonds(m, charge=charge)
    Chem.AssignStereochemistryFrom3D(m)
    return m


def main():
    aas = {r['amino_acid']: r for r in csv.DictReader(open(HERE / 'amino_acids.csv'))}
    if '--labels' in sys.argv:
        confs = {}
        for r in csv.DictReader(open(HERE / 'conformers.csv')):
            confs.setdefault(r['amino_acid'], r['smiles'])
        for aa, smi in confs.items():
            print(f'{aa}\t{configuration(from_smiles(smi))}')
        return
    ref = {r['amino_acid']: r['reference_smiles'] for r in csv.DictReader(open(HERE / 'reference_structures.csv'))}
    out = []
    for r in csv.DictReader(open(HERE / 'conformers.csv')):
        aa = r['amino_acid']
        own = Chem.MolFromSmiles(r['smiles'])
        q = Chem.GetFormalCharge(own)
        rec = dict(amino_acid=aa, state=r['state'], conformer=r['conformer'], xyz=r['xyz'])
        try:
            g = from_xyz(HERE / r['xyz'], q)
            got = Chem.MolToSmiles(Chem.RemoveHs(g))
            want = Chem.MolToSmiles(own)
            conf_g = configuration(g)
            rec.update(geometry_smiles=got,
                       identity=skeleton_key(g) == skeleton_key(Chem.MolFromSmiles(ref[aa])),
                       smiles=got == want,
                       charge=Chem.GetFormalCharge(g) == q and r['state'] == aas[aa]['state'],
                       geometry_configuration=conf_g,
                       configuration=conf_g == aas[aa]['configuration'])
        except Exception as err:  # noqa: BLE001
            rec.update(geometry_smiles=f'FAILED: {err}', identity=False, smiles=False, charge=False,
                       geometry_configuration='', configuration=False)
        rec['all_ok'] = all(rec[k] for k in ('identity', 'smiles', 'charge', 'configuration'))
        out.append(rec)
    with open(HERE / 'structure_check.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator='\r\n')
        w.writeheader()
        w.writerows(out)
    n = len(out)
    print(f'{n} conformers of {len({o["amino_acid"] for o in out})} amino acids')
    for k in ('identity', 'smiles', 'charge', 'configuration', 'all_ok'):
        print(f'  {k:<14} {sum(o[k] for o in out)}/{n}')
    bad = [o for o in out if not o['all_ok']]
    for o in bad:
        print('  FAIL', o['amino_acid'], o['state'], o['conformer'], o['geometry_smiles'], o['geometry_configuration'])
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
