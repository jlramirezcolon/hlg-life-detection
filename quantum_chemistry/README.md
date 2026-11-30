# Quantum-chemical data

Inputs and per-conformer results behind the electronic descriptors in the database
(`data/Amino.Acid.Database.Release.2026-11-21.xlsx`, sheets *Properties* and *Properties Distributions*):

- `HLG_wB97XD_TZVP_pH_7_eV`: HOMO-LUMO gap, Boltzmann-weighted over conformers.
- `S1_TDDFT_eV`: optical gap (lowest singlet vertical excitation energy), highest-weight conformer.
- `Dipole_moment_Debye`: dipole moment, Boltzmann-weighted over conformers.

All calculations were run through [Rowan](https://rowansci.com). Psi4 1.11 was used for ground-state orbitals and GPU4PySCF for TDDFT. Full methods are in the paper (Methods, "Quantum-chemical calculations").

## Files

| File | Contents |
|---|---|
| `geometries/` | 226 conformer geometries (`<amino acid>__<state>__c<conformer>.xyz`), AIMNet2/ALPB(water)-optimized |
| `conformers.csv` | One row per conformer: Boltzmann weight, SMILES, geometry file, HOMO, LUMO, HLG and dipole moment at ωB97X-D3/def2-TZVP/COSMO(water), and HLG at ωB97X-3c/vDZP/COSMO(water) |
| `amino_acids.csv` | One row per amino acid (62): database names, protonation state, configuration, number of conformers, Boltzmann HLG with both methods, Boltzmann dipole moment, S1 (ωB97X/def2-TZVPD/CPCM(water)) with its conformer and oscillator strength, the lowest bright excitation (oscillator strength ≥ 0.01) on the same conformer, and S1 at ωB97X-3c/vDZP |
| `s1_conformers.csv` | S1 on every conformer of the eight amino acids used for the conformer-sensitivity test (Suppl. Table S4) |
| `check_structures.py` | Checks every geometry against its amino acid (see below) and writes `structure_check.csv` |
| `reference_structures.csv` | Connectivity of each amino acid as given by its name, used by `check_structures.py` |
| `structure_check.csv` | Result of `check_structures.py` for every conformer |
| `dscf.csv` | ΔSCF vertical ionization energies and electron affinities of glycine, ε-aminocaproic acid, phenylalanine and tyrosine at up to five levels of theory, with the total energies (Suppl. Table S5) |
| `diffuse_basis/` | Gas-phase HOMO, LUMO and HLG of 14 amino acids at ωB97X-D3/def2-TZVP and ωB97X-D3/def2-TZVPD, with their geometries (see below) |
| `mndo/` | MNDO/COSMO HOMO, LUMO and HLG of every conformer and per amino acid, with the script that computes them (see below) |
| `frequency_check/` | Harmonic frequencies of every conformer at its optimization level, the imaginary modes and the re-optimization test (see below) |

## Structure check

`python check_structures.py` (RDKit 2022.09 or later) perceives the bonds of each geometry from its coordinates and
checks that (1) its connectivity matches the amino acid's name (`reference_structures.csv`), (2) the full molecule,
including protonation and stereochemistry, matches the conformer's SMILES, (3) the net charge matches the stated
protonation state, and (4) its configuration matches the `configuration` column of `amino_acids.csv`. All 226
conformers pass.

## Frequency check

Every conformer was checked by a frequency calculation at the level used to optimize it (AIMNet2/ALPB(water)),
`frequency_check/frequencies.csv`. 133 of the 226 conformers are minima; the other 93 have one or two small imaginary
modes (98 modes, median 42i cm⁻¹, `imaginary_modes.csv`), 91 of them rotations of NH₃⁺, CH₃, CH or OH groups. The 12
most affected conformers were displaced along these modes and re-optimized with tight thresholds
(`reoptimization.csv`); 7 became minima, and the Boltzmann HLG of the affected amino acids changed by at most
0.034 eV (`reoptimization_ensemble_effect.csv`). The released values use the original geometries.

## Diffuse functions

COSMO solvation could not be combined with def2-TZVPD (it gave an unphysical solvation energy, −47.9 Eh for glycine),
so the effect of diffuse functions was estimated in the gas phase. For 14 amino acids, `diffuse_basis/diffuse_basis.csv`
gives the HOMO, LUMO and HLG at ωB97X-D3/def2-TZVP and ωB97X-D3/def2-TZVPD (Psi4, gas phase) on one geometry per amino
acid, the single geometry of the original submission (`diffuse_basis/geometries/`). def2-TZVPD lowers the HLG by
0.67–1.08 eV for the aliphatic amino acids and histidine and by 0.15–0.21 eV for phenylalanine and tyrosine.
`sensitivity/si_sensitivity.py` applies these shifts to the released HLGs to test their effect on the separation,
with the median shift for the amino acids that were not computed. The glutamic acid geometry is the D-form, as in
`amino_acids.csv`.

## MNDO

The earlier submissions also used an MNDO HLG. It was removed from the manuscript at Reviewer 2's recommendation
(response to reviewers, point 2.4). `mndo/run_mndo.py` recomputes it on every conformer of this release with the
MOPAC keywords of the original submission (`MNDO 1SCF EPS=78.4 CHARGE=<q>`, fixed geometry; MOPAC 23.2.5) and writes
`mndo/mndo_conformers.csv` and `mndo/mndo_amino_acids.csv` (Boltzmann average with the weights of `conformers.csv`, and
the highest-weight conformer). `sensitivity/si_sensitivity.py` reports the wvar AUC of these values.

## Conventions

- **Protonation state:** the dominant microstate at pH 7 (Rowan Starling workflow). Most amino acids are zwitterions; those with an ionizable side chain carry its charge (database sheet *pH Analysis*).
- **Conformers:** ETKDG generation, AIMNet2 (ωB97M-D3) optimization with ALPB(water), and Boltzmann weights at 298.15 K. Only conformers with weight above 0.01 were kept, so the stored weights of an amino acid sum to between 0.96 and 1. The HLG is the weighted mean using the weights renormalized over the retained conformers.
- **S1:** linear-response TDDFT without the Tamm-Dancoff approximation, six roots. Solvation is CPCM(water) with the engine's default non-equilibrium treatment (optical dielectric constant 1.78). The functional is ωB97X with D3(0) dispersion, because GPU4PySCF does not implement ωB97X-D3; the dispersion correction does not change excitation energies.
- **Dipole moment:** magnitude of the total dipole from Psi4, about the centre of mass (the reference point matters for the charged amino acids), converted from atomic units with 1 e·a₀ = 2.5417465 D. The database value is the Boltzmann-weighted mean of the magnitudes, with the same weights as the HLG.
- **Enantiomers:** D-, L- and DL- forms share the values of one representative structure, because enantiomers have identical energies and orbitals in an achiral solvent; `database_names` lists every database entry that uses each row. The `configuration` column gives the form that was computed: `achiral`, `L` or `D` with the CIP descriptors for α-amino acids, and the CIP descriptors alone for the others. Locants count from the carboxyl carbon nearest the amino group (C1), as in the amino acid names. For example, alloisoleucine is `L (2S,3R)`, and isoleucine was computed as its D-form, `D (2R,3R)`.
- **The seven extra amino acids:** these occur only in the presence/absence dataset (`in_abundance_database = False`) and were not part of the ωB97X-3c comparison.
- **Energy units:** eV. Orbital energies were converted from hartree with 1 Eh = 27.211386 eV.
