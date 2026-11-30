# Sensitivity analyses

`si_sensitivity.py` recomputes the sensitivity analyses of the Supplementary Information from the released data
(the database sheets *MATLAB* and *Properties*, and `quantum_chemistry/`, including `quantum_chemistry/diffuse_basis/`
and `quantum_chemistry/mndo/`). It first checks that its abundance-weighted
variance (wvar) reproduces the MATLAB output in `out/features_per_sample.csv`, then writes two tables.

Run it from this folder. It needs Python 3 with numpy, openpyxl and scikit-learn.

```bash
python si_sensitivity.py
```

| Output | Contents | Where in the paper |
|---|---|---|
| `si_sensitivity.csv` | wvar AUC of the HLG and S1 for each test below, with the operating points and Pearson correlations | Section 2.5; Suppl. Table S3; Suppl. Discussion 7.3.2–7.3.4 |
| `uv_comparison.csv` | Computed S1 of phenylalanine, tyrosine and tryptophan against their measured lowest absorption band maximum in neutral water (Wetlaufer, *Adv. Protein Chem.* 17, 303–390) | Suppl. Table S2 |

Tests in `si_sensitivity.csv`:

- **All amino acids**, for the HLG and S1 at both functionals (ωB97X-D3 or ωB97X, and ωB97X-3c), and for the lowest bright excitation (oscillator strength ≥ 0.01).
- **Operating points:** overlap (the fewest samples misclassified by any single threshold) and the true positive rate at 0% and 2% false positive rate (Suppl. Table S3).
- **ε-Aminocaproic acid removed** from every sample, with the remaining abundances renormalized.
- **Glycine removed** from every sample.
- **Histidine, phenylalanine, tyrosine and tryptophan removed** from every sample.
- **Unreported aromatic amino acids:** phenylalanine, tyrosine and tryptophan added to every abiotic sample, together making up 0.5%, 1% or 2% of its original total abundance (equal parts).
- **Conformers:** the HLG of the highest-weight conformer only, and one random conformer per amino acid (2,000 draws, fixed seed).
- **Diffuse functions:** the HLG of the 14 amino acids in `quantum_chemistry/diffuse_basis/` shifted by their gas-phase def2-TZVPD − def2-TZVP difference, minus its median (a shift common to all amino acids cannot change the variance; the other amino acids are assumed to take the median shift).
- **MNDO:** the MNDO/COSMO HLG recomputed on the corrected conformer ensembles (`quantum_chemistry/mndo/`), Boltzmann-averaged and for the highest-weight conformer only. MNDO was removed from the manuscript (response to reviewers, point 2.4); these rows show that, recomputed on the corrected structures, it no longer separates the classes better than the ωB97X-D3 HLG.
- **Pearson correlations** of the HLG with S1 and with the ωB97X-3c HLG over the 55 amino acids of the abundance database.

The HLG and S1 are read from the database sheet *Properties* (as MATLAB reads them, rounded to three decimals); the
ωB97X-3c values and the bright excitation come from `quantum_chemistry/amino_acids.csv`.
