# MAJ analytic nuclear mass formulas

**Analytic closed-form nuclear mass formulas as functions of Z and N only: liquid-drop terms plus the W shell term, with no mass tables, no deformation tables and no microscopic calculation.**

Author: Adrian Jose Maldonado, Lomas de Zamora, Argentina
ORCID: [0009-0009-6819-954X](https://orcid.org/0009-0009-6819-954X)

Main record: *AME2020 Analytic Nuclear Mass Formulas BEST RMS 280 KeV (MAJ family)*, Zenodo, version 23, DOI: [10.5281/zenodo.24767504](https://doi.org/10.5281/zenodo.24767504)

## What this is

The MAJ family is a set of 55 analytic nuclear mass formulas, from very compact
models with a handful of coefficients to large models at the accuracy level of
FRDM, HFB, DZ33 and WS4. Every formula is a closed-form function of the proton
number Z and the neutron number N. Nothing else is needed to evaluate it: no
lookup table, no deformation input, no self-consistent calculation. A formula
fits in a PDF page, in LaTeX, or in a few lines of code.

The common element of the family is the shell term W, built on the shell-filling
variable S2. For a nucleon number X (Z or N) inside a shell interval between
consecutive nodes lo and hi, with a = X - lo, b = hi - X and D = hi - lo:

S2 = aZ bZ / DZ + aN bN / DN

W = exp(-((N - Z)/15)^2) + (3/8) cos((pi/2) S2 / (2 pi + 1))

W combines a Gaussian in N - Z with a cosine of the shell filling S2. Removing
W and refitting degrades the compact formulas from the 0.5-0.9 MeV range to
1.1-4.2 MeV, and no published shell term replaces it at the same accuracy.
Variants W* and W7, with a partial derivation of the shell part from the
interacting boson model (IBM), are documented in the Zenodo records.

## Benchmarks

Protocol: AME2020 experimental masses only, A >= 16, 2484 nuclides
(2457 with Z, N >= 8, the WS4 domain). RMS of total binding energy.

| Model | Free coefficients | AME2020 fit RMS (MeV) | Notes |
| --- | --- | --- | --- |
| MAJ C7 | 7 | 0.897 | Compact sub-MeV formula |
| MAJ8-S3-W7 | 8 | 0.642 | 0.669 MeV on 147 new AME2026 nuclides, coefficients frozen on AME2020 |
| MAJ D11 | 11 | 0.590 | |
| MAJ E11 | 11 | 0.526 | 0.697 MeV on the 147 new AME2026 nuclides |
| Duflo-Zuker DZ10 (refitted) | 10 | 0.613 | 0.900 MeV on the 147 new AME2026 nuclides |
| MAJ X36 | 36 | 0.280 | |
| MAJ Z33b | 33 | 0.277 | Best shell-gap RMS of 62 models compared, 0.661 MeV |
| WS4 (published table) | 19 | 0.295 | Not fitted on AME2020; microscopic-macroscopic model |

Prospective test, fitted on AME2012 and evaluated on the 121 nuclides measured
for the first time after AME2012:

| Model | Coefficients | RMS on 121 new nuclides (MeV) |
| --- | --- | --- |
| WS4 (published table) | 19 | 0.365 |
| MAJ X42 | 42 | 0.366 |
| MAJ Z33b | 33 | 0.369 |
| MAJ Z36 | 36 | 0.391 |
| MAJ X36 | 36 | 0.422 |
| DZ31 (refitted) | 31 | 0.746 |

The 11-coefficient MAJ D11 and E11 formulas beat DZ10 on those 121 new
nuclides. DZ10 remains better for light nuclei and shell gaps at that size.

## Caveats, stated plainly

- Counting embedded constants, the large MAJ formulas have 54 to 62 effective
  parameters, against 19 for WS4. The trade is accuracy without any
  microscopic calculation or table.
- In the prospective test the MAJ coefficients never saw the test nuclides,
  but the choice of terms, nodes and constants was made with AME2020 in view.
  Repeating the selection using AME2012 only is still pending.
- These are Zenodo preprints, not peer-reviewed journal articles. The records
  include formula-by-formula documentation so every number above can be
  audited and reproduced.

## Uses

- Fast mass estimates anywhere a closed form is needed: teaching, codes,
  sensitivity studies.
- r-process and astrophysics calculations that need masses far from stability
  without carrying a full mass table.
- An analytic baseline whose residuals fail differently from WS4, FRDM and
  HFB, which makes it useful for model averaging and uncertainty estimates.

## Citation

If you use a MAJ formula, or the W / S2 shell term, please cite:

```bibtex
@misc{maldonado_maj,
  author       = {Maldonado, Adrian Jose},
  title        = {AME2020 Analytic Nuclear Mass Formulas BEST RMS 280 KeV (MAJ family)},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24767504},
  url          = {https://doi.org/10.5281/zenodo.24767504},
  orcid        = {0009-0009-6819-954X}
}
```

## License

Code in this repository: MIT. The formulas and documentation are distributed
through the Zenodo records linked above.
