# A sharp finite-band lower bound on scalar-induced gravitational waves

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25428272.svg)](https://doi.org/10.5281/zenodo.25428272)

**v0.1.1 · Open for scientific review**

**Project author and coordinator** — [Sergio Martín](https://github.com/smartin-dev) ([ORCID](https://orcid.org/0009-0004-6684-3235))

How little gravitational-wave energy can a fixed amount of primordial curvature power produce in a given frequency band? This project proposes a sharp answer in an idealized radiation-era model. We invite independent checks of the proof, the numerical work and the physical assumptions.

[Read the paper](paper/SIGW_octave_bound.pdf) · [Discussion on alphaXiv](https://www.alphaxiv.org/abs/2612.scalar-induced-gravitational-waves-finite-band-bound) · [Read the observational review](experiment/SIGW_observational_review.pdf) · [Report an error or counterexample](https://github.com/smartin-dev/scalar-induced-gravitational-waves-bound/issues/new/choose)

> **Research disclosure.** Sergio Martín initiated and coordinates the project. OpenAI’s ChatGPT generated the research analysis, mathematical derivation, implementation, literature review, figures and text. ChatGPT also ran the computational checks. Independent scientific verification is pending. This project makes no claim of priority or experimental detection.

## Proposed result

Let $A$ be the primordial curvature power integrated in log wavenumber over $[P,2P]$. Let $E$ be the induced gravitational-wave energy fraction integrated over $[P,4P/\sqrt{3}]$ during radiation domination. For Gaussian adiabatic perturbations and the late-time, oscillation-averaged second-order kernel of a perfect radiation fluid, the manuscript proposes

$$
E \ge C_* A^2, \qquad 0.3157 < C_* < 0.3159.
$$

The proposed minimizing distribution places about 48.545% of its mass at the lower endpoint and 51.455% at the upper one. Smooth spectra approach the same infimum. The central claim is that the integrated pair kernel lies above its bilinear interpolant from the corners, with equality only at those corners. The finite computations rely on the analytic derivation and corner estimates in the paper.

## Where to start

| Question | Material |
| --- | --- |
| What is the mathematical argument? | [Manuscript](paper/SIGW_octave_bound.pdf) · [LaTeX source](paper/main.tex) |
| Can the numerical bounds be reproduced? | [Instructions](paper/README.md) · [Rational certificate](paper/certificate.py) · [Partition](paper/boxes.csv) · [Direct quadrature](paper/crosscheck.py) |
| What changes with excluded frequencies? | [O4a analysis](experiment/README.md) · [Grouped data](experiment/grouped.csv) · [Mask](experiment/excluded.csv) |
| What prior work was checked? | [41 annotated documents](review/references.csv) · [Search scope](review/README.md) |
| What could invalidate the claim? | [Questions for reviewers](REVIEW.md) |

The observational companion analyzes public Hanford–Livingston data from O4a. Its conservative coefficient of 0.17 applies to a different, masked statistic with an idealized detector response. The illustrative amplitude scale of 0.046 has no validated experimental coverage. The analysis is independent of the LIGO, Virgo and KAGRA collaborations.

## Reproduce the checks

The proof certificate requires only Python 3.10 or later. Run from the repository root.

```sh
(cd paper && python certificate.py --csv reproduced.csv)
```

For the remaining checks, use an isolated Python 3.12 environment. The high-precision cross-check needs mpmath. The offline O4a exercise uses NumPy and the included derived data.

```sh
python -m pip install -r paper/requirements.txt
(cd paper && python crosscheck.py)
(cd experiment && python offline.py)
```

The [paper instructions](paper/README.md) and [experiment instructions](experiment/README.md) explain the expected outputs and how to rebuild each PDF. To verify the original files before regenerating them, run `sha256sum -c SHA256SUMS` at the repository root.

## Please try to disprove the result

[Open an issue](https://github.com/smartin-dev/scalar-induced-gravitational-waves-bound/issues/new/choose) with any error, counterexample, equivalent prior theorem or failed reproduction. For a numerical objection, include the pair of wavenumbers, normalization, error estimate and a minimal test if available. A report that isolates a problem is valuable even without a fix.

See [AUTHORS.md](AUTHORS.md) for contribution roles, [CITATION.cff](CITATION.cff) for project citation metadata and [metadata.json](metadata.json) for file-level attribution.
