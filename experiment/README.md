# O4a Hanford–Livingston experiment

This is a methodological exercise using public data. This work is independent of the LIGO, Virgo and KAGRA collaborations. The experiment uses one baseline and the historical O4a mask supplied with the file. The later O4c1 analysis updated the O4a mask. We have not performed that combined analysis.

## Inputs

- [LIGO-G2502630-v1](https://dcc.ligo.org/LIGO-G2502630/public), Fig. 2, [C_O4a_HL.txt](https://dcc.ligo.org/public/0204/G2502630/001/C_O4a_HL.txt). The numerical inputs are the first 839 data rows, starting at 20 Hz and ending at 46.1875 Hz. The spacing is 1/32 Hz. We selected centres in [20, 80/sqrt(3)] Hz. There are 783 retained bins.
- [Original isotropic search](https://arxiv.org/abs/2508.20721), [later mask update](https://ligo.org/science-summaries/o4bc1_stoch_isotropic/) and [cosmological search](https://arxiv.org/abs/2510.26848). We use h = 0.679 and the standard high-temperature transfer factor 1.62e-5 for h-squared times today's energy fraction.
- The raw file is not redistributed. The code checks the SHA256 of the selected inputs encoded as little-endian 64-bit floats in row-major order. Public data were checked from two overlapping readings. The command-line tests in the original environment used a local extract of the selected rows.

## Commands

Use Python 3.12 and NumPy 2.3.5. Matplotlib 3.10.8 is only needed to regenerate the graph. Use normal Python, with assertions enabled. Start from the experiment directory.

```sh
python offline.py
```

This checks the conservative response against the stored mask, including an alternate summation with arbitrary-precision integers. It reconstructs the estimator, diagonal uncertainty and correlation stress test from the group totals. See `offline.txt`. For a full recalculation of the estimates from the LVK file, the commands below download it into memory. Alternatively pass `--extract C_O4a_HL.txt` to each of the first three commands to use a local copy. The last two commands overwrite the supplied derived data and figure.

```sh
python masked.py
python audit.py
python regroup.py
python plot.py
```

Compare against `results.txt` and `audit.txt`. Last-digit floating-point changes can depend on the platform. The integer comparison thresholds and partition counts must agree. Each row of `grouped.csv` is one Hz of centres, except the last partial group. Columns hold the starting frequency, total count, count retained, sum of weights, contribution to the measured sum, diagonal variance and coefficient multiplying a hypothetical common nearest-neighbour correlation. A pair straddling a boundary is assigned to its lower bin. The file `excluded.csv` lists inclusive ranges of zero-based excluded indices.

## Interpretation

Assume a calibrated estimator with a nonnegative mean contribution from astrophysical foregrounds and a nonnegative normalized spectral response confined to half a bin on each side of its centre. This is a deliberately idealized assumption. For an input pair p,q in [1,2], the positive part of x decreases in both variables. At the two opposing rectangle corners and the two edges of the bin, we outward-round x and b on a grid with step 1/4096. We bound the positive angular numerator from below and the denominator from above. The nonnegative integrand may be set to zero for x below zero, across the resonance, or where the lower bounds vanish. On either side of the resonance, monotonicity of H bounds max(0,-H)^2. The table uses a truncated positive series for the logarithm after range reduction. Values at x at least 2 are discarded. The two halves of the scalar octave contribute at least 0.22 within each half and 0.12 across halves. The resulting coefficient 0.17 is conservative. Thresholds were chosen after examining the response and mask.

The estimator uses mask times bin width divided by central frequency, not inverse-variance optimal weighting. Its diagonal standard deviation ignores correlations. The reported 0.0459 is a scale under a clipped one-sided Gaussian construction. Its coverage for arbitrary spectra remains unvalidated. No end-to-end injection tests, detector window validation, likelihood fit, foreground subtraction, coverage simulation or nonlinear evolution was performed. The two integer implementations share the analytic assumptions and logarithm table. A new measurement needs an independent review of these assumptions and the actual instrument response.

## Rebuild the companion report

From this directory, run the following command twice with a full TeX Live installation. The plot is already included.

```sh
pdflatex -halt-on-error -jobname=SIGW_observational_review review.tex
```

---

Project author and coordinator · Sergio Martín · v0.1.0 · Research and drafting generated with OpenAI ChatGPT.
