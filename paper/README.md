# A sharp finite-band lower bound on scalar-induced gravitational waves

English research draft, 16 December 2026. Prepared for independent review. Sergio Martín is the project author and coordinator. The manuscript discloses the role of ChatGPT in the analysis and writing. No observational data are used.

## Rebuild the paper

From the repository root, enter the `paper` directory. Run all commands below from there. With a full TeX Live installation, run the following command twice.

```sh
pdflatex -halt-on-error -interaction=nonstopmode -jobname=SIGW_octave_bound main.tex
```

The bibliography is embedded in `main.tex`. Both figure PDFs are included, so building the manuscript requires no Python installation. For Overleaf, choose `main.tex` and pdfLaTeX.

## Reproduce the finite comparisons

Use Python 3.10 or later. The certificate uses only the standard library. The reference run used CPython 3.12.16 on Linux.

```sh
python certificate.py --csv reproduced.csv > reproduced.txt
```

Check for the final line `All rational checks passed.` and compare the files with `boxes.csv` and `certificate.txt`. A failed comparison in the program raises an exception. All decisions use integers and fractions. The rounded decimal printout serves as a summary. The CSV retains exact rational values.

The run constructs 56,066 intervals in the integration variable. Each CSV row describes a closed rectangle in the normalized scalar variables p and q. Reflect across the diagonal to cover the full square. In the 86 rows marked `strict`, the last column bounds the gap K − B from below throughout that rectangle. Three rows refer to the separate derivative argument in Section 5. Their blank gap fields allow equality at the corners.

The proof combines the analytic steps in Sections 2–5 and Appendix A with the finite comparisons in `certificate.py`. The program checks the integration bounds used in the derivative estimates, the corner values, the coefficient interval, the diagonal lower sums and the adaptive partition. It does not mechanically verify the analytic argument. The proposed conclusion is conditional on the correctness of both parts.

## Optional numerical tests and figures

Install the pinned packages in an isolated Python 3.12 environment. The direct cross-check only needs mpmath. The plots use NumPy, SciPy and Matplotlib.

```sh
python -m pip install -r requirements.txt
python crosscheck.py > direct.txt
python figures.py
```

Compare `direct.txt` with `crosscheck.txt`. The program integrates in the original frequency variable and again after the change of variables, using 52 decimal digits at seven pairs. It requires an absolute difference at most 1e-40. The reported digits of the optimal weights and coefficient are quadrature estimates. The interval 0.3157 < C* < 0.3159 is the bound checked using rational arithmetic.

The plotting script reads `boxes.csv` and uses the numerical corner values from the cross-check. It overwrites `figures/kernel.pdf` and `figures/spectra.pdf`. The sampled plots play no role in the proof. Recompile the paper after regenerating them if desired.

## Priorities for independent review

1. Check the physical normalization and both logarithmic Jacobians against the radiation-era convention cited in Section 2.
2. Check the derivative signs at the corners, including the limit where the acoustic resonance reaches the upper integration boundary.
3. Audit the directed rounding, the two singular cells and the coverage of the reflected rectangles. An independent implementation would give a stronger check.
4. Search the literature for equivalent extremal results under other normalizations. This draft makes no priority claim.
5. Check the treatment of the hypothetical band limit in Section 6 separately from the later observational exercise in the experiment directory.

## Integrity

The manifest covers all supplied files except itself. Before regenerating any files, run the following in a shell with GNU coreutils.

```sh
sha256sum -c SHA256SUMS
```

---

Project author and coordinator · Sergio Martín · v0.1.0 · Research and drafting generated with OpenAI ChatGPT.
