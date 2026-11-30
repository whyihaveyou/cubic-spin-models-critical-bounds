# Rigorous bounds on the critical points of the three-dimensional Ashkin–Teller, four-state Potts and Blume–Capel models

This repository contains the manuscript and the code for the exact computations behind its bounds. All results are derived from the bounds

$$
1.5416304831\ldots=R_-\ <\ e^{2K_c^{\mathrm I}}\ <\ R_+=1.5821458507\ldots
$$

on the critical coupling of the simple-cubic Ising model, proved in a companion paper, and from correlation inequalities.

## Main results

| Model | Parameter | Bounds | Where |
|---|---|---|---|
| Ashkin–Teller, $e^{2U}=9/2$ | $e^{2J_c^\sigma}$ | $(1.2416,\ 1.2972)$ | Table 2 |
| four-state Potts | $e^{\beta_c}$ | $(1.5416,\ 2.1504)$ | Corollary 4.4 |
| three-state Potts | $e^{\beta_c}$ | $(1.5416,\ 1.8733)$ | Remark 4.5 |
| four-state clock | $e^{\beta_c}$ | $(1.5416,\ 1.5822)$ | Remark 4.5 |
| Blume–Capel, $D=0$ | $k_BT_c/J$ | $(2.896,\ 3.564)$ | Theorem 5.5, Table 3 |
| Blume–Capel, $-6\le D/J\le 0$ | $k_BT_c/J$ | one pair of bounds per unit strip | Theorem 5.5, Table 3 |

## Contents

| Path | Description |
|---|---|
| `paper/phase_windows_3d.tex`, `.pdf` | Manuscript |
| `paper/fig_phase_windows.pdf` | Figure 1 |
| `code/square_trace.py` | Lemma 3.1 (square partition), Lemma 3.2 (one-square trace), and Theorem 3.3 checked exactly on a $2\times2\times2$ box |
| `code/at_potts_windows.py` | Ashkin–Teller criteria of Theorem 4.1, Table 2, Corollaries 4.3 and 4.4 |
| `code/bc_windows.py` | Exact sums over the 25-site ball, finite-ball criteria of Propositions 5.3 and 5.4, Table 3 |
| `code/exact_bounds.py` | Rational enclosures of square roots, logarithms and Watson's integral |
| `code/make_figure.py` | Draws Figure 1 (needs `matplotlib` and `numpy`) |
| `verify_paper.py` | Reruns all checks and compares the output with the numbers printed in the paper |

## Requirements

Python 3.8 or later. All checks use only the standard library and exact rational arithmetic; `matplotlib` and `numpy` are needed only for the figure.

## Reproducing the results

```sh
cd code
python3 square_trace.py
python3 at_potts_windows.py
python3 bc_windows.py            # Table 3
python3 bc_windows.py --search   # recompute the best endpoints on the grid 10^-3
cd .. && python3 verify_paper.py # everything, compared with the manuscript
```

Each script ends with a line starting with `PASS`. The whole verification takes a few seconds.

## License

The code is released under the MIT License (see `LICENSE`).
