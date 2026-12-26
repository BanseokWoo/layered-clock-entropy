# Programs for the paper on the cost of layered clocks

Python 3 with numpy, no other package. All results are floating-point
numbers without error bounds. The proofs in the paper do not use them.

| File | Purpose |
|---|---|
| `clock.py` | layered clocks of Section 4: auxiliary path, rates, spectrum, entropy production |
| `table.py` | Table 1 and the two small clocks of Section 7 |
| `order_check.py` | order of the eigenvalues for the rows of Table 1, 50-digit arithmetic, independent of `clock.py` |
| `phase_dependent.py` | example of Section 7 with phase-dependent equilibrium exchange |
| `curve.py` | coordinates of the curve in Figure 2 |

Run each script in this folder without arguments:

    python3 table.py
    python3 order_check.py
    python3 phase_dependent.py
    python3 curve.py

`table.py` and `curve.py` take about a second, `order_check.py` a few seconds, `phase_dependent.py` about ten seconds
(dense diagonalization of a matrix with 3630 rows, about 0.6 GB of memory).
The outputs of a run are in `table.out`, `order_check.out` and `phase_dependent.out`.
