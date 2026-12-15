# Mathematical cross-checks

These are independent algebraic and rational-arithmetic checks of selected formulas and explicit examples in the manuscript. They are not a formal verification of the global proof.

| File | What it recalculates | Where to look in the paper |
| --- | --- | --- |
| [`fields.py`](fields.py) | Normal-form changes of coordinates, the weighted-divergence identity, moving-turn expansions and the triple-direction calculation | Sections 2, 5, 6, 8 and 16 |
| [`moments.py`](moments.py) | Turning-point derivatives, the density determinant and sign polynomials, and cubic and cusp identities | Sections 3–5 |
| [`triangle.py`](triangle.py) | Weighted divergence, area-series identities, the straight-line perturbation algebra and exact 256-term rational enclosures with a tail bound for two sign-test examples | Sections 9–16, especially 15–16 |

From the repository root, install [the pinned dependencies](../requirements.txt) in a virtual environment and run `make checks`. The expected output is in [`expected-output.txt`](expected-output.txt). All scripts use exact SymPy algebra or Python's rational `Fraction` arithmetic. The rational sign tests check the stated finite test points and series error, not an independent numerical search for cycles.

For the separate figure-coordinate checks, run `make figures`; see [the figure sources](../paper/figures).
