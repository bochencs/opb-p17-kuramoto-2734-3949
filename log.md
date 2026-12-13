# Search log

## Parameter and density analysis

The construction builds on the split four-cluster family described in the benchmark statement; the Physics Commons record metadata cites K. P. O'Keeffe (arXiv:2610.21271) for the asymptotic bound. All scripts and certificates were built from scratch using the task specification and official checker.

Let the three large cliques have size `s`. Put `p = (d + 1 - s)/(2s)` and `h = 2w - (d + 1 - s)` for W size `w`. An A vertex with B-minus-W imbalance `k` must have `k ≥ -h` to reach the degree target. Thus a negative split of size five requires `w ≥ ps + 2.5`. The achieved ratio is exactly `(s(1 + 2p) - 1)/(s(3 + p) + h/2 - 1)`, so increasing `s` at fixed `p` and `h` yields only an `O(1/s)` gain once the width allowance `h` is fixed.

In the balanced small-angle model let `r` be the B/A rms imbalance ratio, with missing A–B edges coupling opposite signs. Eliminating the stiff within-clique directions gives the two leading soft-mode tests used in `continuum.py`. In units of the A imbalance variance, the common direct term is `1 + r²/2`. The even-mode correction is `(2p - (1 - p)r)²` and the odd-mode correction is `((1 - p)r)² + 2(pr - (1 - p))²`. Equating both margins to zero gives

```text
p = 0.8252845834723994013058322685912456
r = 1.3982781340204611796489464914371700
(1 + 2p)/(3 + p) = 0.6929077063695863636513326879482698
```

This reproduces the task's asymptotic benchmark with `q* = 2p - 1` (it is a model limit, not a universal upper bound). For a baseline split-cluster graph at `s = 1026, p = 846.5/1026, d = 2718, n = 3927` (`d/(n-1) = 9/13`), replacing `p` by `846.5/1026` costs `0.000080595`, adding `2.5` to the W width costs `0.000441066`, and subtracting one from numerator and denominator costs `0.000078353` (total `0.000600014`), whereas cyclic realization itself loses zero minimum degree. The submitted graph raises the parameters to `s = 1032, p = 851.5/1032, w = 854, n = 3950, d = 2734` with the same width allowance.

## Searches and checks

- `continuum.py` screens discrete imbalances by treating missing pairs as a distribution normalized to `E[k²] = 1`, imposing zero A mean and B symmetry, and applying tangent lower bounds on the squared corrections (e.g., `E[(M l)²] ≥ 2αZ - α²X` with `M` the normalized missing matrix, `Z = E[k M l]`, `X = E[k²]`), relaxing capacities and finite-size terms. At the lowest L3-compatible `p` on the tested grid, caps 1–5 gave negative leading margins for two, three, and multiple levels.
- `finite.py` screened 495 target-degree profiles at `n = 3980–4000` with even `s`, varying active mass, integer B mixtures, and parity corrections. A capacitated transportation LP aligns missing pairs and interpolation toward independent margins tunes the aggregate torque. At the selected center 264 profiles bracketed a root, none with a positive reduced Hessian.
- The selected construction keeps a net 14 extra A–B edges over A–W. Two A vertices at imbalance `+5` receive two extra degrees, enabling a tighter B distribution. The A and B squared-imbalance totals are `25s - 116` and `49s - 350`. The signed A imbalances are `-5, -4, 5, 6, 5`; the B magnitudes are `7, 5, 6, 8`.
- `search.py` screens the reduced Hessian via a four-clique Schur complement, then ranks two million seeded combinations of margin-preserving rectangle switches by linearized torque and checks top draws on the realized sparse missing matrix. Draw `1154319` reproduced the selected rectangle table. The final phase solve uses all vertices and pins B for certification.
- `spectral.py` uses sparse omissions plus clique sums for grounded Lanczos, matching both dense smallest eigenvalues. A trial of 239 paired W switches preserved torques and degrees without materially changing either eigenvalue. Greedy first-order additions among minimum-degree vertices covered 2,938 of 2,942, introduced 499 opposite-clique edges, and left maximum torque near 1; neither trial was kept.
- The unmodified seven-worker checker accepted the submitted graph in 180 seconds (`valid: true`, `L2`, `score: 37.0551`). Re-running `construct.py` reproduced both submission files byte-for-byte. L3 (`≥ 0.6926`) remains open.
