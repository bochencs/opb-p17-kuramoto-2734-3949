# Finite certificate

## Construction and exact degree

Before relabeling, the four consecutive cliques W, A, B, C have sizes 854, 1032, 1032, 1032 (`n = 3950`). Opposite cliques have no edges. Write `D` for the A–B adjacency matrix and `J` for index reversal on B. The C–B adjacency matrix is `DJ`, and the W–A and W–C adjacency matrices are identical. Finally transpose labels 0 and 1886, including their phases, so that the checker pins the first vertex of B.

The five row block sizes of `D` are 489, 30, 497, 14, 2. Its eight column block sizes are 484, 1, 22, 9, 9, 22, 1, 484. `table` in `construct.py` gives the number of missing pairs in each rectangle. Row sums divided by row sizes are 183, 182, 178, 177, 177; the corresponding column quantities are 184, 183, 183, 184, 176, 177, 178, 177. The cyclic quota routine carries the cursor across rectangles so every vertex receives its group total. Within each rectangle, the code processes rows in decreasing quota order, assigning distinct columns of highest outstanding quota, and verifies that all column remainders are zero. No assumption of equitable rectangles is needed.

The B degrees of A are therefore 849, 850, 854, 855, 855. The W degrees are 854, 854, 849, 849, 850. Adding 1,031 clique neighbors gives degrees 2734, 2735, 2734, 2735, 2736. C is identical. Each B vertex has its A degree plus the reversed A degree plus 1,031. On each W side there are 2,563 cyclically assigned omissions: one vertex misses four and the others three. The exported degree histogram, counted from nonedges, is:

| Degree | Count |
|---:|---:|
| 2734 | 2942 |
| 2735 | 150 |
| 2736 | 4 |
| 2909 | 1 |
| 2911 | 853 |

This gives 5,475,307 edges and exact connectivity `2734/3949 = 0.6923271714358066`. The improvement over the built-in explicit-graph record `2760/3987` is exactly `406/5248221`. The L3 slack is `5000*2734 - 3463*3949 = -5387`.

## Equilibrium and stability

The exact symmetry ansatz uses phases `0, π/2 + x, π + y, 3π/2 − x` in the original clique order with `Jy = −y`, so reflected edges cancel all W torques and negate those of A at C. (In the exported 42-digit decimal file `submission/theta.txt`, rounding leaves a B reflection residual of order `6e-42`.) Let `a` be the vector of W degrees on A. In local coordinates the neighbor sums, including harmless self terms, are

```text
ZA = sum(exp(i x)) + i D exp(i y) − i a
ZB = sum(exp(i y)) − i Dᵀ exp(i x) + i J Dᵀ exp(−i x).
```

The imaginary parts after componentwise multiplication by `exp(−i x)` and `exp(−i y)` are the respective torques. The constructor uses fixed-point arithmetic at scale `10^42`, relaxing vertex torques at fixed `1032 sum(x)` with a scalar secant update on the summed A torque. The exported phases serve as high-precision starting values; the rigorous existence proof comes from the checker's certified Newton–Kantorovich test.

The unmodified checker refined these phases (reported movement `2.8e-27`) and tested the **full** 3,949-dimensional grounded Hessian by shifted Cholesky factorization. Its estimated smallest eigenvalue is `4.2771e-6`, and after accounting for factorization and entry rounding errors it certifies a rigorous lower bound `λ ≥ 4.1937e-7 > 0`. An independent dense eigensolve on the exported graph and phases gives lowest grounded eigenvalues `4.27522e-6`, `4.68614e-6`, and `7.24033e-2`.

Using the conservative bounds `g ≤ 1.11e-50` on the grounded Euclidean gradient norm and `λ ≥ 4.19e-7` on the smallest grounded eigenvalue at the refined center, together with maximum degree `Δ = 2911`, we have `16gΔ < 5.18e-46 < λ²`. By the row-sum bound and the Lipschitz property of cosine, the grounded Hessian is `4Δ`-Lipschitz. On the ball of radius `2g/λ` its least eigenvalue stays above `λ/2`, so the gradient points outward on the boundary and there is a unique strictly stable interior equilibrium. Grounding removes the global rotation symmetry. The checker's certified ball radius is `5.23e-44` and its phase separation is `3.135` radians, excluding synchronization. See `check_output.txt` for the complete certificate.
