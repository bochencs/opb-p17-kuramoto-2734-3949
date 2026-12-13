# Dense Kuramoto graph: 2734/3949

This submission gives an explicit 3,950-vertex graph with minimum degree 2,734 and a checker-certified strictly stable, non-synchronous equilibrium of the homogeneous Kuramoto model.

Its connectivity is `2734/3949 = 0.6923271714358066`, strictly improving on the benchmark's built-in explicit-graph record of `2760/3987 = 0.6922498118886381` by `406/5248221 ≈ 0.0000773595` (and on the earlier 3,927-vertex split-cluster construction `2718/3926 = 9/13 = 0.6923076923076923` by `1/51337`).

| Construction | Vertices `n` | Min degree `d` | Connectivity `d/(n-1)` |
|---|---:|---:|---:|
| Canale finite reproduction | 3,992 | 2,743 | `0.6872964169` |
| Official built-in explicit record | 3,988 | 2,760 | `0.6922498119` |
| **Submitted graph** | **3,950** | **2,734** | **`0.6923271714`** |
| L3 threshold | — | — | `0.6926000000` |
| Asymptotic split-cluster benchmark | — | — | `0.6929077064` |

The unmodified official checker accepts the submission at milestone **L2** with raw score **37.0551** (20 benchmark points after the L2 milestone cap). The L3 threshold of `0.6926` (which requires minimum degree `2736` at `n = 3950`) is not reached.

## Reproduce

Run from this directory. Construction requires Python 3 with NumPy (tested with Python 3.13.13 and NumPy 2.5.5). Set `TASK_DIR` to a checkout of the official `kuramoto-dense-graphs` task directory:

```sh
python3 construct.py
RSI_CHECK_WORKERS=7 python3 "$TASK_DIR/tests/check.py" submission
```

The regenerated files match the checked submission byte-for-byte with SHA-256 digests:

```text
5c9546465eb9a66cfea66e2ccb95eb3ad31d7e33383dbb89cbcb82014bbf7536  submission/graph.txt
aa547a98e068035acaec4aeff64dbb3dc5b408548736ab9d82721095903ba889  submission/theta.txt
```

`check_output.txt` records the exact checker JSON output. See `Proof.md` for the finite stability certificate and `log.md` for the parameter analysis and search diagnostics. Optional analysis scripts (`search.py`, `continuum.py`, `finite.py`, `spectral.py`) use SciPy and mpmath and are not required to construct or verify the submitted graph.
