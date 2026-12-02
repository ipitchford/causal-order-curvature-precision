# Replay receipt (release 0.1.0-candidate, 2 December 2026)

Replayed by the Evidence Press publication agent from a fresh copy of the approved candidate (before the DOI line was
added to the title page; code and results are byte-identical to the shipped files), working directory = package root, on
one CPU of a macOS arm64 host. Environment and comparison policy: `ENVIRONMENT.txt`.
Interpreter printed inside the run: CPython 3.12.11 (uv-managed); numpy 2.3.5, scipy 1.17.0, mpmath 1.3.0, matplotlib 3.10.8.

| Run (`python3 -I -B -O code/...`) | Exit | Comparison with `results/` |
|---|---|---|
| `check.py` | 0 | byte-identical (p = 1, 1/2, 1/5 enumerations agree exactly; at N = 7, p = 1: mean 1/2, var 1233/140) |
| `check_bias.py` | 0 | byte-identical (continuum -2.8, log coefficient -2.8667; slopes -2.745 to -2.863) |
| `check_sorkin.py` | 0 | byte-identical (SD 1.332070200 at N = 512, p = 1/64) |
| `check_second_order.py` | 0 | byte-identical (beta = 0.18702951212814483669...; ALL CHECKS PASSED) |
| `check_berry_esseen.py` | 0 | byte-identical (ALL CHECKS PASSED) |
| `check_multiscale.py` | 0 | byte-identical (156361541/5400000; ALL CHECKS PASSED) |
| `order_curvature.py` | 0 | byte-identical (120 rank pairs; relabelling identical) |
| `check_anchor_ranks.py` | 0 | byte-identical (5328 integer ranks) |
| `check_order_risk.py` | 0 | byte-identical (rho 800: RMSE 254.35, clip fraction 0.33; rho 3200: median 440.00, clip fraction 0.58) |

Negative controls (copies of the programs, each with one exact change; run under `-O`):

| Change | Result |
|---|---|
| `check_multiscale.py`: expected `Fraction(156361541, 5400000)` -> `Fraction(156361542, 5400000)` | exit 1, `CHECK FAILED: w^T C w exact value` |
| `check_second_order.py`: closed form `gamma + log 2 - 13/12` -> `gamma + log 2 - 12/12` | exit 1, `CHECK FAILED: beta closed form` |
| `check.py`: `6H_n - 27/4` -> `6H_n - 26/4` | exit 1, `CHECK FAILED: variance == 6*sum(...)-Fraction(27,4)` |
| `tools/compare_outputs.py`: a changed exact rational in `check.txt`; a changed digit of the 30-digit beta (CI) | exit 1, `COMPARISON FAILED` |

The comparison policy is byte-for-byte first, with the declared float tolerances of `ENVIRONMENT.txt` only if a platform
prints a floating-point value differently; each negative control is an exact change larger than those tolerances.
Figures were not regenerated; the shipped figures are the approved ones. This is a producer replay, not independent
reproduction.
