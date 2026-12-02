# How precisely does causal order determine curvature?

Exact pointwise fluctuations of the causal-set wave operator, and optimal curvature estimation at a marked event of a two-dimensional causal diamond. Author: Anonymous. Text CC0-1.0; code MIT.

DOI: [10.5281/zenodo.24750790](https://doi.org/10.5281/zenodo.24750790) (this version, 0.1.0-candidate; all versions:
[10.5281/zenodo.24750789](https://doi.org/10.5281/zenodo.24750789)). Code: https://github.com/ipitchford/causal-order-curvature-precision.

## What the problem is

Causal-set theory replaces spacetime by a random discrete set of events that records only which events can influence which others. To compare such a set with a smooth spacetime, points are scattered at random ("sprinkled") with density rho. A standard tool, the causal-set wave operator, counts points in successive layers below an event and forms a signed sum. On average it reproduces the continuum wave operator, and applied to a constant it estimates the scalar curvature. On a single random causal set, however, its value fluctuates. In 2007 Sorkin remarked that these fluctuations should be computable analytically. This paper computes them, in two spacetime dimensions, at a fixed event of a fixed causal diamond.

## What is new

- **The size of the noise.** With smearing density K and p = K/rho, the variance of the operator is 96 (2 - p)^-5 phi(x)^2 (K^3/rho) log(KV), with a Gaussian limit, for every 0 < p <= 1. Without smearing the noise grows like rho (log rho V)^(1/2). At a fixed smearing scale it decays like rho^(-1/2), as Sorkin observed in simulations.
- **When the standard curvature estimator works.** It converges exactly when K^3 log(KV)/rho tends to zero.
- **Refinements.** A rate for the Gaussian approximation that cannot be improved without smearing. An explicit second-order term, gamma + log 2 - 13/12 = 0.187. Separate laws for fields that vanish at the event, one of which is not Gaussian. The curved-space bias. The noise cost of bias correction across smearing scales (about 9.65 times the variance for the standard three-scale correction).
- **How much noise is intrinsic to the data.** Suppose the observer has the whole order of the diamond, the marked event and the density. Then the best possible worst-case error for the curvature is of order rho^(-(s-2)/(s+1)) over C^s densities, the same as if every point's coordinates were known. An estimator built from two auxiliary events attains this rate.

## Limits

These are results for one fixed diamond with a marked tip in two dimensions. They concern sampling noise on a fixed background, not quantum fluctuations of the metric. They do not cover the operator summed over an unbounded past, higher dimensions, or the integrated causal-set action. The rate-optimal order-only estimator is an asymptotic device: at the densities checked it is dominated by its clipping bound. The paper has not been peer reviewed. It was developed with AI assistance.

## Files

- `manuscript.pdf`, `manuscript.tex` (with figures `layers.pdf`, `anchor-strips.pdf`).
- `code/`: check scripts. Each exits non-zero if a check fails, including under `python -O`.
- `results/`: archived standard output of each script and the interpreter versions (`interpreter.txt`).
- Records: `AI_INDEX.md` (machine-oriented map of claims and evidence), `REVIEW_SUMMARY.md` (internal review),
  `PRIOR_ART.md` and `RESEARCH_GATES.json` (positioning and searches), `REPLAY_RECEIPT.md` and `ENVIRONMENT.txt` (release
  replay and comparison policy), `refs.bib`, `CITATION.cff`, `LICENSE.md`, `MANIFEST.sha256`; CI in `.github/workflows/replay.yml`.

## Reproduce

From this folder, with Python 3.12 and the versions in `requirements.txt`:

    W() { uv run --python 3.12 --with numpy==2.3.5 --with scipy==1.17.0 --with mpmath==1.3.0 --with matplotlib==3.10.8 python3 -I -B -O "$@"; }
    W code/check.py               # exact enumeration, variance slopes, projections (results/check.txt)
    W code/check_bias.py          # curved finite-density mean and log-bias coefficient
    W code/check_sorkin.py        # Sorkin's 512-point benchmark, exact fixed-N law
    W code/check_second_order.py  # beta = gamma + log 2 - 13/12; exact Poisson-mixture variances; c(T)
    W code/check_berry_esseen.py  # exact lattice law at p = 1; Kolmogorov distances
    W code/check_multiscale.py    # 156361541/5400000 and the cost of three-scale correction
    W code/order_curvature.py     # reference order-only estimator: rank-extraction and relabelling checks
    W code/check_anchor_ranks.py  # strip ranks against hidden coordinates
    W code/check_order_risk.py    # finite-density behaviour of the order-only estimator (about 30 s)

Exact and high-precision outputs should match the archived files exactly. Quadrature diagnostics (differences of order 1e-12 and the last digits of the bias slopes) may differ across platforms and library versions. `make_figure.py` and `make_strips.py` regenerate the two figures next to the scripts.

Comparison policy (also in CI, `ENVIRONMENT.txt` and `REPLAY_RECEIPT.md`): regenerated outputs are compared with
`results/` by `tools/compare_outputs.py`, byte for byte first. Otherwise every token that is not a decimal
floating-point number (integers, exact rationals, labels, verdict lines and the 30-digit constants) must be identical, and
a printed float may differ by one unit in its last printed place or by 1e-9 relative; for the two deterministic-quadrature
outputs (`check.txt`, `check_bias.txt`) the declared relative tolerance is 1e-5 (absolute 1e-10 near zero). No output
prints interpreter, environment or timing fields (`results/interpreter.txt` records the interpreter and is not
compared). The macOS release replay matched every output byte for byte.
