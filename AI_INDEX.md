# AI index: How precisely does causal order determine curvature? (v0.1.0-candidate)

Machine-oriented map of claims, evidence and limits. Human readers should start with [README.md](README.md) ("What the
problem is") and the paper [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex); Section 1 states
the problem, why it matters, what was known, what is new, what is not claimed and a roadmap; Section 2 fixes notation
with a table and a dictionary to causal-set notation; Section 3 states every result and ends with a practical summary
box; Section 9 lists the checks; Section 10 states the scope and open problems; the end matter has the data statement
and the AI-use statement). Figures: [layers.pdf](layers.pdf) (Figure 1), [anchor-strips.pdf](anchor-strips.pdf)
(Figure 2). DOI 10.5281/zenodo.24750790 (concept 10.5281/zenodo.24750789).
Status: unrefereed candidate; internal AI-assisted review (Claude review panel; Codex gpt-6-astra adversarial review and
proof audit), exact and numerical checks and clean replays only.

## Notation

Two-dimensional causal diamond with null coordinates (u, v) in [0,1]^2 increasing into the past, observation event x
(the future tip) at (0,0); metric -2 m du dv, volume V = int m. Poisson sprinkling of density rho (Palm law at x). Layer
k_y of a point y: number of sprinkled points strictly between y and x. Smearing density 0 < K <= rho, retention
fraction p = K/rho (Sorkin's epsilon), q = 1 - p; layer score f_p(r) = q^r - 2pr q^(r-1) + p^2 C(r,2) q^(r-2). Smeared
operator B phi(x) = -2K phi(x) + 4Kp sum_y f_p(k_y) phi(y) (Sorkin Eq. 7; the p-thinning average of Aslanbeigi,
Saravani and Sorkin App. D). Curvature estimator R_hat = -2 B1 (Benincasa-Dowker). T = KV (flat) or K V_0 (curved);
Q = Box - R/2; A_p = sum f_p(r)^2 = 6/[p(2-p)^5]; E_x(phi): null-trace energy of a field vanishing at x; M_s: chart
densities with c_- <= m <= c_+ and C^s norm <= Gamma.

## Claims and where they are proved

| ID | Claim | Location | Status / dependence |
|---|---|---|---|
| LAW | Conditional on N = n flat points sorted by one null coordinate, the layers are independent and uniform on {0,...,j-1}; exact characteristic function of the operator | Lemma 15 (Sec 4.1) | written proof; `check.py` enumerates every permutation of up to 7 points at p = 1, 1/2, 1/5 (agree exactly; N = 7, p = 1: mean 1/2, var 1233/140) |
| MEAN | Exact flat mean E B1 = 2K(T-1)e^{-T} (Zwane's boundary term) | Sec 4.1 | written proof; `check.py` Poisson mixture = formula |
| VAR | Var(B phi) ~ 96(2-p)^-5 phi(x)^2 (K^3/rho) log T, uniformly in 0 < p <= 1, with a Gaussian limit, flat and curved, Lipschitz fields with phi(x) != 0 | Theorem 1; Lemmas 15-17, 19-23 (Secs 4-5) | written proof; `check.py` fixed-N slopes (p = 1/2: 6.31871 vs 6.32099), A_p identity, first-chaos quadrature (3/16, 3/32, 11/32) |
| REG | Regimes: unsmeared Var ~ 96 rho^2 log(rho V); fixed K: Var = O(K^3/rho), constant field rho Var/K^3 -> c(KV) with c(T) = 3(log T + beta) + o(1); unbounded growth in V at fixed K, rho; T = n^a vanishes exactly when a < 1/3 | Corollary 2 | written proof; `check_second_order.py` fixed-T table (c(8) = 6.7996 vs 6.7994); `check_sorkin.py` SD 1.332 -> 0.326 as N doubles 512 -> 8192 at K = 4 |
| CONS | B phi -> Q phi(x) iff K^3 log T/rho -> 0 (C^4 data, phi(x) != 0); curvature estimator consistent exactly then. A criterion for these estimators, not a limit on the order | Corollary 3 | written proof |
| BE | Constant field, flat: Kolmogorov distance <= C((p/log T)^{1/2} + e^{-cT}); at p = 1 lattice lower bound c (log T)^{-1/2}; curved: e^{-cT} -> C(log T/T)^{1/3} | Proposition 4 | written proof; `check_berry_esseen.py` exact lattice law (d_K * sd about 0.26 for n = 100, 1000, 3000) |
| BETA | p -> 0, p log T -> 0, constant field: Var(B1) = 3(K^3/rho)(log T + beta + o(1)), beta = gamma + log 2 - 13/12 = 0.18702951... | Proposition 5 | written proof; `check_second_order.py` (30 digits; exact/leading ratios 1.137, 1.068, 1.043, 1.027; with beta 1.043, 1.026, 1.0026, 1.0003) |
| EXC | Fields with phi(x) = 0: variance from the null-trace energy; non-Gaussian Poisson-integral limit at fixed p (fourth cumulant > 0); third law 11/2 psi(x)^2 p log T for fields vanishing on both null rays | Theorem 6 | written proof; `check.py` slopes 3/32 and 11/32 |
| INTR | B[phi - phi(x)] estimates Box phi(x) without the log T noise | Proposition 7 | written proof |
| TIPS | Distinct events are asymptotically independent | Proposition 8 | written proof |
| BIAS | E B phi = Q phi(x) + (log T/K) C(phi,g)(x) + O(1/K), C = Box^2 phi/2 - div(R grad phi) + (R^2/4 - Box R/3) phi; full expansion (b) | Theorem 9 | (a) written proof, `check_bias.py` (continuum -2.8, coefficient -2.8667, slopes -2.745 to -2.863); (b) proof given as a detailed outline |
| CROSS | Cross-scale covariance C_ij = 96 (r_i r_j)^4/(r_i + r_j)^5; Gaussian vector limit | Theorem 10 | written proof |
| COST | Three-scale correction (1, -4, 4) at (1/4, 1/2, 1): w^T C w = 156361541/5400000 = 28.96, 9.65 times single scale; geometric-ratio multipliers 7.21, 11.57, 44.21 | Remark 11 | exact arithmetic: `check_multiscale.py` |
| MINIMAX | Given the whole order, marked tip, rho and class constants: minimax squared error for R(x) over M_s (s > 2) is of order rho^{-(s-2)/(s+1)} (absolute loss rho^{-(s-2)/(2s+2)}); lower bound holds even with coordinates | Theorem 12 (Sec 8) | written proof (two-point lower bound; two-anchor order-only estimator with sample splitting, DKW-Massart calibration, kernel derivatives, clipping). `order_curvature.py`, `check_anchor_ranks.py` test the rank-extraction rule (120 rank pairs; 5,328 integer ranks; relabelling invariance), not accuracy |
| RICH | Extrapolated smeared operators P(S)Q_K attain the minimax rate up to logarithms for s = 2j + 2 | Proposition 13 | written proof resting on Theorem 9(b) (detailed outline); Theorem 12 does not depend on it |
| UNMARK | An unmarked target at labelled quantiles (r, t), r != t, is not identifiable from the unlabelled order | Proposition 14 | written proof |
| RISK | At simulated densities the order-only estimator is dominated by its clipping bound: rho = 800, 24 runs, RMSE 254.35, clip fraction 0.33; rho = 3200, 12 runs, median 440.00, clip fraction 0.58 | Sec 9 | `check_order_risk.py` (descriptive) |

## Evidence

- [code/check.py](code/check.py) -> [results/check.txt](results/check.txt): exact enumeration, fixed-N variance slopes, Poisson-mixture mean, first-chaos quadrature.
- [code/check_bias.py](code/check_bias.py) -> [results/check_bias.txt](results/check_bias.txt): curved finite-density mean and log-bias coefficient.
- [code/check_sorkin.py](code/check_sorkin.py) -> [results/check_sorkin.txt](results/check_sorkin.txt): Sorkin's 512-point benchmark (exact SD 1.33207 against his simulated 1.32) and the decay at fixed K.
- [code/check_second_order.py](code/check_second_order.py) -> [results/check_second_order.txt](results/check_second_order.txt): beta to 30 digits, exact Poisson-mixture variances, c(T).
- [code/check_berry_esseen.py](code/check_berry_esseen.py) -> [results/check_berry_esseen.txt](results/check_berry_esseen.txt): exact lattice law at p = 1; Kolmogorov distances.
- [code/check_multiscale.py](code/check_multiscale.py) -> [results/check_multiscale.txt](results/check_multiscale.txt): 156361541/5400000 and the multiscale table.
- [code/order_curvature.py](code/order_curvature.py) -> [results/order_curvature.txt](results/order_curvature.txt); [code/check_anchor_ranks.py](code/check_anchor_ranks.py) -> [results/check_anchor_ranks.txt](results/check_anchor_ranks.txt); [code/check_order_risk.py](code/check_order_risk.py) -> [results/check_order_risk.txt](results/check_order_risk.txt): reference order-only estimator, rank extraction, finite-density behaviour.
- [code/make_figure.py](code/make_figure.py), [code/make_strips.py](code/make_strips.py): the two figures. [results/interpreter.txt](results/interpreter.txt) and [requirements.txt](requirements.txt): interpreter and pins.
- [tools/compare_outputs.py](tools/compare_outputs.py): comparison policy; [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt): release replay; [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md): internal review; [PRIOR_ART.md](PRIOR_ART.md) and [RESEARCH_GATES.json](RESEARCH_GATES.json): positioning, sources and limitation records; [refs.bib](refs.bib): bibliography.

## Credit and limits

- Credit: Sorkin (the smeared operator, the 512-point benchmark, the remark that the fluctuations should be estimable
  analytically); Benincasa and Dowker, Dowker and Glaser (curvature estimator); Aslanbeigi, Saravani and Sorkin App. D
  (thinning prescription; open damping question); Johnston and Belenchia, Benincasa and Liberati (flat logarithmic
  term); Zwane (boundary term); Gnedin (k-records); Last and Penrose (chaos expansion); Boguna and Krioukov (infrared
  order of limits; a local operator); Stone 1980 (classical exponent); Tian 2026 (the same exponent from paired ranks in
  two labelled null directions).
- Scope: two dimensions; one fixed diamond with a marked tip; sampling noise on a fixed background, not quantum
  fluctuations. Nothing is claimed about the operator over an unbounded past (pointwise variance unbounded in 2D),
  higher dimensions or the integrated action. The chart-density class M_s is not diffeomorphism invariant.
- The rate-optimal order-only estimator is an asymptotic device with macroscopic anchors; at simulated densities its
  output is set mainly by its clipping bound. Proposition 13 rests on Theorem 9(b), proved as a detailed outline.
- Open: four-dimensional variance; whole-past operator with an infrared cutoff and the integrated action; fields
  vanishing on both rays at fixed p; local anchors and adaptation; a lower bound for every single-scale smearing.
- Universal statements rest on the written proofs; programs check exact finite laws, constants and implementations. No
  human referee, independent reproduction or proof-assistant formalisation. Literature search of limited scope.

## Replay and records

Commands in [README.md](README.md). CI: [.github/workflows/replay.yml](.github/workflows/replay.yml). Hashes:
[MANIFEST.sha256](MANIFEST.sha256). Licences: [LICENSE.md](LICENSE.md); citation: [CITATION.cff](CITATION.cff).
