# Prior art and positioning

Searches run during the internal review, November to 2 December 2026 (a literature check of limited scope, not a
priority claim):

- arXiv and web searches (2007-2026) for an analytic variance, limit law or fluctuation bound of the pointwise
  causal-set d'Alembertian: "causal set d'Alembertian" fluctuations; "causal set" "wave operator" variance; "smeared"
  "nonlocal d'Alembertian" fluctuations; Benincasa-Dowker curvature estimator variance; works citing Sorkin
  gr-qc/0703099 and Moradi-Yazdi-Zilhao 2025.
- Semantic Scholar title searches (rate-limited during part of the review).
- For the order-only curvature question: "curvature from causal order"; "minimax" curvature causal set; paired ranks
  curvature; order-based curvature estimators (Roy-Sinha-Surya, Glaser-Surya, Shuman, Madsen, Tian).
- The Evidence Press corpus (no earlier release on the causal-set d'Alembertian).

No work found gives an analytic variance or limit law for the pointwise smeared operator in any dimension. Sorkin
(2007, arXiv pp. 12-13) remarked that it should be possible to estimate the fluctuations analytically; Aslanbeigi,
Saravani and Sorkin (App. D) and Johnston (Sec. 6) discuss damping and leave an analytic treatment open; Moradi, Yazdi
and Zilhao decompose the fluctuations of the integrated action without evaluating them.

## What each cited work contributes

| Work | Used for | Relation to this paper |
|---|---|---|
| Sorkin (Approaches to Quantum Gravity, 2009; arXiv gr-qc/0703099) | the smeared operator (Eqs. 7, 7a), the 512-point simulations and N^{-1/2} observation (p. 12), the remark about an analytic estimate (p. 13), the crude 4D estimate (p. 19) | problem; Theorem 1 and Corollary 2(b) answer the remark in two dimensions; the exact finite law reproduces his constant-field value (1.33207 against 1.32) |
| Benincasa, Dowker (PRL 104, 2010); Dowker, Glaser (CQG 30, 2013) | curvature estimator -2B1; generalisations | the estimator whose consistency criterion is Corollary 3 |
| Aslanbeigi, Saravani, Sorkin (JHEP 2014) | App. D: thinning average; damping of fluctuations left open | the operator is their p-thinning average; the damping question is answered in 2D |
| Johnston (CQG 32, 2015); Belenchia, Benincasa, Liberati (JHEP 2015) | flat log-of-density correction to the mean (Eqs. 108-109; Eq. 2.10) | the flat case of the bias coefficient in Theorem 9(a) |
| Belenchia, Benincasa, Dowker (CQG 33, 2016) | continuum limit of the mean in 4D | context |
| Zwane (PhD thesis, Waterloo, 2017) | finite-diamond boundary term (Eq. 3.23); simulated variance | equals E B1 = 2K(T-1)e^{-T} (dictionary in Sec 4.1) |
| Moradi, Yazdi, Zilhao (CQG 42, 2025) | correlation-integral decomposition of the action's fluctuations | pointwise results do not determine the action's variance (Sec 10) |
| de Brito, Eichhorn, Pfeiffer (EPJ Plus 138, 2023) | iterated operators and higher curvature combinations | contrast with the single-operator bias |
| Boguna, Krioukov (PRD 113, 2026) | infrared order of limits for the mean; a different local order-based operator | scope (whole-past operator); alternative operator |
| Roy, Sinha, Surya (PRD 87, 2013); Glaser, Surya (PRD 88, 2013); Shuman (arXiv:2405.10574); Madsen (arXiv:2610.36695) | other routes from order to curvature (interval abundances, partial derivatives, Riemann tensor under counting hypotheses) | context; none gives a pointwise variance or a minimax rate from the order |
| Tian (SSRN 2026, DOI 10.2139/ssrn.7472426) | pointwise expected absolute error N^{-alpha/(6+2alpha)} from paired ranks in two labelled null directions at a fixed marginal-volume coordinate; sample-splitting calibration; lower bound with alternatives preserving total volume and marginals; inference from the partial order alone left open | same exponent; Theorem 12 shows the bare order with a marked tip attains it; Proposition 14 shows an unmarked target is not identifiable |
| Stone (Ann. Statist. 8, 1980) | optimal rate for derivatives, as stated in the Crossref abstract | the classical exponent of Theorem 12 |
| Massart (Ann. Probab. 18, 1990); Reeve (arXiv:2403.16651) | DKW inequality with Massart's constant (Reeve gives an open proof) | coordinate calibration in Sec 8 |
| Gnedin (ECP 13, 2008); Bai, Hwang, Liang, Tsai (EJP 6, 2001) | planar k-records; number of maxima | the layers are k-records; layer 0 is the maxima |
| Last, Penrose (PTRF 150, 2011) | Poisson chaos expansion, covariance inequalities | tools for curved diamonds and varying fields |
| Brightwell, Henson, Surya (CQG 25, 2008); Surya (CQG 29, 2012); Glaser, O'Connor, Surya (CQG 35, 2018) | 2D order models of causal-set quantum gravity | a flat sprinkling induces the labelled random 2D order; the beta = 0 measure is uniform on unlabelled orders and differs at finite N |

Stone 1980 and Massart 1990 are cited only for what their Crossref abstracts state; the DKW-Massart inequality is also
proved in Reeve 2024 (read). Sorkin page numbers refer to the arXiv version.
