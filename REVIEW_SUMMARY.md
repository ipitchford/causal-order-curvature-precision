# Review summary (internal, AI-assisted)

This release has had internal AI-assisted review only. It is not peer review, independent reproduction or formal
verification.

## What was done (November-December 2026)

1. A five-role Claude review panel (editor, methodology, domain, perspective, devil's advocate), run as Claude
   subagents, two at a time, with independent recomputation of the main constants (A_p, W_n, 3/16, 11/32, the bias
   moments and covariant coefficient, C_ij, 156361541/5400000, Sorkin's 1.33207).
2. An AI-assisted adversarial review of the original manuscript by Codex (model gpt-6-astra), asked for the strongest
   counterexample or gap, with no desired verdict.
3. A clean replay of every script from a fresh copy, with a negative control.
4. One revision round with extensions (a Berry-Esseen rate, the second-order variance constant, the regimes corollary,
   the multiscale cost and the Richardson proposition), a full restructure for readability, and the conversion of every
   `assert`-based check into explicit checks that also fail under `python -O`.
5. A re-review of the changes and a proof audit of new and rewritten proofs, with fresh runs of every script.
6. A Codex (gpt-6-astra) audit of the new and rewritten proofs; every finding was applied before freezing.

No reviewer, model or the lead editor found an error that invalidates a main result. All five reviewers and Codex
recomputed the main constants and they hold.

## Main objections and how they were resolved

| Objection | Resolution |
|---|---|
| "Necessary and sufficient condition for recovery of curvature" over-claimed | Now the consistency criterion of the standard estimators (Corollary 3); the text says Theorem 12 recovers curvature at every density |
| The minimax exponent is classical (Stone) and equals the paired-rank exponent of Tian | Said in the abstract, introduction, after Theorem 12 and in Sec 8; the new point is that the bare order with a marked tip attains it; Tian's text was checked against all three passages |
| Side information of Theorem 12 (whole order, marked tip, density, class constants; chart-defined class) | Put into the theorem statement and the class definition |
| The "local order estimator" uses macroscopic anchors | Renamed "order-only estimator"; nonlocality stated; local anchors listed as an open problem |
| Physical framing: fixed diamond, marked tip, 2D; whole-past operator and infrared limit not covered | Scope stated in the abstract, introduction ("What is not claimed") and Sec 10; Boguna-Krioukov described as an infrared caution and a competing local operator |
| Sorkin's "outstanding problem" overstated | Quoted as a remark with arXiv pagination |
| Mean convergence needs C^4 data (Codex counterexample phi = 1 + min(u,v)) | Regularity stated; the counterexample is in the text |
| The reference estimator fixture used a tuned bandwidth; at the theoretical bandwidth clipping dominates | Disclosed; new script `check_order_risk.py` reports RMSE 254.35 and clip fractions 0.33 and 0.58 |
| Richardson near-optimality rests on an expansion proved in outline | Proposition 13 says so; Theorem 12 does not depend on it |
| Corollary 2(b) used a large-T equivalent at fixed T (round 2) | Restated with the exact fixed-T limit c(T) and its large-T expansion; checked numerically |
| The link to 2D-order quantum models was called exact (round 2) | Corrected: sprinkling gives the labelled random 2D order; the beta = 0 measure differs at finite N |
| Cor 2(d) constant on curved diamonds; beta and Berry-Esseen stated for general fields; Remark 11 coefficients (round 2) | Restricted to flat diamonds and the constant field where proved; coefficients corrected to c^-2 and 2 log c/[c^2(1-c)] |
| Readability and notation overload | Context-first introduction; all results in one section with a practical summary; notation table; dictionary to causal-set notation; every section opens with a purpose sentence |
| Missing literature | Added Roy-Sinha-Surya, Glaser-Surya, Belenchia-Benincasa-Dowker, Brightwell-Henson-Surya, Surya 2012, Glaser-O'Connor-Surya, Shuman, Bai-Hwang-Liang-Tsai, Stone, Massart with Reeve |

## Remaining limits

Two dimensions; one fixed diamond with a marked tip; sampling noise, not quantum fluctuations; the whole-past operator,
higher dimensions and the integrated action are not covered. The order-only estimator is an asymptotic device dominated
by its clipping bound at simulated densities. Proposition 13 rests on Theorem 9(b), proved as a detailed outline. Stone
1980 and Massart 1990 are cited only for what their Crossref abstracts state.
