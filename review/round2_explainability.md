# P12 round 2 · Explainability review

Open major issues: 0

Reviewed the rebuilt 21-page main PDF compiled at 02:34:41 and the 202-page supplement compiled at 02:34:49 on 30 November 2026, Tehran time. The page references below are to the rebuilt PDFs.

## Round-one findings

### E1 · Resolved

Main pp. 1, 7–9. Supplement pp. 152–153.

The Abstract and Key Points report a paired advantage for the negative controls. The Results give the ER random-weight contrast of 0.800 (0.700–0.800) and fitted ridge contrast of 0.500 (0.500–0.600), each in 135 pairs. Both estimates match the supplement. The Results call the between-model comparisons descriptive. The Discussion explains that a paired advantage can arise without endpoint-specific fitted weights and limits the interpretation to explanation consistency.

### E2 · Substantive concern addressed

Main pp. 5, 7–8 and 17. Supplement p. 3.

The Methods specify the nearest frozen score within predicted class, allow reuse, identify the cohort-order tie rule, and state that any within-class distance is eligible. They identify the exact-tie issue for kTSP vote fractions and point readers to the comparator identifiers and score distances in the match table. The Discussion explicitly qualifies the reference by comparator reuse and residual tumor differences. Aggregate distance and reuse summaries would be useful as a minor enhancement. The stated eligibility and estimand support the descriptive claim in the current PDFs.

### E3 · Resolved

Main p. 4. Supplement pp. 2–3.

The Methods specify the linear intercept, the expected-margin tree bias, the clipping bounds, the additive raw-margin identity, and the separate kTSP vote scale. The supplement reports zero clipped evaluations among 17,045 evaluations in each of the primary R-rank ridge and GBT families. The largest absolute residuals, 5.33e-15 for ridge and 4.04e-06 for GBT, are below their stated tolerances. The diagnostic denominators are identified as profile-by-endpoint evaluations.

### E4 · Resolved

Main p. 4. Supplement pp. 151 and 154.

The Methods state that zero padding and deterministic ordering made the single-gene leading lists identical. The explanation tables carry the same caution beside the displayed results. The ER single-gene row illustrates the point with a median overlap of 1.000 for both replicate and matched comparisons.

### E5 · Resolved

Main pp. 1, 5, 8 and 17–18. Supplement p. 199.

The Abstract identifies raw margin-change variance explicitly. The Methods give the signed covariance share, and the Discussion explains that flooring, representation and modeling can induce contribution dependence even after independent input perturbation. The interpretation is specific to the G2 comparison after those transformations. The Figure 5 caption identifies the selected gene shares as signed descriptive summaries with pointwise intervals. The Figure 6 caption distinguishes the paired bootstrap intervals from the simulated null limits.

## Disposition

The revised PDFs retain the separate attribution and rule estimands, the model-specific matched references and the cross-task control results. The remaining matching diagnostic is a minor reporting opportunity.
