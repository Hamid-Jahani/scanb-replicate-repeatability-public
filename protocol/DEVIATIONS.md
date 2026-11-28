# Protocol deviations

## 2026-11-28 — Score clipping and additive contributions

The plan specifies clipped log-odds for scores and additive feature contributions on the log-odds scale. When a raw model margin lies outside the clipping bounds, a fixed intercept plus the planned contributions equals the raw margin. Clipping can break that equality.

The score-stage check compares attribution sums with raw margins and records the number of clipped scores for each model bundle. Decision and repeatability estimands use the prespecified clipped scores. Attribution noise shares and the corresponding variance-ratio test use raw margins to preserve the additive decomposition. The effect of clipping will be documented from `results/tables/score_checks.csv` after scoring.

## 2026-11-28 — SAGA initialization and convergence verification

Development-only timing checks showed that initializing the SAGA memory near the elastic-net logistic optimum substantially shortened the full grid fit. They also showed that an earlier coefficient-change stopping rule sometimes returned visibly different margins at weak penalties. The numerical implementation now initializes SAGA from the training-fold dual problem and checks the complete penalized-gradient and intercept conditions after fitting. The original initialization, iteration escalation, and tolerance fallback remain available when the initialized fit fails its certificate. The model family, objective, hyperparameters, labels, folds, and seed assignments remain as specified. The initial partial development checkpoints use a different implementation hash and are excluded from the restarted fit. The separate cold refit will use the same implementation as the restarted fit. No validation scores existed when this choice was made.
