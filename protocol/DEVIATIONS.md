# Protocol deviations

## 2026-11-28 — Score clipping and additive contributions

The plan specifies clipped log-odds for scores and additive feature contributions on the log-odds scale. When a raw model margin lies outside the clipping bounds, a fixed intercept plus the planned contributions equals the raw margin. Clipping can break that equality.

The score-stage check compares attribution sums with raw margins and records the number of clipped scores for each model bundle. Decision and repeatability estimands use the prespecified clipped scores. Attribution noise shares and the corresponding variance-ratio test use raw margins to preserve the additive decomposition. The effect of clipping will be documented from `results/tables/score_checks.csv` after scoring.
