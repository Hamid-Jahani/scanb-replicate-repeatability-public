# Round 1 numeric reproducibility review

I first read the compiled abstract and Results on main PDF pages 1 and 6–7, then traced their displayed study numbers to the registry and result generators. Main PDF SHA-256 `557a150b0cb7db59b6670d08a8092c84713fee78e8e2e9c2f86e5c96af93c21b`.

## Major findings

None. In order, all 18 numeric occurrences in the abstract and all 79 in Results match the rendered values from their result keys. They represent 78 distinct keys across 13 output or configuration sources. Table and figure numbers, line numbers, section numbers, and page numbers were excluded from the study-number comparison. Regenerating the registry in memory from the study tables, ingestion record, and locked configuration reproduced all 61,080 raw values, source assignments, and formatted values. Each of the 78 keys maps to the generating script. Independent recomputation from the GEO inputs is the next phase.

## Minor findings

- **R1. Label signed ERR contrasts in percentage points.** The endpoint range on main PDF page 6 prints `−2.36% to 3.13%` and says it is on the percentage scale. Those are differences between rates. Use percentage points in the text and distinguish the signed contrasts from rates in the corresponding supplement table.
- **R2. Name the threshold and sensitivity denominators with the point estimates.** Main PDF page 6 reports HER2 and Ki67 ERR changes without their intervals in the same paragraph. The earlier sentence provides the recipient cohort size, and the supplement supplies the intervals and separate donor counts. State that the sensitivity estimates retain the primary recipient cohort and point readers to the corresponding intervals or report them directly. Clarify that the negligible boundary crossed by the HER2 and Ki67 intervals is the protocol's one-percent convention.
