# Execution status

| Phase | Status |
|---|---|
| P0 Bootstrap | Complete |
| P1 Ingest | Complete |
| P2 Protocol lock | Complete at `protocol-v1` |
| P3 QC, development and freeze | Identity QC complete. Nested fitting resumed from saved folds with four workers after an eight-worker run aborted. |
| P4 Score and attribute | Code tested on fixtures. Waiting for model freeze. |
| P5 Reliability | Code tested on fixtures. Waiting for frozen scores. |
| P6 Comparisons and sources | Code tested on fixtures. Waiting for reliability results. |
| P7 Noise structure | Code tested on fixtures. Waiting for P6 results. |
| P8 External confirmation | Metadata compatibility check is prepared. Decision follows P7. |
| P9 Figures, tables and numbers | Completed a synthetic fixture render. Waiting for study results. |
| P10 Literature | Prepared 55 verified records and checked all 25 draft citation keys. Final audit follows figure generation. |
| P11 Manuscript | Draft and checklists compiled with a synthetic fixture. Study PDFs await real results. |
| P12 Internal review | Pending |
| P13 Reproducibility and hand-off | Pending |

## Next action

The reciprocal identity check ran after `protocol-v1` and passed for 135 of 136 pairs. `F813` failed the reciprocal top-neighbor rule and remains in the all-pairs sensitivity set. See `results/tables/pair_qc.csv`.

Development-side benchmarks on 2026-11-28 supported restarting the full nested fit with initialized SAGA and explicit optimality checks. The partial checkpoints from the earlier implementation are retained separately. Follow `work/study-runner.stdout.log`, `work/study-runner.stderr.log`, and `work/develop-workers*.log`. The runner performs the independently checkpointed cold refit, compares the manifest, tags the freeze, and generates study figures and inspection PDFs after validation scoring. Figure inspection, internal review, and clean-clone verification require the study outputs. A development-only fixture reproduced all 120 frozen hashes across worker counts after standardizing how numerically identical arrays are serialized. An end-to-end clean clone of a synthetic study independently reproduced 46,716 registered values and rebuilt both PDFs, including the paired bootstrap intervals for variance ratios. The unit suite passed 63 tests.

GitHub backup is private and uses SSH. [Study repository](https://github.com/Hamid-Jahani/scanb-replicate-repeatability)

The external deposit passed the initial metadata gate. Comparing the development-side shared gene symbols with the deposit's official annotation left 663 symbols unmapped. The P8 decision records that compatibility evidence before any external expression download. [Mendeley Data version 4](https://data.mendeley.com/datasets/yzxtxn4nmd/4)
