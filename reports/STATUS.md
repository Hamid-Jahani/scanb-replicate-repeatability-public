# Execution status

| Phase | Status |
|---|---|
| P0 Bootstrap | Complete |
| P1 Ingest | Complete |
| P2 Protocol lock | Complete at `protocol-v1` |
| P3 QC, development and freeze | Identity QC complete. Nested development running. Freeze pending. |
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

Nested development resumed with four workers on 2026-11-28 after a ten-worker allocation failure. Follow `work/p3-develop.stdout.log` and `work/p3-develop.stderr.log`. Completed inner and outer folds have resume receipts in `work/development/`. GBT grid evaluation reuses the same-seed tree prefix, and elastic-net grid evaluation warm-starts successive penalties and checks all excluded coefficients. `scripts/run_study.ps1` waits for the first fit, performs the independently checkpointed cold refit, compares the manifest, and tags the freeze before validation scoring. It then generates the study outputs through P9. The full downstream fixture reached both PDF builds, and the unit suite passed 55 tests. The study results, figure inspection, internal review, and clean-clone verification remain pending.

GitHub backup is private and uses SSH. [Study repository](https://github.com/Hamid-Jahani/scanb-replicate-repeatability)

The external deposit passed the initial metadata gate. Comparing the development-side shared gene symbols with the deposit's official annotation left 663 symbols unmapped. The P8 decision records that compatibility evidence before any external expression download. [Mendeley Data version 4](https://data.mendeley.com/datasets/yzxtxn4nmd/4)
