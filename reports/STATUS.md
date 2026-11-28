# Execution status

| Phase | Status |
|---|---|
| P0 Bootstrap | Complete |
| P1 Ingest | Complete |
| P2 Protocol lock | Complete at `protocol-v1` |
| P3 QC, development and freeze | Identity QC complete. Nested development running. Freeze pending. |
| P4 Score and attribute | Pending |
| P5 Reliability | Pending |
| P6 Comparisons and sources | Pending |
| P7 Noise structure | Pending |
| P8 External confirmation | Go on metadata gate. Execution follows P7. |
| P9 Figures, tables and numbers | Pending |
| P10 Literature | Pending |
| P11 Manuscript | Pending |
| P12 Internal review | Pending |
| P13 Reproducibility and hand-off | Pending |

## Next action

The reciprocal identity check ran after `protocol-v1` and passed for 135 of 136 pairs. `F813` failed the reciprocal top-neighbor rule and remains in the all-pairs sensitivity set. See `results/tables/pair_qc.csv`.

Nested development restarted on 2026-11-28. Follow `work/p3-develop.stdout.log` and `work/p3-develop.stderr.log`. Completed inner and outer folds have resume receipts in `work/development/`. GBT grid evaluation reuses the same-seed tree prefix, and elastic-net grid evaluation warm-starts successive penalties and checks all excluded coefficients. After development finishes, verify cold-refit hashes, run `freeze`, and commit and tag the frozen manifest before validation scoring. The 37-test run passed, including stage guards, synthetic refits, attribution checks, and scoring helpers. The scoring implementation is prepared and has only run on test inputs.

GitHub backup is private and uses SSH. [Study repository](https://github.com/Hamid-Jahani/scanb-replicate-repeatability)

The external deposit passed metadata-only scouting. [Mendeley Data version 4](https://data.mendeley.com/datasets/yzxtxn4nmd/4)
