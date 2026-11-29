# Execution status

| Phase | Status |
|---|---|
| P0 Bootstrap | Complete |
| P1 Ingest | Complete |
| P2 Protocol lock | Complete at `protocol-v1` |
| P3 QC, development and freeze | Complete. Frozen hashes reproduced in a cold refit. |
| P4 Score and attribute | Complete. Model hashes, determinism, and attribution checks passed. |
| P5 Reliability | Complete. Primary, secondary, and sensitivity outputs generated. |
| P6 Comparisons and sources | Complete. Model contrasts, training refits, and context analyses generated. |
| P7 Noise structure | Complete. Noise generators, validation, dose response, and difference bank generated. |
| P8 External confirmation | Complete. See the external-confirmation decision and annotation evidence. |
| P9 Figures, tables and numbers | Figures, tables, and numbers generated. Visual inspection of the six PNG files pending. |
| P10 Literature | Prepared 55 verified records and checked all 25 draft citation keys. Final audit follows figure generation. |
| P11 Manuscript | Draft and checklists compiled with a synthetic fixture. Study PDFs await real results. |
| P12 Internal review | Pending |
| P13 Reproducibility and hand-off | Pending |

## Next action

The reciprocal identity check ran after `protocol-v1` and passed for 135 of 136 pairs. `F813` failed the reciprocal top-neighbor rule and remains in the all-pairs sensitivity set. See `results/tables/pair_qc.csv`.

Development-side benchmarks on 2026-11-28 supported restarting the full nested fit with initialized SAGA and explicit optimality checks. The partial checkpoints from the earlier implementation are retained separately. Follow `work/study-runner.stdout.log`, `work/study-runner.stderr.log`, and `work/develop-workers*.log`. The independent cold-refit cache contains two NHG and two ER gradient-boosted tree bundles fitted with development-only inputs. Both independently fitted ER model files and all 102 ER fold records matched the main-run files byte-for-byte before copying. After the main development run, the runner completes the independent fit, compares the manifest, tags the freeze, and generates study figures and inspection PDFs after validation scoring. Figure inspection, internal review, and clean-clone verification require the study outputs.

A development-only fixture reproduced all 120 frozen hashes across worker counts after standardizing the serialization of numerically identical arrays. An end-to-end clean clone of a synthetic study independently reproduced 46,716 registered values and rebuilt both PDFs. The later synthetic integration rebuilt both revised PDFs after correcting ridge-path denominators, held-out bootstrap intervals, and the zero-dose identity check. It traced all 44 abstract and Results keys. The reproduction script resumes the clean clone for the reviewed commit, retries worker failures at lower concurrency, and verifies publication of `main` and the candidate tag on the private GitHub remote. The unit suite passed 74 tests.

To fit the working-storage limit, P4 now stores retained normalized inputs once per representation and reconstructs the linear attribution products from those inputs and the frozen weights. A synthetic rerun reproduced all eight P4–P5 result files exactly. Three inactive joblib temporary directories from earlier attempts were moved to `E:\scanb-run-scratch` to leave space for the study outputs.

A short processor-affinity trial on the active development workers used the existing folds and model settings. Original affinity masks were restored when available Windows commit memory dropped during the trial. Both fits remained active.

GitHub backup is private and uses SSH. The last verified remote commit is `b7fc977`. Newer commits are saved locally while the requested `G:` drive is unavailable. [Study repository](https://github.com/Hamid-Jahani/scanb-replicate-repeatability)

The external deposit passed the initial metadata gate. Comparing the development-side shared gene symbols with the deposit's official annotation left 663 symbols unmapped. The P8 decision records that compatibility evidence before any external expression download. [Mendeley Data version 4](https://data.mendeley.com/datasets/yzxtxn4nmd/4)
