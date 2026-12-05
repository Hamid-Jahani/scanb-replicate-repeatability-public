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
| P9 Figures, tables and numbers | Complete. The six figures were inspected and regenerated from study results. The final registry contains 61,101 values. |
| P10 Literature | Complete. Cross-checked 55 verified records against BibTeX and audited all 25 distinct cited keys before final drafting. |
| P11 Manuscript | Complete. The results-based manuscript and supplement compiled cleanly with both reporting checklists. |
| P12 Internal review | Complete. Four independent reviews and point-by-point responses are in the review directory. Round two has no open major issues. |
| P13 Reproducibility and hand-off | Complete. See FINAL_AUDIT.md. |

## Last completed analysis note

The reciprocal identity check ran after `protocol-v1` and passed for 135 of 136 pairs. `F813` failed the reciprocal top-neighbor rule and remains in the all-pairs sensitivity set. See `results/tables/pair_qc.csv`.

The real study run completed through figure and table generation. The cold refit independently reproduced all 230 frozen model artifacts byte-for-byte before scoring 3,409 validation profiles. The six study figures were inspected at manuscript width and the reviewed manuscript and supplement compiled cleanly. The numeric review matched 18 abstract and 96 Results values to 93 distinct keys. The P13 rerun started on 2026-11-30 in a fresh checkout of the reviewed version.

A development-only fixture reproduced all 120 frozen hashes across worker counts after standardizing the serialization of numerically identical arrays. An end-to-end clean clone of a synthetic study independently reproduced 46,716 registered values and rebuilt both PDFs. The later synthetic integration rebuilt both revised PDFs after correcting ridge-path denominators, held-out bootstrap intervals, and the zero-dose identity check. It traced all 44 abstract and Results keys. The reproduction script resumes the clean clone for the reviewed commit, retries worker failures at lower concurrency, and verifies publication of `main` and the candidate tag on the private GitHub remote. The unit suite passed 74 tests.

To fit the working-storage limit, P4 now stores retained normalized inputs once per representation and reconstructs the linear attribution products from those inputs and the frozen weights. A synthetic rerun reproduced all eight P4–P5 result files exactly. Three inactive joblib temporary directories from earlier attempts were moved to `E:\scanb-run-scratch` to leave space for the study outputs.

A short processor-affinity trial during development used the existing folds and model settings. Original affinity masks were restored when available Windows commit memory dropped during the trial.

The private GitHub backup uses SSH. The reviewed commit `75416e0` and the `protocol-v1` and `models-frozen-v1` tags were verified on GitHub after the requested `G:` drive returned on 2026-11-30. [Study repository](https://github.com/Hamid-Jahani/scanb-replicate-repeatability)

The external deposit passed the initial metadata gate. Comparing the development-side shared gene symbols with the deposit's official annotation left 663 symbols unmapped. The P8 decision records that compatibility evidence before any external expression download. [Mendeley Data version 4](https://data.mendeley.com/datasets/yzxtxn4nmd/4)

## Submission package refresh (2026-12-05)

The initial code snapshot is public at Zenodo DOI 10.5281/zenodo.24854623 (version be7361a). The refreshed MIT-licensed source archive is public at DOI 10.5281/zenodo.24855355 (version 0.1.1), with source commit a3c05b90c8868e10518c7d593785034c685be2ef and a verified upload checksum. The rebuilt NAR manuscript, supplement, and cover letter are maintained in the repository for ScholarOne. Human confirmations and submission-only ScholarOne fields remain listed in reports/HUMAN_TODO.md.

Hamid Jahani's public ORCID was verified and added to the title page. Hamid confirms that this NAR manuscript is not under consideration elsewhere and has no overlapping text, data, or analyses with other work. Six potential reviewers have been identified with public institutional contacts; author conflict screening remains necessary.

At the corresponding author's instruction, the manuscript ethics wording was revised to describe the public-data secondary analysis and clarify that no participants were newly recruited, contacted, or sampled; the unsupplied secondary-analysis approval assertion and placeholder were removed. The cited source-study ethics and consent report is retained.

A separate public GitHub repository is live at https://github.com/Hamid-Jahani/scanb-replicate-repeatability-public. Its main branch contains the source and manuscript package, and GitHub attributes the project commits to Hamid Jahani. The required protocol-v1 and models-frozen-v1 tags are also present.


Submission follow-up (2026-12-05): Hamid Jahani reviewed the six suggested reviewers and confirmed they are acceptable with no conflicts. Hamid will link his verified ORCID to the ScholarOne account later. The online Data Availability, Standardization, and Reproducibility Checklist and submission portal declarations remain to be completed.
