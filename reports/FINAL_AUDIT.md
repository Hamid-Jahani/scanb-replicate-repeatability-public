# Final reproducibility audit

Protocol commit `cb74bd5fac1570325abfc65e928d64901883a5df` and model freeze `bd7fd12b917dd8d5a41f324a0f807a4288fd4bdf` preceded their respective validation steps.

A fresh clone of `75416e007df454128d7a0fefaad80fbeeea1afcc` reproduced 61,101 registered values and rebuilt both PDFs. Integer values matched exactly and floating-point values matched within a relative tolerance of 1e-6. The numeric source maps matched. The two numeric manifests were byte-for-byte identical. The clean run also regenerated the matching external gate receipt from the public annotation.

The compiled study remains a draft until the author decisions in HUMAN_TODO.md are complete.

| Claim | Quantity | Numeric keys and values | Result source | Script | Location |
|---|---|---|---|---|---|
| C1 | Decisions and continuous scores | `ridge_sigma_w_over_sd_t_min` = 0.02290846, `ridge_sigma_w_over_sd_t_max` = 0.046420787 | reliability.csv | `src/scanb/reliability.py` | Figures 2–3 and Table 2 |
| C2 | Cohort reclassification and gray zone | `ridge_err_min` = 0.0029300066, `ridge_err_max` = 0.012255591 | reliability.csv | `src/scanb/reliability.py` | Figure 3 and Table 3 |
| C3 | Model and representation contrasts | `model_contrast_sigma_w_over_sd_t_min` = -0.079744483, `model_contrast_sigma_w_over_sd_t_max` = 0.10636163 | model_contrasts.csv | `src/scanb/compare.py` | Figure 4 and Table 2 |
| C4 | Explanations and matched comparison | `ridge_paired_contrast_top_10_overlap_min` = 0.5, `ridge_paired_contrast_top_10_overlap_max` = 0.6 | explanation_reliability.csv | `src/scanb/reliability.py` | Figure 5 |
| C5 | Noise structure and held-out prediction | `g3_coverage_min` = 0.94852941, `g3_coverage_max` = 0.95588235 | noise_coverage.csv | `src/scanb/noise.py` | Figure 6 and extended noise tables |
| C6 | Training-sample variability and discordance | `refit_ratio_min` = 23.94901, `refit_ratio_max` = 57.572772 | training_refits.csv | `src/scanb/controls.py` | Figure 6 and Table 3 |

## Numbers in the abstract and Results

| Registry key | Value | Manuscript section | Result source | Script |
|---|---:|---|---|---|
| `development_n` | 405 | Abstract | `work/ingest.json` | `src/scanb/io_geo.py` |
| `discordance_convention` | 0.2 | Results | `config/analysis.yaml` | `src/scanb/tables.py` |
| `discordance_discordant_flip_above_max` | 0.1837708830548926 | Results | `discordance.csv` | `src/scanb/controls.py` |
| `discordance_discordant_flip_above_min` | 0.0571428571428571 | Results | `discordance.csv` | `src/scanb/controls.py` |
| `discordance_discordant_occupancy_max` | 0.1813842482100239 | Results | `discordance.csv` | `src/scanb/controls.py` |
| `discordance_discordant_occupancy_min` | 0.0530612244897959 | Results | `discordance.csv` | `src/scanb/controls.py` |
| `g3_coverage_max` | 0.9558823529411764 | Abstract, Results | `noise_coverage.csv` | `src/scanb/noise.py` |
| `g3_coverage_min` | 0.9485294117647058 | Abstract, Results | `noise_coverage.csv` | `src/scanb/noise.py` |
| `g3_coverage_nominal` | 95 | Abstract, Results | `config/analysis.yaml` | `src/scanb/tables.py` |
| `model_contrast_err_max` | 0.0312830980380036 | Results | `model_contrasts.csv` | `src/scanb/compare.py` |
| `model_contrast_err_min` | -0.023598551696148 | Results | `model_contrasts.csv` | `src/scanb/compare.py` |
| `model_contrast_sigma_w_over_sd_t_max` | 0.1063616336962451 | Results | `model_contrasts.csv` | `src/scanb/compare.py` |
| `model_contrast_sigma_w_over_sd_t_min` | -0.0797444830536786 | Results | `model_contrasts.csv` | `src/scanb/compare.py` |
| `pairs_mixed_n` | 1 | Results | `pair_qc.csv` | `src/scanb/qc.py` |
| `pairs_mixed_qc_n` | 1 | Results | `pair_qc.csv` | `src/scanb/qc.py` |
| `pairs_new_library_n` | 99 | Results | `pair_qc.csv` | `src/scanb/qc.py` |
| `pairs_new_library_qc_n` | 98 | Results | `pair_qc.csv` | `src/scanb/qc.py` |
| `pairs_qc_n` | 135 | Abstract, Results | `pair_qc.csv` | `src/scanb/qc.py` |
| `pairs_resequenced_n` | 36 | Results | `pair_qc.csv` | `src/scanb/qc.py` |
| `pairs_resequenced_qc_n` | 36 | Results | `pair_qc.csv` | `src/scanb/qc.py` |
| `pairs_total_n` | 136 | Abstract, Results | `pair_qc.csv` | `src/scanb/qc.py` |
| `refit_ratio_max` | 57.57277210606991 | Results | `training_refits.csv` | `src/scanb/controls.py` |
| `refit_ratio_min` | 23.94900994122713 | Results | `training_refits.csv` | `src/scanb/controls.py` |
| `ridge_err_max` | 0.0122555907024945 | Abstract, Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_err_min` | 0.0029300065851953 | Abstract, Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_gray_zone_occupancy_max` | 0.0516345860067216 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_gray_zone_occupancy_min` | 0.0137488542621448 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_icc_pop_max` | 0.9994752024664192 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_icc_pop_min` | 0.9978451105106116 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_matched_top_10_overlap_max` | 0.3 | Abstract, Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `ridge_matched_top_10_overlap_min` | 0.2 | Abstract, Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `ridge_n_flips_max` | 3 | Abstract, Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_n_flips_min` | 0 | Abstract | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_paired_contrast_cosine_max` | 0.7413430935663476 | Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `ridge_paired_contrast_cosine_min` | 0.6586970907221179 | Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `ridge_paired_contrast_top_10_overlap_max` | 0.6000000000000001 | Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `ridge_paired_contrast_top_10_overlap_min` | 0.5 | Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `ridge_q95_abs_d_max` | 0.2971414954688309 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_q95_abs_d_min` | 0.1670027188668934 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_replicate_top_10_overlap_max` | 0.9 | Abstract, Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `ridge_replicate_top_10_overlap_min` | 0.8 | Abstract, Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `ridge_sigma_w_over_sd_t_max` | 0.0464207872551556 | Abstract, Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_sigma_w_over_sd_t_min` | 0.0229084598692478 | Abstract, Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_tail_index_max` | 0.8944621797798306 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `ridge_tail_index_min` | 0.7268449174831257 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `sup_accuracy_514_estimate` | 0.5093715545755237 | Results | `accuracy.csv` | `src/scanb/reliability.py` |
| `sup_accuracy_514_estimate_lower` | 0.4762954796030871 | Results | `accuracy.csv` | `src/scanb/reliability.py` |
| `sup_accuracy_514_estimate_upper` | 0.5425655455541292 | Results | `accuracy.csv` | `src/scanb/reliability.py` |
| `sup_dose_response_40_estimate` | 0.0150518497575604 | Results | `dose_response.csv` | `src/scanb/noise.py` |
| `sup_dose_response_44_estimate` | 0.0467236499716172 | Results | `dose_response.csv` | `src/scanb/noise.py` |
| `sup_explanation_reliability_128_estimate` | 0.5 | Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `sup_explanation_reliability_128_estimate_lower` | 0.5 | Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `sup_explanation_reliability_128_estimate_upper` | 0.6000000000000001 | Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `sup_explanation_reliability_80_estimate` | 0.8 | Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `sup_explanation_reliability_80_estimate_lower` | 0.7000000000000001 | Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `sup_explanation_reliability_80_estimate_upper` | 0.8 | Results | `explanation_reliability.csv` | `src/scanb/reliability.py` |
| `sup_noise_coverage_824_estimate` | 0.6565656565656566 | Results | `noise_coverage.csv` | `src/scanb/noise.py` |
| `sup_noise_coverage_824_estimate_lower` | 0.5656565656565656 | Results | `noise_coverage.csv` | `src/scanb/noise.py` |
| `sup_noise_coverage_824_estimate_upper` | 0.7474747474747475 | Results | `noise_coverage.csv` | `src/scanb/noise.py` |
| `sup_noise_coverage_824_n` | 99 | Results | `noise_coverage.csv` | `src/scanb/noise.py` |
| `sup_noise_coverage_920_estimate` | 0.8585858585858586 | Results | `noise_coverage.csv` | `src/scanb/noise.py` |
| `sup_noise_coverage_920_estimate_lower` | 0.7878787878787878 | Results | `noise_coverage.csv` | `src/scanb/noise.py` |
| `sup_noise_coverage_920_estimate_upper` | 0.9191919191919192 | Results | `noise_coverage.csv` | `src/scanb/noise.py` |
| `sup_reader_context_57_estimate` | 0.0514705882352941 | Results | `reader_context.csv` | `src/scanb/controls.py` |
| `sup_reader_context_57_estimate_lower` | 0.0209414767259228 | Results | `reader_context.csv` | `src/scanb/controls.py` |
| `sup_reader_context_57_estimate_upper` | 0.1031734146021663 | Results | `reader_context.csv` | `src/scanb/controls.py` |
| `sup_reader_context_57_n` | 136 | Results | `reader_context.csv` | `src/scanb/controls.py` |
| `sup_training_refits_47_estimate` | 9.983035765538068 | Results | `training_refits.csv` | `src/scanb/controls.py` |
| `sup_training_refits_7_estimate` | 3.041506220293877 | Results | `training_refits.csv` | `src/scanb/controls.py` |
| `sup_variance_ratio_0_estimate` | 5.27948453522311 | Results | `variance_ratio.csv` | `src/scanb/noise.py` |
| `sup_variance_ratio_2_estimate` | 2.158413517538149 | Results | `variance_ratio.csv` | `src/scanb/noise.py` |
| `supplement_her2_ridge_r_rank_primary_zero_threshold_err` | 0.0054845776548901 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_her2_ridge_r_rank_primary_zero_threshold_err_lower` | 0.0040592273406808 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_her2_ridge_r_rank_primary_zero_threshold_err_upper` | 0.0070186891006624 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_ki67_elastic_net_r_rank_primary_qc_sigma_w_over_sd_t` | 0.0662937712886582 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_ki67_ridge_r_rank_primary_qc_sigma_w_over_sd_t` | 0.0280215658846783 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_ki67_ridge_r_rank_primary_recalibrated_not_frozen_err` | 0.0156061445159037 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_ki67_ridge_r_rank_primary_recalibrated_not_frozen_err_lower` | 0.0125888801716658 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_ki67_ridge_r_rank_primary_recalibrated_not_frozen_err_upper` | 0.0188822277053113 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_nhg_ridge_r_rank_primary_all_pairs_sigma_w_over_sd_t` | 0.0628642346574418 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_nhg_ridge_r_rank_primary_all_pairs_sigma_w_over_sd_t_lower` | 0.0202187602202834 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_nhg_ridge_r_rank_primary_all_pairs_sigma_w_over_sd_t_upper` | 0.1053889403876255 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `supplement_nhg_ridge_r_rank_primary_qc_sigma_w_over_sd_t` | 0.0229084598692478 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `t2_er_ridge_auc` | 0.9714437255315655 | Results | `accuracy.csv` | `src/scanb/reliability.py` |
| `t2_er_ridge_flip_rate_upper` | 0.0269550815831828 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `t2_her2_ridge_err` | 0.0122555907024945 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `t2_ki67_elastic_net_auc` | 0.8420407372415342 | Results | `accuracy.csv` | `src/scanb/reliability.py` |
| `t2_ki67_ridge_auc` | 0.8425499956275796 | Results | `accuracy.csv` | `src/scanb/reliability.py` |
| `t2_ki67_ridge_err` | 0.0079112533878119 | Results | `reliability.csv` | `src/scanb/reliability.py` |
| `t2_ki67_ridge_labeled_n` | 1550 | Results | `accuracy.csv` | `src/scanb/reliability.py` |
| `tasks_n` | 5 | Abstract, Results | `config/analysis.yaml` | `src/scanb/tables.py` |
| `validation_n` | 3409 | Results | `work/ingest.json` | `src/scanb/io_geo.py` |
| `validation_primary_n` | 3273 | Abstract, Results | `work/ingest.json` | `src/scanb/io_geo.py` |

## Software release and submission package refresh (2026-12-05)

Zenodo record 24854623 is published and publicly accessible at https://doi.org/10.5281/zenodo.24854623. The public file is the 27.60 MB tracked-source snapshot for commit be7361a983177bcf77481898b2f6bdb1df587890; the record lists Nilofar Arabi first and Hamid Jahani second. Refreshed version 0.1.1 is public at DOI 10.5281/zenodo.24855355 and corresponds to commit a3c05b90c8868e10518c7d593785034c685be2ef. Its MIT license and upload checksum were verified, and its API metadata digest is recorded in literature/verified.csv. The manuscript and cover letter cite the refreshed DOI and disclose coding assistance as requested.

The existing analysis audit and P0-P13 results were not rerun because this refresh changes only author declarations and submission documents, not the locked analysis or results. At the corresponding author's instruction, the manuscripts describe the public-data secondary analysis without claiming it separately received ethics approval; the source investigators' reported ethics oversight and consent are cited. The NAR manuscript and cover letter link the public GitHub source and cite Zenodo DOI 10.5281/zenodo.24855355 under the MIT License. The public repository is owned by Hamid-Jahani, includes Hamid's commit attribution, and contains both required protocol/model-freeze tags. The original working GitHub repository remains private. Remaining author and ScholarOne inputs are listed in reports/HUMAN_TODO.md.
