# Codex Execution Plan — SCAN-B replicate reliability paper ("Beyond concordance")

> **Status:** approved by the authors on 2026-11-27. This plan was prepared during a planning session that inspected the local data and literature but ran no model and wrote no manuscript. Everything below is addressed to Codex, which executes it end to end. Standing rules are summarised in `AGENTS.md`.

**Goal:** Produce a submission-quality LaTeX manuscript (PDF + supplement + fully reproducible code) on the technical repeatability of RNA-seq breast-cancer biomarker classifiers — decisions, scores and gene-level explanations — using the 136 technical-replicate tumor pairs in SCAN-B.

**Architecture:** One Python package (`src/scanb`) driven by one locked config file and a staged CLI. Models are developed only on GSE81538, frozen, then applied once to GSE96058. Every number, table and figure in the manuscript is generated from `results/` by code; the LaTeX build fails if a number is missing.

**Tech stack:** Python 3.12 via `uv`; numpy, pandas, pyarrow, scipy, scikit-learn, xgboost, matplotlib, pyyaml, joblib, requests, pytest. LaTeX via the installed TeX Live 2026 (`latexmk -pdf`). No R, no PyTorch, no `shap` package.

**Run mode:** Fully autonomous. Never stop to ask. When blocked, apply the declared fallback, log it, continue (section 2.3).

---

## 0. Context

The folder holds a draft (`SCAN-B Manuscript.md`) that plans to test whether an ER-status classifier gives the same call, probability and top genes when the same tumor RNA is sequenced twice. A data audit and literature check done during planning showed that this draft would yield a thin paper:

- ER is near ceiling. Only 13 of the 136 replicated tumors are ER-negative; ESR1 technical noise is about 0.08 log2 units against a between-tumor SD of 2.8. Expected decision flips: about zero.
- Binary call concordance on these same 136 pairs is already published (Brueffer 2018: single-gene 534/544, multigene 675/680). Nobody has analysed the continuous scores or the gene contributions.
- For a linear model the attribution difference is exactly `weight × expression difference`, so "explanation stability" of the draft's model is just a restatement of gene-expression noise.

The same public data support a much stronger paper. They contain four harder endpoints (PgR, HER2, Ki67, histologic grade), 3,273 primaries to project replicate noise onto, a replicate taxonomy hidden in the sample IDs (new library vs re-sequencing, same vs cross platform), and multi-pathologist readings for context. The authors chose: **expanded scope, bioinformatics journal, LaTeX output, fully autonomous execution.**

## 1. The paper in one page

**Working title:** *Beyond concordance: technical repeatability of RNA-seq classifier decisions, scores and gene-level explanations in replicate breast tumor profiles.* Finalise the title after results; it must describe, not sell.

**Central question:** When the same tumor RNA is measured twice, how much do a frozen classifier's decision, score and explanation change — and what determines that?

**Claims to estimate (report every one, whatever the direction):**

| ID | Claim under test | Main evidence |
|---|---|---|
| C1 | Binary concordance is high but uninformative; continuous score repeatability differs by biomarker | σ_w, q95(\|d\|), flips, ICC_pop per task (ridge, primary) |
| C2 | Replicate noise projected on the cohort gives a usable "expected reclassification rate" (ERR) and technical gray zone | ERR and gray-zone occupancy over 3,273 primaries; observed vs predicted flips |
| C3 | Models of similar accuracy differ in repeatability; regularisation and input representation move it | Four-model contrast + ridge regularisation path + raw vs rank input |
| C4 | Explanations are less repeatable than scores, and part of their apparent agreement is cohort-shared structure | Top-10 overlap and cosine: replicate vs matched different tumor vs meaningless model |
| C5 | Real technical noise is heavy-tailed and correlated across genes, so synthetic noise misjudges instability | VR test; coverage of G1/G2/G3 noise generators on held-out pairs; dose–response |
| C6 | Size of technical instability relative to (a) training-sample instability and (b) RNA-vs-pathology discordance | Bootstrap-refit variance ratio; gray-zone occupancy of discordant vs concordant cases |

**Positioning (verify each source before citing — Appendix A):** Brueffer 2018 reported only binary concordance. Roder 2021 measured Shapley reproducibility on replicate spectra for an 8-feature proteomic test. Riley & Collins 2023 studied prediction instability from the training sample, not from measurement. Explanation-robustness work (Alvarez-Melis 2018, Ghorbani 2019, Yeh 2019) uses synthetic perturbations. This paper uses real re-measurements of clinical tumor RNA, thousands of genes, five endpoints and formal reliability statistics.

**Deliverables:** `manuscript/main.pdf`, `manuscript/supplement.pdf`, LaTeX sources, `results/` (tables, figures, numbers), completed TRIPOD+AI and GRRAS checklists, `reports/FINAL_AUDIT.md`, `reports/HUMAN_TODO.md`, a git history with protocol and model-freeze tags.

## 2. Ground rules for Codex

### 2.1 Integrity (non-negotiable)

1. Never invent a number, citation, DOI, quotation, method detail, approval number, author, affiliation, funder or disclosure. Unknown → write it to `reports/HUMAN_TODO.md` and use the visible LaTeX placeholder `\todoHuman{...}`.
2. No model fitting, tuning, feature selection or threshold choice may read GSE96058. Development code receives only the GSE81538 objects.
3. `protocol/PROTOCOL.md` is committed and tagged `protocol-v1` before any QC or model touches GSE96058 expression values. Frozen models are tagged `models-frozen-v1` before scoring. The `score` stage refuses to run if either tag or the model hashes are missing.
4. Every change to a locked item goes in `protocol/DEVIATIONS.md` (date, what, why, effect on results) and is reported in the manuscript.
5. Report all prespecified analyses, including null, negative and unflattering ones. The abstract reports the range across the five tasks, never a hand-picked task or model.
6. No result number is typed by hand in LaTeX. Use `\res{key}` (section 6, P9). Prose numbers that are not results (years, cohort sizes) also come from `\res`.
7. Cite only sources you opened and confirmed. Treat Appendix A as leads, not facts.
8. Do not call the work "first" or "novel" unless `literature/search_log.md` supports it; prefer "to our knowledge".
9. Terminology: *repeatability* = same RNA re-measured in the same laboratory. Do not write *reproducibility* for these pairs.

### 2.2 Working practice

- Shell is PowerShell on Windows 11. The project path contains spaces: always quote it, and use relative paths inside the repo.
- Hardware: 12 threads, 16 GB RAM, about 6.8 GB free on `G:`. Never write a decompressed copy of the 591 MB validation matrix. Store matrices as float32 parquet restricted to the shared genes. Keep `work/` under 1.5 GB. Abort with a clear message if free space drops below 1.5 GB.
- Test first: write the unit test from Appendix B (or the stated acceptance check), watch it fail, implement, watch it pass.
- Commit after every task with a conventional message. Keep `reports/STATUS.md` current (phase checklist, decisions, next action) so a fresh session can resume.
- Seeds: one master seed `20261127` in `config/analysis.yaml`; derive all others from it. Set `PYTHONHASHSEED=0`.
- Network is needed for package install, citation verification, journal guidelines and the optional Phase 8.

### 2.3 Blocker policy

Order of response: (1) fix the cause; (2) apply the fallback named in this plan; (3) make the smallest deviation, log it in `DEVIATIONS.md`, continue; (4) if the item is a human decision, log it in `HUMAN_TODO.md`, insert `\todoHuman{}`, continue. No network → skip Phase 8, cite only the five local PDFs plus sources already verified, and flag every other reference as unverified in `HUMAN_TODO.md`.

## 3. Verified facts about the local data (encode as assertions)

All files are in `datasets/`. Values are log2(FPKM + 0.1); the floor is −3.321928. No NaN, no duplicated gene symbols in either matrix.

| Item | Development — GSE81538 | Validation — GSE96058 |
|---|---|---|
| Expression file | `GSE81538_gene_expression_405_transformed.csv.gz` | `GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz` |
| Shape (genes × samples) | 18,802 × 405 (`T1`…`T405`) | 30,865 × 3,409 (`F1`… plus 136 `F###repl`) |
| Shared gene symbols | 18,213 | 18,213 |
| Metadata | `GSE81538_series_matrix.txt.gz` (38 characteristics) | `GSE96058-GPL11154_series_matrix.txt.gz` (3,069 HiSeq 2000) + `GSE96058-GPL18573_series_matrix.txt.gz` (340 NextSeq 500) |
| Pipeline | hg19, TopHat2/Cufflinks, snap-frozen tissue | hg38, RNAlater tissue |

**Series-matrix parsing:** each `!Sample_characteristics_ch1` cell is `key: value`. Parse by key per cell, never by row position. Missing is the string `NA`.

**Development labels (n = 405):** `er consensus` 0/1/2/3 = 82/8/11/304; `pgr consensus` = 117/21/83/184 (0 none, 1 = 1–10%, 2 = 11–50%, 3 = 51–100%); `her2 consensus` 0/1 = 319/86; `ki67 consensus` percent, >20 = 174, ≤20 = 231; `nhg consensus` 1/2/3 = 48/167/190. Individual reader columns exist for every biomarker (routine stain and re-stain).

**Validation labels (3,273 primaries):** `er status` 1/0/NA = 2,832/241/200; `pgr status` = 2,554/386/333; `her2 status` = 420/2,731/122; `ki67 status` = 907/643/1,723; `nhg` G1/G2/G3/NA = 496/1,532/1,184/61. Also `pam50 subtype`, `overall survival days/event`, `age at diagnosis`, `tumor size`, `lymph node status`, `endocrine treated`, `chemo treated`, `instrument model`, `scan-b external id`. The fields `* prediction mgc/sgc` are RNA-derived: never use them as inputs or labels.

**Replicate pairs (n = 136):** pair `F30repl` with `F30`. Both members share the `Q.C.S` prefix of `scan-b external id`; the remaining tokens are processing steps with an optional counter, e.g. `l.r.m2.c.lib.g.k.a.t`. Parse each token with `^([a-z]+)(\d*)$` (empty counter = 1).

| Derived field | Rule | Expected counts |
|---|---|---|
| Replicate type | Differing token `m` → `new_library`; `g` → `resequenced`; both → `new_library` (flag `mixed`) | 99 / 36 / 1 |
| Platform | Same or different `instrument model` | same 100, cross 36 |
| Type × platform | — | new-library 73 same / 26 cross; re-sequenced 27 / 9; mixed 1 cross |
| Run order | Later run = larger counter at the differing token (`m` for the mixed pair) | GEO "primary" is the later run in 53/99 new-library and 32/36 re-sequenced pairs |

The step-token meaning is an inference: the counts match GEO's statement that replicates are "primarily newly constructed and sequenced libraries from the same RNA extraction … the remaining … re-sequencings of the same library". Say so in Methods, and look for confirmation in Saal 2015 (Genome Medicine) before stating it as fact.

Labels among replicated tumors: ER 103+/13−/20 NA; PgR 90/21/25; HER2 18/112/6; Ki67 33/8/95; NHG 9/61/62/4. Deposited PAM50 call differs within 7 of 136 pairs.

**Pilot disclosure (copy into `protocol/PILOT_DISCLOSURE.md`):** during planning, only metadata and expression were inspected — label counts, ID structure, within-pair expression correlation (median r 0.973; one pair, `F813`, r 0.811), gene-wise expression ICC, within-pair differences of ten named genes, and unsupervised cohort shift. No model was fitted and no model output on any GSE96058 profile was seen. The pilot motivated the multi-task scope, robust statistics, the identity QC rule and the replicate strata.

## 4. Locked study design

Put every constant in this section into `config/analysis.yaml`. The protocol document restates them in prose.

### 4.1 Analysis sets

- **Development set:** all 405 GSE81538 tumors.
- **Primaries:** the 3,273 GEO primary profiles (one per tumor) — used for accuracy and as recipients for ERR.
- **Non-replicated primaries:** the 3,137 primaries whose tumor has no replicate — used for SD_T, matched controls, recalibration.
- **Pairs:** 136 pairs oriented as `d = later − earlier`.
- **Identity QC (expression only, run after protocol lock):** on genes passing the low-expression filter, compute Spearman correlation of each of the 272 pair profiles against all other 3,408 profiles. A pair passes if each member's top-1 neighbour is its partner. **Primary pair set = QC-passing pairs; sensitivity = all 136.**

### 4.2 Tasks and labels (fixed order: ER, PgR, HER2, Ki67, NHG)

| Task | Development positive class | n pos / neg | Validation label |
|---|---|---|---|
| ER | consensus code ≥ 2 (>10% staining) | 315 / 90 | `er status` |
| PgR | consensus code ≥ 2 | 267 / 138 | `pgr status` |
| HER2 | `her2 consensus` = 1 | 86 / 319 | `her2 status` |
| Ki67 | consensus > 20% | 174 / 231 | `ki67 status` |
| NHG | grade 3 vs grades 1–2 | 190 / 215 | `nhg` (G3 vs G1/G2) |

ER/PgR use the >10% cut-off because the pathology key labels 1–10% as negative under the Swedish standard that produced the validation labels. Sensitivity: code ≥ 1 (ASCO/CAP ≥1%, as in Brueffer 2018). No repeatability estimand uses labels; labels only provide accuracy context.

### 4.3 Features and input representations

1. Gene universe: the 18,213 shared symbols, in sorted order.
2. Low-expression filter: development median ≥ 0 (FPKM ≥ 0.9). Expect about 12,200 genes.
3. Panel: the 5,000 filtered genes with the largest development variance. One panel for all tasks and models.
4. Representations, both computed per sample with no cohort statistics from validation:
   - **R-rank (primary):** within-sample rank over the 18,213-gene universe, ties averaged, scaled to [0, 1], then panel genes z-scored with development mean and SD.
   - **R-log (sensitivity S1):** raw log2 values of panel genes z-scored with development mean and SD.

### 4.4 Models (all fitted on development data only)

| Model | Specification | Role |
|---|---|---|
| Single gene | Unpenalised logistic on one prespecified gene: ESR1, PGR, ERBB2, MKI67, and AURKA for NHG | Baseline |
| **Ridge** | L2 logistic, `lbfgs`, C ∈ 13 log-spaced values 1e-5…1e1 | **Primary** |
| Elastic net | Logistic, `saga`, l1_ratio 0.5, C ∈ 9 log-spaced values 1e-3…1e1, max_iter 10,000 | Sparse linear |
| GBT | XGBoost, `hist`, depth ∈ {2, 3}, trees ∈ {100, 300}, learning rate 0.05, subsample 0.8, colsample_bytree 0.3, min_child_weight 2 | Non-linear |
| kTSP | Top-scoring gene pairs on the 1,000 most variable panel genes, disjoint pairs, k ∈ {11, 25, 51}, score = fraction of positive votes, threshold 0.5 | Rank-rule model (SSP-like) |
| Controls | Majority class; ridge trained on permuted labels (one fixed permutation); random-weight linear model matched to the ridge weight norm | Negative controls |

- Hyperparameters: inner stratified 5-fold × 3 repeats, minimise mean log-loss (kTSP: maximise balanced accuracy).
- Out-of-fold performance: outer stratified 5-fold × 5 repeats, nested.
- Score `s` = log-odds (clip probabilities to [1e-6, 1 − 1e-6]). kTSP score is the vote fraction.
- Threshold `τ` = Youden-optimal cut on the per-sample mean out-of-fold score; ties → closest to 0. Sensitivity: `τ` = 0 (probability 0.5).
- Final model = refit on all 405. Save a bundle per task × model × representation with weights, panel, scaling parameters, τ, hyperparameters, seeds; write SHA-256 hashes to `results/frozen_manifest.json`.
- Fallbacks: `saga` not converged → max_iter 50,000, then tol 1e-3. XGBoost not bit-reproducible across two fits → `n_jobs=1`.

### 4.5 Attributions (deterministic, log-odds scale)

- Linear models: `a_g = w_g · z_g` (z-scored input, so the reference is the development mean). Sum plus intercept must equal the score to 1e-8.
- GBT: XGBoost native `pred_contribs=True`. Sum must equal the margin to 1e-4.
- kTSP: rule-level votes; no gene-level attribution.
- Determinism check: scoring the same input twice gives identical scores and attributions.

### 4.6 Estimands and statistics

For each task × model, on pairs oriented later − earlier, with `d = s_later − s_earlier`:

| Quantity | Definition |
|---|---|
| Within-tumor SD σ_w | `sqrt(Σ d² / 2n)` |
| Robust σ_w | `1.4826 · MAD(d) / √2`; report the ratio to σ_w as a tail index |
| Bias | median of d, with CI |
| Limits of agreement | 2.5th and 97.5th percentiles of d (non-parametric) |
| Repeatability coefficient | q95 of \|d\| |
| Scale-free noise | σ_w / SD_T, with SD_T = SD of s over non-replicated primaries |
| ICC(1,1) | one-way random, single measure, `(MSB − MSW)/(MSB + MSW)` |
| ICC_pop | `1 − σ_w² / Var(s over non-replicated primaries)` |
| Score-dependent noise | Spearman ρ between \|d\| and \|pair mean − τ\|; q90(\|d\|) by margin tertile |
| Flips | pairs whose two members fall on opposite sides of τ; Clopper–Pearson interval; direction counts |
| **ERR (expected reclassification rate)** | mean over primaries i and signed donors ±d_j of `1{sign(s_i ± d_j − τ) ≠ sign(s_i − τ)}`; leave own pair out for replicated tumors |
| Gray zone | `\|s − τ\| < q90(\|d\|)`; occupancy = share of primaries inside |
| Explanation repeatability | top-10 overlap `\|A ∩ B\| / 10` on absolute attributions, and cosine similarity; median over pairs |
| Explanation floor | same metrics between each replicated tumor's later profile and a different tumor: the non-replicated primary with the same predicted class and nearest score |
| Rule repeatability (kTSP) | share of the k rules voting identically in both members |
| Noise share per gene | `c_g = Cov(Δa_g, Δs) / Var(Δs)` across pairs; sums to 1 |

- **Primary analysis:** ridge, R-rank, QC-passing pairs pooled, five tasks; report σ_w/SD_T, q95(\|d\|), flips and ERR with 95% CIs. Flip counts validate ERR; they are not the headline.
- **Key secondary analyses:** model contrasts on ERR and σ_w/SD_T; ridge regularisation path (accuracy vs repeatability); replicate vs floor explanation contrast; noise-structure test (4.7); training-sample vs technical variance; gray-zone occupancy of discordant vs concordant cases; replicate-type and platform strata (descriptive only).
- **Confidence intervals:** percentile bootstrap over tumors, pairs kept intact; B = 10,000 for score-level quantities, 2,000 for gene-level and ERR. Two-sample quantities resample pairs and primaries independently. Model contrasts reuse the same resamples. State that inference is conditional on the fitted models.
- **Multiplicity:** this is an estimation study. Report intervals; the only tests are the VR test and the order-effect check. No adjustment; say so.
- **Accuracy context (primaries with labels):** AUC, sensitivity, specificity, balanced accuracy, Cohen's κ, calibration-in-the-large and slope, Brier score, bootstrap CIs.
- **Context anchors (not comparators):** pairwise reader κ recomputed from the development readings under the 4.2 definitions; the deposited PAM50 discordance 7/136 with exact CI.

### 4.7 Noise structure and replicate simulator (C5)

All generators add noise on the raw log2 scale over the 18,213 genes, clip at the floor −3.321928, then apply the representation.

| Generator | Construction |
|---|---|
| G1 | i.i.d. Gaussian, one pooled SD of d over panel genes and donor pairs |
| G2 | each gene's d resampled independently across donor pairs (exact marginals, no cross-gene correlation) |
| G3 | whole difference vector of one donor pair, signed ± ("difference transplant") |

- **VR test:** `VR = Var(Δs) / Σ_g Var(Δa_g)` across pairs. Null distribution from 2,000 G2 draws; two-sided. Report VR for ridge and GBT per task.
- **Leave-one-pair-out validation (136 folds, all signed donors, no Monte Carlo for G3):** for each held-out pair predict the distribution of |Δs| and of top-10 overlap from its earlier profile. Report coverage of the 50/80/95% predictive bounds overall and by margin tertile, pinball loss at q90 for G3 vs G1 and G2 (paired bootstrap), and Σ predicted flip probability vs observed flips. Also cross-type transfer: new-library donors → re-sequenced targets and the reverse.
- **Gene-level ERR:** apply G3 with all signed donors to every primary, for ridge R-rank, GBT and kTSP. Compare with the score-level ERR of 4.6. For ridge R-log the two must agree to 1e-9 when no value is clipped (unit test).
- **Dose–response control:** scale d by c ∈ {0, 0.5, 1, 2, 4}. ERR must be non-decreasing and overlap non-increasing; c = 0 gives ERR 0 and overlap 1.
- **Resource:** export the QC-passing difference vectors (panel genes) as `results/noise_bank.parquet` with a README.

### 4.8 Sources of instability and controls (C6)

- **Training-sample instability:** 200 stratified bootstrap refits of ridge and 100 of GBT on the development set, hyperparameters fixed at the frozen choice. For each replicated tumor (later profile) compute the SD of s across refits; report its median against σ_w, and top-10 overlap between refits against overlap between replicates.
- **Discordance:** for each task (ridge), among labelled primaries compare gray-zone occupancy of RNA-vs-pathology discordant and concordant cases (ratio with bootstrap CI) and the share of discordant cases with flip probability ≥ 5%.
- **Run-order check:** per-profile QC proxies (share of genes at the floor; correlation to the cohort centroid). Compare later vs earlier members (Wilcoxon signed-rank). In same-platform new-library pairs the median d should be near 0. Replicated tumors may be QC-triggered re-runs, so frame noise estimates as an upper bound on routine re-measurement noise.
- **Representativeness:** Table 1 compares replicated and non-replicated tumors.

### 4.9 Sensitivity analyses

S1 R-log input. S2 all 136 pairs. S3 intercept-only recalibration, cross-fitted on labelled non-replicated primaries (label it "not frozen"). S4 τ = 0. S5 ER/PgR at ≥1%. S6 top-5 and top-20 overlap. S7 kernel-weighted donors for ERR (Gaussian on |s_i − pair mean|, bandwidth 0.5·SD_T).

### 4.10 Out of scope — do not add

Survival analysis; neural networks; random forest; 3-class grade; PAM50 recomputation; per-gene cohort re-centring of validation data; applying the simulator to the development cohort; ER 1–10% subgroup claims (n = 8); type × platform interaction tests; choosing a "best" configuration using replicate data. Label-stratified pair results (e.g. the 13 ER-negative pairs) are exploratory and go in the supplement.

### 4.11 Prespecified wording thresholds

ICC: <0.5 poor, 0.5–0.75 moderate, 0.75–0.9 good, >0.9 excellent (Koo & Li 2016). ERR: <1% negligible, 1–5% non-negligible, >5% substantial. Discordance: if fewer than 20% of discordant cases lie in the gray zone, write that discordance is mostly not attributable to technical noise. These labels are declared conventions; say so.

## 5. Repository layout

```
CODEX_PLAN.md  AGENTS.md  README.md  pyproject.toml  uv.lock  .gitignore
config/analysis.yaml
datasets/  papers/                      # existing, read-only, git-ignored
archive/SCAN-B Manuscript (original draft).md
src/scanb/  io_geo.py  pairs.py  qc.py  features.py  labels.py  models.py  ktsp.py
            attributions.py  reliability.py  noise.py  bootstrap.py  controls.py
            tables.py  numbers.py  cli.py  figures/fig1.py … fig6.py
tests/
protocol/   PROTOCOL.md  PILOT_DISCLOSURE.md  DEVIATIONS.md
work/       # git-ignored caches: parquet matrices, model bundles
results/    tables/  figures/  numbers.json  frozen_manifest.json  data_manifest.json  env.json
literature/ leads.csv  verified.csv  claims_map.csv  search_log.md
manuscript/ main.tex  supplement.tex  sections/  generated/  references.bib  checklists/  venue/
review/     round1_*.md  response_round1.md  round2_*.md
reports/    STATUS.md  HUMAN_TODO.md  FINAL_AUDIT.md
```

CLI stages, each idempotent and cached: `ingest`, `qc`, `develop`, `freeze`, `score`, `reliability`, `compare`, `noise`, `controls`, `figures`, `tables`, `numbers`, `paper`, `all`. Run as `uv run python -m scanb.cli <stage>`.

## 6. Phases

Each task ends with: tests pass → commit → tick `reports/STATUS.md`.

### P0 — Bootstrap

- [ ] `git init`; `.gitignore` covers `datasets/`, `papers/`, `work/`, `.venv/`, LaTeX build files. Move the old draft to `archive/`.
- [ ] `uv venv --python 3.12`; add the tech-stack packages with pinned versions; commit `pyproject.toml` and `uv.lock`; write `results/env.json`.
- [ ] Write `config/analysis.yaml` from section 4 and `AGENTS.md`-compliant `README.md`.
- [ ] Record SHA-256 and size of every file in `datasets/` in `results/data_manifest.json`.
- **Check:** `uv run pytest -q` runs (zero tests is fine); free disk ≥ 1.5 GB.

### P1 — Ingest (format only; no statistics on validation expression)

- [ ] `io_geo.py`: series-matrix parser (per-cell keys) and expression loaders. Read the validation matrix with `dtype=float32`, keep shared genes only, write `work/dev.parquet` and `work/val.parquet`.
- [ ] `labels.py`, `pairs.py`: task labels, pair table with type, platform, run order.
- **Check:** every count in section 3 is asserted in tests (shapes, shared genes 18,213, label counts, 136 pairs, 99/36/1, 100/36, 53/99, 32/36, PAM50 7/136).

### P2 — Protocol lock

- [ ] Write `protocol/PROTOCOL.md`: objectives, design, sets, tasks, features, models, estimands, statistics, sensitivity list, exclusions, wording thresholds, deviation policy; plus `PILOT_DISCLOSURE.md` and an empty `DEVIATIONS.md`.
- [ ] Phase 8 scouting, metadata only (see P8): record the go/no-go decision in the protocol.
- [ ] Commit; `git tag protocol-v1`.
- **Check:** `scanb.cli` stages `qc` onward exit with an error if the tag is absent.

### P3 — QC, development, freeze

- [ ] `features.py`: universe, filter, panel, both representations (Appendix B tests).
- [ ] `qc.py`: identity check; write `results/tables/pair_qc.csv`.
- [ ] `models.py`, `ktsp.py`: nested CV, thresholds, final fits, controls. `attributions.py` with additivity tests.
- [ ] `freeze`: bundles, `results/frozen_manifest.json`, development performance table; `git tag models-frozen-v1`.
- **Check:** refitting from scratch reproduces identical manifest hashes; a test proves `develop` never opens `work/val.parquet`.

### P4 — Score and attribute

- [ ] Score all 3,409 profiles for every task × model × representation; store scores and decisions in `results/scores.parquet`; store attributions for pair members, matched controls and a fixed random 300 primaries in `work/`.
- **Check:** determinism test; additivity test on real data; accuracy table produced for labelled primaries.

### P5 — Reliability (C1, C2, C4)

- [ ] `reliability.py` and `bootstrap.py` implementing every row of 4.6 (Appendix B tests first).
- [ ] Run primary, secondary, strata and sensitivity analyses; write tidy long-format CSVs under `results/tables/`.
- **Check:** estimator unit tests on synthetic pairs with known σ_w, ICC and flip probability; identical-input pairs give σ_w = 0, overlap = 1.

### P6 — Comparisons and sources (C3, C6)

- [ ] Ridge path over the 13 C values: out-of-fold AUC, validation AUC, σ_w/SD_T, ERR, top-10 overlap.
- [ ] Four-model contrasts with shared bootstrap resamples.
- [ ] Bootstrap refits; discordance analysis; run-order and representativeness checks; reader-κ and PAM50 anchors.

### P7 — Noise structure (C5)

- [ ] `noise.py`: G1/G2/G3, VR test, leave-one-pair-out validation, gene-level ERR, dose–response, noise bank export.
- **Check:** ridge R-log gene-level ERR equals score-level ERR on unclipped synthetic data; dose–response monotone; c = 0 reproduces identity.

### P8 — External confirmation (optional, gated, never blocks)

Scouting happens in P2; execution only after P7 is complete and committed.
- Candidate: the SCAN-B Mendeley deposit `doi:10.17632/yzxtxn4nmd` (reported to include repeated sequencing runs with replicate linkage in its metadata).
- **Go only if all hold:** replicate linkage is unambiguous in the metadata; at least 50 same-RNA replicate pairs exist; gene-level expression is one file ≤ 3 GB readable from Python (`pyreadr` allowed); ≥ 2 GB stays free after download; licence permits reuse.
- If go: apply the frozen ridge R-rank models unchanged, compute σ_w/SD_T, flips and score-level ERR, report overlap with the GSE96058 pairs via `scan-b external id`, label the section "external confirmation".
- If no-go: one sentence in Discussion as future work, reason logged in `STATUS.md`.

### P9 — Figures, tables, numbers

- [ ] `numbers.py` writes `results/numbers.json` and `manuscript/generated/numbers.tex`. Define `\res{key}` so that an undefined key raises a LaTeX error, never prints blank.
- [ ] Tables as booktabs `.tex` files in `manuscript/generated/`.
- [ ] Figures as vector PDF plus a PNG preview. After rendering, open each PNG and check it against the figure rules in section 7; fix and re-render until it passes.

### P10 — Literature

- [ ] Load Appendix A into `literature/leads.csv`. Run your own searches as well (queries logged in `search_log.md`): replicate-based explanation stability; RNA-seq classifier analytical validity; SCAN-B replicate use; prediction instability; reliability reporting.
- [ ] For each source: resolve the DOI/arXiv ID through Crossref, arXiv or PubMed; save the returned metadata; open the abstract or full text; record in `verified.csv`. Build `references.bib` only from verified records.
- [ ] `claims_map.csv`: every cited statement → source key → locator or quote of at most 25 words.
- [ ] Fetch the current author guidelines of the target journal (section 7) into `manuscript/venue/requirements.md` with access date.
- **Check:** 40–60 verified references; zero citation keys in the manuscript that are absent from `verified.csv`.

### P11 — Manuscript

- [ ] Draft in this order: Methods → Results → figure and table captions → Discussion → Introduction → Abstract and Key Points → Supplement. Follow section 7.
- [ ] Complete `checklists/tripod_ai.tex` (all 27 items, with section references) and `checklists/grras.tex` (15 items).
- [ ] Build with `latexmk -pdf -interaction=nonstopmode -halt-on-error`.
- **Check:** zero undefined references, citations or `\res` keys; number-lint passes (no bare decimal or percentage in Abstract, Results or Discussion outside `\res` and generated tables).

### P12 — Internal review (two rounds maximum)

Write each report from the compiled PDF alone, as a fresh pass, severity-ranked (major / minor):
1. Statistical reviewer — estimands, intervals, conditional inference, overclaiming, GRRAS.
2. Breast-cancer genomics reviewer — label definitions, clinical statements, SCAN-B specifics.
3. Explainability reviewer — attribution validity, baselines, controls, triviality objection for linear models.
4. Reproducibility auditor — trace every abstract and Results number to `numbers.json` and its script.

Answer point by point in `review/response_round1.md`, revise, then run round 2 to confirm fixes. Stop when no major issue remains.

### P13 — Final reproducibility and hand-off

- [ ] Fresh clone into a temp folder, link `datasets/`, run `scanb.cli all`, rebuild the PDF. Compare `results/numbers.json` to the committed one (identical, or within 1e-6 relative for floats).
- [ ] Write `reports/FINAL_AUDIT.md` (claim → number → key → script → figure/table) and `reports/HUMAN_TODO.md`.
- [ ] Tag `submission-candidate-v1`.

## 7. Manuscript specification

**Target journal:** *Briefings in Bioinformatics* (primary); fall-backs *NAR Genomics and Bioinformatics*, then *BMC Bioinformatics*. Use the plain `article` class (single column, line numbers, `natbib` numeric). Defaults until P10 confirms the live guidelines: abstract ≤ 250 words, unstructured; 3–5 Key Points; main text 5,000–6,500 words; ≤ 6 figures and ≤ 3 tables in the main text. The final choice of journal is a human decision.

**Structure and content**

| Section | Content |
|---|---|
| Abstract | Problem; data (405 + 3,273 + 136 pairs); what was frozen; range of σ_w/SD_T, flips and ERR across tasks; explanation vs floor; noise-structure finding; one-sentence implication. No task cherry-picking |
| Introduction (600–800 words) | Clinical RNA-seq classifiers and why re-measurement matters → concordance is what gets reported → scores and explanations are what get used → gap in prior work → what this study adds (four bullet contributions) |
| Methods | Cohorts and sets; replicate taxonomy and run order; labels; representations; models and freezing; attributions; estimands; noise generators and validation; controls; statistics; protocol, pilot disclosure and deviations; software |
| Results | R1 pairs, QC, representativeness · R2 accuracy context · R3 decisions and scores · R4 ERR, gray zone, discordance · R5 model and design determinants · R6 explanations vs floor · R7 noise structure · R8 technical vs training-sample instability · (R9 external confirmation) |
| Discussion | Principal findings; relation to prior work; practical recommendations (report σ_w, ERR and gray zone; test robustness with real replicate noise); limitations; conclusion |
| Back matter | Key Points; data and code availability; `\todoHuman` placeholders for authors, contributions, funding, competing interests, ethics wording, AI-use statement |
| Supplement | Protocol, pilot disclosure, deviations, checklists, all sensitivity analyses, per-task extended tables, exploratory label-stratified results |

**Limitations that must appear:** one laboratory and one protocol family; replicates may be QC-triggered re-runs (upper bound); 136 pairs and few minority-class pairs; tails set by a handful of pairs; mixed replicate types; development and validation differ in pipeline, genome build and preservation; routine vs consensus labels; Ki67 labels missing not at random; attributions describe the model, not biology; no pre-analytical or biopsy-sampling variation; inference conditional on fitted models; step-token interpretation inferred.

**Main figures**

| Fig | Content |
|---|---|
| 1 | Study design and replicate taxonomy (type × platform × run order); identity QC |
| 2 | Score differences vs pair mean on the logit scale for five tasks (ridge), flips marked, non-parametric limits, tail inset |
| 3 | Score distributions of primaries with gray zone; ERR forest by task × model; predicted vs observed flips |
| 4 | Accuracy vs repeatability along the ridge path and across the model families; raw vs rank input |
| 5 | Explanation repeatability: replicate vs matched different tumor vs permuted-label model; rule agreement for kTSP; noise share by gene |
| 6 | Noise structure: coverage of G1/G2/G3, VR, dose–response, technical vs training-sample SD |

**Main tables:** T1 cohorts, and replicated vs non-replicated tumors. T2 task × model: AUC, κ, calibration, σ_w, q95, ICC_pop, flips, ERR. T3 gray-zone width, occupancy, discordant-to-concordant ratio.

**Figure rules:** matplotlib; vector PDF; widths 85 mm or 178 mm; text ≥ 7 pt at final size; Okabe–Ito colours with one fixed colour per model and the fixed task order; intervals drawn wherever an estimate is shown; n stated in panel or caption; panel letters; no in-figure titles; nothing readable only by colour.

**Writing rules:** one point per paragraph, stated in its first sentence. Every estimate carries its interval and n. Past tense for what was done and found. Define each abbreviation once. No causal or clinical-benefit claims. No "robust", "striking", "novel". Negative findings stay in the main text when they concern a prespecified claim. Mark every exploratory result as exploratory.

## 8. Verification (definition of done)

1. `uv run pytest -q` passes, including all section 3 assertions and Appendix B cases.
2. `git log` shows `protocol-v1` before any commit containing validation QC or scores, and `models-frozen-v1` before `results/scores.parquet`.
3. The clean-clone rerun in P13 reproduces `results/numbers.json`.
4. `latexmk` builds `main.pdf` and `supplement.pdf` with no undefined reference, citation or `\res` key; number-lint passes.
5. Every citation key is in `literature/verified.csv`; every cited claim is in `claims_map.csv`.
6. TRIPOD+AI and GRRAS checklists are complete, each item pointing to a section.
7. All six claims C1–C6 have a Results paragraph, a figure or table, and an entry in `FINAL_AUDIT.md`.
8. Round-2 review reports contain no open major issue.
9. `HUMAN_TODO.md` lists every `\todoHuman` placeholder; the manuscript is marked "draft — not submission-ready" until humans clear them.

## 9. Human decisions (Codex must not make these)

Author list, order, affiliations, contributions; funding and competing interests; ethics statement wording; AI-use disclosure (Codex records what it did, humans word it); final journal; public code/data repository and DOI; any contact with the SCAN-B group; approval to submit. Optional before starting: move the project to `E:` (1.1 TB free) if Phase 8 is wanted without disk pressure.

---

## Appendix A — Literature leads (verify before citing; drop any that do not resolve)

**Local PDFs (`papers/`):** Brueffer 2018 `10.1200/PO.17.00135`; Saghir 2022 `10.3390/cancers14164000`; Lundberg & Lee 2017 (arXiv 1705.07874); Yeh 2019 (arXiv 1901.09392); Collins 2024 TRIPOD+AI `10.1136/bmj-2023-078378`. Note: the Brueffer Data Supplement is not in the PDF.

**SCAN-B:** Saal 2015 `10.1186/s13073-015-0131-9`; Vallon-Christersson 2019 `10.1038/s41598-019-48570-x`; Staaf 2022 `10.1038/s41523-022-00465-3`; Brueffer 2020 `10.15252/emmm.202012118`.

**Replicate-based explanation or label repeatability:** Roder 2021 `10.1186/s12911-021-01569-9`; Hurson 2023 `10.1007/s10549-023-06888-1`; Mulder 2023 `10.1038/s41598-023-45477-6`.

**Explanation robustness:** Alvarez-Melis & Jaakkola 2018 (arXiv 1806.08049); Ghorbani 2019 `10.1609/aaai.v33i01.33013681`; Krishna 2024 (arXiv 2202.01602); Agarwal 2022 (arXiv 2206.11104); Slack 2020 `10.1145/3375627.3375830`.

**Signature and prediction instability:** Ein-Dor 2005 `10.1093/bioinformatics/bth469`; Michiels 2005 `10.1016/S0140-6736(05)17866-0`; Riley & Collins 2023 `10.1002/bimj.202200302`; Riley 2023 `10.1186/s12916-023-03212-y`; Luijken 2019 `10.1002/sim.8183`; Paquet & Hallett 2015 `10.1093/jnci/dju357`.

**Reliability methods and reporting:** GRRAS, Kottner 2011 `10.1016/j.jclinepi.2010.03.002`; Koo & Li 2016 `10.1016/j.jcm.2016.02.012`; Bland & Altman 1999 `10.1177/096228029900800204`; CLSI EP05-A3 and EP12 (standards; cite only if the document details are confirmed).

**Analytical validity of expression assays:** Nielsen 2014 `10.1186/1471-2407-14-177`; Glas 2006 `10.1186/1471-2164-7-278`; Cronin 2007 (PMID 17463177); SEQC 2014 `10.1038/nbt.2957`.

**High-risk leads (reported by a search agent, not confirmed — cite only after opening the source):** NaS Research PAM50 technical repeatability report (2026, non-peer-reviewed, same 136 pairs); Bhat et al. arXiv 2610.37472; "Explanation multiplicity in SHAP" arXiv 2601.12654; ERI arXiv 2602.05082; Arends 2026 `10.1093/ehjdh/ztag038`; Miller & Blume arXiv 2603.00192; Kimbung 2025 `10.1158/1078-0432.CCR-24-3435`; Peula 2025 (NAR Cancer); Mendeley deposits `10.17632/yzxtxn4nmd` and `10.17632/w8tsvd5zrf.1`.

## Appendix B — Unit-test cases with expected values

| Function | Input | Expected |
|---|---|---|
| Token parser | `l.r.m2.c.lib.g.k.a.t` | `[(l,1),(r,1),(m,2),(c,1),(lib,1),(g,1),(k,1),(a,1),(t,1)]` |
| Pair type / order | primary `…m.c.lib.g…`, repl `…m2.c.lib.g…` | `new_library`; later = repl |
| Pair type / order | primary `…lib.g2…`, repl `…lib.g…` | `resequenced`; later = primary |
| Rank representation | `[3, 1, 2]` | `[1.0, 0.0, 0.5]`; ties averaged |
| σ_w | later `[2,1,1]`, earlier `[0,1,3]` | `1.154701` |
| ICC(1,1) | pairs `(1,2),(3,4),(5,6)` | `0.882353` |
| Flips | τ = 0; pairs `(−0.1, 0.2)`, `(0.5, 0.7)` | 1 of 2 |
| ERR | s = `[−1, 0.2, 2]`, τ = 0, donors `[0.5]` signed | `1/6` |
| Top-10 overlap | identical vectors; disjoint top sets | `1.0`; `0.0` |
| Linear additivity | any fitted linear bundle | `Σ a_g + intercept = s` within 1e-8 |
| GBT additivity | any fitted GBT bundle | `Σ contribs = margin` within 1e-4 |
| Gene-level vs score-level ERR | ridge R-log, synthetic data away from the floor | equal within 1e-9 |
| Dose–response | c = 0 | ERR = 0, overlap = 1 |
| kTSP | synthetic data where gene A > gene B iff class 1 | top pair (A, B); accuracy 1.0 |
| Synthetic reliability | pairs simulated with known σ_w = 0.3 and between-tumor SD 1.0 (n = 5,000) | σ_w within 2% of 0.3; ICC within 0.01 of 0.917 |
| Stage guard | run `score` without tags | non-zero exit with message |
