# Response to round 1

The revisions clarify the analysis already performed. The response refers to named sections and displays in the revised manuscript. The study protocol, fitting, and evaluation are unchanged. Revised numeric displays come from the original outputs, locked settings, or the verified source-cohort report.

## Statistical review

- **S1. Transfer direction.** Methods defines both directions and the mixed pair's inclusion in pooled validation and exclusion from cross-type transfers. The held-out coverage and flip tables name donors and targets, and their count column is labeled target pairs. Results gives the target denominator where the largest undercoverage examples are discussed.
- **S2. Coverage intervals.** Methods and the supplement specify that resampling held each target's simulated bounds, probability, and stratum fixed. The supplement explains collapsed intervals at all or no coverages and identifies expected-count intervals. The abstract, Key Points, and Discussion limit coverage to within-cohort holdouts and the observed donor bank.
- **S3. ERR resampling.** Methods describes separate donor and recipient draws, zero-weight self-donation by original tumor ID, and recomputation of gray-zone width. Discussion states the donor-to-recipient transport assumption and the omission of covariance for tumors in both groups. Marginal interval comparisons are described as descriptive.
- **S4. Cutoffs and width.** Results gives the one-percent ERR convention. Table 3 labels the full zone width and the proportion of discordant tumors at or above the registered flip-probability cutoff. The caption defines both.
- **S5. Score metrics.** Methods specifies empirical agreement limits and the uncentered within-tumor mean square. It defines population ICC from the relative noise ratio. The Table 2 caption and supplement name the non-replicated reference primaries separately from the ERR recipient cohort.
- **S6. Training refits.** Methods specifies the fixed refit ensemble, shared target-pair resamples, and squared median per-tumor score SD relative to technical variance. The Discussion and Key Points carry through the fixed hyperparameter and stratification scope.
- **S7. Repeat conditions.** Methods and the GRRAS checklist state the instrument and run-order information that was available and identify unrecorded repeat details. Table 1 now provides Ki67 missingness with the denominator.

## Genomics review

- **G1. Pathology definitions.** Methods and the supplement give separate accession-specific labels and exact codes. The ER/PgR sensitivity changes only the development labels and keeps the routine validation labels. The development pathology key defines the 10% boundary and Ki67 positive-nuclei measure. The supplement distinguishes fixed HER2 statuses from individual IHC and SISH readings and states what the validation archive provides.
- **G2. Population and use.** The abstract and Results describe the donor projection. Discussion identifies differences between donors and recipients, uncertain transport, and the research interpretation of the gray zone. Clinical retesting would need separate evaluation.
- **G3. Repeat taxonomy.** Methods explains the inferred categories and recorded instruments. Figure 1 and the headline transfer finding identify the inference. Results gives retained and deposited counts for each category.
- **G4. Cohort provenance.** Methods identifies the development sampling enrichment, surgical specimen preservation by accession, and the validation cohort's eligibility and accrual period. It gives the alignment and expression workflow using the original publication and deposit metadata.
- **G5. Ki67 availability.** Table 1 now reports the missing counts and proportions by repeat status. The caption identifies all-tumor denominators and the supplement provides other endpoint counts.
- **G6. Agreement context.** Results gives the all-pair PAM50 denominator. Methods distinguishes the RNA-derived subtype from routine HER2 status. The supplement gives the collapsed reader cutoffs and equivocal and missing value handling.
- **G7. Model quantities.** Figure 5 identifies selected, model- and representation-specific signed gene shares and pointwise intervals. Methods and the supplement explain the impact of deterministic zero padding on single-gene overlap.

## Explainability review

- **E1. Negative-control contrasts.** Results reports the existing ER random-weight and trained ridge paired contrasts with intervals and pair counts. The abstract, Key Points, and Discussion acknowledge the repeat advantage in score-matched negative controls. The comparison is descriptive and conditions on each model's matches.
- **E2. Comparator quality.** Methods states that nearest eligible matching had no distance limit, that the same comparison tumor could recur, and that kTSP vote fractions can produce exact ties. The existing match record provides the pair-level distances and comparator IDs.
- **E3. Attribution and clipping.** Methods gives the raw-margin reference terms, clipping bounds and additivity tolerances. The supplement summarizes the observed clipping and additivity checks for primary R-rank ridge and gradient-boosted trees.
- **E4. Single-gene overlap.** Methods and the supplement explain why padding and deterministic tie ordering make single-gene leading lists identical.
- **E5. Covariance scope.** The abstract identifies raw margin-change variance. Discussion conditions the comparison on the G2 simulator after flooring, representation and scoring. Figure 5 identifies the selected descriptive gene summaries and pointwise intervals.

## Numeric reproducibility review

- **R1. Signed contrasts.** Results and the corresponding supplement table express differences between ERRs in percentage points.
- **R2. Sensitivity estimates.** Results names the recipient cohort and donor denominator, gives intervals for the two sensitivity point estimates, and points to Table 2 for the primary intervals. It states the one-percent convention alongside the estimates.
