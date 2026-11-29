# P12 round 1 · Explainability review

Reviewed the 20-page main PDF compiled on 30 November 2026 at 02:25:52 and the 193-page supplement compiled at 02:23:15, both Tehran time. Page numbers refer to the compiled PDFs. The evidence below comes from the two PDFs.

## Major

### E1 · Interpret the negative controls on the paired contrast

Main pp. 1, 7–9 and 16. Supplement pp. 152, 157, 159 and 162.

The explanation conclusion emphasizes the ridge repeat-minus-matched contrast. The control discussion emphasizes absolute repeat overlap, which answers a different question. The supplement shows that a control can also reproduce or exceed the paired advantage. For ER, the random-weight model's median paired top-ten contrast was 0.800 (0.700–0.800), and the fitted ridge contrast was 0.500 (0.500–0.600). Both used 135 pairs and each model used its own score matches. This changes what a positive ridge contrast can establish about the endpoint, even when its interval excludes zero.

Bring the existing control contrasts into the main Results and carry their implication into the Abstract, Discussion and Key Points. Treat between-model point comparisons as descriptive. The evidence supports repeat agreement above the selected reference in this cohort, and the negative controls show that an endpoint-trained model need not be the source of that advantage.

## Minor

### E2 · Qualify the score-matched reference when matches vary in quality

Main pp. 2, 4, 7–8 and 16. Supplement pp. 151–162.

The matching rule and coverage are clear. Every retained ridge pair had an eligible match. Eligibility permits any score distance within the predicted class. Exact ties use cohort order, and controls can recur. This distinction especially matters for kTSP vote fractions, where repeated exact-score ties may concentrate the comparison in a small set of tumors.

Describe the baseline as the closest eligible different tumor under the frozen score and tie rule. State that match enumeration alone establishes eligibility. If match distances or reuse summaries are available from the named match record, give the reader a compact diagnostic for the plotted ridge and kTSP comparisons.

### E3 · Expose the attribution identity and clipping checks to the reader

Main pp. 4–5. Supplement p. 2.

The draft separates raw additive margins from the clipped scores used for repeatability and matching, and it states that numerical additivity and deterministic attribution were checked. The two PDFs give no clipping bounds, observed clipping counts or numerical additivity residuals. The supplement names the detailed diagnostics. Clipping could create additional score ties while leaving the raw-margin explanations distinct. The tree contribution description also leaves the model's reference term implicit.

State the exact clipping bounds and the raw-output reference term used in each identity. Summarize the existing clipping counts and maximum additivity errors beside their tolerances for the families underlying the main figures. This would let a reader assess the practical effect of the two scales from the paper.

### E4 · Mark the single-gene overlap as structurally determined

Main pp. 4 and 8. Supplement p. 153.

For single-gene models, the methods give the unused genes zero attribution and a deterministic order. In the ER example the repeat and different-tumor top-ten medians and their interval limits were all 1.000. The apparent perfect overlap follows the one-feature representation and shared zero padding.

Annotate the single-gene rows or the explanation methods with that interpretation. Readers should be able to identify values driven by the feature list and tie convention before comparing families.

### E5 · Keep the covariance result tied to the processed model scale

Main pp. 1, 5, 8, 16–17. Supplement p. 191.

The variance ratio compares variance of raw margin changes with the summed variances of raw gene-contribution changes. The simulation removes cross-gene dependence at the raw perturbation step and then reapplies flooring, ranking and the model. These transformations may induce dependence on the contribution scale. The largest-absolute-share genes in Figure 5 are also selected from within each task.

Use “variance of raw margin changes” in the Abstract and describe the evidence against the specific G2 simulator after preprocessing. Identify the Figure 5 gene bars as pointwise intervals around selected descriptive summaries. The signed shares describe covariance with the model margin and can reflect cancellation across contributions.

## What passed

- The methods distinguish linear contributions on the development-standardized margin, native tree Shapley contributions, and kTSP rule votes. Figure 5 presents rule agreement separately from gene contributions. Main pp. 3–5 and 16.
- The paired contrast compares both explanations with the corresponding later profile. The reported ridge results include a paired cosine contrast and cover the shorter and longer top-list sensitivities. The intervals condition on the fixed selected comparators. Main pp. 4, 7 and 16. Supplement pp. 152–162.
- The Discussion addresses the fixed-weight objection directly, distinguishes explanation repeatability from biological or clinical support, and qualifies inference to fitted models and this cohort. Main p. 8.
- Signed gene shares retain their interpretation on the raw additive margin, and the simulation null limits and paired bootstrap intervals are visually distinct. The text reports weaker cross-type transfer and model-dependent overlap losses. Main pp. 5, 7–8 and 16–17. Supplement pp. 189–191.
