# Repeatability of RNA sequencing–based estrogen receptor predictions and explanations in breast cancer

*Manuscript draft. The analysis is planned and results are pending.*

## Abstract

RNA sequencing classifiers can predict estrogen receptor (ER) status in breast tumors. A repeated measurement can yield the same classification even when the model assigns a different probability or highlights different genes. We propose a paired evaluation using two public cohorts from the Sweden Cancerome Analysis Network–Breast (SCAN-B). We will develop expression-based classifiers on 405 tumors with consensus pathology and evaluate them on a separate cohort of 3,273 tumors, including 136 with a technical replicate. With the models and decision thresholds fixed, we will quantify changes in ER classifications, predicted probabilities, and gene attributions between the two measurements of each replicated tumor. We will also assess agreement with recorded diagnostic pathology using one profile per tumor. The study will estimate how closely agreement in binary classifications tracks score and explanation stability under repeat measurement of the same extracted RNA.

## Introduction

ER status is a standard breast cancer biomarker recorded in diagnostic pathology. Brueffer and colleagues used SCAN-B RNA sequencing data to develop single-gene and multigene classifiers for ER and other breast cancer biomarkers. Across the 136 tumors with technical replicates, their multigene classifiers agreed on 675 of 680 paired classifications (99.3%). This result pooled five biomarkers. Agreement at a fixed threshold leaves open how far the underlying scores moved and whether the same genes contributed most strongly on both measurements. [Brueffer et al., 2018](https://doi.org/10.1200/PO.17.00135)

The two measurements in a technical replicate pair represent the same tumor RNA. Holding the tumor and model fixed lets us measure the variability associated with library preparation and sequencing. Studies comparing biopsies with surgical specimens also include differences in which tissue was sampled. The SCAN-B technical pairs address repeated measurement of prepared material. [SCAN-B validation cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058) · [Paired biopsy and surgical specimen study](https://doi.org/10.3390/cancers14164000)

### Research question

**When the same breast tumor RNA is sequenced twice, how reproducible are a fixed model’s ER classification, estimated probability of ER positivity, and gene attributions?**

The principal analysis will characterize probability and attribution changes on all eligible replicate pairs. A prespecified secondary analysis will estimate how much variation remains among pairs with the same predicted ER class.

## Materials and methods

### Cohorts and reference labels

| Dataset | Published cohort size | Study role |
| --- | ---: | --- |
| GSE81538 | 405 tumors | Develop models using consensus histopathology. Use the GEO sample annotations and accompanying pathology key to decode ER status. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81538) |
| GSE96058 | 3,273 tumors, including 136 with a technical replicate | Evaluate patient-level performance against recorded diagnostic ER status. Use paired profiles to estimate technical repeatability. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058) |

The validation accession documents primary and repeat names such as `F30` and `F30repl`. The sample annotations yield 136 one-to-one pairs after removing `repl` from repeat titles. The two records in each pair have different SCAN-B external IDs. Join the expression columns to the sample titles and retain tumors with one primary and one repeat profile for the paired evaluation.

| GEO sample annotation audit | ER positive | ER negative | ER missing |
| --- | ---: | ---: | ---: |
| GSE81538 consensus at the primary study definition | 323 | 82 | 0 |
| GSE96058 primary profiles | 2,832 | 241 | 200 |
| GSE96058 tumors with a technical replicate | 103 | 13 | 20 |

Clinical agreement analyses require an interpretable pathology label. Replicate comparisons require two matched profiles and can include pairs without a recorded pathology label. The deposited `er prediction sgc` and `er prediction mgc` values match within all 136 pairs in the metadata. The repeatability analysis will compute a fresh prediction from each expression profile using the frozen model. [Development sample matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE81nnn/GSE81538/matrix/) · [Validation sample matrices](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96058/matrix/)

The development cohort has consensus pathology, while the validation cohort records binary diagnostic pathology. The development key encodes ER as no staining (0), 1–10% staining (1), 11–50% staining (2), or 51–100% staining (3). The primary development label will group codes 1–3 as ER positive and code 0 as ER negative. A sensitivity analysis will group codes 2–3 as ER positive and codes 0–1 as ER negative to evaluate how the lowest staining category affects training. The published bins place exactly 10% staining with the lower category. Use the validation cohort’s recorded pathology ER status as released and exclude RNA-derived ER classifications, molecular subtype predictions, and other target-derived metadata from the inputs. [Development accession and pathology key](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81538) · [Validation sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2528363) · [Original SCAN-B study](https://doi.org/10.1200/PO.17.00135)

### Models and preprocessing

Use the public transformed gene-level matrices. The development expression profiles use hg19 and the validation profiles use hg38. Match shared, unambiguous gene symbols and document the effect of the differing annotations and processing. A logistic regression on `ESR1` expression will be the single-gene baseline. A ridge logistic regression on multiple genes will be the main model. Select variable genes, fit scaling parameters, and tune regularization within the development folds. Refit the selected pipeline on GSE81538. Freeze its features, transformations, parameters, and decision threshold before scoring GSE96058. Use 0.5 as the model’s study decision threshold. [Development sample processing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2155612) · [Validation sample processing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2528363)

For the multigene model, define a gene’s local contribution on the log-odds scale as its fitted coefficient times the difference between that profile’s expression and the development reference mean on the model input scale. This additive decomposition has a fixed reference across the two members of a pair. Rank genes by absolute contribution and retain contribution signs for comparison. A single-gene model provides a score repeatability baseline. Its one-feature explanation has no ranking to compare. [Lundberg and Lee, 2017](https://arxiv.org/abs/1705.07874) · [Yeh et al., 2019](https://proceedings.neurips.cc/paper/2019/hash/a7471fdc77b3435276507cc8f2dc2569-Abstract.html)

In a sensitivity analysis, repeat multigene model development without `ESR1` to assess how much agreement depends on the expression of the gene encoding ER. Report changes in pathology agreement alongside changes in repeatability.

### Repeatability outcomes

| Outcome | Planned measurement |
| --- | --- |
| Prediction score | Absolute within-pair difference in estimated ER-positive probability. Report the median, interquartile range, and 90th percentile. Also report signed differences to assess systematic shifts and absolute log-odds differences to examine changes compressed near probabilities of zero or one. |
| Gene attribution | Within-pair overlap among the ten largest absolute contributions, expressed as the number of shared genes divided by ten. Break exact ties by gene symbol. Report agreement in attribution direction among shared genes and repeat the overlap calculation at five and twenty genes. |
| Binary decision | Proportion of pairs whose ER classification changes at the fixed threshold, with counts in each direction. |

Report all eligible pairs first and then the subset with the same predicted class. Describe how changes vary with the distance of the primary score from the decision threshold. Rescore identical inputs as a check that model predictions and attributions are deterministic. For context, compare the attribution overlap of technical replicates with pairs of distinct tumors matched on predicted class and similar model scores. Specify the matching rule before examining the replicate outcomes. Include an always-positive classifier as a control when reporting binary repeatability and pathology agreement. Its outputs illustrate the agreement attainable without using expression measurements.

### Pathology agreement and statistical analysis

For evaluation against pathology, use the primary profile from each eligible GSE96058 tumor. Report discrimination, sensitivity and specificity at the fixed threshold, and probability calibration against the recorded ER label. Report the number of included tumors and the number with missing labels. Keep performance against pathology separate from pair agreement so that two identical incorrect predictions are counted appropriately in both analyses. [TRIPOD+AI reporting guidance](https://www.bmj.com/content/385/bmj-2023-078378)

Estimate 95% confidence intervals for paired score and attribution summaries by resampling tumors, keeping both measurements together. Use an exact binomial interval for the decision-change proportion. Even zero observed changes in 136 pairs would give a two-sided 95% upper limit of about 2.7%. Report conditional analyses with their own denominators and treat the small pathology-negative subgroup as exploratory.

## Scope and limitations

Most technical replicates in GSE96058 are independent libraries prepared from the same RNA extraction. The remainder are repeated sequencing of the same library. Pooled estimates cover the mix of technical repeats in the public release. Differences between the development and validation cohorts include specimen preservation and reference genome annotation. Interpret performance against pathology in light of those combined cohort differences. Independent biopsy sampling, laboratory transfer, and clinical benefit would require different evidence. Attribution overlap measures explanation consistency for the fitted model. Biological mechanisms require separate evidence. [GSE96058 replicate description](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058) · [SCAN-B sample preparation](https://doi.org/10.1200/PO.17.00135)

## Data availability

The analysis uses the public processed gene-expression tables and sample annotations from NCBI GEO. The validation release has two series matrices, one for each sequencing platform. Both are required to recover the full set of sample annotations. [GSE81538](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81538) · [GSE96058](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058)

| Cohort | Local expression table | Local sample and label files |
| --- | --- | --- |
| Development | [GSE81538 gene expression](datasets/GSE81538_gene_expression_405_transformed.csv.gz) | [Series matrix](datasets/GSE81538_series_matrix.txt.gz) · [Pathology key](datasets/GSE81538_pathology_consensus_key.xlsx) |
| Validation | [GSE96058 gene expression](datasets/GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz) | [HiSeq matrix](datasets/GSE96058-GPL11154_series_matrix.txt.gz) · [NextSeq matrix](datasets/GSE96058-GPL18573_series_matrix.txt.gz) |

## References

1. Brueffer C, Vallon-Christersson J, Grabau D, et al. Clinical value of RNA sequencing–based classifiers for prediction of the five conventional breast cancer biomarkers. *JCO Precision Oncology*. 2018. [Article](https://doi.org/10.1200/PO.17.00135) · [Local PDF](papers/01-brueffer-2018-scan-b-biomarker-classifiers.pdf)
2. Saghir H, Veerla S, Malmberg M, et al. How reliable are gene expression-based and immunohistochemical biomarkers assessed on a core-needle biopsy? A study of paired core-needle biopsies and surgical specimens in early breast cancer. *Cancers*. 2022. [Article](https://doi.org/10.3390/cancers14164000) · [Local PDF](papers/02-saghir-2022-scan-b-paired-biopsy.pdf)
3. Lundberg SM, Lee SI. A unified approach to interpreting model predictions. *NeurIPS*. 2017. [Article](https://arxiv.org/abs/1705.07874) · [Local PDF](papers/03-lundberg-lee-2017-shap.pdf)
4. Yeh CK, Hsieh CY, Suggala A, Inouye DI, Ravikumar PK. On the (in)fidelity and sensitivity of explanations. *NeurIPS*. 2019. [Article](https://proceedings.neurips.cc/paper/2019/hash/a7471fdc77b3435276507cc8f2dc2569-Abstract.html) · [Local PDF](papers/04-yeh-2019-explanation-fidelity-sensitivity.pdf)
5. Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement. *BMJ*. 2024. [Article](https://doi.org/10.1136/bmj-2023-078378) · [Local PDF](papers/05-collins-2024-tripod-ai.pdf)
