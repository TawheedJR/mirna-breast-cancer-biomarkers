# miRNA biomarkers of breast carcinoma (TCGA-BRCA)

Which microRNAs are expressed differently in breast tumors than in normal breast tissue, and how well do they tell the two apart?

This is the analysis from my B.Sc. thesis in Computer Science and Engineering at the German University in Cairo (2025), supervised by Dr. Mohamed Hamed. It uses miRNA-seq counts for 1,207 TCGA breast cancer samples. It finds the differentially expressed miRNAs (DEMs) with DESeq2, then trains three classifiers on them.

The write-up is in [paper.pdf](paper.pdf) (IEEE format, 7 pages), updated to the corrected results below.

![Volcano plot](results/figures/volcano.png)

## Data

| | Samples |
|---|---|
| Primary tumor | 1,096 (1,091 after removing 5 duplicate files) |
| Solid tissue normal | 104 |
| Metastatic | 7 (not used: too few for their own group) |

Each file holds read counts for the 1,881 miRNA precursors in miRBase 21. [data/README.md](data/README.md) explains how to download them from the GDC.

## Method

1. **Load the counts.** Every file is matched to its sample through the GDC sample sheet, and the script stops if any file is unmatched. Duplicate files of the same sample are removed.
2. **Filter low counts.** Keep miRNAs with at least 10 reads in at least 104 samples (the size of the normal group), which leaves **381 of 1,881**.
3. **Differential expression** with DESeq2, tumor vs normal, with normal as the reference. A DEM has a Benjamini-Hochberg adjusted p-value below 0.05 and a fold change of at least 2 (|log2FC| ≥ 1).
4. **Variance-stabilising transform** for the PCA and the heatmap. It is computed blind to the labels.
5. **Machine learning,** set up so the test set stays unseen:
   - **The split is by patient, not by sample.** 103 of the 104 normal samples come from patients whose tumor is also in the data, and 13 patients have two tumor samples. Every sample of a patient goes to the same side, so no patient is in both training and test. The split is stratified, so the test set keeps the same tumor/normal ratio.
   - Everything is learned from the training patients only:
     - the features, which are the DEMs that DESeq2 finds on the training samples
     - the normalisation (DESeq2 size factors and the variance-stabilising transform), which is then applied to the test samples
     - the scaling of the features
   - The models are a random forest (each tree draws equal numbers of tumors and normals), a linear SVM and a LASSO logistic regression. LASSO's λ is chosen by 10-fold CV, with the folds also split by patient. The SVM and LASSO use balanced class weights.
   - Every model reports P(tumor). Because 91% of samples are tumors, accuracy alone is misleading, so the models are also scored on balanced accuracy, sensitivity, specificity and ROC AUC.
   - Two evaluations:
     - one held-out test set (30% of the patients), used for the ROC curves and feature importance
     - 5-fold cross-validation repeated 5 times, also split by patient. The whole pipeline, feature selection included, is refitted in each of the 25 folds. This shows how much the scores change from one split to the next.

## Results

**154 DEMs: 93 higher in tumor, 61 lower** ([results/dems.csv](results/dems.csv)).

The strongest ones agree with the breast cancer literature:
- **Higher in tumor:** miR-21, miR-96, miR-182, miR-183, the miR-200 family (miR-200a/b/c, miR-141, miR-429) and miR-155.
- **Lower in tumor:** miR-139, miR-145, miR-486, miR-451a, miR-125b, miR-99a, miR-10b and miR-378a.

| PCA | Top 50 DEMs |
|---|---|
| ![PCA](results/figures/pca_2d.png) | ![Heatmap](results/figures/heatmap_top50_dems.png) |

**Repeated cross-validation** (5 folds × 5 repeats, split by patient; mean ± SD over the 25 test folds, worst fold in brackets):

| Model | ROC AUC | Balanced accuracy | Sensitivity (tumor) | Specificity (normal) |
|---|---|---|---|---|
| Random forest | 0.990 ± 0.018 (0.953) | 0.982 ± 0.016 | 0.987 ± 0.006 | 0.977 ± 0.031 |
| Linear SVM | 0.990 ± 0.017 (0.954) | 0.973 ± 0.021 | 0.996 ± 0.004 | 0.950 ± 0.042 |
| LASSO logistic regression | 0.991 ± 0.015 (0.957) | 0.989 ± 0.010 | 0.987 ± 0.008 | 0.990 ± 0.020 |

**Held-out test set** (327 patients: 333 tumor samples and 33 normal samples; 152 DEM features from the training patients). The 95% intervals (Wilson) show how little 33 normal samples can pin down:

| Model | Balanced accuracy | Sensitivity (tumor) | Specificity (normal) | ROC AUC |
|---|---|---|---|---|
| Random forest | 0.976 | 0.982 (0.961–0.992) | 0.970 (0.847–0.995) | 0.972 |
| Linear SVM | 0.970 | 1.000 (0.989–1.000) | 0.939 (0.804–0.983) | 0.971 |
| LASSO logistic regression | 0.977 | 0.985 (0.965–0.994) | 0.970 (0.847–0.995) | 0.987 |

Full tables: [results/ml_cv_summary.csv](results/ml_cv_summary.csv), [results/ml_cv_folds.csv](results/ml_cv_folds.csv) and [results/ml_test_metrics.csv](results/ml_test_metrics.csv). The held-out AUCs sit a little below the cross-validation mean but inside its range. The ROC curves show why: all three models score one of the 33 normal samples as more tumor-like than most tumors. With so few normals, one sample like that costs about 0.03 of AUC. Tissue sampled next to a tumor can contain some tumor cells, which may explain it.

**Which miRNAs matter.** On the held-out split LASSO keeps 11 of the 152 miRNAs, so a small panel is enough. Across the 25 cross-validation fits LASSO picks miR-21 every time, miR-10b in 24, miR-96 in 22 and miR-139 in 21 ([results/ml_lasso_stability.csv](results/ml_lasso_stability.csv)). The random forest also ranks miR-139, miR-96, miR-21 and miR-10b in its top 10, so these four are the most dependable markers here. The linear SVM spreads its weight across many correlated miRNAs and ranks a different set first ([results/ml_feature_importance.csv](results/ml_feature_importance.csv), [figure](results/figures/feature_importance_top10.png)).

Separating tumor from normal tissue is an easy task for miRNA profiles, so these scores show the signal is real. They are not a diagnostic test. The normal samples are tissue next to the tumor, from the same patients. Tumor and normal samples may also have been sequenced in different batches, which this analysis does not check, so part of the difference could be technical.

![ROC curves](results/figures/roc_curves.png)

### Functional enrichment

The 154 DEMs ([results/dems_for_tam.txt](results/dems_for_tam.txt)) were run through [TAM 2.0](http://www.lirmed.com/tam2/) overrepresentation analysis against its default background of 2,054 miRNAs. Each TAM category was corrected separately with Benjamini-Hochberg.

- **Functions:** 84 terms have FDR < 0.05. The strongest are inflammation (47 DEMs, FDR 3e-24), cell proliferation, cell cycle, cell death, stem-cell regulation, immune response and epithelial-to-mesenchymal transition. These are the processes miR-21, miR-155, the miR-200 family and miR-10b are known for.
- **Diseases:** 336 terms have FDR < 0.05. Breast carcinoma is second (100 of its 348 miRNAs, FDR 3e-42), behind hepatocellular carcinoma. Most of the top terms are carcinomas, because cancer-associated miRNAs overlap heavily between tumor types.

![TAM 2.0 enrichment](results/figures/tam2_enrichment.png)

Full table: [results/tam2_enrichment.csv](results/tam2_enrichment.csv). TAM's own output is in [results/tam2_raw_output.tsv](results/tam2_raw_output.tsv).

**About TAM's p-values.** TAM 2.0 reports P(X > k) for its hypergeometric test where it should report P(X ≥ k). Its p-values match P(X > k) to within rounding for every term. This makes every p-value too small, and gives p = 0 to any set whose members are all DEMs (for example 2 of 2), so small sets crowd the top of TAM's ranking. [R/tam_enrichment.R](R/tam_enrichment.R) recomputes P(X ≥ k) from TAM's own counts and redoes the FDR.

## Corrections to the thesis version

The thesis ran an earlier version of this script. It had bugs that change the results:

- **Scrambled labels in the DESeq2 step.** The expression columns were renamed to sample IDs, but the sample sheet was never reordered to match. DESeq2 pairs labels with columns by position, so 96 of the 104 normal samples were analysed as tumors. That run found only **18 weak DEMs**, all with small fold changes, and several with the wrong direction (miR-9 higher in normal tissue). With the labels matched it finds **154**. The enrichment, volcano plot and heatmap in the thesis came from those 18. They are replaced here and in [paper.pdf](paper.pdf).
- **LASSO predictions were flipped.** The model gives P(normal), and the code labelled every sample with P > 0.5 as a tumor. This produced the thesis's LASSO accuracy of 0.025 and recall of 0.009. The random forest and SVM also scored the normal-class probability. The ROC package's automatic direction setting hid all of this in the AUCs.
- **ML set-up.**
  - Features were chosen using every sample, test set included.
  - The split was by sample and not stratified, so one patient's samples could be on both sides.
  - There was a single split, with no measure of how much the scores vary.
  - Accuracy, precision and recall were the only metrics, on data that is 91% tumors.
- **Smaller fixes:**
  - duplicate sample files are removed
  - normalization is VST, as the thesis describes (the old code used a log transform)
  - the ML part no longer depends on an undefined `dems_18.exp` object or on packages that were never loaded

## Running it

R 4.6 with the packages loaded at the top of [R/analysis.R](R/analysis.R) (DESeq2 and ComplexHeatmap from Bioconductor, the rest from CRAN). Exact versions are in [results/sessionInfo.txt](results/sessionInfo.txt).

```r
Rscript R/analysis.R
```

The full run takes a while, because the cross-validation refits the whole pipeline, DESeq2 included, 25 times. DESeq2 reports many outliers by Cook's distance, which is common in large TCGA cohorts. With this many samples DESeq2 replaces those counts and refits automatically.

Then, for the enrichment step (it reads TAM's saved output, so it needs no web access):

```r
Rscript R/tam_enrichment.R
```

## Credits

Data: The Cancer Genome Atlas (TCGA-BRCA), via the NCI Genomic Data Commons. The data-loading and DESeq2 steps follow the Multi-Omics course material by Dr. Mohamed Hamed (German University in Cairo).
