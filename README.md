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
4. **Variance-stabilising transform**, used for the PCA, the heatmap and the ML features. It is computed blind to the labels.
5. **Machine learning,** set up so the test set stays unseen:
   - A stratified 70/30 split is made **before** choosing features, so the test set keeps the same tumor/normal ratio.
   - The features are the DEMs that DESeq2 finds on the **training samples only**.
   - Features are standardised with the training set's means and SDs.
   - The models are a random forest (each tree draws equal numbers of tumors and normals), a linear SVM and a LASSO logistic regression (λ chosen by 10-fold CV). The SVM and LASSO use balanced class weights.
   - Every model reports P(tumor). Because 91% of samples are tumors, accuracy alone is misleading, so the test set is scored on balanced accuracy, sensitivity, specificity and ROC AUC as well.

## Results

**154 DEMs: 93 higher in tumor, 61 lower** ([results/dems.csv](results/dems.csv)).

The strongest ones agree with the breast cancer literature:
- **Higher in tumor:** miR-21, miR-96, miR-182, miR-183, the miR-200 family (miR-200a/b/c, miR-141, miR-429) and miR-155.
- **Lower in tumor:** miR-139, miR-145, miR-486, miR-451a, miR-125b, miR-99a, miR-10b and miR-378a.

| PCA | Top 50 DEMs |
|---|---|
| ![PCA](results/figures/pca_2d.png) | ![Heatmap](results/figures/heatmap_top50_dems.png) |

**Classification on the held-out test set** (327 tumors, 31 normals; 155 DEM features):

| Model | Accuracy | Balanced accuracy | Sensitivity (tumor) | Specificity (normal) | ROC AUC |
|---|---|---|---|---|---|
| Random forest | 0.989 | 0.994 | 0.988 | 1.000 | 1.000 |
| Linear SVM | 0.989 | 0.965 | 0.994 | 0.935 | 0.999 |
| LASSO logistic regression | 0.989 | 0.994 | 0.988 | 1.000 | 0.999 |

LASSO keeps 16 of the 155 miRNAs, which means a small panel is enough. The random forest and LASSO both put miR-139, miR-21, miR-96 and miR-10b in their top 10. The linear SVM spreads its weight across many correlated miRNAs and ranks a different set first ([results/ml_feature_importance.csv](results/ml_feature_importance.csv), [figure](results/figures/feature_importance_top10.png)).

Separating tumor from normal tissue is an easy task for miRNA profiles, so these scores show the signal is real. They are not a diagnostic test. The 31 normal samples in the test set are also too few for tight specificity estimates.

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
- **ML set-up.** Features were chosen using every sample (test set included). The split was not stratified. Accuracy, precision and recall were the only metrics, on data that is 91% tumors.
- **Smaller fixes:**
  - duplicate sample files are removed
  - normalization is VST, as the thesis describes (the old code used a log transform)
  - the ML part no longer depends on an undefined `dems_18.exp` object or on packages that were never loaded

## Running it

R 4.6 with the packages loaded at the top of [R/analysis.R](R/analysis.R) (DESeq2 and ComplexHeatmap from Bioconductor, the rest from CRAN). Exact versions are in [results/sessionInfo.txt](results/sessionInfo.txt).

```r
Rscript R/analysis.R
```

The full run takes a few minutes. DESeq2 reports many outliers by Cook's distance, which is common in large TCGA cohorts. With this many samples DESeq2 replaces those counts and refits automatically.

Then, for the enrichment step (it reads TAM's saved output, so it needs no web access):

```r
Rscript R/tam_enrichment.R
```

## Credits

Data: The Cancer Genome Atlas (TCGA-BRCA), via the NCI Genomic Data Commons. The data-loading and DESeq2 steps follow the Multi-Omics course material by Dr. Mohamed Hamed (German University in Cairo).
