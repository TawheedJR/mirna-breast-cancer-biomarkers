# Data

The raw count files are not in this repository: 1,207 files, about 58 MB. They are open-access TCGA data and can be downloaded from the NCI Genomic Data Commons (GDC).

| File | What it is |
|---|---|
| `gdc_manifest.txt` | GDC manifest of the 1,207 files used (TCGA-BRCA, miRNA Expression Quantification, downloaded 2025-03-18) |
| `gdc_sample_sheet.tsv` | GDC sample sheet: file ID, file name, sample ID and sample type for each file |

## Download

With the [GDC Data Transfer Tool](https://gdc.cancer.gov/access-data/gdc-data-transfer-tool):

```bash
gdc-client download -m data/gdc_manifest.txt -d data/raw
```

The tool saves each file as `data/raw/<File ID>/<File Name>`. The analysis script finds them there and matches each one to its sample through the sample sheet. Files renamed to `<File ID>.mirbase21.mirnas.quantification.txt` also work.

To read the data from somewhere else, set `MIRNA_DATA_DIR` (and `MIRNA_SAMPLE_SHEET`) before running `Rscript R/analysis.R`.
