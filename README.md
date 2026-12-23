# NSCLC Immunotherapy Response Prediction

# Classification of Immunotherapy Response Using Single-Cell RNA Sequencing

This repository contains a Python-based bioinformatics workflow for classification of immunotherapy response using single-cell RNA sequencing data from patients with non-small cell lung cancer (NSCLC).

The workflow incorporates single-cell data preprocessing, gene expression normalization, sample-level aggregation, supervised machine learning, and model performance evaluation.

## Biological Background

Although immunotherapy has improved treatment outcomes for patients with NSCLC, resistance remains a significant challenge.

Single-cell RNA sequencing allows for the examination of gene expression across individual cells within a heterogeneous population of immune cells. This project investigates whether pretreatment immune transcriptional profiles can distinguish between different responses to immunotherapy.

## Workflow Overview

The workflow performs the following steps:

1. Obtain single-cell gene expression data and associated metadata
2. Filter the dataset and convert expression data into a sparse matrix representation
3. Examine quality control metrics
4. Normalize gene expression and apply log transformation
5. Partition the training and testing datasets at the biological sample level
6. Aggregate gene expression across individual biological samples
7. Develop LASSO, Ridge, and Random Forest classification models
8. Evaluate model performance using stratified three-fold cross-validation
9. Examine regularization and model complexity
10. Evaluate classification performance using the testing dataset
11. Generate visualizations
12. Automate the workflow using Docker and Nextflow

## Dataset

The dataset was obtained from NCBI Gene Expression Omnibus (GEO) under accession number GSM8712033, associated with series GSE285888.

The dataset contains single-cell RNA sequencing data from peripheral blood mononuclear cells (PBMCs) collected from patients with NSCLC prior to immunotherapy.

Following data filtering, the dataset consisted of:

- 138,012 cells
- 28,911 genes
- 21 biological samples
- 13 PD samples
- 8 DR samples

The dataset partitions include:

- Training dataset: 15 biological samples
- Testing dataset: 6 biological samples

## Files

### `scripts/preprocess.py`

Python script containing data filtering, expression matrix alignment, and sparse matrix conversion.

### `scripts/analysis.py`

Python script containing quality control assessment, gene expression normalization, and log transformation.

### `scripts/data_prep.py`

Python script containing stratified sample-level partitioning.

### `scripts/aggregation.py`

Python script containing gene expression aggregation and classification label alignment.

### `scripts/classification.py`

Python script containing classification model development, cross-validation, feature selection, and classification performance evaluation.

### `scripts/visualization.py`

Python script containing quality control visualizations and visualization of previously recorded LASSO performance.

### `nsclc_environment.txt`

Python package dependencies and associated versions.

### `Dockerfile`

Instructions for establishing the containerized Python environment.

### `main.nf`

Nextflow script containing the automated bioinformatics workflow.

### `nextflow.config`

Configuration file containing Docker integration and workflow execution settings.

## Tools and Technologies

- Python
- Linux
- NumPy
- Pandas
- SciPy
- Scanpy
- AnnData
- Scikit-learn
- Matplotlib
- Docker
- Nextflow
- Git and GitHub
- LASSO and Ridge logistic regression
- Random Forest

## Example Results

Three classification models were evaluated using stratified three-fold cross-validation and a held-out testing dataset.

Model evaluation produced the following results:

| Metric | LASSO | Ridge | Random Forest |
|---|---:|---:|---:|
| Training Accuracy | 100% | 100% | 100% |
| Validation Accuracy | 86.7% | 80.0% | 80.0% |
| Test Accuracy | 50.0% | 50.0% | 66.7% |
| Test Sensitivity | 25.0% | 25.0% | 50.0% |
| Test Specificity | 100% | 100% | 100% |
| Test Balanced Accuracy | 62.5% | 62.5% | 75.0% |
| Test ROC-AUC | 0.500 | 0.500 | 0.500 |

Increasing L1 regularization reduced the mean number of genes selected by LASSO by approximately 72% while maintaining a validation accuracy of 86.7%.

![LASSO Classification Performance](results/lasso_accuracy.png)

Although the initial cross-validation results appeared promising, the reduction in classification performance across the testing dataset suggests limited model generalizability.

## Usage

Docker, Nextflow, and a compatible version of Java are required to execute the automated workflow.

Download the following supplementary files from NCBI GEO accession GSM8712033:

- `GSM8712033_metadata.csv.gz`
- `GSM8712033_matrix.txt.gz`

Create the raw data directory:

```bash
mkdir -p data/raw
```

Place both files within the `data/raw/` directory.

Build the Docker image:

```bash
docker build -t nsclc-analysis:1.0 .
```

Execute the Nextflow workflow:

```bash
nextflow run main.nf
```

Classification results and visualizations are generated within `workflow_results/results/`.

The automated workflow was successfully executed in approximately 11 minutes and reproduced the held-out classification results obtained during the original analysis.

## References

- NCBI GEO: [GSE285888](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285888)
- NCBI GEO: [GSM8712033](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8712033)
- Scanpy: [https://scanpy.readthedocs.io/](https://scanpy.readthedocs.io/)
- Scikit-learn: [https://scikit-learn.org/](https://scikit-learn.org/)
- Docker: [https://www.docker.com/](https://www.docker.com/)
- Nextflow: [https://www.nextflow.io/](https://www.nextflow.io/)
