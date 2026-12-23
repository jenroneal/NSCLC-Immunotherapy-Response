import pandas as pd
import scipy.sparse as sp
import scanpy as sc

# Load processed expression matrix
exp_matrix = sp.load_npz("data/processed/exp_matrix.npz")

# Load resistance metadata
df_resistance = pd.read_csv(
    "data/processed/resis_metadata.csv", index_col=0
)

# Load gene identifiers
gene_ids = pd.read_csv("data/processed/gene_ids.csv")

# Verify dimensions
print(exp_matrix.shape)
print(df_resistance.shape)
print(gene_ids.shape)

# Combine gene expression and metadata
adata = sc.AnnData(
    X=exp_matrix.T.tocsr(),
    obs=df_resistance,
    var=gene_ids.set_index("gene_id")
)

# Inspect single-cell dataset
print(adata)

# Inspect cell quality metrics
qc_metrics = adata.obs[["nCount_RNA", "nFeature_RNA"]]

# Summarize quality metrics
print(qc_metrics.describe())

# Calculate total expression counts per cell
total_counts = adata.X.sum(axis=1).A1

# Compare calculated counts with original QC metrics
print(total_counts[:5])
print(adata.obs["nCount_RNA"].head())

# Verify agreement between calculated and reported counts
print((total_counts == adata.obs["nCount_RNA"].to_numpy()).mean())

# Normalize total RNA counts per cell
sc.pp.normalize_total(adata, target_sum=10000)

# Verify normalization
norm_counts = adata.X.sum(axis=1).A1

print(norm_counts[:5])
print(norm_counts.min())
print(norm_counts.max())

# Log transform normalized expression counts
sc.pp.log1p(adata)

# Inspect transformed expression values
print(adata.X.min())
print(adata.X.max())

# Save normalized single-cell expression data
adata.write_h5ad("data/processed/resis_normalized.h5ad")
