import pandas as pd
import gzip
import numpy as np
import scipy.sparse as sp

# Load single-cell data
df = pd.read_csv("data/raw/GSM8712033_metadata.csv.gz", index_col=0)

# Inspect dataset dimensions
print(df.shape)

# Preview the first five rows
print(df.head())

# Select primary and acquired resistance groups
df_resistance = df[df["SubType"].isin(["PD", "DR"])].copy()

# Inspect dimensions and class distribution
print(df_resistance.shape)
print(df_resistance["SubType"].value_counts())

# Inspect number of patients per resistance group
print(df_resistance.groupby("SubType")["orig.ident"].nunique())

# Inspect cell identifiers in gene expression matrix
with gzip.open("data/raw/GSM8712033_matrix.txt.gz", "rt") as file:
    cell_ids = file.readline().split()

print(len(cell_ids))
print(cell_ids[:5])

# Remove quotation marks from cell identifiers
cell_ids = [cell.strip('"') for cell in cell_ids]

# Identify cells that belong to the resistance groups
cell_mask = pd.Index(cell_ids).isin(df_resistance.index)

# Verify number of matching cells
print(cell_mask.sum())

# Check for duplicate cell identifiers
print(pd.Index(cell_ids).is_unique)
print(df_resistance.index.is_unique)

# Retain cell identifiers from resistance groups
resistance_cells = pd.Index(cell_ids)[cell_mask]

# Align metadata with gene expression matrix
df_resistance = df_resistance.loc[resistance_cells]

# Verify cell alignment
print(df_resistance.index.equals(resistance_cells))

# Inspect gene expression values
with gzip.open("data/raw/GSM8712033_matrix.txt.gz", "rt") as file:
    next(file)
    gene_row = file.readline().split()

# Separate gene identifier from expression counts
gene_id = gene_row[0].strip('"')
exp_counts = np.array(gene_row[1:], dtype=np.int32)

# Inspect gene expression data
print(gene_id)
print(exp_counts.shape)
print(exp_counts[:20])

# Retain expression counts for resistance groups
resis_counts = exp_counts[cell_mask]

# Inspect filtered expression counts
print(resis_counts.shape)
print(np.count_nonzero(resis_counts))

# Convert filtered expression counts to a sparse matrix
sparse_counts = sp.csr_matrix(resis_counts)

# Inspect sparse matrix
print(sparse_counts.shape)
print(sparse_counts.nnz)

# Initialize lists for gene identifiers and sparse counts
gene_ids = []
sparse_rows = []

# Process all genes
# Process all genes
with gzip.open("data/raw/GSM8712033_matrix.txt.gz", "rt") as file:
    next(file)

    for i, row in enumerate(file):
        gene_row = row.split()
        gene_id = gene_row[0].strip('"')
        exp_counts = np.array(gene_row[1:], dtype=np.int32)

        resis_counts = exp_counts[cell_mask]
        sparse_counts = sp.csr_matrix(resis_counts)

        gene_ids.append(gene_id)
        sparse_rows.append(sparse_counts)

        # Monitor processing progress
        if (i + 1) % 1000 == 0:
            print(f"Processed {i + 1} genes", flush=True)

# Combine sparse rows into one expression matrix
exp_matrix = sp.vstack(sparse_rows, format="csr")

# Inspect expression matrix
print(exp_matrix.shape)
print(len(gene_ids))
print(exp_matrix.nnz)

# Save filtered gene expression matrix
sp.save_npz("data/processed/exp_matrix.npz", exp_matrix)

# Save filtered metadata
df_resistance.to_csv("data/processed/resis_metadata.csv")

# Save gene identifiers
pd.Series(gene_ids, name="gene_id").to_csv(
    "data/processed/gene_ids.csv", index=False
)
