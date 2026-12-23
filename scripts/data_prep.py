import pandas as pd
import scanpy as sc
from sklearn.model_selection import train_test_split

adata = sc.read_h5ad("data/processed/resis_normalized.h5ad")

# Extract unique sample identifiers and resistance labels
df_samples = adata.obs[["orig.ident", "SubType"]].drop_duplicates()

# Inspect sample identifiers and resistance group distribution
print(df_samples)
print(df_samples["SubType"].value_counts())

# Verify the total number of unique samples
print("Unique samples:", df_samples["orig.ident"].nunique())

# Perform sample-level train/test split
train_samples, test_samples = train_test_split(
    df_samples,
    test_size=0.25,
    random_state=42,
    stratify=df_samples["SubType"]
)

# Inspect resistance group distribution in the training set
print("Training samples:")
print(train_samples["SubType"].value_counts())

# Inspect resistance group distribution in the testing set
print("Testing samples:")
print(test_samples["SubType"].value_counts())

# Check overlapping sample identifiers between training and testing sets
overlap = set(train_samples["orig.ident"]) & set(test_samples["orig.ident"])

# Verify no samples are shared between datasets
print("Overlapping samples:", len(overlap))

# Subset normalized expression data using training sample identifiers
adata_train = adata[
    adata.obs["orig.ident"].isin(train_samples["orig.ident"])
].copy()

# Subset normalized expression data using testing sample identifiers
adata_test = adata[
    adata.obs["orig.ident"].isin(test_samples["orig.ident"])
].copy()

# Inspect the dimensions of the training and testing datasets
print("Training dataset:", adata_train.shape)
print("Testing dataset:", adata_test.shape)

# Verify the total number of cells after splitting
print("Total cells:", adata_train.n_obs + adata_test.n_obs)

# Save training and testing expression datasets
adata_train.write_h5ad("data/processed/resis_train.h5ad")
adata_test.write_h5ad("data/processed/resis_test.h5ad")

# Confirm datasets have been saved
print("Training and testing datasets saved.")
