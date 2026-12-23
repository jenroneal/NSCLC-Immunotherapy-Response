import scanpy as sc
import pandas as pd
import numpy as np

# Load normalized training and testing datasets
adata_train = sc.read_h5ad("data/processed/resis_train.h5ad")
adata_test = sc.read_h5ad("data/processed/resis_test.h5ad")

# Extract unique sample identifiers
train_ids = adata_train.obs["orig.ident"].unique()
test_ids = adata_test.obs["orig.ident"].unique()

# Verify the number of samples in each dataset
print("Training samples:", len(train_ids))
print("Testing samples:", len(test_ids))

# Calculate mean gene expression for each sample
def aggregate_expression(adata):

    # Create lists to store mean expression and sample IDs
    mean_expr = []
    sample_ids = []

    # CYcle  through each sample
    for sample in adata.obs["orig.ident"].unique():

        # Extract cells associated with each sample
        sample_cells = adata[adata.obs["orig.ident"] == sample]

        # Calculate mean expression across cells for each gene
        gene_mean = np.asarray(sample_cells.X.mean(axis=0)).flatten()

        # Append mean expression and sample ID to lists
        mean_expr.append(gene_mean)
        sample_ids.append(sample)

    # Convert aggregated expression data to a dataframe
    return pd.DataFrame(
        mean_expr,
        index=sample_ids,
        columns=adata.var_names
    )

# Aggregate mean expression for training and testing datasets
X_train = aggregate_expression(adata_train)
X_test = aggregate_expression(adata_test)

# Inspect dimensions after aggregation
print("Aggregated training dataset:", X_train.shape)
print("Aggregated testing dataset:", X_test.shape)

# Extract sample identifiers and corresponding classification labels
train_labels = adata_train.obs[["orig.ident", "SubType"]].drop_duplicates()
test_labels = adata_test.obs[["orig.ident", "SubType"]].drop_duplicates()

# Align classification labels with aggregated expression data
y_train = train_labels.set_index("orig.ident").loc[X_train.index, "SubType"]
y_test = test_labels.set_index("orig.ident").loc[X_test.index, "SubType"]

# Verify classification labels
print(y_train)
print(y_test)

# Verify that sample identifiers are unique
print("Unique training samples:", X_train.index.is_unique)
print("Unique testing samples:", X_test.index.is_unique)

# Verify alignment of expression data and classification labels
print("Training alignment:", X_train.index.equals(y_train.index))
print("Testing alignment:", X_test.index.equals(y_test.index))

# Check for missing classification labels
print("Missing training labels:", y_train.isna().sum())
print("Missing testing labels:", y_test.isna().sum())

# Save aggregated gene expression data
X_train.to_csv("data/processed/X_train.csv")
X_test.to_csv("data/processed/X_test.csv")

# Save corresponding classification labels
y_train.to_csv("data/processed/y_train.csv")
y_test.to_csv("data/processed/y_test.csv")

# Confirm files have been saved
print("Aggregated expression data and classification labels saved.")
