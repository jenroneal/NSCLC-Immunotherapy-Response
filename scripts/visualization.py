import matplotlib.pyplot as plt
import pandas as pd

# Establish regularization strengths
C_values = [0.01, 0.1, 0.5, 1.0]

# Establish mean training accuracy
training_accuracy = [0.4, 0.4, 1.0, 1.0]

# Establish mean validation accuracy
validation_accuracy = [0.4, 0.4, 13/15, 13/15]

# Make figure
plt.figure(figsize=(7, 5))

# Plot training accuracy
plt.plot(
    C_values,
    training_accuracy,
    marker="o",
    label="Training Accuracy"
)

# Plot validation accuracy
plt.plot(
    C_values,
    validation_accuracy,
    marker="s",
    label="Validation Accuracy"
)

# Establish axis labels
plt.xlabel("Regularization Parameter (C)")
plt.ylabel("Accuracy")

# Establish figure title
plt.title("Effect of L1 Regularization on LASSO Performance")

# Establish logarithmic scale for C values
plt.xscale("log")
plt.xticks(C_values, ["0.01", "0.1", "0.5", "1.0"])

# Establish accuracy range
plt.ylim(0, 1.05)

# Add legend
plt.legend()

# Adjust figure layout
plt.tight_layout()

# Save figure
plt.savefig("results/lasso_accuracy.png", dpi=300)

# Close figure
plt.close()

# Load metadata
metadata = pd.read_csv("data/processed/resis_metadata.csv")

# Examine metadata dimensions
print("Metadata dimensions:", metadata.shape)

# Examine metadata columns
print("Metadata columns:", metadata.columns)

# Examine quality control metrics
print(metadata[["nCount_RNA", "nFeature_RNA"]].describe())

# Make quality control plots
figure, plots = plt.subplots(1, 2, figsize=(12, 5))

# Plot RNA counts per cell
plots[0].hist(
    metadata["nCount_RNA"],
    bins=50,
    edgecolor="black"
)

# Establish RNA count plot labels
plots[0].set_xlabel("RNA Counts per Cell")
plots[0].set_ylabel("Frequency")
plots[0].set_title("RNA Count Distribution")

# Plot detected genes per cell
plots[1].hist(
    metadata["nFeature_RNA"],
    bins=50,
    edgecolor="black"
)

# Establish gene count plot labels
plots[1].set_xlabel("Detected Genes per Cell")
plots[1].set_ylabel("Frequency")
plots[1].set_title("Gene Count Distribution")

# Adjust figure layout
plt.tight_layout()

# Save figure
plt.savefig("results/qc_distribution.png", dpi=300)

# Close figure
plt.close()
