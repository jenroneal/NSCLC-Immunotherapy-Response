import pandas as pd
import numpy as np
from sklearn.feature_selection import VarianceThreshold
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold, cross_validate
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.metrics import (
    make_scorer,
    recall_score,
    accuracy_score,
    balanced_accuracy_score,
    roc_auc_score,
    confusion_matrix
)
from sklearn.ensemble import RandomForestClassifier

# Load aggregated training expression data
X_train = pd.read_csv("data/processed/X_train.csv", index_col=0)

# Load corresponding classification labels
y_train = pd.read_csv("data/processed/y_train.csv", index_col=0)["SubType"]

# Inspect dimensions of training data
print("Training expression data:", X_train.shape)
print("Training labels:", y_train.shape)

# Inspect classification distribution
print(y_train.value_counts())

# Calculate gene expression variance across training samples
variance = X_train.var(axis=0)

# Inspect the distribution of gene expression variance
print(variance.describe())

# Determine the number of genes with zero variance
print("Genes with zero variance:", (variance == 0).sum())

# Determine the number of genes with nonzero variance
print("Genes with nonzero variance:", (variance > 0).sum())

# Calculate gene expression variance across training samples
variance = X_train.var(axis=0)

# Inspect the distribution of gene expression variance
print(variance.describe())

# Determine the number of genes with zero variance
print("Genes with zero variance:", (variance == 0).sum())

# Determine the number of genes with nonzero variance
print("Genes with nonzero variance:", (variance > 0).sum())

# Make a threshold to remove genes with zero variance
variance_filter = VarianceThreshold(threshold=0.0)

# Standardize gene expression features
scaler = StandardScaler()

# Build classification performance metrics
scoring = {
    "accuracy": "accuracy",
    "sensitivity": make_scorer(recall_score, pos_label="PD"),
    "specificity": make_scorer(recall_score, pos_label="DR"),
    "roc_auc": "roc_auc"
}

# Make 3 fold cross validation
cv = StratifiedKFold(n_splits=3, shuffle=True, random_state=42)

# Make LASSO logistic regression pipeline
lasso = Pipeline([
    ("variance", variance_filter),
    ("scaler", scaler),
    ("classifier", LogisticRegression(
        l1_ratio=1.0,
        solver="liblinear",
        C=1.0,
        random_state=42,
        max_iter=1000
    ))
])

C_values = [0.01, 0.1, 0.5, 1.0]

# Cycle through each regularization strength
for C in C_values:

    # Update regularization strength
    lasso.set_params(classifier__C=C)

    # Evaluate LASSO using stratified 3 fold cross validation
    lasso_results = cross_validate(
        lasso,
        X_train,
        y_train,
        cv=cv,
        scoring=scoring,
        return_train_score=True,
        return_estimator=True
    )

    # Inspect training and validation performance
    print("\nC value:", C)
    print("Training accuracy:", lasso_results["train_accuracy"])
    print("Validation accuracy:", lasso_results["test_accuracy"])
    print("Sensitivity:", lasso_results["test_sensitivity"])
    print("Specificity:", lasso_results["test_specificity"])
    print("ROC-AUC:", lasso_results["test_roc_auc"])
# Determine the number of selected genes in each fold
    selected_genes = []

    for estimator in lasso_results["estimator"]:
        coefficients = estimator.named_steps["classifier"].coef_
        selected_genes.append(np.count_nonzero(coefficients))

    print("Selected genes per fold:", selected_genes)

    # Identify selected genes for C=0.5
    if C == 0.5:

        # Cycle through each fitted model
        for fold, estimator in enumerate(lasso_results["estimator"], start=1):

            # Retrieve genes retained after variance filtering
            retained_genes = X_train.columns[
                estimator.named_steps["variance"].get_support()
            ]

            # Extract gene coefficients
            coefficients = estimator.named_steps["classifier"].coef_.flatten()

            # Identify genes with nonzero coefficients
            genes = retained_genes[coefficients != 0]

            # Extract coefficients of selected genes
            gene_coefficients = coefficients[coefficients != 0]

            # Create dataframe of selected genes and coefficients
            gene_results = pd.DataFrame({
                "Gene": genes,
                "Coefficient": gene_coefficients
            })

            # Inspect classification order
            print("\nFold:", fold)
            print(estimator.named_steps["classifier"].classes_)

            # Inspect selected genes and coefficients
            print(gene_results)

# Make Ridge logistic regression pipeline
ridge = Pipeline([
    ("variance", VarianceThreshold(threshold=0.0)),
    ("scaler", StandardScaler()),
    ("classifier", LogisticRegression(
        l1_ratio=0.0,
        solver="liblinear",
        C=1.0,
        random_state=42,
        max_iter=1000
    ))
])

# Cycle through each regularization strength
for C in C_values:
    # Update regularization strength
    ridge.set_params(classifier__C=C)

    # Evaluate Ridge using stratified 3 fold cross validation
    ridge_results = cross_validate(
        ridge,
        X_train,
        y_train,
        cv=cv,
        scoring=scoring,
        return_train_score=True,
        return_estimator=True
    )

    # Inspect training and validation performance
    print("\nRidge C value:", C)
    print("Training accuracy:", ridge_results["train_accuracy"])
    print("Validation accuracy:", ridge_results["test_accuracy"])
    print("Sensitivity:", ridge_results["test_sensitivity"])
    print("Specificity:", ridge_results["test_specificity"])
    print("ROC-AUC:", ridge_results["test_roc_auc"])

    # Inspect coefficient magnitude across folds
    coefficient_norms = []

    # Cycle through each fitted model
    for estimator in ridge_results["estimator"]:
        coefficients = estimator.named_steps["classifier"].coef_
        coefficient_norms.append(np.linalg.norm(coefficients))

    print("Coefficient norms:", coefficient_norms)

# Make Random Forest parameters
num_trees = 500
tree_depth = 3
min_leaf_samples = 2
features_per_split = "sqrt"

# Make Random Forest classification pipeline
random_forest = Pipeline([
    ("variance", VarianceThreshold(threshold=0.0)),
    ("classifier", RandomForestClassifier(
        n_estimators=num_trees,
        max_depth=tree_depth,
        min_samples_leaf=min_leaf_samples,
        max_features=features_per_split,
        random_state=42
    ))
])

# Inspect Random Forest using stratified 3 fold cross validation
# Establish different levels of tree complexity
tree_parameters = [
    (None, 1),
    (3, 2),
    (2, 3)
]

# Cycle through each level of tree complexity
for depth, leaf_samples in tree_parameters:
    # Update Random Forest parameters
    random_forest.set_params(
        classifier__max_depth=depth,
        classifier__min_samples_leaf=leaf_samples
    )

    # Inspect Random Forest using stratified 3 fold cross validation
    rf_results = cross_validate(
        random_forest,
        X_train,
        y_train,
        cv=cv,
        scoring=scoring,
        return_train_score=True,
        return_estimator=True
    )

    # Inspect training and validation performance
    print("\nRandom Forest results:")
    print("Maximum tree depth:", depth)
    print("Minimum leaf samples:", leaf_samples)
    print("Training accuracy:", rf_results["train_accuracy"])
    print("Validation accuracy:", rf_results["test_accuracy"])
    print("Sensitivity:", rf_results["test_sensitivity"])
    print("Specificity:", rf_results["test_specificity"])
    print("ROC-AUC:", rf_results["test_roc_auc"])


# Make final model parameters
lasso_C = 0.5
ridge_C = 0.01
final_depth = 3
final_leaf_samples = 2

# Update LASSO parameters
lasso.set_params(classifier__C=lasso_C)

# Update Ridge parameters
ridge.set_params(classifier__C=ridge_C)

# Update Random Forest parameters
random_forest.set_params(
    classifier__max_depth=final_depth,
    classifier__min_samples_leaf=final_leaf_samples
)

# Load aggregated test expression data
X_test = pd.read_csv(
    "data/processed/X_test.csv",
    index_col=0
)

# Load corresponding classification labels
y_test = pd.read_csv(
    "data/processed/y_test.csv",
    index_col=0
)["SubType"]

# Inspect dimensions of test data
print("\nTest expression data:", X_test.shape)
print("Test labels:", y_test.shape)

# Confirm alignment of test data
print("Sample alignment:", X_test.index.equals(y_test.index))
print("Gene alignment:", X_train.columns.equals(X_test.columns))

# Fit finalized models using all training samples
lasso.fit(X_train, y_train)
ridge.fit(X_train, y_train)
random_forest.fit(X_train, y_train)

# Generate classification predictions
lasso_predictions = lasso.predict(X_test)
ridge_predictions = ridge.predict(X_test)
rf_predictions = random_forest.predict(X_test)

# Create dataframe to compare classification results
test_results = pd.DataFrame({
    "Actual": y_test,
    "LASSO": lasso_predictions,
    "Ridge": ridge_predictions,
    "Random Forest": rf_predictions
})

# Inspect classification results
print("\nTest classification results:")
print(test_results)


# Make selected models for performance evaluation
selected_models = {
    "LASSO": lasso,
    "Ridge": ridge,
    "Random Forest": random_forest
}

# Cycle through each selected model
for classifier_name, classifier in selected_models.items():
    # Retrieve classification predictions
    predicted_labels = test_results[classifier_name]

    # Calculate predicted probabilities for PD
    predicted_probabilities = classifier.predict_proba(X_test)[:, 1]
    # Verify classification order
    print("\nClassification order:", classifier.classes_)

    # Inspect predicted probabilities for each test sample
    probability_results = pd.DataFrame({
        "Actual": y_test,
        "Predicted": predicted_labels,
        "PD Probability": predicted_probabilities
    })

    print(probability_results)

    # Examine test performance
    print("\nTest performance:", classifier_name)
    print("Accuracy:", accuracy_score(y_test, predicted_labels))
    print("Sensitivity:", recall_score(y_test, predicted_labels, pos_label="PD"))
    print("Specificity:", recall_score(y_test, predicted_labels, pos_label="DR"))
    print("Balanced accuracy:", balanced_accuracy_score(y_test, predicted_labels))
    print("ROC-AUC:", roc_auc_score(y_test == "PD", predicted_probabilities))

    # Inspect confusion matrix
    print("Confusion matrix:")
    print(confusion_matrix(y_test, predicted_labels, labels=["DR", "PD"]))
