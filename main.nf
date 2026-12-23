nextflow.enable.dsl=2

// Establish input files
params.metadata = "data/raw/GSM8712033_metadata.csv.gz"
params.matrix = "data/raw/GSM8712033_matrix.txt.gz"

// Establish preprocessing process
process PREPROCESS {

    container 'nsclc-analysis:1.0'

    input:
    path metadata
    path matrix

    output:
    path "data/processed/exp_matrix.npz"
    path "data/processed/resis_metadata.csv"
    path "data/processed/gene_ids.csv"

    script:
    """
    mkdir -p data/raw data/processed

    ln -s ../../${metadata} data/raw/GSM8712033_metadata.csv.gz
    ln -s ../../${matrix} data/raw/GSM8712033_matrix.txt.gz

    python /app/scripts/preprocess.py
    """
}


// Establish normalization process
process NORMALIZE {

    container 'nsclc-analysis:1.0'

    input:
    path exp_matrix
    path metadata
    path gene_ids

    output:
    path "data/processed/resis_normalized.h5ad"

    script:
    """
    mkdir -p data/processed

    ln -s ../../${exp_matrix} data/processed/exp_matrix.npz
    ln -s ../../${metadata} data/processed/resis_metadata.csv
    ln -s ../../${gene_ids} data/processed/gene_ids.csv

    python /app/scripts/analysis.py
    """
}


// Establish sample-level partitioning process
process PARTITION {

    container 'nsclc-analysis:1.0'

    input:
    path normalized_data

    output:
    path "data/processed/resis_train.h5ad"
    path "data/processed/resis_test.h5ad"

    script:
    """
    mkdir -p data/processed

    ln -s ../../${normalized_data} data/processed/resis_normalized.h5ad

    python /app/scripts/data_prep.py
    """
}


// Establish gene expression aggregation process
process AGGREGATE {

    container 'nsclc-analysis:1.0'

    input:
    path train_data
    path test_data

    output:
    path "data/processed/X_train.csv"
    path "data/processed/X_test.csv"
    path "data/processed/y_train.csv"
    path "data/processed/y_test.csv"

    script:
    """
    mkdir -p data/processed

    ln -s ../../${train_data} data/processed/resis_train.h5ad
    ln -s ../../${test_data} data/processed/resis_test.h5ad

    python /app/scripts/aggregation.py
    """
}


// Establish classification process
process CLASSIFY {

    container 'nsclc-analysis:1.0'

    input:
    path X_train
    path X_test
    path y_train
    path y_test

    output:
    path "results/classification_results.txt"

    script:
    """
    mkdir -p data/processed results

    ln -s ../../${X_train} data/processed/X_train.csv
    ln -s ../../${X_test} data/processed/X_test.csv
    ln -s ../../${y_train} data/processed/y_train.csv
    ln -s ../../${y_test} data/processed/y_test.csv

    python /app/scripts/classification.py > results/classification_results.txt
    """
}


// Establish visualization process
process VISUALIZE {

    container 'nsclc-analysis:1.0'

    input:
    path metadata

    output:
    path "results/lasso_accuracy.png"
    path "results/qc_distribution.png"

    script:
    """
    mkdir -p data/processed results

    ln -s ../../${metadata} data/processed/resis_metadata.csv

    python /app/scripts/visualization.py
    """
}


// Establish workflow execution
workflow {

    // Establish raw data inputs
    metadata = Channel.fromPath(params.metadata, checkIfExists: true)
    matrix = Channel.fromPath(params.matrix, checkIfExists: true)

    // Execute preprocessing
    PREPROCESS(metadata, matrix)

    // Execute normalization
    NORMALIZE(
        PREPROCESS.out[0],
        PREPROCESS.out[1],
        PREPROCESS.out[2]
    )

    // Execute sample-level partitioning
    PARTITION(NORMALIZE.out)

    // Execute gene expression aggregation
    AGGREGATE(
        PARTITION.out[0],
        PARTITION.out[1]
    )

    // Execute classification
    CLASSIFY(
        AGGREGATE.out[0],
        AGGREGATE.out[1],
        AGGREGATE.out[2],
        AGGREGATE.out[3]
    )

    // Execute visualization
    VISUALIZE(PREPROCESS.out[1])
}
