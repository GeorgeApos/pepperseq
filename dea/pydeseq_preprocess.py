import pandas as pd
import os

def preprocess_for_pydeseq(counts_file, metadata_file, output_dir):
    """
    Convert featureCounts output into a PyDESeq2-compatible count matrix + metadata.
    """
    os.makedirs(output_dir, exist_ok=True)

    df = pd.read_csv(counts_file, sep="\t", comment="#")

    remove = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
    sample_cols = [c for c in df.columns if c not in remove]

    count_matrix = df[["Geneid"] + sample_cols].copy()
    count_matrix = count_matrix.set_index("Geneid")

    count_matrix = count_matrix.astype(int)

    metadata = pd.read_csv(metadata_file, sep="\t")

    # Rename sample_id → sample for PyDESeq2
    metadata = metadata.rename(columns={"sample_id": "sample"})
    metadata = metadata.set_index("sample")

    # condition = treatment
    if "condition" not in metadata.columns:
        metadata["condition"] = metadata["treatment"]

    # Ensure order matches count matrix
    metadata = metadata.loc[count_matrix.columns]

    return count_matrix, metadata


if __name__ == "__main__":
    counts_file = r"C:\Users\geoap\Documents\WUR\groupproject_final\count\counts.txt"

    metadata_file = r"C:\Users\geoap\Documents\WUR\groupproject_final\dummy_data\metadata.csv"

    output_dir = r"C:\Users\geoap\Documents\WUR\groupproject_final\dea\preprocessed_output"

    count_matrix, metadata = preprocess_for_pydeseq(
        counts_file,
        metadata_file,
        output_dir
    )

    print("✔ Count matrix and metadata prepared for PyDESeq2.")
    print("\n🔍 Count matrix preview:")
    print(count_matrix.head())

    print("\n🔍 Metadata preview:")
    print(metadata)
