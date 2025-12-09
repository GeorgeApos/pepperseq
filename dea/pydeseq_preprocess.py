import pandas as pd
import os

import pandas as pd
import os

def preprocess_for_pydeseq(counts_file, metadata_file, output_dir, samples_to_keep=None):
    """
    Convert featureCounts output into a PyDESeq2-compatible count matrix + metadata.

    Parameters
    ----------
    counts_file : str
        Path to combined featureCounts counts.txt (Geneid + all sample columns)

    metadata_file : str
        Path to filtered metadata file (samples.csv)

    output_dir : str
        Directory where intermediate processed files may be stored

    samples_to_keep : list[str], optional
        List of sample IDs to keep (for timepoint-specific DE analysis).
        If None → keep all samples.

    Returns
    -------
    count_matrix : DataFrame
        Genes x Samples count matrix

    metadata : DataFrame
        Metadata indexed by sample ID, matching columns in count_matrix
    """

    os.makedirs(output_dir, exist_ok=True)

    # -------------------------------------------------------------
    # Load counts
    # -------------------------------------------------------------
    df = pd.read_csv(counts_file, sep="\t", comment="#")

    # Columns that featureCounts adds but we do NOT need
    remove = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
    sample_cols_raw = [c for c in df.columns if c not in remove]

    # -------------------------------------------------------------
    # Clean column names (remove .bam/.sam/_1/_2 etc.)
    # -------------------------------------------------------------
    def clean_name(x):
        base = os.path.basename(x)  # e.g. SRR8692579_hisat2.bam
        no_ext = (
            base.replace("_hisat2.bam", "")
            .replace("_Aligned.out.bam", "")
            .replace("_Aligned.sortedByCoord.out.bam", "")
            .replace(".bam", "")
            .replace(".sam", "")
            .replace("_1", "")
            .replace("_2", "")
        )
        return no_ext

    sample_cols_clean = [clean_name(c) for c in sample_cols_raw]

    # Rename raw → clean
    df = df.rename(columns=dict(zip(sample_cols_raw, sample_cols_clean)))

    # All sample names available
    all_samples = sample_cols_clean

    # -------------------------------------------------------------
    # If we restrict samples (timepoint-specific run)
    # -------------------------------------------------------------
    if samples_to_keep is not None:
        samples_to_keep = list(samples_to_keep)

        # Safety check: remove samples not present
        samples_to_keep = [s for s in samples_to_keep if s in all_samples]

        if len(samples_to_keep) < 2:
            raise ValueError(
                f"❌ At least 2 samples required after filtering. Got: {samples_to_keep}"
            )
    else:
        samples_to_keep = all_samples

    # -------------------------------------------------------------
    # Build count matrix (genes x samples)
    # -------------------------------------------------------------
    count_matrix = df[["Geneid"] + samples_to_keep].copy()
    count_matrix = count_matrix.set_index("Geneid")
    count_matrix = count_matrix.astype(int)

    # -------------------------------------------------------------
    # Load metadata and filter to match the samples
    # -------------------------------------------------------------
    metadata = pd.read_csv(metadata_file, sep="\t")

    # Rename sample_id → sample for PyDESeq2
    metadata = metadata.rename(columns={"sample_id": "sample"})

    # Set index to sample ID
    metadata = metadata.set_index("sample")

    # Ensure condition column exists
    if "condition" not in metadata.columns:
        # default fallback: use treatment column
        metadata["condition"] = metadata["treatment"]

    # Filter metadata to only selected samples
    metadata = metadata.loc[samples_to_keep]

    # Ensure ordering matches count_matrix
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
