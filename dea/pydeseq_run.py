import os
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# ----- Pretty printing helpers -----

def ok(msg): print(f"✔ {msg}")
def warn(msg): print(f"⚠ {msg}")
def fail(msg): print(f"❌ {msg}")
def step(msg): print(f"\n🔍 {msg}")

# ----- Main DESeq2 Runner -----

def run_pydeseq(count_matrix, metadata, output_dir):
    """
    Run differential expression using PyDESeq2 with full validation
    and detailed success/failure logs.
    """

    step("Validating input matrices...")

    # 1) Count matrix must be genes x samples
    if count_matrix.shape[1] < 2:
        fail("Count matrix must contain at least 2 samples.")
        return None
    if count_matrix.shape[0] < 2:
        fail("Count matrix must contain at least 2 genes.")
        return None

    ok("Count matrix structure: OK")

    # 2) Metadata must match sample names
    missing = [c for c in count_matrix.columns if c not in metadata.index]
    if missing:
        fail(f"Metadata missing rows for samples: {missing}")
        return None
    ok("Metadata samples match count matrix columns")

    # Ensure correct ordering
    metadata = metadata.loc[count_matrix.columns]

    step("Transposing counts for PyDESeq2/AnnData...")
    counts_t = count_matrix.T

    # Validate transpose
    if counts_t.shape[0] != metadata.shape[0]:
        fail(f"Mismatch: samples={counts_t.shape[0]} but metadata rows={metadata.shape[0]}")
        return None
    ok("Transpose validation: OK")

    step("Preparing DESeq2 dataset...")
    try:
        dds = DeseqDataSet(
            counts=counts_t,
            metadata=metadata,
            design_factors="condition"
        )
        ok("DeseqDataSet successfully constructed.")
    except Exception as e:
        fail(f"DeseqDataSet construction failed: {e}")
        return None

    step("Running DESeq2 (normalization, dispersion, LFCs)...")
    try:
        dds.deseq2()
        ok("DESeq2 core model run finished.")
    except Exception as e:
        fail(f"DESeq2 failed: {e}")
        return None

    # Contrast
    contrast = ["condition", "stress", "control"]

    step(f"Calculating statistics with contrast {contrast} ...")
    try:
        stat_res = DeseqStats(
            dds,
            contrast=contrast,
            n_cpus=4
        )
        stat_res.summary()
        ok("DE statistics calculated.")
    except Exception as e:
        fail(f"DeseqStats failed: {e}")
        return None

    # Save results
    os.makedirs(output_dir, exist_ok=True)
    output_file = os.path.join(output_dir, "deseq2_results.csv")

    try:
        results = stat_res.results_df
        results.to_csv(output_file)
        ok(f"Results saved to: {output_file}")
    except Exception as e:
        fail(f"Failed to save DESeq2 results: {e}")
        return None

    return output_file


# ----- MAIN EXECUTION -----

if __name__ == "__main__":

    step("Loading synthetic dataset...")

    try:
        count_matrix = pd.read_csv(r"synthetic_data\count_matrix.csv", index_col=0)
        metadata = pd.read_csv(r"synthetic_data\metadata.csv", index_col=0)
        ok("Synthetic data loaded.")
    except Exception as e:
        fail(f"Failed to load input files: {e}")
        raise SystemExit

    print("\n🔍 Count matrix preview:")
    print(count_matrix.head())

    print("\n🔍 Metadata preview:")
    print(metadata)

    step("Running PyDESeq2 pipeline...")
    results_file = run_pydeseq(
        count_matrix=count_matrix,
        metadata=metadata,
        output_dir=r"synthetic_data\deseq2_output"
    )

    if results_file:
        print(f"\n🎉 PyDESeq2 finished successfully!")
        print(f"📁 Results saved at: {results_file}")
    else:
        fail("Pipeline failed. Check messages above for details.")
