"""
Differential Expression Analysis (DEA) Module
---------------------------------------------
This module integrates the PyDESeq2 workflow into the main pipeline.
It uses two components:

    • preprocess_for_pydeseq()  — Convert featureCounts table → matrix + metadata
    • run_pydeseq()             — Run DESeq2 model + export results

Author: George David Apostolidis
"""

from .pydeseq_preprocess import preprocess_for_pydeseq
from .pydeseq_run import run_pydeseq


def run_dea_pydeseq(count_file, metadata_csv, output_dir, samples_to_keep=None):
    """
    Full PyDESeq2 pipeline: preprocess + DESeq2 run.

    Parameters
    ----------
    count_file : str
        Path to counts.txt (combined or per-sample output from featureCounts)

    metadata_csv : str
        Metadata file containing sample, condition, etc.

    output_dir : str
        Folder where DESeq2 results will be saved.

    Returns
    -------
    str or None
        Path to DESeq2 results file, or None if failure.
    """
    print("\n🔬 Starting DESeq2 preprocessing...")
    counts, metadata = preprocess_for_pydeseq(
        count_file,
        metadata_csv,
        output_dir,
        samples_to_keep=samples_to_keep
    )
    print("\n🚀 Running PyDESeq2 model...")
    results = run_pydeseq(counts, metadata, output_dir)

    if results:
        print(f"\n🎉 DEA completed successfully: {results}")
    else:
        print("❌ DEA failed. Check logs above.")

    return results
