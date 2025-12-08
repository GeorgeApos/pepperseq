"""
RNA-seq QC Module
-----------------
This module provides the QC stage of an RNA-seq preprocessing pipeline.
It wraps the functions from `csv_filtering.py` and orchestrates the entire
quality-control workflow: metadata filtering, FASTQ discovery, FastQC,
and MultiQC summarization.

Pipeline Stage: QC (Quality Control)
------------------------------------
This module automates:

    1. Filtering metadata to select relevant samples.
    2. Locating FASTQ files for each sample (R1 / R2).
    3. Running FastQC for per-sample quality analysis.
    4. Aggregating all QC results using MultiQC.

Usage (inside a main pipeline script):
    from qc import run_qc

    run_qc(
        metadata_csv="metadata.csv",
        fastq_dir="path/to/FASTQ/",
        fastqc_out="results/fastqc/",
        multiqc_out="results/multiqc/"
    )

Inputs
------
    metadata.csv
        CSV file containing sample information.

    FASTQ_DIR
        Directory containing raw FASTQ files
        (sampleID_1.fastq.gz, sampleID_2.fastq.gz).

    FASTQC_OUT_DIR
        Directory where FastQC output reports will be stored.

    MULTIQC_OUT_DIR
        Directory where the MultiQC summary report will be written.

Outputs
-------
    • samples.csv
        Filtered sample table generated from metadata.

    • FastQC reports
        One report per FASTQ file in FASTQC_OUT_DIR.

    • MultiQC report
        Aggregated QC summary in MULTIQC_OUT_DIR.

Notes
-----
    • FastQC is automatically skipped for samples that already have
      *_fastqc.zip files (safe to restart).

    • This module assumes that FastQC and MultiQC are installed and
      accessible in the active Python environment (WSL recommended).

Author
------
    George David Apostolidis
"""

from pathlib import Path

# Import all implemented QC functions from the existing script
from .csv_filtering import (
    filtering,
    find_fastq_files,
    run_fastqc,
    run_multiqc
)


def run_qc(metadata_csv: str, fastq_dir: str, fastqc_out: str, multiqc_out: str):
    """
    Run the complete QC processing workflow using the implementations
    in csv_filtering.py.

    Parameters
    ----------
    metadata_csv : str
        Path to metadata CSV containing sample information.

    fastq_dir : str
        Directory containing raw FASTQ files.

    fastqc_out : str
        Directory for FastQC output.

    multiqc_out : str
        Directory for MultiQC summary output.
    """

    print("\n🔎 [QC] Step 1: Filtering metadata...")
    df = filtering(metadata_csv)

    print("\n🔍 [QC] Step 2: Running FastQC on matched samples...")
    for sid in df["sample_id"]:
        print(f"\n[QC] Processing sample: {sid}")

        fwd, rev = find_fastq_files(sid, fastq_dir)

        if fwd is None or rev is None:
            print(f"⚠️ [QC] Skipping {sid}: FASTQ files missing.")
            continue

        run_fastqc(fwd, rev, fastqc_out)

    print("\n📊 [QC] Step 3: Running MultiQC summary...")
    run_multiqc(fastqc_out, multiqc_out)

    print("\n✅ QC pipeline stage completed successfully.")

    # Save filtered metadata to disk
    metadata_out = "samples.csv"
    df.to_csv(metadata_out, sep="\t", index=False)

    return df, metadata_out
