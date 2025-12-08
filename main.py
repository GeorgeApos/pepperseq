"""
RNA-seq Processing Pipeline
---------------------------
Master pipeline controller that executes all stages of an RNA-seq analysis
in sequential order. Each stage (QC, mapping, counting, DESeq2,
enrichment) is implemented as an independent Python module for clarity
and reproducibility.

Current Stage Implemented:
    • QC (Quality Control)

Upcoming Stages:
    • Mapping (HISAT2 / STAR)
    • Feature counting (featureCounts)
    • Differential expression (DESeq2)
    • Enrichment analysis (GO/KEGG)

Usage:
    python3 main.py

Project Structure Example:
    project/
        main.py
        qc/
            __init__.py
            csv_filtering.py
        mapping/
        counting/
        deseq2/
        enrichment/

Author:
    George David Apostolidis
"""

import os
from pathlib import Path

from mapping import run_mapping
from qc import run_qc

from qc.csv_filtering import find_fastq_files, filtering
from mapping import run_mapping



def ensure_dir(path: str):
    """Create directory if it doesn't exist."""
    Path(path).mkdir(parents=True, exist_ok=True)


def main():
    print("\n==============================")
    print("  RNA-seq PIPELINE START")
    print("==============================\n")

    # -------------------------------------------------------------
    # Configuration
    # -------------------------------------------------------------
    metadata_csv = "data/GSE132824.csv"              # Input metadata file
    fastq_dir = "/mnt/local_scratch/BIF30806/project/data/GSE132824"             # Raw FASTQ directory
    results_dir = "fastqc_results/"                   # Root results folder

    fastqc_out = os.path.join(results_dir, "fastqc/")
    multiqc_out = os.path.join(results_dir, "multiqc/")

    # Make sure output directories exist
    ensure_dir(results_dir)
    ensure_dir(fastqc_out)
    ensure_dir(multiqc_out)

    # -----------------------------
    # Step 1: QC
    # -----------------------------
    df = run_qc(
        metadata_csv=metadata_csv,
        fastq_dir=fastq_dir,
        fastqc_out=fastqc_out,
        multiqc_out=multiqc_out
    )

    sample_ids = df["sample_id"].tolist()

    # Build FASTQ dictionary
    sample_fastqs = {}

    for sid in sample_ids:
        fwd, rev = find_fastq_files(sid, fastq_dir)
        if fwd and rev:
            sample_fastqs[sid] = (str(fwd), str(rev))
        else:
            print(f"⚠️ Missing FASTQ files for {sid}, skipping for mapping.")

    # Keep only valid samples
    valid_samples = list(sample_fastqs.keys())

    print(f"\n➡️ {len(valid_samples)} samples ready for mapping.")

    print("\n🎉 QC stage completed successfully.")

    # -------------------------------------------------------------
    # Step 2: Mapping stage
    # -------------------------------------------------------------
    print("\n🧭 Choose a mapping method:")
    print("1 = HISAT2")
    print("2 = STAR")

    choice = input("Enter choice (1 or 2): ").strip()

    if choice == "1":
        mapper = "hisat2"
    elif choice == "2":
        mapper = "star"
    else:
        raise ValueError("Invalid mapper selection")

    run_mapping(
        method=mapper,
        samples=sample_ids,
        fastqs=sample_fastqs,
        output_dir="mapping_output/"
    )

    print("\n🎉 Mapping stage completed.")

    print("==============================")
    print("  RNA-seq PIPELINE FINISHED")
    print("==============================\n")


if __name__ == "__main__":
    main()
