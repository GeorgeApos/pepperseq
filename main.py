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
from count import run_counting
from dea import run_dea_pydeseq
from enrichment import run_go_enrichment

from mapping import run_mapping
from qc import run_qc

from qc.csv_filtering import find_fastq_files, filtering
from mapping import run_mapping



def main():
    print("\n==============================")
    print("  RNA-seq PIPELINE START")
    print("==============================\n")

    # -------------------------------------------------------------
    # Configuration
    # -------------------------------------------------------------
    metadata_csv = "data/GSE132824.csv"              # Input metadata file
    fastq_dir = "/mnt/local_scratch/BIF30806/project/data/GSE132824"             # Raw FASTQ directory
    results_dir = "/lustre/BIF/nobackup/BIF30806/multi_seq/FINAL/qc/fastqc_results"                   # Root results folder

    # -----------------------------
    # Step 1: QC
    # -----------------------------

    df, metadata_csv_filtered = run_qc(
        metadata_csv=metadata_csv,
        fastq_dir=fastq_dir,
        fastqc_out=results_dir,
        multiqc_out=results_dir + "/multiqc_result"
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
        samples=valid_samples,
        fastqs=sample_fastqs,
        output_dir="mapping_output/"
    )

    print("\n🎉 Mapping stage completed.")

    # -------------------------------------------------------------
    # Step 3: Counting stage (FeatureCounts)
    # -------------------------------------------------------------
    print("\n🔧 Stage 3/6: FeatureCounts")

    # Determine which annotation to use
    if mapper == "hisat2":
        # HISAT2 + StringTie output annotation
        gtf_file = "mapping_output/merged_stringtie_refined.gtf"
    else:
        # STAR uses the raw GTF annotation
        gtf_file = "annotation.all_transcripts.all_features.can.gff3"

    # Count each BAM file individually
    for sample in valid_samples:
        if mapper == "hisat2":
            bam_file = f"mapping_output/{sample}_hisat2.bam"
        else:
            bam_file = f"output/{sample}_Aligned.out.bam"

        if not os.path.exists(bam_file):
            print(f"⚠️ Missing BAM for {sample}, skipping FeatureCounts.")
            continue

        print(f"\n📄 Running FeatureCounts for {sample}...")

        run_counting(
            bam_file=bam_file,
            gtf_file=gtf_file,
            output_dir=f"results/counts/{sample}/",  # <-- separate folder per sample
            threads=4
        )

    print("\n🎉 Counting stage completed.")

    # -------------------------------------------------------------
    # Step 4: Differential Expression (PyDESeq2)
    # -------------------------------------------------------------
    print("\n🔧 Stage 4/6: DESeq2 (PyDESeq2)")

    # TODO: how to handle multiple samples' counts?

    # Choose which counts file to use
    # Since you currently generate:
    #    results/counts/<sample>/counts.txt
    # we will use the FIRST sample
    if len(valid_samples) == 0:
        raise RuntimeError("❌ No valid samples available for DESeq2.")

    first_sample = valid_samples[0]
    count_file = f"results/counts/{first_sample}/counts.txt"

    if not os.path.exists(count_file):
        raise RuntimeError(f"❌ Count file not found: {count_file}")

    print(f"📄 Using count matrix from sample: {first_sample}")
    print(f"➡️ Count file: {count_file}")

    dea_output = "results/dea_pydeseq/"
    os.makedirs(dea_output, exist_ok=True)

    results_file = run_dea_pydeseq(
        count_file=count_file,
        metadata_csv=metadata_csv_filtered,
        output_dir=dea_output
    )

    if results_file:
        print(f"\n🎉 DESeq2 results saved at: {results_file}")
    else:
        print("❌ DESeq2 failed. Check logs.")

    # -------------------------------------------------------------
    # Step 5: GO Enrichment
    # -------------------------------------------------------------

    print("\n🔧 Stage 5/6: GO Enrichment Analysis")

    go_file = "data/go.can.csv"  # <-- adjust path to your GO annotation file
    go_output = "results/go_enrichment/"
    os.makedirs(go_output, exist_ok=True)

    go_results, go_output_file = run_go_enrichment(
        go_file=go_file,
        deseq2_file=results_file,
        output_dir=go_output
    )

    print(f"\n🎉 GO enrichment completed!")
    print(f"📁 Results saved at: {go_output_file}")

    # -------------------------------------------------------------
    # Step 6: Pathway Enrichment (Not Implemented Yet)
    # -------------------------------------------------------------
    print("\n🔧 Stage 6/6: Pathway Enrichment Analysis")

    print("⚠️ Pathway enrichment is not implemented yet.")

    print("==============================")
    print("  RNA-seq PIPELINE FINISHED")
    print("==============================\n")


if __name__ == "__main__":
    main()
