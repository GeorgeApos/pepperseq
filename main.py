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
import pandas as pd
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

    metadata_df, metadata_csv_filtered = run_qc(
        metadata_csv=metadata_csv,
        fastq_dir=fastq_dir,
        fastqc_out=results_dir,
        multiqc_out=results_dir + "/multiqc_result"
    )

    # -------------------------------------------------------------
    # Normalize time column → extract numeric hours into time_h
    # -------------------------------------------------------------
    metadata_df = metadata_df.copy()
    metadata_df["time_h"] = (
        metadata_df["time"]
        .astype(str)
        .str.extract(r"(\d+)", expand=False)
        .astype(int)
    )

    print("\n📌 Extracted numeric time column (time_h):")
    print(metadata_df[["sample_id", "time", "time_h"]].head())

    sample_ids = metadata_df["sample_id"].tolist()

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
    # Step 3.5: Combine per-sample FeatureCounts into one matrix
    # -------------------------------------------------------------
    print("\n🔧 Stage 3.5/6: Combining per-sample counts for DESeq2")

    combined_counts_dir = "results/counts/"
    combined_counts_file = combined_counts_dir + "combined_counts.txt"

    dfs = []
    missing = []

    for sample in valid_samples:
        sample_count_file = f"results/counts/{sample}/counts.txt"

        if not os.path.exists(sample_count_file):
            print(f"⚠ Missing count file for {sample}, skipping.")
            missing.append(sample)
            continue

        count_file_df = pd.read_csv(sample_count_file, sep="\t", comment="#")

        # Keep Geneid + the count column
        gene_col = "Geneid"
        sample_col = count_file_df.columns[-1]  # ✔ CORRECT

        df_sample = count_file_df[[gene_col, sample_col]].copy()
        df_sample = df_sample.rename(columns={sample_col: sample})

        dfs.append(df_sample)

    if len(dfs) < 2:
        raise RuntimeError("❌ Need at least 2 samples for DESeq2.")

    print(f"➡ Merging {len(dfs)} samples into combined count matrix...")

    combined = dfs[0]
    for df_part in dfs[1:]:
        combined = combined.merge(df_part, on="Geneid", how="outer")

    combined = combined.fillna(0)  # missing counts become 0

    os.makedirs(combined_counts_dir, exist_ok=True)
    combined.to_csv(combined_counts_file, sep="\t", index=False)

    print(f"🎉 Combined count matrix written to: {combined_counts_file}")

    # THIS is the correct file for preprocess_for_pydeseq
    count_file = combined_counts_file

    # -------------------------------------------------------------
    # Step 4: Differential Expression per timepoint
    # -------------------------------------------------------------
    print("\n🔧 Stage 4/6: DESeq2 (timepoint-specific analysis)")

    dea_output_root = "results/dea_pydeseq/"
    os.makedirs(dea_output_root, exist_ok=True)

    # Timepoints to analyze (hours)
    timepoints = ["3", "6", "12", "24", "72"]

    # Keep track of which timepoints produced DE results
    dea_results_by_tp = {}

    for tp in timepoints:
        print(f"\n⏱️ Running DESeq2 for timepoint: {tp}h")

        # Subset samples for this timepoint and that are valid
        subset = metadata_df[
            (metadata_df["time_h"] == int(tp)) &
            (metadata_df["sample_id"].isin(valid_samples))
            ]["sample_id"].tolist()

        if len(subset) < 2:
            print(f"⚠️ Not enough samples at {tp}h (found {len(subset)}), skipping.")
            continue

        output_dir = os.path.join(dea_output_root, f"{tp}h")
        os.makedirs(output_dir, exist_ok=True)

        results_file = run_dea_pydeseq(
            count_file=count_file,
            metadata_csv=metadata_csv_filtered,
            output_dir=output_dir,
            samples_to_keep=subset
        )

        if results_file:
            print(f"🎉 Timepoint {tp}h DESeq2 saved → {results_file}")
            dea_results_by_tp[tp] = results_file
        else:
            print(f"❌ DESeq2 failed for {tp}h")

    if len(dea_results_by_tp) == 0:
        print("⚠ No DESeq2 results for any timepoint. Skipping GO enrichment.")
        return

    # -------------------------------------------------------------
    # Step 5: GO Enrichment (per timepoint)
    # -------------------------------------------------------------
    print("\n🔧 Stage 5/6: GO Enrichment Analysis (per timepoint)")

    go_file = "data/go.can.csv"  # adjust if needed
    go_output_root = "results/go_enrichment/"
    os.makedirs(go_output_root, exist_ok=True)

    if not dea_results_by_tp:
        print("⚠️ No DESeq2 results available for any timepoint. Skipping GO enrichment.")
    else:
        for tp, deseq2_file in dea_results_by_tp.items():
            print(f"\n🔬 Running GO enrichment for {tp}h ...")

            tp_go_output = os.path.join(go_output_root, f"{tp}h")
            os.makedirs(tp_go_output, exist_ok=True)

            go_results, go_output_file = run_go_enrichment(
                go_file=go_file,
                deseq2_file=deseq2_file,
                output_dir=tp_go_output
            )

            print(f"🎉 GO enrichment for {tp}h completed!")
            print(f"📁 Results saved at: {go_output_file}")
    print(metadata_df.columns)
    print(metadata_df[["sample_id", "treatment", "time"]].head())
    print(metadata_df["time"].unique())
    print(metadata_df["time_h"].value_counts())

    print("==============================")
    print("  RNA-seq PIPELINE FINISHED")
    print("==============================\n")


if __name__ == "__main__":
    main()
