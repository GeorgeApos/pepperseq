#!/usr/bin/env python3
""""
Author: Demian Fluit
Script for running HISAT2 using a list of input sample names
Usage: python3 <script_name>
"""
from pathlib import Path
from subprocess import run, DEVNULL

def unzip_fastq(sample, data_dir, out_dir):
    """Function to unzip the paired fastq files with transcriptome data

    :param sample: str, the sample name
    :param data_dir: str, the name of the directory with data
    :param out_dir: str, the name of the output directory
    :return: the unzipped fastq filenames corresponding to the paired reads
    """
    # Input
    reads1 = sample + "_1.fastq.gz"
    reads2 = sample + "_2.fastq.gz"
    r1 = Path(data_dir + reads1)
    r2 = Path(data_dir + reads2)
    # Output
    o1 = out_dir + sample + "_1.fastq"
    o2 = out_dir + sample + "_2.fastq"
    # Unzip
    run(f"gunzip -c {r1} > {o1}", shell=True)
    run(f"gunzip -c {r2} > {o2}", shell=True)
    return o1, o2

def unzip_annotation(genome_dir, out_dir, annotation_file):
    """Function to unzip the zipped annotated genome file

    :param genome_dir: str, the name of the directory with the genome data
    :param out_dir: str, the name of the output directory
    :param annotation_file: str, the name of the file with genome annotation
    :return: the unzipped filename corresponding to the genome annotation
    """
    genome = Path(genome_dir + annotation_file)
    out_file = Path(out_dir + annotation_file[:-3])

    # Unzip
    run(f"gunzip -c {genome} > {out_file}", shell=True)
    return out_file

def hisat2(sample, r1, r2, index_prefix, out_dir):
    """Function to execute HISAT2 for mapping paired transcripts to a genome

    :param sample: str, the sample name
    :param r1: path, the path to the unzipped fastq transcriptome for reads 1
    :param r2: path, the path to the unzipped fastq transcriptome for reads 2
    :param index_prefix: str, the folder- and filename of the annotation
    file corresponding to the used genome
    :param out_dir: str, the name of the output directory
    :return: the name of the output SAM file with mapped reads
    """
    out_file = Path(out_dir + sample + "_hisat2.sam") # Output SAM file
    threads = 1
    # Run HISAT2
    cmd = (f"hisat2 -p {threads} -x {index_prefix} "
           f"-1 {r1} -2 {r2} -S {out_file}")
    args = cmd.split()
    run(args, check=True, stdout=DEVNULL, stderr=DEVNULL)
    return out_file

def sam_to_bam(sample, out_dir):
    """"Function to index SAM and convert to file to BAM

    :param sample: str, the sample name
    :param out_dir: str, the name of the output directory
    :return: the filename of the indexed BAM file
    """
    sam = Path(out_dir + f"{sample}_hisat2.sam")
    out_file = Path(out_dir + f"{sample}_hisat2.bam")

    # Run samtools
    cmd = (f"samtools sort -o {out_file} {sam}")
    args = cmd.split()
    run(args, check=True, stdout=DEVNULL, stderr=DEVNULL)
    return out_file

def stringtie(sample, out_dir, annotation):
    """"Function to execute StringTie for read counting

    :param sample: str, the sample name
    :param out_dir: str, the name of the output directory
    :param annotation: str, the name of the file with genome annotation
    :return: the GTF filename
    """
    bam = Path(out_dir + sample + "_hisat2.bam")
    out_file = Path(out_dir + sample + "_hisat2.gtf")

    # Run StringTie
    cmd = f"stringtie {bam} -G {annotation} -o {out_file} -e"
    run(cmd, shell=True, check=True)
    return out_file

def merge_gtf(merged_gtf_path, annotation_path, out_dir):
    print("Merging into a single GTF file")
    # Make .txt file with all GTF names
    cmd = f"ls {out_dir}/SRR*_hisat2.gtf > mergelist.txt"
    run(cmd, shell=True, check=True)

    cmd = f"stringtie --merge -G {annotation_path} -o {merged_gtf_path} mergelist.txt"
    run(cmd, shell=True, check=True)

def refine_combined_gtf(merged_gtf_path, output_gtf_path):
    """Function to refine the merged GTF file to use correct gene names.

    :param merged_gtf_path: path, path to the merged GTF file
    :param output_gtf_path: path, path to the output GTF file
    :return: path to the output GTF file

    After merging all GTF files, some genes have names starting with MSTRG,
    but have a reference gene ID. These MSTRG names are likely given due to
    slight differences between the found genes and genes in the annotated file.
    This function replaces these MSTRG names with the corresponding reference
    gene ID for correct downstream analysis.

    Note: part of the function was written with help from ChatGPT. Changes
    were made and the output was checked for correctness.
    """
    with open(merged_gtf_path, "r") as in_file, open(output_gtf_path,
                                                     "w") as out_file:
        for line in in_file:
            # Do no use header lines
            if line.startswith("#"):
                out_file.write(line)  # Directly write to new line
                continue

            # Split lines
            fields = line.strip().split("\t")
            attr_str = fields[8]

            attrs = {}
            # Attribute string split
            attribute_list = attr_str.strip().split(";")

            # Loop over attributes
            for attribute in attribute_list:
                attribute = attribute.strip()
                if attribute != "":  # Skip empty strings
                    # Split the attribute into key and value
                    parts = attribute.split(" ", 1)
                    key = parts[0]  # Gene ID
                    value = parts[1]  # All other parts of string
                    # Store into attribute dictionary
                    attrs[key] = value

            # Make gene ID ref_gene_id if it starts with "MSTRG"
            if "gene_id" in attrs and attrs["gene_id"].startswith('"MSTRG'):
                if "ref_gene_id" in attrs:
                    attrs["gene_id"] = attrs["ref_gene_id"]

            # Build the attributes string for writing to file
            new_attr_str = "; ".join(
                f"{k} {v}" for k, v in attrs.items()) + ";"
            fields[8] = new_attr_str

            # Write the modified line to the output file
            out_file.write("\t".join(fields) + "\n")
    return output_gtf_path

def delete_temp_file(del_file):
    """Function to delete files after usage

    :param del_file: path, the path to the file to be deleted after use
    :return: None
    """
    p = Path(del_file)
    if p.exists():
        print(f"Deleting {p}")
        p.unlink() # Deletes the file

def run_hisat2_pipeline(samples, fastqs, output_dir, **kwargs):
    """
    Pipeline wrapper for HISAT2 mapping.
    Uses sample IDs and FASTQ paths produced by QC.

    Parameters
    ----------
    samples : list
        List of sample IDs (e.g., ["SRR8692579", "SRR8692580"]).

    fastqs : dict
        Dictionary mapping sample → (fastq_r1, fastq_r2)

        Example:
        {
            "SRR8692579": ("/path/R1.fastq.gz", "/path/R2.fastq.gz"),
            ...
        }

    output_dir : str
        Directory where mapping output will be written.
    """

    # Ensure output directory exists
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # HISAT2 index and annotation
    genome_dir = "/mnt/local_scratch/BIF30806/project/genome/PLAZA/"
    hisat_index_prefix = genome_dir + "can_all_scaffolds"
    annotation_gz = "annotation.all_transcripts.all_features.can.gff3.gz"

    # Unzip annotation once
    annotation_file = unzip_annotation(genome_dir, output_dir, annotation_gz)

    for sample in samples:
        print(f"\n===== Processing sample {sample} =====")

        # FASTQ paths from QC
        r1, r2 = fastqs[sample]

        # Expected output file paths
        sam_path = out_dir / f"{sample}_hisat2.sam"
        bam_path = out_dir / f"{sample}_hisat2.bam"
        gtf_path = out_dir / f"{sample}_hisat2.gtf"

        # --------------------------------------------
        # SKIP LOGIC — exactly like original main()
        # --------------------------------------------

        # If GTF AND BAM exist → completely done
        if gtf_path.exists() and bam_path.exists():
            print(f"✔ {sample}: GTF and BAM already exist. Skipping.")
            continue

        # If BAM exists but no GTF → run StringTie only
        if bam_path.exists() and not gtf_path.exists():
            print(f"✔ {sample}: BAM exists, running StringTie.")
            stringtie(sample, output_dir, annotation_file)
            continue

        # If GTF exists but BAM missing, mark skip
        skip_stringtie = False
        if gtf_path.exists():
            print(f"✔ {sample}: GTF exists but BAM missing → will skip StringTie.")
            skip_stringtie = True

        # If SAM exists → convert to BAM
        if sam_path.exists():
            print(f"✔ {sample}: SAM exists, converting to BAM.")
            sam_to_bam(sample, output_dir)
            continue

        # --------------------------------------------
        # RUN HISAT2 (no unzipping, QC gives FASTQs)
        # --------------------------------------------
        print(f"🚀 Running HISAT2 for {sample}")
        sam_file = hisat2(sample, r1, r2, hisat_index_prefix, output_dir)

        print("🔄 Converting SAM → BAM")
        sam_to_bam(sample, output_dir)

        # Remove temporary FASTQ and SAM files (optional)
        # Only delete SAM:
        delete_temp_file(sam_file)

        # --------------------------------------------
        # RUN STRINGTIE
        # --------------------------------------------
        if not skip_stringtie:
            print(f"🎼 Running StringTie for {sample}")
            stringtie(sample, output_dir, annotation_file)

    print("\n🎉 HISAT2 mapping finished for all samples.")

