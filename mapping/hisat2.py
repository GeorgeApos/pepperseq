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
    Wrapper to run HISAT2 on the filtered sample list from QC.
    Uses fastqs[sample] to get (r1, r2).
    """

    # Ensure output directory exists
    Path(output_dir).mkdir(parents=True, exist_ok=True)

    # HISAT2 parameters
    genome_dir = "/mnt/local_scratch/BIF30806/project/genome/PLAZA/"
    hisat_index_prefix = genome_dir + "can_all_scaffolds"

    # Annotation
    annotation_gz = "annotation.all_transcripts.all_features.can.gff3.gz"
    annotation_file = unzip_annotation(genome_dir, output_dir, annotation_gz)

    for sample in samples:
        r1, r2 = fastqs[sample]

        print(f"\n⚙️ Running HISAT2 for {sample}")

        # Normal pipeline flow
        sam = hisat2(sample, r1, r2, hisat_index_prefix, output_dir)
        bam = sam_to_bam(sample, output_dir)
        stringtie(sample, output_dir, annotation_file)



def main():
    """Main function of this script"""
    sample_list = [
# NaCL
# 3h
"SRR8692588",
"SRR8692641",
"SRR8692642",
# 6h
"SRR8692587",
"SRR8692589",
"SRR8692590",
# 12 h
"SRR8692579",
"SRR8692594",
"SRR8692644",
# 24 h
"SRR8692593",
"SRR8692616",
"SRR8692617",
# 72 h
"SRR8692627",
"SRR8692611",
"SRR8692645",

# Mock
# 0 h
"SRR8692623",
"SRR8692624",
"SRR8692625",
# 3 h
"SRR8692620",
"SRR8692621",
"SRR8692622",
# 6 h
"SRR8692580",
"SRR8692618",
"SRR8692619",
# 12 h
"SRR8692599",
"SRR8692600",
"SRR8692629",
# 24 h
"SRR8692596",
"SRR8692601",
"SRR8692602",
# 72 h
"SRR8692595",
"SRR8692597",
"SRR8692598",
]
    # Specify directories
    data_dir = "/mnt/local_scratch/BIF30806/project/data/GSE132824/"
    genome_dir = "/mnt/local_scratch/BIF30806/project/genome/PLAZA/"
    out_dir = "/lustre/BIF/nobackup/BIF30806/multi_seq/mapping_output/"

    # Specify annotation + HISAT2 index
    annotation_gz = "annotation.all_transcripts.all_features.can.gff3.gz"
    hisat_index_prefix = genome_dir + "can_all_scaffolds" # index files

    # Specify merged GTF file
    merged_gtf = "merged_stringtie.gtf"
    merged_gtf_path = Path(out_dir + merged_gtf)
    # Specify refined output_gtf_file
    refined_gtf_path = Path(out_dir + "merged_stringtie_refined.gtf")

    # Unzip annotation file, needed for each sample
    annotation_file = unzip_annotation(genome_dir, out_dir, annotation_gz)

    # Loop over all the samples
    for sample in sample_list:
        gtf = Path(out_dir + f"{sample}_hisat2.gtf")
        bam = Path(out_dir + f"{sample}_hisat2.bam")
        sam = Path(out_dir + f"{sample}_hisat2.sam")
        r1 = Path(out_dir + f"{sample}_1.fastq")
        r2 = Path(out_dir + f"{sample}_2.fastq")

        # If GTF and BAM exist, then done
        if gtf.exists() and bam.exists():
            print(f"GTF and BAM already present for {sample}, skipping.")
            continue

        # If only GTF exists, need BAM still
        if bam.exists() and not gtf.exists():
            print(f"BAM exists for {sample} but no GTF, running stringtie.")
            stringtie(sample, out_dir, annotation_file)
            continue

        skip_stringtie = False
        if gtf.exists():
            print(f"GTF is already present for {sample}, but BAM missing")
            skip_stringtie = True
        # If SAM exists then convert to BAM
        if sam.exists():
            print(f"SAM for {sample} is already present, converting to BAM")
            sam_to_bam(sample, out_dir)
            # delete sam
            continue
        # If not BAM or SAM, run pipeline
        # First check whether unzipped .fastq files exist
        if not r1.exists() or not r2.exists():
            print(f"Unzipping fastq files for {sample}")
            r1, r2 = unzip_fastq(sample, data_dir, out_dir)
        # Run HISAT2
        print(f"Running HISAT2 for {sample}")
        sam_file = hisat2(sample, r1, r2, hisat_index_prefix, out_dir)
        # SAM to BAM
        print(f"Converting SAM to BAM")
        sam_to_bam(sample, out_dir)
        # Delete FASTQ and SAM, are not needed anymore
        delete_temp_file(r1)
        delete_temp_file(r2)
        delete_temp_file(sam_file)
        # Run StringTie if GTF not present
        if not skip_stringtie:
            stringtie(sample, out_dir, annotation_file)

    # Check merged GTF file
    if not merged_gtf_path.exists():
        print("Merging GTF file")
        merge_gtf(merged_gtf_path, annotation_file, out_dir)
    # Check if refined merged GTF file exists
    if not refined_gtf_path.exists():
        print("Refining merged GTF file")
        refine_combined_gtf(merged_gtf_path, refined_gtf_path)

if __name__ == "__main__":
    main()
