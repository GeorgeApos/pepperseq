#!/usr/bin/env python3
""""
Author: Demian Fluit
Script for running HISAT2 using a list of input samples
Usage: python3
    with ...
"""
from sys import argv
from pathlib import Path
from subprocess import run, DEVNULL

def unzip_fastq(sample, data_dir, out_dir):
    """Function to unzip fastq files with transcript data

    """
    # Input
    reads1 = sample + "_1.fastq.gz"
    reads2 = sample + "_1.fastq.gz"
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
    """Function to unzip annotated genome file

    :param genome_dir:
    :param out_dir:
    :param annotation_file:
    :return:
    """
    genome = Path(genome_dir + annotation_file)
    out_file = Path(out_dir + annotation_file[:-3])

    # Unzip
    run(f"gunzip -c {genome} > {out_file}", shell=True)

    return out_file

def hisat2(sample, r1, r2, index_prefix, out_dir):
    """Function to execute HISAT2 for mapping transcripts to a genome

    :param sample:
    :param r1:
    :param r2:
    :param index_prefix:
    :param out_dir:
    :param   :
    :return:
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
    """"Function to index SAM and convert to BAM

    :param sample:
    :return:
    """
    sam = Path(out_dir + f"{sample}_hisat2.sam")
    out_file = Path(out_dir + f"{sample}_hisat2.bam")

    # Run samtools
    cmd = (f"samtools sort -o {out_file} {sam}")
    args = cmd.split()
    run(args, check=True, stdout=DEVNULL, stderr=DEVNULL)
    return out_file

def stringtie(sample, out_dir, annotation):
    """"

    """
    bam = Path(out_dir + sample + "_hisat2.bam")
    out_file = Path(out_dir + sample + "_hisat2.gtf")

    # Run StringTie
    cmd = (f"stringtie -G {annotation} -o {out_file} -l {sample} {bam}")
    args = cmd.split()
    run(args, shell=True, check=True, stdout=DEVNULL, stderr=DEVNULL)
    return out_file

def delete_temp_file(del_file):
    """
    """
    p = Path(del_file)
    if p.exists():
        print(f"Deleting {p}")
        p.unlink() # Deletes the file

def main():
    """Main function of this script"""
    sample_list = ["SRR8692588"] # test condition salt 3h

    # Specify directories
    data_dir = "/mnt/local_scratch/BIF30806/project/data/GSE132824/"
    genome_dir = "/mnt/local_scratch/BIF30806/project/genome/PLAZA/"
    out_dir = "/lustre/BIF/nobackup/BIF30806/multi_seq/python_hisat_test/"

    # Specify annotation + HISAT2 index
    annotation_gz = "annotation.all_transcripts.all_features.can.gff3.gz"
    hisat_index_prefix = genome_dir + "can_all_scaffolds" # index files

    # Unzip annotation file, needed for each sample
    annotation_file = unzip_annotation(genome_dir, out_dir, annotation_gz)

    # Loop over all the samples
    for sample in sample_list:
        bam = Path(out_dir + f"{sample}_hisat2.bam")
        sam = Path(out_dir + f"{sample}_hisat2.sam")
        r1 = Path(out_dir + f"{sample}_1.fastq")
        r2 = Path(out_dir + f"{sample}_2.fastq")

        # If BAM exists, then done
        if bam.exists():
            print(f"Bam is already present for {sample}")
            continue
        # If SAM exists then convert to BAM
        if sam.exists():
            print(f"SAM for {sample} is already present, converting to BAM")
            sam_to_bam(sample, out_dir)
            # delete sam
            continue
        # If not BAM or SAM, run pipeline
        # First check whether unzipped .fastq files exist
        if not r1.exists() or not r2.exists():
            r1, r2 = unzip_fastq(sample, data_dir, out_dir)
        # HISAT2
        sam_file = hisat2(sample, r1, r2, hisat_index_prefix, out_dir)
        # SAM to BAM
        sam_to_bam(sample, out_dir)
        # Delete FASTQ and SAM, are not needed anymore
        delete_temp_file(r1)
        delete_temp_file(r2)
        delete_temp_file(sam_file)

        # Run StringTie
        #stringtie(sample, out_dir, annotation_file)

if __name__ == "__main__":
    main()
