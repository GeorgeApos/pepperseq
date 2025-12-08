#!/usr/bin/env python3

"""
Author: Ilse Aalberts
Description: Map RNA paired reads to reference genome using STAR
Usage: python3 star.py
"""

import subprocess
from pathlib import Path

def run_star():
    #index
    cmd_indexing = './STAR --runMode genomeGenerate --genomeDir index --genomeFastaFiles can_all_scaffolds.fasta \
    --sjdbGTFtagExonParentTranscript annotation.all_transcripts.all_features.can.gff3 --genomeSAindexNbases 10'
    print('Executing:', cmd_indexing)
    subprocess.run(cmd_indexing, shell=True, check=True)
    print('Succes')

    #map
    with open('samples.tsv', 'r') as infile:
        lines = infile.readlines()
        for line in lines:
            line = line.strip().split('\t')
            r1, r2, sample = line
            filename = Path(f'output/{sample}_Aligned.out.bam')
            if filename.is_file():
                print("File exists")
            else:
                print("File does not exist")
                cmd = f'./STAR --runThreadN 4 --genomeDir index --readFilesIn {r1} {r2} \
                --readFilesCommand gunzip -c --outFileNamePrefix output/{sample}_ \
                --outSAMtype BAM Unsorted'
                print('Executing:', cmd)
                subprocess.run(cmd, shell=True, check=True)
                print('Succes')

def run_star_pipeline(**kwargs):
    """
    Wrapper for STAR mapping pipeline.
    """
    print("Running STAR pipeline...")
    run_star()   # calls original run_star()

if __name__ == "__main__":
    run_star()
