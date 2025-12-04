#!/usr/bin/env python3

"""
Author: Ilse Aalberts
Description: Map RNA paired reads to reference genome using STAR
Usage: python3 Mapping_star_2samples.py
"""

import subprocess

def run_star():
    commands = []

    #index
    commands.append('./STAR --runMode genomeGenerate --genomeDir index --genomeFastaFiles Annuum.v.2.0.PEP.fa \
    --sjdbGTFtagExonParentTranscript annotation.all_transcripts.all_features.can.gff3 --genomeSAindexNbases 10')
    #map
    commands.append('./STAR --genomeDir index --readFilesManifest 2samples.tsv --readFilesCommand gunzip -c \
    --outFileNamePrefix output/ --outSAMtype BAM Unsorted')

    print('Getting ready to execute the following commands:')
    for c in commands:
        print(c)

    # START EXECUTION
    for cmd in commands:
        print('Executing:', cmd)
        subprocess.run(cmd, shell=True, check=True)
        print('Succes')

if __name__ == "__main__":
    run_star()
