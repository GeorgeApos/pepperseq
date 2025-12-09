"""
Counting Module
---------------
This module integrates FeatureCounts into the RNA-seq pipeline.

It simply wraps the existing run_featurecounts() function from
featureCounts.py so that main.py can call it cleanly.

Author: George David Apostolidis
"""

import os
from .featureCounts import run_featurecounts


def run_counting(bam_file, gtf_file, output_dir="results/counts/", threads=4):
    """
    Pipeline wrapper for FeatureCounts with skip logic.

    Parameters
    ----------
    bam_file : str
        Path to the BAM file from mapping.

    gtf_file : str
        Path to the annotation GTF file.

    output_dir : str
        Output directory for counts.txt.

    threads : int
        Number of CPU threads to use.
    """

    # The output that featureCounts will generate
    output_file = os.path.join(output_dir, "counts.txt")

    # Skip if already done
    if os.path.exists(output_file):
        print(f"⏩ Skipping FeatureCounts: {output_file} already exists.")
        return output_file

    # Otherwise run featureCounts
    return run_featurecounts(
        bam_file=bam_file,
        gtf=gtf_file,
        output_dir=output_dir,
        threads=threads
    )
