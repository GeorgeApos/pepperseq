#!usr/bin/env python3
"""
Simple RNA-seq preprocessing pipeline: filter samples, find FASTQ files, run FastQC,
and summarize results with MultiQC.

Usage:
    python3 script.py <metadata.csv> <FASTQ_DIR> <FASTQC_OUT_DIR> <MULTIQC_OUT_DIR>

Inputs:
    metadata.csv      CSV file containing sample information.
    FASTQ_DIR         Directory with raw FASTQ files (sampleID_1.fastq.gz, sampleID_2.fastq.gz).
    FASTQC_OUT_DIR    Directory where FastQC output will be written.
    MULTIQC_OUT_DIR   Directory for the final MultiQC report.

Output:
    • samples.csv  – filtered sample table
    • FastQC reports in FASTQC_OUT_DIR
    • MultiQC summary report in MULTIQC_OUT_DIR

Notes:
    • FastQC is skipped for samples that already have *_fastqc.zip output files.
    • Script supports safe restart after interruption.

Author: Elif Ozdogan
"""


import csv

import pandas as pd
from subprocess import run
from pathlib import Path
from sys import argv


def filtering(fastqccsv):
    """
        Filter a metadata CSV file on treatment, time, and temperature.

        The function:
              - reads a CSV containing 'Sample Name', 'time', and 'temp'
              - asks the user for a treatment (substring match), optional time,
              and optional temperature
              - keeps all matching samples + all 'mock' samples
              - returns a list of tuples (sample_id, treatment, temperature, time)
              - writes the filtered samples to 'samples.csv' (TSV, no index)

            Parameters
            ----------
            fastqccsv : str
                Path to the input metadata CSV.

            Returns
            -------
            dataframe
                Filtered samples as (sample_id, treatment, temperature, time).
            """
    with (open(fastqccsv) as f):
        csv_reader = csv.DictReader(f)
        header = csv_reader.fieldnames # define header

        needed = ['Sample Name', 'time', 'temp']
        for col in needed:
            if col not in header:
                print( f" column {col} is missing")

        id_column = header[0]

        treatment_value = input("Treatment: ").strip().lower()
        time_value = input("Time(Press enter for all times):").strip().lower()
        temp_value = input("Temperature(Press enter for all temperatures):"
                           ).strip().lower()


        # reset file so it reads from the top again
        f.seek(0)
        reader = csv.DictReader(f)

        matches = []

        treatment_ok = ""

        for row in reader: # specify which rows we want to filter on
            found = False
            tr = row["Sample Name"].strip().lower()
            ti = row["time"].strip().lower()
            tp = row["temp"].strip().lower()

            if "mock" in tr:
                mock_treatment = "mock"
                mock_time = ti
                mock_temp = tp

                if mock_treatment and mock_time and mock_temp:
                    matches.append((row[id_column], mock_treatment, mock_temp,
                                    mock_time))
                    found  = True

            if treatment_value in tr: # if inputted treatment value is within the row assign to new value

                treatment_ok = treatment_value
                time_ok = (time_value == "" or ti == time_value)
                temp_ok = (temp_value == "" or tp == temp_value)

                if treatment_ok and time_ok and temp_ok:
                    matches.append((row[id_column], treatment_ok, tp, ti))
                    found = True

        if not found:
            print("No matches.")

    df = pd.DataFrame(
        matches,
        columns=["sample_id", "treatment", "temperature", "time"]
    )

    df.to_csv("samples.csv", sep="\t", index=False)


    return df

def find_fastq_files(sample_id, fastq_dir):
    """

    This funciton finds the directory of where the fastq files reside in

    :param sample_id: dataframe containing all sample names
    :param fastq_dir:  directory where all the fastq files are
    :return: list of forward sample_id and reverse sample id
    """
    fastq_dir = Path(fastq_dir)

    forward = list(fastq_dir.rglob(f"{sample_id}_1*.fastq.gz*"))
    reverse = list(fastq_dir.rglob(f"{sample_id}_2*.fastq.gz*"))

    if not forward or not reverse:
        print(f"Warning: FASTQs missing for {sample_id}")
        return None, None

    return str(forward[0]), str(reverse[0])

def run_fastqc(fwd, rev, fastqc_dir):
    """

    this function runs fastqc on all forward and reverse samples and output this
    in the specified directory

    :param fwd: list of forward sample_id
    :param rev: list of reverse smaple_id
    :param fastqc_dir: output directory where all fastqc files should go
    :return: fastqc files
    """
    out_dir = Path(fastqc_dir)
    out_dir.mkdir(exist_ok=True, parents=True)

    sample_fwd = Path(fwd).stem.replace(".fastq", "")
    sample_rev = Path(rev).stem.replace(".fastq", "")

    fastqc_zip_fwd = out_dir / f"{sample_fwd}_fastqc.zip"
    fastqc_zip_rev = out_dir / f"{sample_rev}_fastqc.zip"

    if fastqc_zip_fwd.exists() and fastqc_zip_rev.exists():
        print(f"⏩ Skipping {sample_fwd}/{sample_rev}: FastQC already done.")
        return

    print(f"Running FastQC on:")
    print(f"  Forward: {fwd}")
    print(f"  Reverse: {rev}")

    run(["fastqc", "-o", str(out_dir), str(fwd)])
    run(["fastqc", "-o", str(out_dir), str(rev)])


from pathlib import Path
from subprocess import run

def run_multiqc(fastqc_dir, outmulti_dir):
    """
    Run MultiQC only if needed:
        - if MultiQC report doesn't exist
        - OR if any FastQC result is newer than the existing MultiQC report
    """

    print("\n📊 Checking MultiQC status...")

    fastqc_dir = Path(fastqc_dir)
    out_dir = Path(outmulti_dir)
    out_dir.mkdir(exist_ok=True, parents=True)

    report_file = out_dir / "multiqc_report.html"

    # -------------------------------------------------------------
    # CASE 1 — MultiQC never run before
    # -------------------------------------------------------------
    if not report_file.exists():
        print("➡️ MultiQC report not found — running MultiQC...")
        return _run_multiqc_now(fastqc_dir, out_dir)

    # -------------------------------------------------------------
    # CASE 2 — MultiQC exists: check timestamps
    # -------------------------------------------------------------
    multiqc_mtime = report_file.stat().st_mtime

    # Collect FastQC output files
    fastqc_files = list(fastqc_dir.rglob("*"))

    # If ANY FastQC output is newer → rerun MultiQC
    for f in fastqc_files:
        if f.is_file() and f.stat().st_mtime > multiqc_mtime:
            print(f"🔄 New/updated FastQC file detected: {f.name}")
            print("➡️ Re-running MultiQC...")
            return _run_multiqc_now(fastqc_dir, out_dir)

    # If nothing changed → skip
    print("⏩ Skipping MultiQC — everything is up-to-date.")
    return report_file


def _run_multiqc_now(fastqc_dir, out_dir):
    """Internal helper to run MultiQC."""
    run([
        "multiqc",
        str(fastqc_dir),
        "-o",
        str(out_dir)
    ], check=True)

    report_file = out_dir / "multiqc_report.html"
    print(f"🎉 MultiQC completed: {report_file}")
    return report_file





