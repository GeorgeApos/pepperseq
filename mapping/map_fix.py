#!/usr/bin/env python3
""""
Author: Demian Fluit
Script for running HISAT2 using a list of input sample names
Usage: python3 <script_name>
"""
from pathlib import Path
from subprocess import run, DEVNULL

from pathlib import Path

out_dir = "/lustre/BIF/nobackup/BIF30806/multi_seq/mapping_output/"
merged_gtf = "merged_stringtie.gtf"
merged_gtf_path = Path(out_dir + merged_gtf)
output_gtf_path = Path(out_dir + "merged_stringtie_updated.gtf")

with open(merged_gtf_path, "r") as in_file, open(output_gtf_path, "w") as out_file:
    for line in in_file:
        # Do no use header lines
        if line.startswith("#"):
            out_file.write(line) # Directly write to new line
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
                key = parts[0] # Gene ID
                value = parts[1] # All other parts of string
                # Store into attribute dictionary
                attrs[key] = value

        # Make gene ID ref_gene_id if it starts with "MSTRG"
        if "gene_id" in attrs and attrs["gene_id"].startswith('"MSTRG'):
            if "ref_gene_id" in attrs:
                attrs["gene_id"] = attrs["ref_gene_id"]

        # Build the attributes string for writing to file
        new_attr_str = "; ".join(f"{k} {v}" for k, v in attrs.items()) + ";"
        fields[8] = new_attr_str

        # Write the modified line to the output file
        out_file.write("\t".join(fields) + "\n")
