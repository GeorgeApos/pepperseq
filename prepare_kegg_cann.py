#!/usr/bin/env python3
"""
Prepare KEGG gene–pathway mapping for Capsicum annuum (cann).

- If raw KEGG mapping (cann_gene_pathway.txt) does not exist, download it using wget.
- If cleaned TSV (cann_gene_pathway_clean.tsv) does not exist, create it.
  The cleaned TSV has two columns:
      pathway_id\tgene_id
  where:
      pathway_id = e.g. map04075 (without 'path:')
      gene_id    = e.g. 107843984 (without 'cann:')

Usage:
    python prepare_kegg_cann.py

You can then use 'cann_gene_pathway_clean.tsv' in your enrichment script.
"""

import subprocess
from pathlib import Path
import sys


ORG_CODE = "cann"
RAW_FILE = Path("cann_gene_pathway.txt")
CLEAN_FILE = Path("cann_gene_pathway_clean.tsv")


def download_kegg_with_wget(org_code: str, raw_file: Path) -> None:
    """Download KEGG gene→pathway mapping using wget if file does not exist."""
    if raw_file.exists():
        return

    url = f"https://rest.kegg.jp/link/pathway/{org_code}"
    print(f"[INFO] Raw KEGG file not found. Downloading from:\n  {url}")

    try:
        subprocess.run(
            ["wget", url, "-O", str(raw_file)],
            check=True,
        )
    except FileNotFoundError:
        print("[ERROR] 'wget' not found. Install it or download the file manually.")
        sys.exit(1)
    except subprocess.CalledProcessError as e:
        print(f"[ERROR] wget failed with exit code {e.returncode}")
        sys.exit(1)



def create_clean_tsv(raw_file: Path, clean_file: Path, org_code: str) -> None:
    """
    Create a cleaned TSV from the raw KEGG mapping.

    Equivalent to:
        awk '{g=$1; p=$2; sub("cann:","",g); sub("path:","",p); print p"\\t"g}' \
            cann_gene_pathway.txt > cann_gene_pathway_clean.tsv
    but implemented in pure Python.
    """
    if clean_file.exists():
        print(f"[INFO] Clean TSV already exists: {clean_file}")
        return

    if not raw_file.exists():
        print(f"[ERROR] Raw KEGG file {raw_file} not found. Cannot create clean TSV.")
        sys.exit(1)

    print(f"[INFO] Creating clean TSV: {clean_file}")

    org_prefix = f"{org_code}:"
    path_prefix = "path:"

    with raw_file.open() as fin, clean_file.open("w") as fout:
        # Optional header:
        fout.write("pathway_id\tgene_id\n")

        for line in fin:
            line = line.strip()
            if not line:
                continue
            # Expect two columns: gene  path
            try:
                gene_raw, path_raw = line.split("\t")
            except ValueError:
                print(f"[WARN] Skipping malformed line: {line}")
                continue

            gene_id = gene_raw.replace(org_prefix, "")
            pathway_id = path_raw.replace(path_prefix, "")

            fout.write(f"{pathway_id}\t{gene_id}\n")

    print(f"[INFO] Wrote cleaned TSV to: {clean_file}")


def main():
    download_kegg_with_wget(ORG_CODE, RAW_FILE)
    create_clean_tsv(RAW_FILE, CLEAN_FILE, ORG_CODE)
    print("[INFO] Done.")

if __name__ == "__main__":
    main()
