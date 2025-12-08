"""
GO Enrichment Module
--------------------
This module wraps the GO enrichment analysis code (ge_enrich.py)
into pipeline-friendly functions that can be called from main.py.

Author: George David Apostolidis
"""

import os
from .ge_enrich import (
    read_GO_file,
    parse_deseq2,
    count_GO_terms_by_sets,
    fisher_test_all
)


def run_go_enrichment(go_file, deseq2_file, output_dir):
    """
    Run GO enrichment using Fisher exact test.

    Parameters
    ----------
    go_file : str
        Path to GO annotation file (e.g., go.can.csv)

    deseq2_file : str
        Path to DESeq2 DE results (deseq2_results.csv)

    output_dir : str
        Directory where GO results will be written.

    Returns
    -------
    results : list of tuples
        List of (GO_term, pvalue, matrix)
    """
    print("\n🔬 Starting GO enrichment analysis...")

    os.makedirs(output_dir, exist_ok=True)

    # Load GO annotation
    GO_dict = read_GO_file(go_file)

    # Load DESeq2 results
    DE_dict, dataset_genes = parse_deseq2(deseq2_file)

    # Build contingency tables per GO term
    counts = count_GO_terms_by_sets(GO_dict, DE_dict, dataset_genes)

    # Collect results
    results = []
    for go, table in counts.items():
        stat, pvalue = fisher_test_all_single(go, table)
        results.append((go, pvalue, table))

    # Output file
    out_path = os.path.join(output_dir, "go_enrichment_results.tsv")

    with open(out_path, "w") as f:
        f.write("GO_term\tpvalue\ta,b;c,d\n")
        for go, pvalue, table in results:
            f.write(f"{go}\t{pvalue}\t{table}\n")

    print(f"🎉 GO enrichment results saved to: {out_path}")

    return results, out_path


# Helper: single-term fisher test
from scipy.stats import fisher_exact
def fisher_test_all_single(go, table):
    stat, pvalue = fisher_exact(table)
    return stat, pvalue
