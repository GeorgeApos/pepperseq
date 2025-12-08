#!/usr/bin/env python3
"""
Author: Laurens van den Heuvel
Description:
    KEGG pathway enrichment for Capsicum annuum using Fisher's exact test
    and Benjamini–Hochberg FDR correction.

Usage:
    python3 pathway_enrichment_cann.py all_genes.txt sig_genes.txt cann_gene_pathway_clean.tsv

Inputs:
    all_genes.txt
        One gene ID per line (all tested genes; the universe).

    sig_genes.txt
        One gene ID per line (significant genes; subset of all_genes).

    cann_gene_pathway_clean.tsv
        KEGG mapping with header:
            pathway_id<TAB>gene_id

Output:
    A tab-separated text file 'kegg_enrichment_simple.txt' with columns:
        pathway_id  DE_genes  adj_pvalue
"""

#import statements
import sys
from pathlib import Path
from collections import defaultdict
from scipy.stats import fisher_exact

def check_input(argv):
    """Check if the user input is of correct size

    Keyword arguments:
    argv - input filenames, list
    """
    if len(argv) != 4:
        print("Please provide 3 arguments for pathway_enrichment_cann.py")
        sys.exit()

def load_gene_set(path):
    """Load a text file with one gene ID per line into a set."""
    genes = set()
    with path.open() as f:
        for line in f:
            g = line.strip()
            if g:
                genes.add(g)
    return genes

def load_kegg_mapping(mapping_file: Path, all_genes: set[str]):
    """
    Load KEGG mapping (pathway_id\gene_id) into dict: pathway -> set(genes),
    """
    pathway2genes: dict[str, set[str]] = defaultdict(set)

    #opens the cann_gene_pathay_clean.tsv
    with mapping_file.open() as f:
        header = f.readline()  # skip header

        for line in f:
            line = line.strip()

            #to skip empty lines:
            if not line:
                continue

            #to split lines into pathay & genes
            pathway_id, gene_id = line.split("\t")
            if gene_id in all_genes:
                pathway2genes[pathway_id].add(gene_id)
    return pathway2genes

def benjamini_hochberg(pvals: list[float]) -> list[float]:
    """Benjamini–Hochberg FDR correction.
    to correct for false enriched pathway discoveries"""

    #to quantify total number of tests:
    m = len(pvals)

    #to order by smalles p-vals
    order = sorted(range(m), key=lambda i: pvals[i])
    #creates a list of pval list length where every elemt is 0.0
    adj = [0.0] * m

    prev = 1.0
    #indexing over the ordered pvals list
    for rank, idx in enumerate(order, start=1):
        p = pvals[idx]
        q = p * m / rank
        if q > prev:
            q = prev
        prev = q
        adj[idx] = min(q, 1.0)
    return adj

def main():
    # 1) check input
    check_input(sys.argv)

    # 2) Turning arguments into Path objects
    all_genes_file = Path(sys.argv[1])
    sig_genes_file = Path(sys.argv[2])
    mapping_file = Path(sys.argv[3])

    # 3) Load the gene files into sets and check if valid
    all_genes = load_gene_set(all_genes_file)
    sig_genes = load_gene_set(sig_genes_file)

    # Make sure sig_genes is a subset of all_genes
    sig_genes &= all_genes

    #checking length of gene sets and if they are 0, stop the program
    N = len(all_genes)
    n_DE = len(sig_genes)
    if N == 0 or n_DE == 0:
        print("One of the gene files is empty.", file=sys.stderr)
        sys.exit(1)

    # 4) Load KEGG mapping
    pathway2genes = load_kegg_mapping(mapping_file, all_genes)

    # 5) For each pathway, build contingency table and run Fisher test
    results = []
    for pathway_id, genes_in_path in pathway2genes.items():
        genes_in_path = genes_in_path & all_genes
        n_p = len(genes_in_path)
        if n_p == 0:
            continue

        # a = DE in pathway. Here a is the number of significant genes of pathw.
        a = len(genes_in_path & sig_genes)
        if a == 0:
            # no DE genes in this pathway → skip (will never be enriched)
            continue

        # b = non-significant genes in pathway
        b = n_p - a

        # c = Significant genes that are in other pathways
        c = n_DE - a

        # d = not significant genes in other pathways
        d = N - n_p - c

        #do the test
        table = [[a, b], [c, d]]
        odds_ratio, pvalue = fisher_exact(table, alternative="greater")
        results.append((pathway_id, a, n_p, odds_ratio, pvalue))

    if not results:
        print(file=sys.stderr)
        sys.exit(0)

    # 6) FDR correction
    #make a list of all p-vals (5th element in each tuple)
    pvals = [r[4] for r in results]
    #passes the list to BH function to adjust for FDR
    qvals = benjamini_hochberg(pvals)

    # 5) Prepare simple records: (pathway_id, DE_count, qvalue)
    records = []
    for (pathway_id, a, n_p, odds_ratio, pvalue), q in zip(results, qvals):
        records.append((pathway_id, a, q))

    # 6) Sort by adjusted p-value (q)
    records_sorted = sorted(records, key=lambda x: x[2])

    # 7) Write to a text file, one result per line
    output_file = Path("kegg_enrichment_simple.txt")
    with output_file.open("w") as out:
        # header line (remove this line if you don't want a header)
        out.write("pathway_id\tDE_genes\tadj_pvalue\n")

        for pathway_id, de_count, q in records_sorted:
            out.write(f"{pathway_id}\t{de_count}\t{q:.3e}\n")

if __name__ == "__main__":
    main()

