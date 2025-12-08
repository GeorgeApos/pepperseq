#!/usr/bin/env python3
"""
Script to map GO terms to genes and do a Fisher exact test to find GO terms
which are significantly enriched
Author: Demian Fluit and Laurens van den Heuvel

Usage: python3 ge_entrich.py
"""

from scipy import stats

def read_GO_file(go_filename):
    """Parse GO terms file to get genes and corresponding GO terms

    :go_filename: string, string of the filename mapping genes and GO terms
    :return: a dictionary with keys: genes and values: a list of
        all GO terms corresponding to a gene
    """
    go_col_index = 7 # Colnr with GO term description (in words)
    GO_dict = {}
    with open(go_filename, "r") as f:
        for line in f:
            # SKip lines without GO term data
            if line.startswith("#") or line.strip() == "":
                continue
            cols = line.strip().split("\t")
            # Skip incomplete lines
            if len(cols) <= go_col_index:
                continue
            gene = cols[0].strip()
            go_term = cols[go_col_index].strip()
            if gene == "" or go_term == "":
                continue
            GO_dict.setdefault(gene, []).append(go_term)
    return GO_dict

def parse_deseq2(input_file):
    """Parse DESEQ2 output file to obtain genes and p-value for DE

    :param input_file: string, the name of the DESEQ2 input file
    :return: 1) a dictionary with keys: the gene names and values: a string
        stating "yes" or "no" depending on whether the p-adjusted-value was
        below 0.05 or not, i.e. whether the gene is differentially expressed.
        2) a set of all available unique genes
    """
    padj_col = 6 # Colnr of p-adj-value
    DE_dict = {}
    genes = set() # Set for all unique genes in used dataset
    with open(input_file, "r") as f:
        header = f.readline() # Skip header of file
        for line in f:
            if not line.strip():
                continue
            cols = line.strip().split(",")
            if len(cols) <= padj_col:
                continue
            gene = cols[0].strip()
            padj = cols[padj_col].strip()
            genes.add(gene)
            if padj == "" or padj.upper() == "NA":
                DE_dict[gene] = "no"
            else:
                try:
                    if float(padj) < 0.05:
                        DE_dict[gene] = "yes"
                    else:
                        DE_dict[gene] = "no"
                except ValueError:
                    DE_dict[gene] = "no"
    return DE_dict, genes

def count_GO_terms_by_sets(GO_dict, DE_dict, dataset_genes):
    """Function to find genes with GO term and DE, builds corresponding matrix

    :param GO_dict: a dictionary with keys: genes and values: a list of
        all GO terms corresponding to a gene
    :param DE_dict: a dictionary with keys: the gene names and values: a string
        stating "yes" or "no" depending on whether the p-adjusted-value was
        below 0.05 or not, i.e. whether the gene is differentially expressed.
    :param dataset_genes: a set of all available unique genes
    :return: a dictionary with keys: GO terms and values:
        [0][0]: number of genes corresponding to GO term and DE
        [0][1]: number of genes not corresponding to GO term and DE
        [1][0]: number of genes corresponding to GO term and not DE
        [1][1]: number of genes not corresponding to GO term and not DE

    Note: function written with the help of ChatGPT. LLM output used as
    scaffold to build entire function.
    """
    # Map GO to gene
    GO_to_genes = {}
    for gene in GO_dict: # Loop over all available genes with GO terms
        if gene in dataset_genes: # Check if gene in used dataset
            go_list = GO_dict[gene]
            # Map go-terms to genes
            for go in go_list:
                if go not in GO_to_genes:
                    GO_to_genes[go] = set()
                GO_to_genes[go].add(gene)

    # Find DE genes and genes not DE
    DE_genes = set()
    notDE_genes = set()
    for gene in dataset_genes: # Loop over all available genes
        if gene in DE_dict:
            if DE_dict[gene] == "yes": # Check if DE or not
                DE_genes.add(gene)
            else:
                notDE_genes.add(gene)
        else:
            notDE_genes.add(gene)

    # Find genes per GO term and not in GO term
    counts = {}
    for go in GO_to_genes: # Loop over GO terms
        genes_with_go = GO_to_genes[go]
        in_go = set()
        not_in_go = set()
        for gene in dataset_genes: # Loop over all available genes
            if gene in genes_with_go: # Check if gene has GO term
                in_go.add(gene)
            else:
                not_in_go.add(gene)

        # Matrix entries
        a = 0  # DE and in GO
        b = 0  # DE and not in GO
        c = 0  # not DE and in GO
        d = 0  # not DE and not in GO

        # Fill matrix
        for gene in in_go: # Loop over all genes with GO term
            # Check DE or not
            if gene in DE_genes:
                a += 1
            else:
                c += 1
        for gene in not_in_go: # Loop over all genes without Go term
            # Check DE or not
            if gene in DE_genes:
                b += 1
            else:
                d += 1

        counts[go] = [[a, b], [c, d]] # Put counts per GO term into matrix
    return counts

def fisher_test_all(counts):
    """Function to perm the Fisher exact test for each GO term matrix

    :param counts: a dictionary with keys: GO terms and values:
        [0][0]: number of genes corresponding to GO term and DE
        [0][1]: number of genes not corresponding to GO term and DE
        [1][0]: number of genes corresponding to GO term and not DE
        [1][1]: number of genes not corresponding to GO term and not DE
    """
    for go, table in counts.items():
        stat, pvalue = stats.fisher_exact(table)
        print(f"{go}\t{pvalue}\t{table}")

if __name__ == "__main__":
    """Main function of this script"""
    # Define GO filename and path
    GO_file = "/home/fluit016/BIF30806/scripts/group/groupproject_final/enrichment/go.can.csv"
    # Define deseq2 filename and path
    deseq2_file = "/home/fluit016/BIF30806/scripts/group/groupproject_final/enrichment/deseq2_results.csv"

    # Parse GO terms
    GO_dict = read_GO_file(GO_file)

    # Parse deseq2 for padj per gene
    DE_dict, dataset_genes = parse_deseq2(deseq2_file)

    # Get counts matrix
    counts = count_GO_terms_by_sets(GO_dict, DE_dict, dataset_genes)

    # Run Fisher using matrix
    fisher_test_all(counts)
