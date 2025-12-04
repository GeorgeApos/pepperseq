#!/usr/bin/env python3
"""
Script to blahblahbalh .... fill in later
Author:

inspiration from script used ....
"""

from scipy import stats

def read_GO_file(go_filename, go_col_index=7):
    """Parse GO terms file

    Default select GO term description
    """
    GO_dict = {}
    with open(go_filename, "r") as f:
        for line in f:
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

def parse_deseq2(input_file, padj_col=6, sep=","):
    """Parse deseq2 output

    use separation , since csv and padj

    IF DE use yes for later step instead of stroing full padj
    """
    DE_dict = {}
    genes = set() # Set for all unique genes in used dataset
    with open(input_file, "r") as f:
        header = f.readline()
        for line in f:
            if not line.strip():
                continue
            cols = line.strip().split(sep)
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

def build_GO_term_list(GO_dict):
    """"Function to get unique GO terms

    ChatGPT build to prevent loop of GO terms
    """
    terms = set()
    for go_list in GO_dict.values():
        terms.update(go_list) # adds items not yet present
    return list(terms)

def count_GO_terms_by_sets(GO_dict, DE_dict, dataset_genes):
    """Function to make matrix for test
    """
    # Map GO to gene
    GO_to_genes = {}
    for gene in GO_dict:
        if gene in dataset_genes:
            go_list = GO_dict[gene]
            for go in go_list:
                if go not in GO_to_genes:
                    GO_to_genes[go] = set()
                GO_to_genes[go].add(gene)

    # Find DE genes and genes not DE
    DE_genes = set()
    notDE_genes = set()
    for gene in dataset_genes:
        if gene in DE_dict:
            if DE_dict[gene] == "yes":
                DE_genes.add(gene)
            else:
                notDE_genes.add(gene)
        else:
            notDE_genes.add(gene)

    # Find genes per GO term and not in GO term
    counts = {}
    for go in GO_to_genes:
        genes_with_go = GO_to_genes[go]
        in_go = set()
        not_in_go = set()
        for gene in dataset_genes:
            if gene in genes_with_go:
                in_go.add(gene)
            else:
                not_in_go.add(gene)

        # Matrix entries
        a = 0  # DE and in GO
        b = 0  # DE and not in GO
        c = 0  # not DE and in GO
        d = 0  # not DE and not in GO

        # Fill matrix
        for gene in in_go:
            if gene in DE_genes:
                a += 1
            else:
                c += 1
        for gene in not_in_go:
            if gene in DE_genes:
                b += 1
            else:
                d += 1
        counts[go] = [[a, b], [c, d]]

    return counts, GO_to_genes

def fisher_test_all(counts):
    """Fisher exact test each matrix


    """
    for go, table in counts.items():
        try:
            stat, pvalue = stats.fisher_exact(table)
        except Exception as e:
            pvalue = "NA"
        print(f"{go}\t{pvalue}\t{table}")

if __name__ == "__main__":
    GO_file = "/home/fluit016/BIF30806/scripts/group/groupproject_final/enrichment/go.can.csv"
    deseq2_file = "/home/fluit016/BIF30806/scripts/group/groupproject_final/enrichment/deseq2_results.csv"

    # Parse GO terms
    GO_dict = read_GO_file(GO_file, go_col_index=7)

    # Parse deseq2 for padj per gene
    DE_dict, dataset_genes = parse_deseq2(deseq2_file, padj_col=6, sep=",")

    # Get counts matrix
    counts, GO_to_genes = count_GO_terms_by_sets(GO_dict, DE_dict, dataset_genes)

    # Run Fisher using matrix
    fisher_test_all(counts)
