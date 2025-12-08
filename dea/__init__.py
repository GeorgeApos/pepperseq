from .pydeseq_preprocess import preprocess_for_pydeseq
from .pydeseq_run import run_pydeseq

def run_dea_pydeseq(count_file, metadata_csv, output_dir):
    """
    Full PyDESeq2 pipeline: preprocess + DE analysis.
    """
    counts, metadata = preprocess_for_pydeseq(count_file, metadata_csv, output_dir)
    results = run_pydeseq(counts, metadata, output_dir)
    return results
