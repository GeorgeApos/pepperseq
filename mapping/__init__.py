# mapping/__init__.py
"""
Mapping Module
--------------
Provides an interface for running RNA-seq read alignment using either:

    • HISAT2
    • STAR

The user selects the mapper in main.py, and this module forwards the call
to the appropriate script.

Author: George David Apostolidis
"""

from .hisat2 import run_hisat2_pipeline
from .star import run_star_pipeline


def run_mapping(method: str, **kwargs):
    """
    Run the selected mapping method.

    Parameters
    ----------
    method : str
        Either "hisat2" or "star".

    kwargs : dict
        Additional arguments passed to the specific mapper function.

    """

    method = method.lower()

    if method == "hisat2":
        print("\n🔧 Mapping using HISAT2...")
        return run_hisat2_pipeline(**kwargs)

    elif method == "star":
        print("\n🔧 Mapping using STAR...")
        return run_star_pipeline(**kwargs)

    else:
        raise ValueError(
            f"Unknown mapping method '{method}'. "
            "Choose either 'hisat2' or 'star'."
        )
