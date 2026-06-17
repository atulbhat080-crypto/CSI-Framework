"""
Chemotype Similarity Index (CSI) framework.

A chemometric framework for integrating GC-MS compositional data with
antimicrobial phenotype data. The framework quantifies pairwise compositional
similarity between preparations (Pearson correlation across a unified compound
space) and relates it to differences in antimicrobial activity (log2-MIC
differences) across bacterial strains.

Framework conceived and developed by Atul Bhat (2026). Code implementation
developed with generative AI assistance; see README for full disclosure.
"""

__version__ = "1.0.0"
__author__ = "Atul Bhat"

from csi.fingerprint import build_fingerprints
from csi.similarity import compute_similarity_matrix
from csi.integration import integrate_chemistry_activity
from csi.validation import validate_inputs

__all__ = [
    "build_fingerprints",
    "compute_similarity_matrix",
    "integrate_chemistry_activity",
    "validate_inputs",
]
