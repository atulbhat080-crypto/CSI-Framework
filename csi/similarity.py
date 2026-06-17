"""Stage 2: pairwise compositional similarity.

Computes the symmetric CSI similarity matrix: for every pair of preparations,
the Pearson product-moment correlation coefficient between their aligned
compositional vectors across the unified compound space.

Pearson correlation is used (rather than Jaccard or cosine similarity) because
it captures both the direction and magnitude of compositional correspondence
across the shared compound space, and is the metric most commonly applied in
GC-MS chemometric comparison. Pairs in which either vector has zero variance
(e.g. an all-zero preparation) yield an undefined correlation, reported as NaN.
"""

from __future__ import annotations

import warnings
import itertools
import numpy as np
import pandas as pd
from scipy.stats import pearsonr


def _safe_pearson(vec_a: np.ndarray, vec_b: np.ndarray) -> float:
    """Return Pearson r, or NaN if it is undefined for these vectors.

    Args:
        vec_a: First compositional vector.
        vec_b: Second compositional vector.

    Returns:
        The Pearson correlation coefficient, or float NaN when either vector has
        zero variance (correlation undefined).
    """
    if np.std(vec_a) == 0 or np.std(vec_b) == 0:
        return float("nan")
    r, _ = pearsonr(vec_a, vec_b)
    return float(r)


def compute_similarity_matrix(fingerprints: pd.DataFrame) -> pd.DataFrame:
    """Compute the symmetric CSI (Pearson) similarity matrix.

    Args:
        fingerprints: Aligned fingerprint vectors indexed by preparation name,
            one column per compound (output of build_fingerprints).

    Returns:
        A symmetric n x n DataFrame of Pearson correlation coefficients, indexed
        and columned by preparation name. The diagonal is 1.0 for preparations
        with non-zero variance, NaN otherwise. Undefined pairs are NaN.
    """
    preps = fingerprints.index.tolist()
    matrix = pd.DataFrame(index=preps, columns=preps, dtype=float)

    nan_pairs = []
    for prep_a, prep_b in itertools.combinations_with_replacement(preps, 2):
        vec_a = fingerprints.loc[prep_a].to_numpy(dtype=float)
        vec_b = fingerprints.loc[prep_b].to_numpy(dtype=float)
        r = _safe_pearson(vec_a, vec_b)
        matrix.loc[prep_a, prep_b] = r
        matrix.loc[prep_b, prep_a] = r
        if np.isnan(r) and prep_a != prep_b:
            nan_pairs.append((prep_a, prep_b))

    if nan_pairs:
        warnings.warn(
            f"Could not compute CSI for {len(nan_pairs)} pair(s) with zero "
            f"compositional variance (reported as NaN): {nan_pairs}",
            stacklevel=2,
        )

    return matrix
