"""Stage 1: compositional fingerprinting.

Builds aligned compositional vectors across the unified compound space (the
union of all compounds detected across all preparations). Compounds absent from
a given preparation are encoded as 0, not as missing values.

By default, fingerprints use the relative abundances exactly as provided in the
input (e.g. GC-MS relative percentages). This reproduces the values reported in
the accompanying manuscript. An optional normalisation to proportions (summing
to 1) is available via the `normalise` flag; note that enabling it will change
the resulting correlation values relative to the published analysis, because
preparations whose reported abundances sum to different totals are rescaled
non-uniformly.
"""

from __future__ import annotations

import pandas as pd


def build_fingerprints(
    compositions: pd.DataFrame,
    normalise: bool = False,
) -> pd.DataFrame:
    """Build aligned compositional fingerprint vectors.

    Aligns every preparation across the unified compound space (all columns),
    filling undetected compounds with 0.

    Args:
        compositions: Compositional data indexed by preparation name, with
            compounds as columns and relative abundances as values. Missing or
            undetected compounds may be blank (NaN) or 0.
        normalise: If True, each preparation vector is divided by its own sum so
            that abundances become proportions summing to 1. Default False, which
            preserves the input scale and reproduces the published manuscript
            values. See module docstring for the implication of enabling this.

    Returns:
        A DataFrame of fingerprint vectors, indexed by preparation name, with one
        column per compound in the unified compound space, NaNs replaced by 0.
    """
    fingerprints = compositions.fillna(0.0).astype(float)

    if normalise:
        row_sums = fingerprints.sum(axis=1)
        # Avoid division by zero; zero-abundance rows stay all-zero.
        safe_sums = row_sums.replace(0, 1.0)
        fingerprints = fingerprints.div(safe_sums, axis=0)

    return fingerprints
