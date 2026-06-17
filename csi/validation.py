"""Input validation utilities for the CSI framework."""

from __future__ import annotations

import warnings
import pandas as pd


def validate_inputs(
    compositions: pd.DataFrame,
    mic_data: pd.DataFrame,
) -> None:
    """Validate that composition and MIC data are consistent and usable.

    Checks for empty inputs, mismatched preparation names between the two
    files, and preparations that have zero total abundance across all
    compounds. Issues are reported as warnings (recoverable) or raised as
    ValueErrors (fatal).

    Args:
        compositions: Compositional data indexed by preparation name, with
            compounds as columns and relative abundances as values.
        mic_data: MIC data indexed by preparation name, with bacterial strains
            as columns and MIC values as cells.

    Raises:
        ValueError: If either input is empty, or if no preparations are shared
            between the two files.

    Returns:
        None. Warnings are emitted for non-fatal issues.
    """
    if compositions.empty:
        raise ValueError("Composition data is empty. Check compositions.csv.")
    if mic_data.empty:
        raise ValueError("MIC data is empty. Check mic_data.csv.")

    comp_preps = set(compositions.index)
    mic_preps = set(mic_data.index)

    shared = comp_preps & mic_preps
    if not shared:
        raise ValueError(
            "No preparation names are shared between compositions.csv and "
            "mic_data.csv. Preparation names must match exactly (including "
            "spelling and case)."
        )

    only_in_mic = mic_preps - comp_preps
    if only_in_mic:
        warnings.warn(
            f"Preparations present in mic_data.csv but missing from "
            f"compositions.csv (these pairs cannot be analysed): "
            f"{sorted(only_in_mic)}",
            stacklevel=2,
        )

    only_in_comp = comp_preps - mic_preps
    if only_in_comp:
        warnings.warn(
            f"Preparations present in compositions.csv but missing from "
            f"mic_data.csv (composition-only; included in CSI matrix but not "
            f"in chemistry-activity integration): {sorted(only_in_comp)}",
            stacklevel=2,
        )

    # Zero-abundance preparations (all compounds zero/blank)
    row_sums = compositions.fillna(0).sum(axis=1)
    zero_preps = row_sums[row_sums == 0].index.tolist()
    if zero_preps:
        warnings.warn(
            f"Preparations with zero total abundance across all compounds "
            f"(will yield NaN correlations): {zero_preps}",
            stacklevel=2,
        )
