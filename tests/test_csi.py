"""Unit tests for the CSI framework.

Run with:  pytest tests/

The tests cover the three pipeline stages, input validation, edge cases, and a
regression test asserting that the code reproduces the exact correlation values
reported in the accompanying manuscript for the three real essential oils.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from csi.fingerprint import build_fingerprints
from csi.similarity import compute_similarity_matrix
from csi.integration import integrate_chemistry_activity
from csi.validation import validate_inputs

REPO_ROOT = Path(__file__).resolve().parent.parent


# ---------------------------------------------------------------------------
# Regression test: reproduce the published manuscript values
# ---------------------------------------------------------------------------
def test_reproduces_published_manuscript_values():
    """The three real essential oils must reproduce the published CSI values.

    Published values (manuscript Table 3.7.1):
        Lavender vs Lemongrass  r = -0.153
        Lavender vs doTERRA     r = +0.716
        Lemongrass vs doTERRA   r = -0.256
    """
    comp = pd.read_csv(REPO_ROOT / "example_data" / "compositions.csv", index_col=0)
    fps = build_fingerprints(comp, normalise=False)
    matrix = compute_similarity_matrix(fps)

    assert matrix.loc["Lavender", "Lemongrass"] == pytest.approx(-0.153, abs=1e-3)
    assert matrix.loc["Lavender", "doTERRA"] == pytest.approx(0.716, abs=1e-3)
    assert matrix.loc["Lemongrass", "doTERRA"] == pytest.approx(-0.256, abs=1e-3)


# ---------------------------------------------------------------------------
# Synthetic dataset regression
# ---------------------------------------------------------------------------
def test_synthetic_matrix_values():
    """Synthetic test data must reproduce its pre-computed expected values."""
    comp = pd.read_csv(REPO_ROOT / "test_data" / "compositions.csv", index_col=0)
    fps = build_fingerprints(comp, normalise=False)
    matrix = compute_similarity_matrix(fps)

    assert matrix.loc["Prep_A", "Prep_B"] == pytest.approx(0.994393, abs=1e-5)
    assert matrix.loc["Prep_C", "Prep_D"] == pytest.approx(0.986367, abs=1e-5)
    assert matrix.loc["Prep_A", "Prep_C"] == pytest.approx(-0.413969, abs=1e-5)


def test_matrix_is_symmetric():
    """The similarity matrix must be symmetric with a unit diagonal."""
    comp = pd.read_csv(REPO_ROOT / "test_data" / "compositions.csv", index_col=0)
    matrix = compute_similarity_matrix(build_fingerprints(comp))
    assert np.allclose(matrix.to_numpy(), matrix.to_numpy().T, equal_nan=True)
    for prep in matrix.index:
        assert matrix.loc[prep, prep] == pytest.approx(1.0, abs=1e-9)


# ---------------------------------------------------------------------------
# Stage 1: fingerprinting
# ---------------------------------------------------------------------------
def test_fingerprint_fills_missing_with_zero():
    """Blank / NaN compounds must be encoded as 0, not dropped."""
    df = pd.DataFrame(
        {"C1": [1.0, np.nan], "C2": [np.nan, 2.0]},
        index=["X", "Y"],
    )
    fps = build_fingerprints(df)
    assert fps.loc["X", "C2"] == 0.0
    assert fps.loc["Y", "C1"] == 0.0


def test_normalisation_sums_to_one():
    """With normalise=True, each preparation vector must sum to 1."""
    df = pd.DataFrame({"C1": [40.0, 0.0], "C2": [60.0, 50.0]}, index=["X", "Y"])
    fps = build_fingerprints(df, normalise=True)
    assert fps.loc["X"].sum() == pytest.approx(1.0)
    assert fps.loc["Y"].sum() == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# Stage 3: integration
# ---------------------------------------------------------------------------
def test_log2_mic_difference():
    """log2-MIC difference must equal the dilution-step separation."""
    matrix = pd.DataFrame(
        [[1.0, 0.5], [0.5, 1.0]], index=["X", "Y"], columns=["X", "Y"]
    )
    mic = pd.DataFrame({"S1": [1.0, 4.0]}, index=["X", "Y"])
    out = integrate_chemistry_activity(matrix, mic)
    # log2(4) - log2(1) = 2
    assert out.loc[0, "log2_mic_difference"] == pytest.approx(2.0)


def test_zero_mic_yields_nan():
    """Non-positive or missing MIC values must yield NaN log2 differences."""
    matrix = pd.DataFrame(
        [[1.0, 0.5], [0.5, 1.0]], index=["X", "Y"], columns=["X", "Y"]
    )
    mic = pd.DataFrame({"S1": [0.0, 4.0]}, index=["X", "Y"])
    out = integrate_chemistry_activity(matrix, mic)
    assert math.isnan(out.loc[0, "log2_mic_difference"])


# ---------------------------------------------------------------------------
# Edge cases and validation
# ---------------------------------------------------------------------------
def test_zero_variance_pair_is_nan():
    """A preparation with identical abundance everywhere yields NaN correlation."""
    df = pd.DataFrame(
        {"C1": [1.0, 5.0], "C2": [2.0, 5.0], "C3": [3.0, 5.0]},
        index=["Normal", "Flat"],
    )
    with pytest.warns(UserWarning):
        matrix = compute_similarity_matrix(build_fingerprints(df))
    assert math.isnan(matrix.loc["Normal", "Flat"])


def test_validation_raises_on_no_shared_preparations():
    """Disjoint preparation names between files must raise ValueError."""
    comp = pd.DataFrame({"C1": [1.0]}, index=["X"])
    mic = pd.DataFrame({"S1": [1.0]}, index=["Z"])
    with pytest.raises(ValueError):
        validate_inputs(comp, mic)


def test_validation_warns_on_partial_mismatch():
    """A preparation in MIC but not compositions must warn, not crash."""
    comp = pd.DataFrame({"C1": [1.0, 2.0]}, index=["X", "Y"])
    mic = pd.DataFrame({"S1": [1.0, 2.0]}, index=["X", "Z"])
    with pytest.warns(UserWarning):
        validate_inputs(comp, mic)
