#!/usr/bin/env python3
"""
Chemotype Similarity Index (CSI) — command-line analysis tool.

Reads a compositional data file and an MIC data file, computes the CSI
similarity matrix, integrates it with antimicrobial activity as log2-MIC
differences, and writes the matrix, the pairwise dataset, and one diagnostic
plot per strain.

Usage:
    python csi_analysis.py --compositions compositions.csv --mic mic_data.csv \\
        --output-dir results/

Optional:
    --normalise        Normalise each preparation to proportions summing to 1.
                       OFF by default. Note: enabling this changes correlation
                       values relative to the published manuscript analysis.
    --no-labels        Do not label points on the diagnostic plots (use for
                       datasets with many preparations).

CSI framework conceived and developed by Atul Bhat (2026). Code implementation
developed with generative AI assistance; see README.md for full disclosure.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from csi.validation import validate_inputs
from csi.fingerprint import build_fingerprints
from csi.similarity import compute_similarity_matrix
from csi.integration import integrate_chemistry_activity
from csi.visualisation import plot_chemistry_activity


def _read_indexed_csv(path: str | Path) -> pd.DataFrame:
    """Read a CSV whose first column is the preparation-name index.

    Args:
        path: Path to the CSV file.

    Returns:
        The data as a DataFrame indexed by the first column.

    Raises:
        SystemExit: If the file cannot be found or read.
    """
    try:
        return pd.read_csv(path, index_col=0)
    except FileNotFoundError:
        sys.exit(f"ERROR: file not found: {path}")
    except Exception as exc:  # noqa: BLE001 (CLI: report any read error clearly)
        sys.exit(f"ERROR: could not read {path}: {exc}")


def run(
    compositions_path: str,
    mic_path: str,
    output_dir: str,
    normalise: bool = False,
    label_points: bool = True,
) -> None:
    """Run the full CSI pipeline and write all outputs.

    Args:
        compositions_path: Path to compositions.csv.
        mic_path: Path to mic_data.csv.
        output_dir: Directory for outputs (created if absent).
        normalise: Whether to normalise fingerprints to proportions.
        label_points: Whether to annotate plot points with pair identifiers.

    Returns:
        None. Writes csi_matrix.csv, pairwise_csi_mic.csv and per-strain PNGs.
    """
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    compositions = _read_indexed_csv(compositions_path)
    mic_data = _read_indexed_csv(mic_path)

    validate_inputs(compositions, mic_data)

    fingerprints = build_fingerprints(compositions, normalise=normalise)
    matrix = compute_similarity_matrix(fingerprints)
    pairwise = integrate_chemistry_activity(matrix, mic_data)

    matrix_path = out / "csi_matrix.csv"
    pairwise_path = out / "pairwise_csi_mic.csv"
    matrix.to_csv(matrix_path)
    pairwise.to_csv(pairwise_path, index=False)

    plots = plot_chemistry_activity(pairwise, out, label_points=label_points)

    print("CSI analysis complete.")
    print(f"  Similarity matrix : {matrix_path}")
    print(f"  Pairwise dataset  : {pairwise_path}")
    for p in plots:
        print(f"  Diagnostic plot   : {p}")


def main() -> None:
    """Parse command-line arguments and run the pipeline."""
    parser = argparse.ArgumentParser(
        description="Compute the Chemotype Similarity Index and integrate it "
        "with antimicrobial activity data."
    )
    parser.add_argument("--compositions", required=True, help="Path to compositions.csv")
    parser.add_argument("--mic", required=True, help="Path to mic_data.csv")
    parser.add_argument("--output-dir", default="results", help="Output directory")
    parser.add_argument(
        "--normalise",
        action="store_true",
        help="Normalise each preparation to proportions summing to 1 "
        "(OFF by default; changes values relative to the published analysis).",
    )
    parser.add_argument(
        "--no-labels",
        action="store_true",
        help="Do not label points on diagnostic plots (use for many preparations).",
    )
    args = parser.parse_args()

    run(
        compositions_path=args.compositions,
        mic_path=args.mic,
        output_dir=args.output_dir,
        normalise=args.normalise,
        label_points=not args.no_labels,
    )


if __name__ == "__main__":
    main()
