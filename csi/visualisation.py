"""Diagnostic visualisation for the CSI framework.

Produces, for each bacterial strain, a scatter plot of CSI score (x-axis)
against log2-MIC difference (y-axis). The shape of this relationship indicates
whether the chemistry-activity link is convergent (low Delta-MIC regardless of
CSI), monotonic (Delta-MIC rises as CSI falls), or inverted (high CSI paired
with high Delta-MIC).
"""

from __future__ import annotations

from pathlib import Path
import matplotlib

matplotlib.use("Agg")  # headless backend; safe on servers without a display
import matplotlib.pyplot as plt


def plot_chemistry_activity(
    pairwise: "pd.DataFrame",  # noqa: F821 (pandas imported by caller)
    output_dir: str | Path,
    label_points: bool = True,
    dpi: int = 300,
) -> list[Path]:
    """Save one CSI-vs-log2-MIC scatter plot per strain.

    Args:
        pairwise: Long-format dataset from integrate_chemistry_activity.
        output_dir: Directory in which to save PNG files (created if absent).
        label_points: If True, annotate each point with its pair_id. For large
            datasets (many preparations) set False to avoid overplotting.
        dpi: Output resolution. Default 300 for publication quality.

    Returns:
        A list of Paths to the saved PNG files, one per strain.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    saved = []
    for strain, sub in pairwise.groupby("strain"):
        sub = sub.dropna(subset=["csi_score", "log2_mic_difference"])
        fig, ax = plt.subplots(figsize=(6, 5))
        ax.scatter(
            sub["csi_score"],
            sub["log2_mic_difference"],
            s=60,
            edgecolor="black",
            zorder=3,
        )
        if label_points:
            for _, row in sub.iterrows():
                ax.annotate(
                    row["pair_id"],
                    (row["csi_score"], row["log2_mic_difference"]),
                    textcoords="offset points",
                    xytext=(6, 4),
                    fontsize=8,
                )
        ax.set_xlabel("CSI score (Pearson r)")
        ax.set_ylabel("Absolute log\u2082-MIC difference")
        ax.set_title(f"Chemistry\u2013activity relationship: {strain}")
        ax.grid(True, linestyle=":", alpha=0.5, zorder=0)
        fig.tight_layout()

        safe_strain = "".join(c if c.isalnum() else "_" for c in str(strain))
        out_path = output_dir / f"csi_vs_mic_{safe_strain}.png"
        fig.savefig(out_path, dpi=dpi)
        plt.close(fig)
        saved.append(out_path)

    return saved
