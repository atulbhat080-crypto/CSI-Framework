# Chemotype Similarity Index (CSI)

A reproducible Python framework for integrating GC–MS compositional data with
antimicrobial phenotype data. CSI quantifies how chemically similar a set of
preparations (essential oils, extracts) are to one another, and relates that
similarity to differences in their antimicrobial activity across bacterial
strains.

This code accompanies the manuscript:

> Bhat, A. and Sherry, A. (2026). *Convergent anti-MRSA potency across
> compositionally distinct essential oils: a chemotype similarity index for
> strain-dependent chemistry–activity analysis.*

If you just want to run it, read **USER_GUIDE.md** for simple step-by-step
instructions. This README explains the method and the design choices.

---

## What CSI measures

CSI answers a specific question: *when two preparations have similar (or
dissimilar) chemical compositions, do they also have similar (or dissimilar)
antimicrobial activity — and does that relationship hold across different
bacterial strains?*

The framework runs in three stages.

**Stage 1 — Compositional fingerprinting.** Each preparation is represented as
a vector of compound abundances across the *unified compound space*: the union
of every compound detected across all preparations. A compound absent from a
given preparation is encoded as 0 (not as missing data), so all vectors share
the same coordinate system and are directly comparable.

**Stage 2 — Pairwise compositional similarity.** For every pair of
preparations, the Pearson correlation coefficient between their fingerprint
vectors is computed. This is the CSI score for that pair, ranging from −1
(opposite composition) through 0 (unrelated) to +1 (identical compositional
profile). The result is a symmetric similarity matrix.

**Stage 3 — Chemistry–activity integration.** For every pair and every
bacterial strain, the absolute log₂-fold difference in MIC is computed and
paired with that pair's CSI score. Plotting CSI against log₂-MIC difference for
each strain reveals whether the chemistry–activity relationship is:

- **convergent** — low MIC difference regardless of CSI (composition does not
  predict activity);
- **monotonic** — MIC difference rises as CSI falls (more dissimilar chemistry,
  more divergent activity);
- **inverted** — high CSI paired with high MIC difference (similar chemistry,
  divergent activity).

## Design choices

**Why Pearson correlation (not Jaccard or cosine)?** Jaccard treats compounds
as present/absent and discards abundance. Cosine ignores the mean and is
insensitive to baseline shifts. Pearson correlation captures both the direction
and the magnitude of compositional correspondence across the shared compound
space, which is what "chemotype similarity" is intended to express, and it is
the metric most commonly applied in GC–MS chemometric comparison.

**Why log₂-MIC differences (not raw MIC ratios)?** MIC values are produced by
two-fold serial dilution, so the meaningful unit of difference is the number of
dilution steps. A log₂ difference of 2 means "two dilution steps apart"
regardless of the absolute concentrations, giving an additive, symmetric scale
that is comparable across strains and preparations.

**Why no normalisation by default?** Fingerprints use the relative abundances
exactly as provided (e.g. GC–MS relative percentages). This reproduces the
values reported in the manuscript. An optional `--normalise` flag rescales each
preparation to proportions summing to 1; because preparations whose reported
abundances sum to different totals are rescaled non-uniformly, enabling it
changes the correlation values relative to the published analysis. Leave it off
to match the manuscript.

## Reproducing the published values

The file `example_data/compositions.csv` contains the three essential oil
profiles from the manuscript (Table 3.6.2). Running the tool on it reproduces
the published CSI values exactly:

| Pair | Published CSI |
|------|--------------:|
| Lavender vs Lemongrass | −0.153 |
| Lavender vs doTERRA    | +0.716 |
| Lemongrass vs doTERRA  | −0.256 |

This is enforced by an automated regression test (`tests/test_csi.py`).

## Input format

**`compositions.csv`** — first column is the preparation name; remaining columns
are compounds; cells are relative abundance (any positive scale); blank or 0 for
undetected compounds.

**`mic_data.csv`** — first column is the preparation name (matching
`compositions.csv`); remaining columns are bacterial strains; cells are MIC
values in consistent units (e.g. mg/mL).

## Output

- `csi_matrix.csv` — symmetric matrix of CSI scores between all preparations.
- `pairwise_csi_mic.csv` — long-format table: `pair_id, preparation_A,
  preparation_B, strain, csi_score, mic_A, mic_B, log2_mic_difference`.
- `csi_vs_mic_<strain>.png` — one 300 DPI diagnostic scatter plot per strain.

## How to run

```bash
pip install -r requirements.txt
python csi_analysis.py --compositions compositions.csv --mic mic_data.csv --output-dir results/
```

Verify your installation against the bundled synthetic data:

```bash
python csi_analysis.py --compositions test_data/compositions.csv --mic test_data/mic_data.csv --output-dir check/
pytest tests/
```

See **USER_GUIDE.md** for a fuller walk-through.

## Citation

If you use this framework, please cite both the software and the manuscript:

> Bhat, A. (2026). *Chemotype Similarity Index (CSI) framework* (v1.0.0)
> [Software]. Zenodo. DOI:  https://doi.org/10.5281/zenodo.20725211.
>
> Bhat, A. and Sherry, A. (2026). *Convergent anti-MRSA potency across
> compositionally distinct essential oils: a chemotype similarity index for
> strain-dependent chemistry–activity analysis.*

## Limitations

CSI is an **exploratory** framework. It describes how a panel of preparations
relate to one another; it is not a validated predictive tool, and the
manuscript's analysis is based on a small number of preparations. CSI is
sensitive to GC–MS compound detection thresholds (which compounds are included
in the unified space directly affects the correlations), and it assumes
consistent GC–MS acquisition conditions across all preparations being compared.
Pearson correlation can be influenced by a single dominant high-abundance
compound; inspect the fingerprint vectors before interpreting borderline
scores.

## Authorship and AI use

The CSI framework and the data analysis were conceived and developed by Atul
Bhat. Generative AI assistance (Anthropic Claude) was used to implement and
verify this code so that the framework could be applied reproducibly to the
manuscript dataset and by others to comparable datasets. All conceptual
contributions, data, and interpretation are the author's own, and the author
takes full responsibility for the correctness of the results, which are
verified against the published values by the included test suite. This
disclosure is consistent with the Acknowledgments of the accompanying
manuscript.

## License

MIT License — see `LICENSE`.
