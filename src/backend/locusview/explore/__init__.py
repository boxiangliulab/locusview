"""Explore multiple displays: a gallery of plots, one module per plot.

Each display keeps its whole data preparation in its own file, so a figure can
be reproduced from that file alone: :mod:`locusview.explore.locuscompare`,
:mod:`locusview.explore.correlation`, :mod:`locusview.explore.heatmap`,
:mod:`locusview.explore.manhattan`, :mod:`locusview.explore.qqplot`,
:mod:`locusview.explore.expression` and :mod:`locusview.explore.finemapping`.
The comparison displays build on :mod:`locusview.explore.pairdata`, the shared
step that loads datasets over one window and lines their variants up.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Display:
    """One gallery tile: its URL slug, title and one-sentence description."""

    slug: str
    title: str
    summary: str
    half_window: int = 1_000_000  # a gene's window: its start +/- this
    # Not offered (no gallery tile, no page); its module and API stay.
    hidden: bool = False


DISPLAYS: tuple[Display, ...] = (
    Display(
        "locuscompare",
        "LocusCompare plot",
        "Compare the association strength of two datasets variant by variant, "
        "colored by LD "
        "with the lead variant, next to each dataset's LocusZoom plot.",
    ),
    Display(
        "correlation",
        "Correlation plot",
        "Correlate the effect sizes of two datasets over the variants they "
        "share, with "
        "Spearman's rho and its 95% confidence interval.",
        half_window=100_000,
    ),
    Display(
        "heatmap",
        "Heatmap across contexts",
        "See how a gene's lead variants act in many QTL contexts at once: the "
        "direction and "
        "strength of each variant's effect, context by context.",
        hidden=True,  # set aside until its variant choice is redesigned
    ),
    Display(
        "manhattan",
        "Manhattan plot",
        "See one GWAS across the whole genome, with the genome-wide "
        "significance threshold marked.",
    ),
    Display(
        "qqplot",
        "QQ plot",
        "Check one GWAS for inflation: observed against expected p-values of "
        "every variant, "
        "with the genomic inflation factor.",
    ),
    Display(
        "expression",
        "Gene expression",
        "See a gene's median expression (TPM) in every tissue and cell type "
        "that records it, "
        "one panel per dataset.",
    ),
    Display(
        "finemapping",
        "Fine-mapping",
        "See a fine-mapped QTL phenotype's LocusZoom plot with its credible "
        "sets, and every "
        "variant of each set with its posterior inclusion probability (PIP).",
    ),
    Display(
        "regulatory",
        "Regulatory landscape",
        "See a locus cell type by cell type on one genomic axis: QTL and GWAS "
        "signals with "
        "credible sets, ENCODE cCREs, DNase, ATAC, histone and CTCF signal, "
        "enhancer-gene "
        "links and chromatin loops.",
        half_window=500_000,
    ),
)
