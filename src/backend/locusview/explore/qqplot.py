"""GWAS QQ plot: observed against expected -log10(P), from every variant.

Reproduce a figure with :func:`histogram` and :func:`build` on the same
request:

    counts = qqplot.histogram(repo, 1)  # slow: reads every variant; cache it
    figure = qqplot.build(repo, 1, counts)

Every variant's -log10(P) is counted per bin of width 1 / ``RESOLUTION``
(``QtlRepository.gwas_pvalue_histogram``). Sorting the bins from the
strongest p-value down gives each variant's rank, so the expected -log10(P)
of rank i among n, -log10((i - 0.5) / n), is exact for every variant; each
bin is drawn as one point at its variants' middle rank (in the significant
tail a bin holds one or a few variants). The genomic inflation factor lambda
is the median chi-square (1 df) of all p-values divided by its expected value
under the null, 0.4549.
"""

from __future__ import annotations

import math
from statistics import NormalDist
from typing import Any

from locusview.explore.pairdata import PairError, compact
from locusview.requestinfo import QtlRepository

RESOLUTION = 1000  # bins per unit of -log10(P)
CHI2_MEDIAN_NULL = 0.454936  # median of a chi-square with 1 degree of freedom


def histogram(repo: QtlRepository, gwas_id: int) -> dict[str, Any]:
    """Every variant counted per -log10(P) bin: {"resolution", "bins",
    "counts"}."""
    rows = repo.gwas_pvalue_histogram(gwas_id, RESOLUTION)
    return {
        "resolution": RESOLUTION,
        "bins": [b for b, _ in rows],
        "counts": [n for _, n in rows],
    }


def chi2_from_p(p: float) -> float:
    """The 1-df chi-square statistic whose upper-tail probability is p."""
    p = min(max(p, 1e-300), 1.0)
    return NormalDist().inv_cdf(1 - p / 2) ** 2 if p < 1 else 0.0


def build(
    repo: QtlRepository, gwas_id: int, counts: dict[str, Any]
) -> dict[str, Any]:
    """The figure's data: one point per occupied bin, the null line's extent and
    lambda."""
    dataset = next((d for d in repo.gwas_datasets() if d.id == gwas_id), None)
    if dataset is None:
        raise PairError(f"unknown GWAS dataset: gwas:{gwas_id}")
    res = counts["resolution"]
    pairs = sorted(
        zip(counts["bins"], counts["counts"], strict=True), reverse=True
    )  # strongest first
    n = sum(c for _, c in pairs)
    expected, observed = [], []
    median_p = None
    rank = 0
    for b, c in pairs:
        mid = rank + (c + 1) / 2  # the bin's middle rank, 1-based
        expected.append(compact(-math.log10((mid - 0.5) / n)))
        observed.append(compact((b + 0.5) / res))
        if median_p is None and rank + c >= (n + 1) / 2:
            median_p = 10 ** (-(b + 0.5) / res)
        rank += c
    lam = (
        chi2_from_p(median_p) / CHI2_MEDIAN_NULL
        if median_p is not None
        else None
    )
    trait = dataset.trait.replace("_", " ")
    return {
        "display": "qqplot",
        "gwas": {
            "key": f"gwas:{gwas_id}",
            "label": f"{trait} ({dataset.population})",
            "detail": f"{dataset.source} {dataset.accession}",
        },
        "n": n,
        "lambda": None if lam is None else round(lam, 4),
        "expected": expected,
        "observed": observed,
        "max_expected": compact(-math.log10(0.5 / n)) if n else 0,
    }
