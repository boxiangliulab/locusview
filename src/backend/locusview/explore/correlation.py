"""Correlation plot: effect sizes (beta) of dataset A against dataset B over
shared variants.

Reproduce a figure with :func:`build` on the same request:

    pair = pairdata.load_pair(repo, "qtl:9", "qtl:12", gene="TP53")
    figure = correlation.build(pair, p_threshold=1e-5)

Both betas refer to dataset A's alt allele (see
:mod:`locusview.explore.pairdata`). With ``p_threshold``, only variants whose
p-value is below it in at least one dataset are kept. The correlation is
Spearman's rho (the Pearson correlation of the ranks, ties sharing their average
rank), robust to a few variants with very large effects. Its 95% confidence
interval uses the Fisher z transform with the variance 1.06 / (n - 3) of Fieller
et al. (1957). The least-squares line of beta B on beta A is given for drawing
only.
"""

from __future__ import annotations

import math
from typing import Any

from locusview.explore.pairdata import Pair, compact, point_name
from locusview.viz import neg_log10_p

MIN_POINTS = 3  # fewer shared variants than this give no correlation


def pearson(xs: list[float], ys: list[float]) -> dict[str, float | None]:
    """r, r², its 95% confidence interval (Fisher z) and the least-squares line
    y = a + b * x."""
    n = len(xs)
    out: dict[str, float | None] = dict.fromkeys(
        ("r", "r2", "ci_low", "ci_high", "slope", "intercept")
    )
    if n < MIN_POINTS:
        return out
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys, strict=True))
    if sxx == 0 or syy == 0:
        return out
    r = max(-1.0, min(1.0, sxy / math.sqrt(sxx * syy)))
    out |= {
        "r": r,
        "r2": r * r,
        "slope": sxy / sxx,
        "intercept": my - sxy / sxx * mx,
    }
    if n > 3 and abs(r) < 1:
        z, half = math.atanh(r), 1.959964 / math.sqrt(n - 3)
        out |= {"ci_low": math.tanh(z - half), "ci_high": math.tanh(z + half)}
    return out


def ranks(values: list[float]) -> list[float]:
    """1-based ranks; tied values share the average of their ranks."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            out[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return out


def spearman(xs: list[float], ys: list[float]) -> dict[str, float | None]:
    """Spearman's rho, its 95% confidence interval and, for drawing, the
    least-squares line."""
    n = len(xs)
    out: dict[str, float | None] = {"method": "spearman"} | dict.fromkeys(
        ("rho", "ci_low", "ci_high", "slope", "intercept")
    )
    if n < MIN_POINTS:
        return out
    rank_fit = pearson(ranks(xs), ranks(ys))
    if rank_fit["r"] is None:
        return out
    rho = rank_fit["r"]
    line = pearson(xs, ys)
    out |= {"rho": rho, "slope": line["slope"], "intercept": line["intercept"]}
    if n > 3 and abs(rho) < 1:
        z, half = math.atanh(rho), 1.959964 * math.sqrt(1.06 / (n - 3))
        out |= {"ci_low": math.tanh(z - half), "ci_high": math.tanh(z + half)}
    return out


def build(pair: Pair, p_threshold: float | None = None) -> dict[str, Any]:
    """The figure's data: one point per shared variant with both betas, and the
    correlation."""
    kept = [
        r
        for r in pair.rows
        if r["beta_a"] is not None
        and r["beta_b"] is not None
        and (p_threshold is None or min(r["p_a"], r["p_b"]) < p_threshold)
    ]
    stats = spearman([r["beta_a"] for r in kept], [r["beta_b"] for r in kept])
    # Plot data as one array per field (much smaller than one object per point).
    points = {
        "position": [r["position"] for r in kept],
        "name": [point_name(r) for r in kept],
        "beta_a": [compact(r["beta_a"]) for r in kept],
        "beta_b": [compact(r["beta_b"]) for r in kept],
        "log_p_a": [compact(neg_log10_p(r["p_a"])) for r in kept],
        "log_p_b": [compact(neg_log10_p(r["p_b"])) for r in kept],
        "flipped_b": [int(r["flipped_b"]) for r in kept],
    }
    return pair.summary() | {
        "display": "correlation",
        "p_threshold": p_threshold,
        "n": len(kept),
        "stats": stats,
        "points": points,
    }
