"""LocusCompare plot: -log10(P) of dataset A against dataset B, variant by
variant.

Reproduce a figure with :func:`build` on the same request:

    pair = pairdata.load_pair(repo, "gwas:1", "qtl:9", gene="TP53")
    figure = locuscompare.build(repo, pair, population="EUR")

Points are the variants both datasets hold (see
:mod:`locusview.explore.pairdata`). They are colored by r² with a lead variant
in the 1000 Genomes panel of ``population``: the variant given as
``lead_rs_id``, else the shared variant with an rs id whose -log10(P) summed
over both datasets is largest. The same points and colors draw each dataset's
LocusZoom panel. Spearman's rho of the two datasets' -log10(P) over the shared
variants (as in :func:`locusview.explore.correlation.spearman`; variants with p
reported as 0 are left out of it) summarises how alike the two association
profiles are.
"""

from __future__ import annotations

from typing import Any

from locusview.explore.correlation import spearman
from locusview.explore.pairdata import Pair, compact, point_name
from locusview.requestinfo import QtlRepository, RepositoryTimeoutError
from locusview.viz import ld_legend, neg_log10_p, r2_color


def pick_lead(
    rows: list[dict[str, Any]], lead_rs_id: int | None = None
) -> dict[str, Any] | None:
    """The requested lead when it is among the rows, else the strongest shared
    signal with an rs id."""
    with_rs = [r for r in rows if r["rs_id"] is not None]
    if lead_rs_id is not None:
        chosen = next((r for r in with_rs if r["rs_id"] == lead_rs_id), None)
        if chosen is not None:
            return chosen
    return max(
        with_rs,
        key=lambda r: (
            (neg_log10_p(r["p_a"]) or 0) + (neg_log10_p(r["p_b"]) or 0)
        ),
        default=None,
    )


def build(
    repo: QtlRepository,
    pair: Pair,
    population: str = "EUR",
    lead_rs_id: int | None = None,
) -> dict[str, Any]:
    """The figure's data: one point per shared variant, LD colors, the lead and
    the legend."""
    lead = pick_lead(pair.rows, lead_rs_id)
    r2map: dict[int, float] = {}
    ld_note = None
    if lead is not None:
        try:
            r2map = repo.ld_r2(pair.window.chrom, lead["rs_id"], population)
        except RepositoryTimeoutError:
            ld_note = (
                "The LD lookup failed; points are shown without LD colors."
            )
        if not r2map and ld_note is None:
            ld_note = (
                f"The lead variant is not in the 1000 Genomes {population} "
                "panel; "
                "points are shown without LD colors."
            )
    ld_available = bool(r2map)
    # Plot data as one array per field (much smaller than one object per point).
    # Colors are indexes into ``palette``: the LD legend's colors, or gray /
    # lead orange without LD.
    palette = (
        [item["color"] for item in ld_legend()]
        if ld_available
        else ["#64748b", "#f97316"]
    )
    lead_index = None
    log_a, log_b, r2s, colors = [], [], [], []
    for i, r in enumerate(pair.rows):
        is_lead = lead is not None and r is lead
        if is_lead:
            lead_index = i
        r2 = (
            1.0
            if is_lead
            else r2map.get(r["rs_id"])
            if r["rs_id"] is not None
            else None
        )
        log_a.append(compact(neg_log10_p(r["p_a"])))
        log_b.append(compact(neg_log10_p(r["p_b"])))
        r2s.append(compact(r2, 2) if ld_available else None)
        color = (
            r2_color(r2, is_lead=is_lead, has_rsid=r["rs_id"] is not None)
            if ld_available
            else palette[int(is_lead)]
        )
        colors.append(palette.index(color))
    finite = [
        (a, b)
        for a, b in zip(log_a, log_b, strict=True)
        if a is not None and b is not None
    ]
    stats = spearman([a for a, _ in finite], [b for _, b in finite])
    stats["n"] = len(finite)
    points = {
        "position": [r["position"] for r in pair.rows],
        "name": [point_name(r) for r in pair.rows],
        "log_p_a": log_a,
        "log_p_b": log_b,
        "r2": r2s,
        "color": colors,
    }
    return pair.summary() | {
        "display": "locuscompare",
        "population": population,
        "ld_available": ld_available,
        "ld_note": ld_note,
        "lead": None
        if lead is None
        else {
            "rs_id": lead["rs_id"],
            "position": lead["position"],
            "variant_id": lead["variant_id"],
        },
        "legend": ld_legend(),
        "palette": palette,
        "stats": stats,
        "lead_index": lead_index,
        "points": points,
    }
