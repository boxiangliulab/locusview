"""Heatmap across contexts: the effect of a gene's lead variants in each chosen
QTL context.

Reproduce a figure with :func:`build` on the same request:

    figure = heatmap.build(repo, ["qtl:9", "qtl:12", "qtl:30"], gene="TP53")

All contexts plot one phenotype: the given one, else the first context's chosen
phenotype (see :mod:`locusview.explore.pairdata`); a context without it is left
out and listed. The variants are the given rs ids, else each context's lead
variant (smallest p-value in the window), strongest first, at most
``MAX_VARIANTS``. Each cell is that variant in that context: beta, standard
error, z = beta / se and -log10(P). Betas refer to one alt allele per variant
(the first context that has the variant sets it; where another lists the alleles
the other way round its beta is negated). A context that did not test a variant
leaves its cell empty.
"""

from __future__ import annotations

from typing import Any

from locusview.explore import pairdata
from locusview.explore.pairdata import compact
from locusview.requestinfo import QtlRepository
from locusview.viz import neg_log10_p

MAX_CONTEXTS = 30  # each context is one database query
MAX_VARIANTS = 10


def parse_rsids(text: str | None) -> list[int]:
    """'rs123, rs456' or '123 456' -> [123, 456]."""
    out = []
    for token in (text or "").replace(",", " ").split():
        digits = token.lower().removeprefix("rs")
        if not digits.isdigit():
            raise pairdata.PairError(f"not an rs id: {token}")
        out.append(int(digits))
    return list(dict.fromkeys(out))


def canon(key: tuple[int, str, str]) -> tuple[int, str, str]:
    """Position and the alleles in sorted order, so alleles listed either way
    meet."""
    pos, ref, alt = key
    low, high = sorted((ref, alt))
    return (pos, low, high)


def build(
    repo: QtlRepository,
    keys: list[str],
    *,
    gene: str | None = None,
    chrom: str | None = None,
    start: int | None = None,
    end: int | None = None,
    phenotype: str | None = None,
    rsids: str | None = None,
    half_window: int = pairdata.HALF_WINDOW,
) -> dict[str, Any]:
    """The figure's data: contexts, variants and, per cell, beta / se / z /
    -log10(P)."""
    keys = list(dict.fromkeys(k for k in keys if k))
    if len(keys) < 2:
        raise pairdata.PairError("choose at least two contexts")
    if len(keys) > MAX_CONTEXTS:
        raise pairdata.PairError(f"choose at most {MAX_CONTEXTS} contexts")
    if any(pairdata.parse_key(k)[0] != "qtl" for k in keys):
        raise pairdata.PairError("the heatmap compares QTL contexts only")
    wanted = parse_rsids(rsids)
    window = pairdata.resolve_window(repo, gene, chrom, start, end, half_window)
    sides: list[pairdata.Side] = []
    left_out: list[dict[str, str]] = []
    for key in keys:
        try:
            side = pairdata.load_side(repo, key, window, phenotype)
        except pairdata.PairError as exc:
            left_out.append({"key": key, "reason": str(exc)})
            continue
        if phenotype is None:
            phenotype = (
                side.phenotype
            )  # the first loaded context sets the phenotype for the rest
        if side.phenotype != phenotype:
            left_out.append(
                {
                    "key": key,
                    "label": f"{side.detail} {side.label}",
                    "reason": f"no {phenotype} phenotype in this context",
                }
            )
            continue
        sides.append(side)
    if not sides:
        raise pairdata.PairError(
            "no chosen context has this phenotype in the window"
        )
    by_canon = [
        {canon(k): (k, v) for k, v in side.variants.items()} for side in sides
    ]

    # The rows: the requested rs ids, else every context's lead variant,
    # strongest first.
    rows: list[tuple[int, str, str]] = []
    if wanted:
        for rs in wanted:
            hit = next(
                (
                    k
                    for side in sides
                    for k, v in side.variants.items()
                    if v.rs_id == rs
                ),
                None,
            )
            if hit is None:
                left_out.append(
                    {
                        "key": f"rs{rs}",
                        "reason": "not tested in any chosen context",
                    }
                )
            else:
                rows.append(hit)
    else:
        leads = sorted(
            (
                min(side.variants.items(), key=lambda kv: kv[1].pvalue)
                for side in sides
                if side.variants
            ),
            key=lambda kv: kv[1].pvalue,
        )
        for k, _ in leads:
            if canon(k) not in {canon(r) for r in rows}:
                rows.append(k)
        rows = rows[:MAX_VARIANTS]

    variants, beta, se, z, log_p = [], [], [], [], []
    for pos, ref, alt in rows:
        key = canon((pos, ref, alt))
        hits = [m[key][1] for m in by_canon if key in m]
        variants.append(
            {
                "position": pos,
                "ref": ref,
                "alt": alt,
                "rs_id": next(
                    (v.rs_id for v in hits if v.rs_id is not None), None
                ),
                "variant_id": f"chr{window.chrom}_{pos}_{ref}_{alt}",
            }
        )
        row_b, row_se, row_z, row_p = [], [], [], []
        for m in by_canon:
            hit = m.get(key)
            if hit is None or hit[1].beta is None:
                for row in (row_b, row_se, row_z, row_p):
                    row.append(None)
                continue
            (_, _, own_alt), v = hit
            b = (
                v.beta if own_alt == alt else -v.beta
            )  # the same alt allele in every context
            row_b.append(compact(b))
            row_se.append(compact(v.se))
            row_z.append(compact(b / v.se) if v.se else None)
            row_p.append(compact(neg_log10_p(v.pvalue)))
        beta.append(row_b)
        se.append(row_se)
        z.append(row_z)
        log_p.append(row_p)
    return {
        "display": "heatmap",
        "window": window.as_dict(),
        "phenotype": phenotype,
        "phenotypes": sides[0].phenotypes,
        "contexts": [
            {"key": s.key, "label": s.label, "detail": s.detail} for s in sides
        ],
        "variants": variants,
        "beta": beta,
        "se": se,
        "z": z,
        "log_p": log_p,
        "left_out": left_out,
    }
