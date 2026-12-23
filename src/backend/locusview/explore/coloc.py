"""Colocalisation of the two datasets of a LocusCompare plot: coloc's
``coloc.abf`` (approximate Bayes factors, Giambartolomei et al. 2014),
computed on the shared variants of the window shown.

Reproduce a result with :func:`run` on the same request:

    pair = pairdata.load_pair(
        repo, "gwas:1", "qtl:1", chrom="17", start=7_600_000, end=7_700_000
    )
    result = coloc.run(repo, pair)

This is coloc 5.2.3's ``coloc.abf(dataset1, dataset2, p1, p2, p12)`` step for
step, with each dataset given as (beta, varbeta, type, N, MAF), as in
LocusCompare2's coloc R script:

  - varbeta = se^2; a dataset's z = beta / sqrt(varbeta);
  - the prior sd of the effect is 0.2 for a case-control trait ("cc") and
    0.15 * sdY for a quantitative one ("quant"), sdY estimated as coloc's
    ``sdY.est``: the least-squares slope, through the origin, of
    2 N MAF (1 - MAF) on 1 / varbeta, square-rooted;
  - each variant's log ABF = 0.5 (log(1 - r) + r z^2),
    r = sd.prior^2 / (sd.prior^2 + varbeta);
  - the posteriors of H0..H4 are coloc's ``combine.abf``, after its
    ``adjust_prior`` (a prior p with nsnps * p >= 1 becomes 1 / (nsnps + 1));
    each variant's SNP.PP.H4 is its share of the summed log ABFs.

As coloc requires, a variant enters only with beta, se > 0 and a MAF strictly
between 0 and 1 in both datasets. Each dataset uses its own MAF column; where
it has none for a variant, the other dataset's (the R script gives both
datasets the QTL's). B's beta refers to A's alt allele
(:func:`pairdata.line_up`); coloc.abf does not depend on the allele, only on
z^2.
"""

from __future__ import annotations

import math
from typing import Any

from locusview import annotation
from locusview.explore.pairdata import Pair, PairError, compact, parse_key
from locusview.requestinfo import QtlRepository

P1, P2, P12 = 1e-4, 1e-4, 1e-5  # coloc's defaults
MIN_SNPS = 2


def logsum(xs: list[float]) -> float:
    m = max(xs)
    return m + math.log(sum(math.exp(x - m) for x in xs))


def logdiff(x: float, y: float) -> float:
    m = max(x, y)
    return m + math.log(math.exp(x - m) - math.exp(y - m))


def sdy_est(varbeta: list[float], maf: list[float], n: int) -> float:
    """coloc's ``sdY.est``: sqrt of the slope of lm(2 N maf (1 - maf) ~ 1 /
    varbeta - 1)."""
    x = [1 / v for v in varbeta]
    y = [2 * n * f * (1 - f) for f in maf]
    cf = sum(a * b for a, b in zip(x, y, strict=True)) / sum(a * a for a in x)
    if cf < 0:
        raise PairError(
            "the estimated sdY is negative; coloc can't be computed on these "
            "variants"
        )
    return math.sqrt(cf)


def labf(
    beta: list[float], varbeta: list[float], kind: str, sdy: float | None
) -> list[float]:
    """coloc's ``approx.bf.estimates``: each variant's log approximate Bayes
    factor."""
    sd_prior = 0.15 * (sdy or 0.0) if kind == "quant" else 0.2
    out = []
    for b, v in zip(beta, varbeta, strict=True):
        z = b / math.sqrt(v)
        r = sd_prior**2 / (sd_prior**2 + v)
        out.append(0.5 * (math.log(1 - r) + r * z * z))
    return out


def adjust_prior(p: float, nsnps: int) -> float:
    return 1 / (nsnps + 1) if nsnps * p >= 1 else p


def abf(
    d1: dict[str, Any],
    d2: dict[str, Any],
    p1: float = P1,
    p2: float = P2,
    p12: float = P12,
) -> dict[str, Any]:
    """coloc.abf on two datasets of the same variants: each {beta, varbeta, maf,
    type, n}."""
    nsnps = len(d1["beta"])
    sdy, labfs = [], []
    for d in (d1, d2):
        s = (
            sdy_est(d["varbeta"], d["maf"], d["n"])
            if d["type"] == "quant"
            else None
        )
        sdy.append(s)
        labfs.append(labf(d["beta"], d["varbeta"], d["type"], s))
    p1, p2, p12 = (
        adjust_prior(p1, nsnps),
        adjust_prior(p2, nsnps),
        adjust_prior(p12, nsnps),
    )
    lsum = [a + b for a, b in zip(labfs[0], labfs[1], strict=True)]
    l1, l2, ls = logsum(labfs[0]), logsum(labfs[1]), logsum(lsum)
    lh = [0.0, math.log(p1) + l1, math.log(p2) + l2]
    # H3 needs logsum(l1) + logsum(l2) > logsum(lsum); with one variant they are
    # equal: H3 = 0
    lh.append(
        math.log(p1) + math.log(p2) + logdiff(l1 + l2, ls)
        if l1 + l2 > ls
        else -math.inf
    )
    lh.append(math.log(p12) + ls)
    denom = logsum([x for x in lh if x != -math.inf])
    pp = [math.exp(x - denom) if x != -math.inf else 0.0 for x in lh]
    snp_pp = [math.exp(x - ls) for x in lsum]
    return {
        "nsnps": nsnps,
        "pp": pp,
        "priors": [p1, p2, p12],
        "sdy": sdy,
        "snp_pp_h4": snp_pp,
    }


def _top_annotation(
    repo: QtlRepository, chrom: str, row: dict[str, Any]
) -> dict[str, Any] | None:
    """The top variant's annotation; ``None`` if it can't be read (coloc's
    result doesn't depend on it)."""
    try:
        return annotation.of_variant(
            repo, chrom, row["position"], row["ref"], row["alt"]
        )
    except Exception:
        return None


def _info(repo: QtlRepository, key: str) -> dict[str, Any]:
    kind, dataset_id = parse_key(key)
    info = repo.coloc_info(kind, dataset_id)
    return {"kind": kind, "dataset_id": dataset_id, **info}


def run(
    repo: QtlRepository,
    pair: Pair,
    p1: float = P1,
    p2: float = P2,
    p12: float = P12,
    types: tuple[str | None, str | None] = (None, None),
) -> dict[str, Any]:
    """coloc.abf of the pair's shared variants in its window (see the module
    docstring)."""
    w = pair.window
    infos = [_info(repo, pair.a.key), _info(repo, pair.b.key)]
    for info, chosen, label in zip(infos, types, ("A", "B"), strict=True):
        if chosen:
            info["type"] = chosen
        if info.get("type") not in ("quant", "cc"):
            raise PairError(
                f"dataset {label}: the trait type (quantitative or "
                "case-control) is not recorded"
            )
        if info["type"] == "quant" and not info.get("sample_size"):
            raise PairError(
                f"dataset {label}: the sample size, which coloc needs for a "
                "quantitative trait, "
                "is not recorded"
            )
    mafs = [
        repo.variant_mafs(
            info["kind"],
            info["dataset_id"],
            w.chrom,
            w.start,
            w.end,
            side.phenotype,
        )
        for info, side in zip(infos, (pair.a, pair.b), strict=True)
    ]
    used, skipped = [], 0
    for r in pair.rows:
        key = (r["position"], r["ref"], r["alt"])
        flipped = (
            r["position"],
            r["alt"],
            r["ref"],
        )  # B may list the alleles the other way round
        maf_a = mafs[0].get(key)
        maf_b = mafs[1].get(flipped if r.get("flipped_b") else key)
        maf_a = maf_a if maf_a is not None else maf_b
        maf_b = maf_b if maf_b is not None else maf_a
        ok = (
            r["beta_a"] is not None
            and r["beta_b"] is not None
            and (r["se_a"] or 0) > 0
            and (r["se_b"] or 0) > 0
            and maf_a is not None
            and 0 < maf_a < 1
            and 0 < maf_b < 1  # type: ignore[operator]
        )
        if not ok:
            skipped += 1
            continue
        used.append((r, maf_a, maf_b))
    if len(used) < MIN_SNPS:
        raise PairError(
            f"only {len(used)} shared variant{'s' if len(used) != 1 else ''} "
            "with beta, se and MAF "
            "here; coloc needs more (zoom out)"
        )
    d = [
        {
            "beta": [r[f"beta_{s}"] for r, _, _ in used],
            "varbeta": [r[f"se_{s}"] ** 2 for r, _, _ in used],
            "maf": [x[1 + i] for x in used],  # x = (row, maf of A, maf of B)
            "type": info["type"],
            "n": info.get("sample_size") or 0,
        }
        for i, (s, info) in enumerate(zip(("a", "b"), infos, strict=True))
    ]
    res = abf(d[0], d[1], p1, p2, p12)
    top = max(range(len(used)), key=lambda i: res["snp_pp_h4"][i])
    r_top = used[top][0]
    return {
        "range": {"chrom": w.chrom, "start": w.start, "end": w.end},
        "nsnps": res["nsnps"],
        "skipped": skipped,
        "pp": {f"H{i}": compact(x, 6) for i, x in enumerate(res["pp"])},
        "priors": {
            "p1": res["priors"][0],
            "p2": res["priors"][1],
            "p12": res["priors"][2],
        },
        "datasets": [
            {
                "type": info["type"],
                "sample_size": info.get("sample_size"),
                "sdY": compact(s, 6),
            }
            for info, s in zip(infos, res["sdy"], strict=True)
        ],
        "top_snp": {
            "variant_id": r_top["variant_id"],
            "rs_id": r_top["rs_id"],
            "position": r_top["position"],
            "snp_pp_h4": compact(res["snp_pp_h4"][top], 6),
            # its region and gene (locusview.annotation), None when unknown
            "annotation": _top_annotation(repo, w.chrom, r_top),
            "annotation_sources": annotation.SOURCES,
        },
    }
