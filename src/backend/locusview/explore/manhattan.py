"""Manhattan plot: -log10(P) of one GWAS along the genome.

Reproduce a figure with :func:`sample` and :func:`build` on the same request:

    points = manhattan.sample(repo, 1)  # slow: reads every variant; cache it
    figure = manhattan.build(repo, 1, points)

Every variant more significant than the threshold (default 5e-8) is drawn;
below it a random share per order of magnitude: 10% within one order of the
threshold, 5% within two, 1% beyond (:func:`tiers`). A GWAS of tens of
millions of variants still loads in a browser, and every drawn point is a
real variant. The draw is seeded (``SEED``), so the same table always gives
the same picture. A p-value reported as 0 (it underflowed below the smallest
stored value) has no place on a -log10 axis, so those variants are left out
of the figure (and counted). Variants are not labelled. Positions are GRCh38;
chromosomes are laid end to end by their GRCh38 lengths.
"""

from __future__ import annotations

from typing import Any

from locusview.explore.pairdata import PairError, compact
from locusview.requestinfo import QtlRepository
from locusview.viz import neg_log10_p

# GRCh38 chromosome lengths (bp), chromosomes 1-22 and X.
GRCH38_LENGTHS = {
    "1": 248_956_422, "2": 242_193_529, "3": 198_295_559, "4": 190_214_555,
    "5": 181_538_259, "6": 170_805_979, "7": 159_345_973, "8": 145_138_636,
    "9": 138_394_717, "10": 133_797_422, "11": 135_086_622,
    "12": 133_275_309, "13": 114_364_328, "14": 107_043_718,
    "15": 101_991_189, "16": 90_338_345, "17": 83_257_441, "18": 80_373_285,
    "19": 58_617_616, "20": 64_444_167, "21": 46_709_983, "22": 50_818_468,
    "X": 156_040_895,
}  # fmt: skip
GENOME_WIDE = 5e-8  # the default threshold
SHARES = (
    0.10,
    0.05,
)  # drawn within one, then two orders of magnitude below the threshold
REST = 0.01  # drawn beyond that
SEED = 0.42


def tiers(threshold: float = GENOME_WIDE) -> tuple[tuple[float, float], ...]:
    """(upper p-value bound, share of the band's variants drawn), tested in
    order: all variants below the threshold, then one band per order of
    magnitude, then the rest (p <= 1)."""
    out = [(threshold, 1.0)]
    for k, share in enumerate(SHARES, start=1):
        bound = float(
            f"{threshold * 10**k:.12g}"
        )  # 5e-8 * 100 is 5e-6, not 4.9999999999999996e-06
        if bound >= 1:
            break
        out.append((bound, share))
    out.append((1.0 + 1e-9, REST))
    return tuple(out)


def layout() -> tuple[list[str], list[int]]:
    """Chromosome order and each chromosome's start on the genome-wide axis."""
    chroms, offsets, cursor = list(GRCH38_LENGTHS), [], 0
    for c in chroms:
        offsets.append(cursor)
        cursor += GRCH38_LENGTHS[c]
    return chroms, offsets


def sample(
    repo: QtlRepository, gwas_id: int, threshold: float = GENOME_WIDE
) -> dict[str, Any]:
    """The drawn variants, one array per field: chromosome index, position,
    -log10(P), whether p was reported as 0, and the variant id of those below
    the threshold (for labels)."""
    chroms, _ = layout()
    index = {c: i for i, c in enumerate(chroms)}
    bands = tiers(threshold)
    drawn = repo.gwas_manhattan_sample(gwas_id, bands, SEED)
    rows = [r for r in drawn.rows if r[0].removeprefix("chr") in index]
    finite = [neg_log10_p(r[2]) for r in rows if r[2] > 0]
    top = max(finite, default=1.0)
    return {
        "threshold": threshold,
        "tiers": [list(t) for t in bands],
        "top": top,
        "chrom": [index[r[0].removeprefix("chr")] for r in rows],
        "position": [r[1] for r in rows],
        "log_p": [
            compact(neg_log10_p(r[2])) if r[2] > 0 else top for r in rows
        ],
        "zero_p": [int(r[2] == 0) for r in rows],
        "name": [r[3] if r[2] < threshold else None for r in rows],
    }


def build(
    repo: QtlRepository,
    gwas_id: int,
    points: dict[str, Any],
) -> dict[str, Any]:
    """The figure's data: chromosome layout, the drawn points (without those
    whose p was reported as 0) and the tiers."""
    dataset = next((d for d in repo.gwas_datasets() if d.id == gwas_id), None)
    if dataset is None:
        raise PairError(f"unknown GWAS dataset: gwas:{gwas_id}")
    chroms, offsets = layout()
    keep = [i for i, z in enumerate(points["zero_p"]) if not z]
    drawn = {
        k: [points[k][i] for i in keep] for k in ("chrom", "position", "log_p")
    }
    trait = dataset.trait.replace("_", " ")
    return {
        "display": "manhattan",
        "gwas": {
            "key": f"gwas:{gwas_id}",
            "label": f"{trait} ({dataset.population})",
            "detail": f"{dataset.source} {dataset.accession}",
        },
        "tiers": points["tiers"],
        "threshold": points["threshold"],
        "default_threshold": GENOME_WIDE,
        "n_total": repo.gwas_row_version(gwas_id),
        "n_zero_p": len(points["zero_p"])
        - len(keep),  # left out: p reported as 0
        "chroms": chroms,
        "offsets": offsets,
        "lengths": [GRCH38_LENGTHS[c] for c in chroms],
        "points": drawn,
    }
