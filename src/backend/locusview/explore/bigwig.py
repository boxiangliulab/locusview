"""Read a window of a bigWig signal file (DNase, ATAC, ChIP-seq, PhyloP) as
fixed bins.

Files are opened once and kept open (a handful of signal files per figure, read
many times). Only paths registered in LocusCompare2's ``regulatory_sources``
reach this module.
"""

from __future__ import annotations

import math
import threading
from functools import lru_cache

import pyBigWig

_LOCK = threading.Lock()


@lru_cache(maxsize=256)
def _open(path: str):  # pyBigWig has no type stubs
    return pyBigWig.open(path)


def read_bins(
    path: str, chrom: str, start: int, end: int, bins: int, stat: str = "max"
) -> list[float | None]:
    """``stat`` ("max" or "mean") of each of ``bins`` equal bins over [start,
    end) on ``chrom`` (no "chr"). Peaks of chromatin signal read best as maxima;
    conservation, which has a highly conserved base in almost every kilobase, as
    means.

    A bin with no data is ``None``; a chromosome the file lacks gives all
    ``None``."""
    with _LOCK:  # pyBigWig handles are not thread-safe
        bw = _open(path)
        name = f"chr{chrom}"
        length = bw.chroms(name)
        if not length:
            return [None] * bins
        lo, hi = max(0, start), min(end, length)
        if hi <= lo:
            return [None] * bins
        span = (end - start) / bins
        first = int((lo - start) // span)
        last = min(bins, math.ceil((hi - start) / span))
        values = bw.stats(
            name,
            int(start + first * span),
            int(min(hi, start + last * span)),
            type=stat,
            nBins=max(1, last - first),
            # Exact values from the data, not the file's zoom-level summaries: a
            # summary block can reach past a bin's edges and carry a
            # neighbouring peak into it.
            exact=True,
        )
    out: list[float | None] = [None] * bins
    for i, v in enumerate(values):
        if v is not None and not math.isnan(v):
            out[first + i] = float(
                f"{float(v):.5g}"
            )  # 5 significant digits (small values stay non-zero)
    return out


def read_segments(
    path: str, chrom: str, start: int, end: int
) -> list[tuple[int, int, str, str]]:
    """The bigBed's segments overlapping [start, end) on ``chrom`` (no "chr"):
    (start, end, name, itemRgb), e.g. a ChromHMM state "1_TssA" and its colour
    "255,0,0" ("" when none)."""
    if path.endswith(
        ".gz"
    ):  # a bgzip BED with its tabix index (Roadmap's dense segmentations)
        return _tabix_segments(path, chrom, start, end)
    with _LOCK:
        bb = _open(path)
        name = f"chr{chrom}"
        if not bb.chroms(name):
            return []
        entries = bb.entries(name, max(0, start), end) or []
    out = []
    for s, e, rest in entries:
        f = rest.split("\t")
        out.append((int(s), int(e), f[0], f[5] if len(f) > 5 else ""))
    return out


@lru_cache(maxsize=256)
def _tabix(path: str):  # pysam has no type stubs
    import pysam

    return pysam.TabixFile(path)


def _tabix_segments(
    path: str, chrom: str, start: int, end: int
) -> list[tuple[int, int, str, str]]:
    """BED9 rows (chrom, start, end, name, score, strand, thickStart, thickEnd,
    itemRgb)."""
    with _LOCK:
        tbx = _tabix(path)
        name = f"chr{chrom}"
        if name not in tbx.contigs:
            return []
        rows = [
            line.split("\t") for line in tbx.fetch(name, max(0, start), end)
        ]
    return [
        (int(f[1]), int(f[2]), f[3], f[8] if len(f) > 8 else "") for f in rows
    ]
