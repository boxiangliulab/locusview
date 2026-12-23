"""Regulatory landscape: one genomic window, global tracks on top, then one
group per biosample.

Reproduce a figure with :func:`build` on the same request:

    figure = regulatory.build(
        repo, qtl=["qtl:1"], set_ids=[12, 40], gene="KLF1"
    )

Global tracks (top to bottom):

  genes        GENCODE genes in the window
  qtl          per chosen QTL context: each variant with p below ``eqtl_p``
               linked to the gene (or caQTL peak) it acts on, and the PIP of
               the phenotype's fine-mapped credible sets
  gwas         the chosen GWAS's -log10(P) in the window
  annotation   the data sets that belong to no single biosample, or are shown
               for every one: ENCODE cCRE V4, CRISPR-tested elements and
               positives (K562), PhyloP conservation; the TF ChIP-seq peaks
               (ReMap 2022) that cover the focus variant

Then the Roadmap epigenomes, and one block per data source (ENCODE signal,
ENCODE cCREs of each biosample, SCREEN links, ENCODE-rE2G, ABC, scE2G, the
two PCHi-C studies, Hi-C and ChIA-PET loops) with the chosen sets
(``set_ids``) under the source's own sample names. :func:`source_table` lists
every set a page can choose, by block; the biosample table, cells harmonized
across sources, helps choose a cell's sets in every block at once.

The focus variant (the dashed line through every track) is the given
position, else the lead variant of the first QTL context, else of the GWAS.
Every set carries its version and download url; what was downloaded and how
it was normalized is in lc3private/19_regulatory_links/README.md.
"""

from __future__ import annotations

import dataclasses
import re
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from typing import Any

from locusview.annotation import SOURCES as ANNOTATION_SOURCES
from locusview.annotation import at_position
from locusview.explore import pairdata
from locusview.explore.pairdata import PairError, compact
from locusview.requestinfo import QtlRepository, RegulatorySet
from locusview.viz import neg_log10_p

MAX_QTL = 4
MAX_LINKS = 300
EQTL_P = 1e-5
MAX_EQTL_VARIANTS = 60
MAX_REGION_PHENOTYPES = 10
MAX_GENES = 200
MAX_TRANSCRIPTS = (
    1000  # "all transcripts" in a window; the response says how many there were
)
BINS = 600
FETCH_THREADS = 8
PEAK = re.compile(r"^(?:chr)?([0-9XY]+)[_:](\d+)[_-](\d+)")


@dataclasses.dataclass(frozen=True)
class DataType:
    """One kind of data a biosample group can show. ``category`` is the kind of
    evidence (a group's tracks are drawn in blocks by category); the label says
    whose data it is; ``sets`` is how many of a biosample's sets of this type
    are drawn by default; ``note`` is shown with the type's option."""

    key: str
    label: str
    category: str
    kind: str  # "signal", "element", "segments" or "link"
    sets: int = 1
    note: str = ""


SIGNAL = "Chromatin signal"
CONTACTS = "3D chromatin contacts"
E2G = "Enhancer-gene predictions"
SCREEN = "SCREEN"
_SAME_EXPERIMENTS = (
    "SCREEN's cCRE-gene links, computed from the same ENCODE experiments as "
    "the Hi-C and ChIA-PET "
    "loops (compare the experiment accessions)"
)
_EXTENDED = (
    "the extended model, with more input features; only GM12878 and K562"
)
# Every per-biosample data type, in the order a group shows them (grouped by
# category). SCREEN, ENCODE's registry of cCREs, is its own block: the
# biosample's cCREs and SCREEN's cCRE-gene links.
DATA_TYPES = [
    DataType("dnase", "DNase-seq", SIGNAL, "signal"),
    DataType("atac", "ATAC-seq", SIGNAL, "signal"),
    DataType("h3k4me3", "H3K4me3", SIGNAL, "signal"),
    DataType("h3k27ac", "H3K27ac", SIGNAL, "signal"),
    DataType("h3k4me1", "H3K4me1", SIGNAL, "signal"),
    DataType("ctcf", "CTCF", SIGNAL, "signal"),
    DataType("ccre", "cCREs (registry V4)", SCREEN, "element"),
    DataType(
        "screen_hic",
        "Intact-HiC cCRE-gene links",
        SCREEN,
        "link",
        1,
        _SAME_EXPERIMENTS,
    ),
    DataType(
        "screen_ctcf",
        "CTCF ChIA-PET cCRE-gene links",
        SCREEN,
        "link",
        1,
        _SAME_EXPERIMENTS,
    ),
    DataType(
        "screen_rnapii",
        "RNAPII ChIA-PET cCRE-gene links",
        SCREEN,
        "link",
        1,
        _SAME_EXPERIMENTS,
    ),
    DataType("screen_crispr", "CRISPRi cCRE-gene links", SCREEN, "link"),
    DataType("hic", "Hi-C loops", CONTACTS, "link"),
    DataType("chiapet", "ChIA-PET loops", CONTACTS, "link"),
    DataType("pchic_javierre", "PCHi-C (Javierre 2016)", CONTACTS, "link"),
    DataType("pchic_jung", "PCHi-C (Jung 2019)", CONTACTS, "link"),
    DataType("re2g", "ENCODE-rE2G", E2G, "link"),
    DataType(
        "re2g_extended", "ENCODE-rE2G (extended)", E2G, "link", 1, _EXTENDED
    ),
    DataType("abc", "ABC (Nasser 2021)", E2G, "link"),
    DataType("sce2g_multiome", "scE2G multiome (Sheth 2025)", E2G, "link"),
    DataType("sce2g_atac", "scE2G ATAC (Sheth 2025)", E2G, "link"),
]
TYPES = {t.key: t for t in DATA_TYPES}
_BY_SOURCE = {
    "ENCODE cCRE V4 (biosample)": "ccre",
    "ENCODE-rE2G": "re2g",
    "ENCODE-rE2G (extended)": "re2g_extended",
    "Hi-C loops (ENCODE portal)": "hic",
    "ChIA-PET loops (ENCODE portal)": "chiapet",
    "SCREEN cCRE-gene links (CRISPR)": "screen_crispr",
    "ABC Nasser 2021": "abc",
    "scE2G multiome": "sce2g_multiome",
    "scE2G ATAC": "sce2g_atac",
    "PCHi-C Javierre 2016": "pchic_javierre",
    "PCHi-C Jung 2019": "pchic_jung",
}
_SCREEN_3D = {
    "Intact-HiC": "screen_hic",
    "CTCF-ChIAPET": "screen_ctcf",
    "RNAPII-ChIAPET": "screen_rnapii",
}


def _created(rs: RegulatorySet) -> str:
    """A file's creation date, from its version ("... created 2022-08-26
    ...")."""
    m = re.search(r"created (\d{4}-\d{2}-\d{2})", rs.version)
    return m.group(1) if m else ""


def type_of(rs: RegulatorySet) -> str | None:
    """The data type key of a per-biosample set (None for a set no group
    shows)."""
    if rs.kind == "signal" and rs.source.endswith("(ENCODE portal)"):
        what = rs.target or rs.assay
        return next(
            (
                t.key
                for t in DATA_TYPES
                if t.kind == "signal" and t.label == what
            ),
            None,
        )
    if rs.source == "SCREEN cCRE-gene links (3D chromatin)":
        return _SCREEN_3D.get(rs.assay)
    return _BY_SOURCE.get(rs.source)


GLOBAL_SOURCES = [
    "ENCODE cCRE V4",
    "CRISPR tested elements",
    "CRISPR positives",
    "PhyloP 241 mammals",
    "PhyloP 100 vertebrates",
]
TF_SOURCE = "ReMap 2022 TF peaks"
# Roadmap: the 25-state imputed ChromHMM only. ENCODE's own ChromHMM sets
# (ENCODE4 15-state, EpiMap 18-state) stay registered but are not drawn.
ROADMAP_SOURCES = ["ChromHMM Roadmap 25-state"]

# The figure's blocks below the global tracks: one per data source, each listing
# its chosen sets under the source's own sample names (key, title, the data
# types it holds).
SOURCE_BLOCKS = [
    (
        "encode_signal",
        "ENCODE portal: chromatin signal",
        ("dnase", "atac", "h3k4me3", "h3k27ac", "h3k4me1", "ctcf"),
    ),
    ("encode_ccre", "ENCODE cCREs of each biosample", ("ccre",)),
    (
        "screen",
        "SCREEN cCRE-gene links",
        ("screen_hic", "screen_ctcf", "screen_rnapii", "screen_crispr"),
    ),
    ("re2g", "ENCODE-rE2G", ("re2g", "re2g_extended")),
    ("abc", "ABC (Nasser 2021)", ("abc",)),
    ("sce2g", "scE2G (Sheth 2025)", ("sce2g_multiome", "sce2g_atac")),
    ("pchic_javierre", "PCHi-C (Javierre 2016)", ("pchic_javierre",)),
    ("pchic_jung", "PCHi-C (Jung 2019)", ("pchic_jung",)),
    ("hic", "Hi-C loops (ENCODE portal)", ("hic",)),
    ("chiapet", "ChIA-PET loops (ENCODE portal)", ("chiapet",)),
]
BLOCK_OF = {t: key for key, _title, types in SOURCE_BLOCKS for t in types}
MAX_SETS = 80  # sets drawn below the global tracks, over every block


def ranked(candidates: list[RegulatorySet]) -> list[RegulatorySet]:
    """A biosample's sets of one type in the order a few are picked for it:
    signals, the newest file first; others, untreated samples first, then the
    plainest names."""
    if candidates and candidates[0].kind == "signal":
        return sorted(candidates, key=_created, reverse=True)
    return sorted(
        candidates,
        key=lambda r: (
            bool(re.search(r"treat", r.sample or r.biosample, re.I)),
            len(r.biosample),
            len(r.sample),
            r.accession,
        ),
    )


def _target(
    repo: QtlRepository, phenotype: str, window: pairdata.Window
) -> tuple[int, str] | None:
    """Where a phenotype acts: its gene's TSS, or the centre of a caQTL peak;
    with a label."""
    gene = window.gene
    if gene is None or not phenotype.startswith(gene.ensembl_id.split(".")[0]):
        core = phenotype.split(".")[0].split(":")[-1]
        gene = repo.resolve_gene(core) if "ENSG" in phenotype else None
    if gene is not None:
        return (gene.end if gene.strand == "-" else gene.start), gene.symbol
    m = PEAK.match(phenotype)
    if m and m.group(1) == window.chrom:
        return (int(m.group(2)) + int(m.group(3))) // 2, phenotype
    return None


def _qtl_track(
    repo: QtlRepository, key: str, window: pairdata.Window, eqtl_p: float
) -> dict[str, Any]:
    side = pairdata.load_side(repo, key, window)
    phenotypes = (
        [side.phenotype]
        if window.gene is not None
        else side.phenotypes[:MAX_REGION_PHENOTYPES]
    )
    sides = [side] + [
        pairdata.load_side(repo, key, window, p) for p in phenotypes[1:]
    ]
    variant, log_p, target, target_name = [], [], [], []
    lead = min(side.variants.values(), key=lambda v: v.pvalue, default=None)
    for s in sides:
        t = _target(repo, s.phenotype or "", window)
        if t is None:
            continue
        strong = sorted(
            (v for v in s.variants.values() if v.pvalue < eqtl_p),
            key=lambda v: v.pvalue,
        )
        for v in strong[:MAX_EQTL_VARIANTS]:
            variant.append(v.position)
            log_p.append(compact(neg_log10_p(v.pvalue)))
            target.append(t[0])
            target_name.append(t[1])
    # Fine-mapped credible sets of the (first) phenotype: each member's PIP at
    # its position.
    pip_pos, pip, pip_set = [], [], []
    sets = (
        repo.credible_sets(side.dataset_id, side.phenotype)
        if side.phenotype
        else None
    )
    by_snp = {
        v.snp_id: v.position
        for v in side.variants.values()
        if getattr(v, "snp_id", None) is not None
    }
    for cs in sets or []:
        for snp_id, p in cs.members:
            if snp_id in by_snp:
                pip_pos.append(by_snp[snp_id])
                pip.append(compact(p))
                pip_set.append(cs.source_id)
    return {
        "kind": "qtl",
        "key": key,
        "page": dataset_page(side.detail),
        "axis": [side.detail, side.label],
        "phenotype": side.phenotype,
        "p_threshold": eqtl_p,
        "variant": variant,
        "log_p": log_p,
        "target": target,
        "target_name": target_name,
        "fine_mapped": sets is not None,
        "pip": {"position": pip_pos, "pip": pip, "set": pip_set},
        "lead": None
        if lead is None
        else {
            "position": lead.position,
            "rs_id": lead.rs_id,
            "log_p": compact(neg_log10_p(lead.pvalue)),
        },
    }


def _gwas_track(
    repo: QtlRepository, key: str, window: pairdata.Window
) -> dict[str, Any]:
    side = pairdata.load_side(repo, key, window)
    vs = sorted(side.variants.values(), key=lambda v: v.position)
    lead = min(vs, key=lambda v: v.pvalue, default=None)
    return {
        "kind": "gwas",
        "key": key,
        "page": dataset_page(side.detail),
        "axis": side.axis or [side.label],
        "position": [v.position for v in vs],
        "log_p": [compact(neg_log10_p(v.pvalue)) for v in vs],
        "lead": None
        if lead is None
        else {
            "position": lead.position,
            "rs_id": lead.rs_id,
            "log_p": compact(neg_log10_p(lead.pvalue)),
        },
    }


# The page that describes each source (not its download link): a track's link on
# the figure.
ENCODE_CRISPR = "https://www.encodeproject.org/annotations/ENCSR998YDI/"
UCSC_TRACK = "https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g="
SOURCE_PAGES = {
    "ENCODE cCRE V4": "https://screen.wenglab.org/",
    "ABC Nasser 2021": "https://doi.org/10.1038/s41586-021-03446-x",
    "PCHi-C Javierre 2016": "https://osf.io/u8tzp/",
    "PCHi-C Jung 2019": (
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE86189"
    ),
    "CRISPR tested elements": ENCODE_CRISPR,
    "CRISPR positives": ENCODE_CRISPR,
    "ReMap 2022 TF peaks": "https://remap.univ-amu.fr/",
    "PhyloP 100 vertebrates": UCSC_TRACK + "cons100way",
    "PhyloP 241 mammals": UCSC_TRACK + "cactus241way",
}
GENES_PAGE = "https://www.gencodegenes.org/human/release_39.html"
# QTL datasets by the name LocusHub shows for them.
DATASET_PAGES = {
    "GTEx": "https://gtexportal.org/",
    "eQTL-Catalogue": "https://www.ebi.ac.uk/eqtl/",
    "FinnGen": "https://www.finngen.fi/en/access_results",
    "ADSP-FunGen-xQTL-Atlas": "https://dss.niagads.org/datasets/ng00184/",
}


def source_page(rs: RegulatorySet) -> str:
    """Where a set comes from, for people: its ENCODE file page (which links the
    experiment, biosample and pipeline), the source's site, paper or GEO series,
    else the download url."""
    acc = rs.accession or ""
    if rs.source.startswith("scE2G") and "/" in acc:
        study = acc.split("/")[0]
        return (
            f"https://data.broadinstitute.org/scE2Gpredictions/{study}/scE2G/"
        )
    if rs.source in SOURCE_PAGES:
        return SOURCE_PAGES[rs.source]
    if re.fullmatch(
        r"ENC[A-Z]{2}\d{3}[A-Z]{3}", acc
    ):  # ENCFF file or ENCSR experiment
        return f"https://www.encodeproject.org/{acc}/"
    if rs.source.startswith("SCREEN"):
        return "https://screen.wenglab.org/"
    return rs.url


def dataset_page(name: str) -> str:
    """A QTL or GWAS dataset's site, from the label LocusHub shows (empty when
    unknown)."""
    gcst = re.search(r"GCST\d+", name)
    if gcst:
        return f"https://www.ebi.ac.uk/gwas/studies/{gcst.group(0)}"
    return next(
        (url for key, url in DATASET_PAGES.items() if name.startswith(key)), ""
    )


def _meta(rs: RegulatorySet) -> dict[str, Any]:
    return {
        "page": source_page(rs),
        "set_id": rs.id,
        "source": rs.source,
        "accession": rs.accession,
        "producer": rs.producer,
        "project": rs.project,
        "distributor": rs.distributor,
        "experiment": rs.experiment,
        "sample": rs.sample or rs.biosample,
        "life_stage": rs.life_stage,
        "biosample": rs.biosample,
        "assay": rs.target or rs.assay,
        "score_name": rs.score_name,
        "version": rs.version,
        "url": rs.url,
    }


def _elements(
    repo: QtlRepository, rs: RegulatorySet, w: pairdata.Window
) -> dict[str, Any]:
    rows = repo.regulatory_elements(rs.id, w.chrom, w.start, w.end)
    return _meta(rs) | {
        "kind": "elements",
        "start": [r[0] for r in rows],
        "end": [r[1] for r in rows],
        "name": [r[2] for r in rows],
        "class": [r[3] for r in rows],
    }


def _links(
    repo: QtlRepository,
    rs: RegulatorySet,
    w: pairdata.Window,
    limit: int,
    min_score: float | None = None,
) -> dict[str, Any]:
    rows = repo.regulatory_links(
        rs.id, w.chrom, w.start, w.end, limit, min_score
    )
    n_window, n_pass = repo.regulatory_link_counts(
        rs.id, w.chrom, w.start, w.end, min_score
    )
    return _meta(rs) | {
        "n_window": n_window,  # links with an end in the window
        "n_pass": n_pass,  # of those, scoring at least min_score
        "min_score": min_score,
        "kind": "links",
        "start1": [r.start1 for r in rows],
        "end1": [r.end1 for r in rows],
        "start2": [r.start2 for r in rows],
        "end2": [r.end2 for r in rows],
        "gene": [r.gene_symbol for r in rows],
        "score": [compact(r.score) for r in rows],
        "max_links": limit,
    }


def _signal(
    repo: QtlRepository, rs: RegulatorySet, w: pairdata.Window, bins: int
) -> dict[str, Any]:
    stat = "mean" if rs.assay == "conservation" else "max"
    values = repo.signal_bins(rs.id, w.chrom, w.start, w.end, bins, stat)
    return _meta(rs) | {"kind": "signal", "values": values, "stat": stat}


def _segments(
    repo: QtlRepository, rs: RegulatorySet, w: pairdata.Window
) -> dict[str, Any]:
    rows = repo.segments(rs.id, w.chrom, w.start, w.end)
    return _meta(rs) | {
        "kind": "states",
        "start": [r[0] for r in rows],
        "end": [r[1] for r in rows],
        "state": [r[2] for r in rows],
        "color": [r[3] for r in rows],
    }


def _track(
    repo: QtlRepository,
    rs: RegulatorySet,
    w: pairdata.Window,
    limit: int,
    bins: int,
    min_score: float | None = None,
) -> dict[str, Any]:
    if rs.kind == "segments":
        return _segments(repo, rs, w)
    if rs.kind == "signal":
        return _signal(repo, rs, w, bins)
    if rs.kind == "element":
        return _elements(repo, rs, w)
    return _links(repo, rs, w, limit, min_score)


def _rank(order: list[str], name: str) -> int:
    return order.index(name) if name in order else len(order)


def _focus_annotations(
    repo: QtlRepository, chrom: str, focus: int | None
) -> list[dict[str, Any]]:
    """The focus variant's annotations; none when there is no focus or they
    can't be read (the figure doesn't depend on them)."""
    if focus is None:
        return []
    try:
        return at_position(repo, chrom, focus)
    except Exception:
        return []


def build(
    repo: QtlRepository,
    *,
    qtl: list[str] | None = None,
    set_ids: list[int] | None = None,
    gwas: str | None = None,
    focus: int | None = None,
    gene: str | None = None,
    chrom: str | None = None,
    start: int | None = None,
    end: int | None = None,
    half_window: int = 500_000,
    eqtl_p: float = EQTL_P,
    max_links: int = MAX_LINKS,
    bins: int = BINS,
    context_gene: str | None = None,
    roadmap: list[str] | None = None,
    min_scores: dict[str, float] | None = None,
    all_transcripts: bool = False,
    variant: str | None = None,
) -> dict[str, Any]:
    """The figure's data: the window, the global tracks and one group per
    biosample.

    The window: a gene's start, or a ``variant``'s position (rsID, variant id or
    chrom:position), +/- ``half_window``; or a region. A variant is the focus
    unless ``focus`` is given.

    Gene models: each gene's Ensembl canonical transcript (GENCODE v39), or
    every transcript when ``all_transcripts`` (at most :data:`MAX_TRANSCRIPTS`,
    the count in the window given).

    ``set_ids`` are the data sets drawn (``None``: every genome-wide track and
    no other), in one block per data source (:data:`SOURCE_BLOCKS`); per data
    type, ``min_scores`` keeps only links scoring at least that much (the counts
    in the window are returned either way)."""
    min_scores = min_scores or {}
    qtl = list(dict.fromkeys(k for k in (qtl or []) if k))
    chosen_ids = None if set_ids is None else list(dict.fromkeys(set_ids))
    if len(qtl) > MAX_QTL:
        raise PairError(f"choose at most {MAX_QTL} QTL contexts")
    if variant:
        window = pairdata.variant_window(repo, variant, half_window)
        if focus is None:
            focus = window.variant["position"]
    else:
        window = pairdata.resolve_window(
            repo, gene, chrom, start, end, half_window
        )
    # A zoomed region keeps the gene it was zoomed from: its QTL phenotype, TSS
    # and focus.
    if context_gene and window.gene is None:
        g = repo.resolve_gene(context_gene)
        if g is not None and g.chrom == window.chrom:
            window = dataclasses.replace(window, gene=g)
    left_out: list[dict[str, str]] = []

    qtl_tracks = []
    for key in qtl:
        try:
            qtl_tracks.append(_qtl_track(repo, key, window, eqtl_p))
        except PairError as exc:
            left_out.append({"key": key, "reason": str(exc)})
    gwas_track = None
    if gwas:
        try:
            gwas_track = _gwas_track(repo, gwas, window)
        except PairError as exc:
            left_out.append({"key": gwas, "reason": str(exc)})
    if focus is None:
        # The first lead variant that passes its track's cut (QTL: eqtl_p; GWAS:
        # 5e-8), else the gene's TSS: a weak "lead" would mark a meaningless
        # position.
        cuts = [(t, neg_log10_p(eqtl_p)) for t in qtl_tracks] + (
            [(gwas_track, neg_log10_p(5e-8))] if gwas_track else []
        )
        lead = next(
            (
                t["lead"]
                for t, cut in cuts
                if t["lead"] and (t["lead"]["log_p"] or 0) >= cut
            ),
            None,
        )
        if lead is not None:
            focus = lead["position"]
        elif window.gene is not None:
            focus = (
                window.gene.end
                if window.gene.strand == "-"
                else window.gene.start
            )

    sets = repo.regulatory_sets()
    picked = None if chosen_ids is None else set(chosen_ids)
    # Genome-wide tracks: all of them, or those among set_ids (the page ticks
    # them by default).
    annotation_sets = sorted(
        (
            s
            for s in sets
            if s.source in GLOBAL_SOURCES and (picked is None or s.id in picked)
        ),
        key=lambda s: _rank(GLOBAL_SOURCES, s.source),
    )
    tfs: list[dict[str, Any]] = []
    tf_set = next(
        (
            s
            for s in sets
            if s.source == TF_SOURCE and (picked is None or s.id in picked)
        ),
        None,
    )
    if tf_set is not None and focus is not None:
        # focus is a 1-based position: the base [focus - 1, focus) in the peaks'
        # 0-based coordinates
        for s0, e0, cells, tf in repo.regulatory_elements(
            tf_set.id, window.chrom, focus - 1, focus
        ):
            # all of them: the page lists every TF, the figure the first lines
            if s0 < focus <= e0:
                tfs.append(
                    {"tf": tf, "start": s0, "end": e0, "biosamples": cells}
                )
        tfs.sort(key=lambda t: (t["tf"].upper(), t["start"]))
        tfs.sort(key=lambda t: t["tf"])

    # One block per data source: the chosen sets of that source, ordered by the
    # source's own sample name, then data type (a band per sample in the
    # figure).
    by_id = {s.id: s for s in sets}
    blocks: dict[str, list[RegulatorySet]] = defaultdict(list)
    for sid in chosen_ids or []:
        rs = by_id.get(sid)
        if rs is None:
            left_out.append({"key": f"set:{sid}", "reason": "unknown data set"})
            continue
        key = type_of(rs)
        if (
            key is None
            or rs.source in GLOBAL_SOURCES
            or rs.source == TF_SOURCE
            or rs.source in ROADMAP_SOURCES
        ):
            continue  # genome-wide (above) or Roadmap (below)
        blocks[BLOCK_OF[key]].append(rs)
    if sum(len(v) for v in blocks.values()) > MAX_SETS:
        raise PairError(f"choose at most {MAX_SETS} data sets")
    order = [t.key for t in DATA_TYPES]
    groups = []
    for key, title, _types in SOURCE_BLOCKS:
        if blocks.get(key):
            own = sorted(
                blocks[key],
                key=lambda r: (
                    r.biosample.lower(),
                    order.index(type_of(r) or ""),
                    r.accession,
                ),
            )
            groups.append(
                {"block": {"key": key, "title": title}, "tracks": own}
            )

    # Roadmap epigenomes, a block of their own with Roadmap's names (never
    # merged into the ENCODE biosample groups): each chosen epigenome's ChromHMM
    # segmentations, 18-state then 15-state.
    roadmap_blocks = []
    by_eid: dict[str, list[RegulatorySet]] = defaultdict(list)
    for rs in sets:
        if rs.source in ROADMAP_SOURCES and rs.accession:
            by_eid[rs.accession].append(rs)
    roadmap_meta = {
        b.term_id.split(":", 1)[1]: b
        for b in (repo.regulatory_biosamples() if roadmap else [])
        if b.term_id.startswith("Roadmap:")
    }
    for eid in dict.fromkeys(roadmap or []):
        own = sorted(
            by_eid.get(eid, []), key=lambda r: ROADMAP_SOURCES.index(r.source)
        )
        if not own:
            left_out.append(
                {
                    "key": f"roadmap:{eid}",
                    "reason": "no Roadmap epigenome with this id",
                }
            )
            continue
        meta = roadmap_meta.get(eid)
        roadmap_blocks.append(
            {
                "eid": eid,
                "name": own[0].biosample,
                "group": meta.system_slims if meta else "",
                "color": meta.color if meta else "",
                "tracks": own,
            }
        )

    # Every track's rows at once: each query waits on disk, not on the CPU, and
    # opens its own connection, so a figure of 30 tracks costs about as long as
    # its slowest track.
    wanted = (
        {s.id: s for s in annotation_sets}
        | {s.id: s for g in groups for s in g["tracks"]}
        | {s.id: s for b in roadmap_blocks for s in b["tracks"]}
    )
    with ThreadPoolExecutor(max_workers=FETCH_THREADS) as pool:
        data = dict(
            zip(
                wanted,
                pool.map(
                    lambda s: _track(
                        repo,
                        s,
                        window,
                        max_links,
                        bins,
                        min_scores.get(type_of(s) or ""),
                    ),
                    wanted.values(),
                ),
                strict=True,
            )
        )
    annotation = [data[s.id] for s in annotation_sets]
    for b in roadmap_blocks:
        b["tracks"] = [
            data[s.id]
            | {
                "type": "roadmap",
                "type_label": s.source.replace(
                    "ChromHMM Roadmap ", "ChromHMM "
                ),
            }
            for s in b["tracks"]
        ]
    for g in (
        groups
    ):  # within a block, each sample (as the source names it) is a band
        g["tracks"] = [
            data[s.id]
            | {
                "type": t.key,
                "type_label": t.label,
                "category": t.category,
                "band": s.biosample,
            }
            for s in g["tracks"]
            for t in [TYPES[type_of(s) or ""]]
        ]

    genes = repo.genes_in_region(window.chrom, window.start, window.end)[
        :MAX_GENES
    ]
    found = repo.transcripts_in_region(
        window.chrom,
        window.start,
        window.end,
        canonical_only=not all_transcripts,
    )
    limit = MAX_TRANSCRIPTS if all_transcripts else MAX_GENES
    transcripts = {
        "mode": "all" if all_transcripts else "canonical",
        "n_window": len(found),
        "items": [
            {
                "id": t.transcript_id,
                "name": t.name,
                "type": t.transcript_type,
                "gene": t.gene_symbol,
                "gene_id": t.gene_ensembl_id,
                "start": t.start,  # 1-based inclusive, as GENCODE
                "end": t.end,
                "strand": t.strand,
                "cds": [t.cds_start, t.cds_end]
                if t.cds_start is not None
                else None,
                "canonical": t.is_canonical,
                "mane": t.is_mane_select,
                "exons": [list(x) for x in t.exons],
            }
            for t in found[:limit]
        ],
    }
    return {
        "display": "regulatory",
        "window": window.as_dict(),
        "genes_page": GENES_PAGE,
        "focus": focus,
        # the focus variant's annotated allele pairs (locusview.annotation)
        "focus_annotations": _focus_annotations(repo, window.chrom, focus),
        "annotation_sources": ANNOTATION_SOURCES,
        "transcripts": transcripts,
        "genes": {
            "symbol": [g.symbol for g in genes],
            "start": [g.start for g in genes],
            "end": [g.end for g in genes],
            "strand": [g.strand for g in genes],
        },
        "qtl": qtl_tracks,
        "gwas": gwas_track,
        "annotation": annotation,
        "roadmap": roadmap_blocks,
        "tfs": tfs,
        "groups": groups,
        "bins": bins,
        "types": [
            dataclasses.asdict(t) for t in DATA_TYPES
        ],  # the options a page can offer
        "options": {"min_scores": min_scores},
        "left_out": left_out,
    }


def roadmap_table(repo: QtlRepository) -> list[dict[str, Any]]:
    """Every Roadmap epigenome with data, under Roadmap's own id, name, anatomy
    and type."""
    out = []
    for b in repo.regulatory_biosamples():
        if b.term_id.startswith("Roadmap:"):
            out.append(
                {
                    "eid": b.term_id.split(":", 1)[1],
                    "name": b.name,
                    "anatomy": b.organ_slims,
                    # Roadmap's GROUP (e.g. "Blood & T-cell") and its colour
                    "group": b.system_slims,
                    "color": b.color,
                    "type": b.classification,
                    "datasets": dict(b.datasets),
                }
            )
    return sorted(out, key=lambda x: x["eid"])


# Registered but not drawn (the page shows Roadmap's ChromHMM only): left out of
# the biosample table.
NOT_DRAWN = {"ChromHMM ENCODE4 15-state", "ChromHMM EpiMap 18-state"}


def biosample_table(repo: QtlRepository) -> list[dict[str, Any]]:
    """The big table: every biosample with data the figure can draw, and its
    sets by data type. Sets that are not drawn are not counted, and a biosample
    with only those is not listed."""
    out = []
    for b in repo.regulatory_biosamples():
        if b.term_id.startswith(
            "Roadmap:"
        ):  # Roadmap epigenomes: roadmap_table
            continue
        datasets = {k: n for k, n in b.datasets if k not in NOT_DRAWN}
        if datasets:
            out.append(
                {
                    "id": b.id,
                    "name": b.name,
                    "term_id": b.term_id,
                    "classification": b.classification,
                    "organ": b.organ_slims,
                    "system": b.system_slims,
                    "datasets": datasets,
                }
            )
    return out


def source_table(repo: QtlRepository) -> list[dict[str, Any]]:
    """Every set a page can draw, one block per data source (and the genome-wide
    tracks first): the source's own sample name and accession, the harmonized
    cell it belongs to, and its rank among that cell's sets of its type (0 is
    picked first; see :func:`ranked`)."""
    sets = repo.regulatory_sets()
    rank: dict[int, int] = {}
    by_cell_type: dict[tuple[int | None, str], list[RegulatorySet]] = (
        defaultdict(list)
    )
    for rs in sets:
        key = type_of(rs)
        if key is not None:
            by_cell_type[(rs.biosample_id, key)].append(rs)
    for group in by_cell_type.values():
        for i, rs in enumerate(ranked(group)):
            rank[rs.id] = i
    names = {b.id: b.name for b in repo.regulatory_biosamples()}

    def row(rs: RegulatorySet, key: str | None) -> dict[str, Any]:
        return {
            "id": rs.id,
            "source": rs.source,
            "type": key or "",
            "type_label": TYPES[key].label if key else rs.source,
            "sample": rs.biosample,
            "accession": rs.accession,
            "experiment": rs.experiment,
            "description": rs.sample,
            "cell_id": rs.biosample_id,
            "cell": names.get(rs.biosample_id, ""),
            "rank": rank.get(rs.id, 0),
        }

    out = [
        {
            "key": "genome_wide",
            "title": "Genome-wide tracks",
            "types": [],
            "sets": [
                row(rs, None)
                for src in [*GLOBAL_SOURCES, TF_SOURCE]
                for rs in sets
                if rs.source == src
            ],
        }
    ]
    order = [t.key for t in DATA_TYPES]
    for key, title, types in SOURCE_BLOCKS:
        own = [rs for rs in sets if type_of(rs) in types]
        own.sort(
            key=lambda r: (
                r.biosample.lower(),
                order.index(type_of(r) or ""),
                r.accession,
            )
        )
        out.append(
            {
                "key": key,
                "title": title,
                "types": list(types),
                "sets": [row(rs, type_of(rs)) for rs in own],
            }
        )
    return out


def locate(repo: QtlRepository, text: str) -> dict[str, Any]:
    """Where a gene (its TSS), a variant (rsID, variant id) or a position
    (chr16:53767042) is."""
    t = text.strip()
    try:
        v = pairdata.resolve_variant(repo, t)
        name = (
            v["rsid"] or v["variant_id"] or f"chr{v['chrom']}:{v['position']:,}"
        )
        return {"chrom": v["chrom"], "position": v["position"], "label": name}
    except PairError:
        if re.fullmatch(r"rs\d+", t, re.I):
            raise  # an rsID that is not known: say so, not "not a gene"
    g = repo.resolve_gene(t)
    if g is None:
        raise PairError(f"not a gene, variant or position: {t}")
    tss = g.end if g.strand == "-" else g.start
    return {"chrom": g.chrom, "position": tss, "label": f"{g.symbol} TSS"}
