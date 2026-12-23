"""Regulatory data for one gene or one variant, as JSON for scripts
(``/api/regulatory-data``).

- **Gene** (``KLF1`` or ``ENSG00000105610``): the gene (GENCODE v39:
  coordinates, strand, its Ensembl canonical transcript and TSS) and every link
  that names it, in every source that ties an element to a gene (ENCODE-rE2G,
  ABC, scE2G, SCREEN's cCRE-gene links, the ENCODE CRISPR benchmark, both PCHi-C
  studies), plus the Hi-C and ChIA-PET loops with an anchor on its TSS.
- **Variant or position** (``rs1421085``, ``chr16_53767042_T_C`` or
  ``chr16:53767042``): every link with an end on that base (any source, loops
  included), the elements on it (the cCRE registry, the cCRE's class in each
  biosample, TF ChIP-seq peaks, CRISPR-tested elements), and the variant's QTL
  and GWAS associations below the p-value threshold in every context, as
  ``/api/search-data`` gives them.

Every row says where it comes from: the source, the sample as the source names
it, LC2's harmonized cell type, the file or experiment accession, and the
source's own score with its name. Intervals are GRCh38, 0-based half-open (BED);
variant positions are 1-based.
"""

from __future__ import annotations

from collections import Counter
from typing import Any

from locusview import annotation
from locusview.explore import pairdata, regulatory
from locusview.requestinfo import (
    Gene,
    QtlRepository,
    RegulatoryLinkRow,
    RegulatorySet,
)
from locusview.routers import search_data
from locusview.search import QueryKind, parse_query

DEFAULT_LIMIT = 5_000
MAX_LIMIT = 50_000
# A gene end lies at the gene's TSS in one annotation or another: within the
# gene, +/- this.
GENE_PAD = 5_000

# What each link source is, and which end is the gene (None: a loop, neither end
# named).
LINK_KIND = {
    "ENCODE-rE2G": "enhancer-gene prediction",
    "ENCODE-rE2G (extended)": "enhancer-gene prediction",
    "ABC Nasser 2021": "enhancer-gene prediction",
    "scE2G multiome": "enhancer-gene prediction",
    "scE2G ATAC": "enhancer-gene prediction",
    "SCREEN cCRE-gene links (3D chromatin)": "cCRE-gene link (3D chromatin)",
    "SCREEN cCRE-gene links (CRISPR)": "cCRE-gene link (CRISPRi)",
    "CRISPR positives": "CRISPRi element-gene pair",
    "PCHi-C Javierre 2016": "promoter capture Hi-C",
    "PCHi-C Jung 2019": "promoter capture Hi-C",
    "Hi-C loops (ENCODE portal)": "chromatin loop",
    "ChIA-PET loops (ENCODE portal)": "chromatin loop",
}
GENE_END = {
    "PCHi-C Javierre 2016": "end1",
    "PCHi-C Jung 2019": "end1",
    "Hi-C loops (ENCODE portal)": None,
    "ChIA-PET loops (ENCODE portal)": None,
}
LOOPS = ("Hi-C loops (ENCODE portal)", "ChIA-PET loops (ENCODE portal)")
# The ``sources`` parameter: short names for groups of sources.
SOURCE_KEYS = {
    "re2g": ("ENCODE-rE2G", "ENCODE-rE2G (extended)"),
    "abc": ("ABC Nasser 2021",),
    "sce2g": ("scE2G multiome", "scE2G ATAC"),
    "screen": (
        "SCREEN cCRE-gene links (3D chromatin)",
        "SCREEN cCRE-gene links (CRISPR)",
    ),
    "crispr": ("CRISPR positives",),
    "pchic": ("PCHi-C Javierre 2016", "PCHi-C Jung 2019"),
    "hic": ("Hi-C loops (ENCODE portal)",),
    "chiapet": ("ChIA-PET loops (ENCODE portal)",),
}
ELEMENT_SOURCES = (
    "ENCODE cCRE V4",
    "ENCODE cCRE V4 (biosample)",
    "ReMap 2022 TF peaks",
    "CRISPR tested elements",
)


class RegulatoryDataError(ValueError):
    """Input the API can't answer: ``status`` is the HTTP status to return."""

    def __init__(self, message: str, status: int = 400) -> None:
        super().__init__(message)
        self.status = status


def parse_sources(text: str) -> tuple[str, ...]:
    """``"re2g,abc"`` -> the catalog source names; empty: every link source."""
    keys = [k.strip().lower() for k in (text or "").split(",") if k.strip()]
    unknown = [k for k in keys if k not in SOURCE_KEYS]
    if unknown:
        raise RegulatoryDataError(
            f"unknown source {', '.join(unknown)}: use any of "
            f"{', '.join(SOURCE_KEYS)}"
        )
    return tuple(s for k in (keys or list(SOURCE_KEYS)) for s in SOURCE_KEYS[k])


def _catalog(
    repo: QtlRepository,
) -> tuple[dict[int, RegulatorySet], dict[int, str]]:
    sets = {s.id: s for s in repo.regulatory_sets()}
    cells = {b.id: b.name for b in repo.regulatory_biosamples()}
    return sets, cells


def _provenance(rs: RegulatorySet, cells: dict[int, str]) -> dict[str, Any]:
    key = regulatory.type_of(rs)
    return {
        "source": rs.source,
        "data_type": regulatory.TYPES[key].label if key else rs.source,
        "biosample": rs.biosample,  # as the source names it
        "cell": cells.get(
            rs.biosample_id or -1, ""
        ),  # LC2's harmonized cell type
        "accession": rs.accession,
        "experiment": rs.experiment,
    }


def _link_row(
    rs: RegulatorySet, chrom: str, x: RegulatoryLinkRow, cells: dict[int, str]
) -> dict[str, Any]:
    return _provenance(rs, cells) | {
        "kind": LINK_KIND.get(rs.source, rs.source),
        "chrom": chrom,
        "start1": x.start1,
        "end1": x.end1,
        "start2": x.start2,
        "end2": x.end2,
        "gene_end": GENE_END.get(rs.source, "end2"),
        "gene": x.gene_symbol,
        "score": x.score,
        "score_name": rs.score_name,
    }


def _ordered(
    rows: list[dict[str, Any]], limit: int
) -> tuple[list[dict[str, Any]], bool]:
    order = {s: i for i, s in enumerate(LINK_KIND)}
    rows.sort(
        key=lambda r: (
            order.get(r["source"], len(order)),
            r["biosample"].lower(),
            -(r["score"] or 0),
        )
    )
    return rows[:limit], len(rows) > limit


def _canonical(repo: QtlRepository, gene: Gene) -> dict[str, Any] | None:
    for t in repo.transcripts_in_region(
        gene.chrom, gene.start, gene.end, canonical_only=True
    ):
        if t.gene_ensembl_id == gene.ensembl_id or t.gene_symbol == gene.symbol:
            return {
                "transcript_id": t.transcript_id,
                "name": t.name,
                "type": t.transcript_type,
                "mane_select": t.is_mane_select,
                "start": t.start,  # 1-based inclusive, as GENCODE
                "end": t.end,
                "tss": t.start if t.strand == "+" else t.end,  # 1-based
                "exons": len(t.exons),
            }
    return None


def gene_data(
    repo: QtlRepository, query: str, sources: tuple[str, ...], limit: int
) -> dict[str, Any]:
    gene = repo.resolve_gene(query)
    if gene is None:
        raise RegulatoryDataError(f"Gene {query} was not found.", 404)
    canonical = _canonical(repo, gene)
    tss = (
        canonical["tss"]
        if canonical
        else (gene.start if gene.strand == "+" else gene.end)
    )
    sets, cells = _catalog(repo)
    named = [
        i
        for i, s in sets.items()
        if s.kind == "link" and s.source in sources and s.source not in LOOPS
    ]
    loops = [
        i
        for i, s in sets.items()
        if s.kind == "link" and s.source in sources and s.source in LOOPS
    ]
    rows = [
        _link_row(sets[i], gene.chrom, x, cells)
        for i, x in repo.regulatory_links_at(
            named,
            gene.chrom,
            max(0, gene.start - 1 - GENE_PAD),
            gene.end + GENE_PAD,
            gene.symbol,
            MAX_LIMIT,
        )
    ]
    # loops: no gene named; those with an anchor on the TSS base
    rows += [
        _link_row(sets[i], gene.chrom, x, cells)
        for i, x in repo.regulatory_links_at(
            loops, gene.chrom, tss - 1, tss, None, MAX_LIMIT
        )
    ]
    by_source = dict(Counter(r["source"] for r in rows))
    rows, truncated = _ordered(rows, limit)
    return {
        "type": "gene",
        "gene": {
            "symbol": gene.symbol,
            "ensembl_id": gene.ensembl_id,
            "chrom": gene.chrom,
            "start": gene.start,  # 1-based inclusive, as GENCODE
            "end": gene.end,
            "strand": gene.strand,
            "tss": tss,
            "canonical_transcript": canonical,
            # gnomAD v4.1 pLI, LOEUF ... (locusview.annotation.SOURCES)
            "constraint": annotation.constraint_of(repo, gene.ensembl_id),
        },
        "n_links_found": sum(by_source.values()),
        "n_links": len(rows),
        "links_truncated": truncated,
        "links_by_source": by_source,  # every link found, before ``limit``
        "links": rows,
    }


def variant_data(
    repo: QtlRepository,
    query: str,
    p: str,
    sources: tuple[str, ...],
    limit: int,
) -> dict[str, Any]:
    # The variant and its associations, exactly as /api/search-data finds them.
    outcome = search_data._search(repo, query, "", p)
    if outcome.mode != "variant" or outcome.variant is None:
        raise RegulatoryDataError(
            outcome.message or f"Couldn't search {query}.",
            outcome.status if outcome.status != 200 else 400,
        )
    chrom, pos, rsid = outcome.variant
    sets, cells = _catalog(repo)
    link_sets = [
        i for i, s in sets.items() if s.kind == "link" and s.source in sources
    ]
    all_links = [
        _link_row(sets[i], chrom, x, cells)
        for i, x in repo.regulatory_links_at(
            link_sets, chrom, pos - 1, pos, None, MAX_LIMIT
        )
    ]
    by_source = dict(Counter(r["source"] for r in all_links))
    links, truncated = _ordered(all_links, limit)
    element_sets = [i for i, s in sets.items() if s.source in ELEMENT_SOURCES]
    elements = []
    for i, start, end, ident, klass in repo.regulatory_elements_at(
        element_sets, chrom, pos - 1, pos
    ):
        rs = sets[i]
        row = _provenance(rs, cells) | {
            "chrom": chrom,
            "start": start,
            "end": end,
        }
        if rs.source == "ReMap 2022 TF peaks":  # ReMap's name is TF:cell types
            row |= {
                "element": "TF ChIP-seq peak",
                "tf": klass,
                "tf_cells": ident,
            }
        elif rs.source == "CRISPR tested elements":
            row |= {"element": "CRISPR-tested element", "tested_genes": klass}
        else:
            row |= {"element": "cCRE", "ccre": ident, "ccre_class": klass}
        elements.append(row)
    associations = search_data._table_rows(outcome)
    return {
        "type": "variant",
        "variant": {"rsid": rsid, "chrom": chrom, "position": pos},
        # per allele pair at the position (locusview.annotation.at_position)
        "annotations": outcome.annotations,
        "annotation_sources": annotation.SOURCES,
        "p_threshold": outcome.max_p,
        "n_links_found": sum(by_source.values()),
        "n_links": len(links),
        "links_truncated": truncated,
        "links_by_source": by_source,  # every link found, before ``limit``
        "links": links,
        "n_elements": len(elements),
        "tfs": sorted({e["tf"] for e in elements if "tf" in e}),
        "elements": elements,
        "datasets_searched": outcome.n_searched,
        "datasets_failed": outcome.failed,
        "n_contexts": len(outcome.rows),
        "n_associations": len(associations),
        "associations": associations,
    }


def lookup(
    repo: QtlRepository,
    q: str,
    p: str,
    sources: str = "",
    limit: int = DEFAULT_LIMIT,
) -> dict[str, Any]:
    """The response body for ``q`` (see the module docstring); raises
    RegulatoryDataError."""
    query = q.strip()
    if not query:
        raise RegulatoryDataError(
            "Enter a gene, rsID, variant id or chr:position."
        )
    if not 1 <= limit <= MAX_LIMIT:
        raise RegulatoryDataError(f"limit must be between 1 and {MAX_LIMIT}.")
    chosen = parse_sources(sources)
    parsed = parse_query(query)
    # a variant id (chr16_53767042_T_C) first: it would also pass for a gene
    # symbol
    if m := pairdata._VARIANT_ID.match(query):
        body = variant_data(
            repo, f"chr{m.group(1)}:{m.group(2)}", p, chosen, limit
        )
    elif parsed.kind in (QueryKind.RSID, QueryKind.VARIANT):
        body = variant_data(repo, query, p, chosen, limit)
    elif parsed.kind in (QueryKind.GENE_SYMBOL, QueryKind.ENSEMBL_GENE):
        body = gene_data(
            repo,
            parsed.gene_symbol or parsed.ensembl_id or query,
            chosen,
            limit,
        )
    elif parsed.kind is QueryKind.REGION:
        raise RegulatoryDataError(
            "Look up one gene or one variant; a region is drawn on the Explore "
            "regulatory "
            "landscape page."
        )
    else:
        raise RegulatoryDataError(
            f"Couldn't recognize “{query}” as a gene, rsID, variant id or "
            "chr:position."
        )
    return {"query": query, **body}
