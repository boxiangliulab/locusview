"""Fine-mapping: one fine-mapped QTL dataset's credible sets for a phenotype
in a window.

Reproduce a figure with :func:`build` on the same request:

    window = pairdata.resolve_window(
        repo, "SORT1", None, None, None, finemapping.HALF_WINDOW
    )
    figure = finemapping.build(repo, "qtl:1", window)

The page draws the phenotype's LocusZoom panel as the Data Browser does (its
variants, LD colors and a dashed line at each credible set's top variant,
from ``/api/locus/qtl-phenotype`` and ``/api/locus/qtl-finemapping``); this
module adds what the panel needs and the full member list of every credible
set: each variant (``chr{chrom}_{position}_{ref}_{alt}``, rsID when known)
with its PIP, highest first, and what the variant annotation tables say of it
(:meth:`QtlRepository.variant_annotations`): its Ensembl 105 consequence and
its gnomAD v4.1 genomes frequency, CADD, SpliceAI and REVEL scores and
LOFTEE pLoF call. Only
phenotypes with at least one credible set are offered, the most significant
first (by the lead p-value in the window).
Sets are numbered CS1, CS2 ... in the order the Data Browser's legend uses.
"""

from __future__ import annotations

from typing import Any

from locusview.annotation import (
    GENE_SEARCH,
    SOURCES,
    add_constraints,
    describe,
    gene_of,
)
from locusview.explore import pairdata
from locusview.explore.pairdata import PairError, compact
from locusview.requestinfo import QtlRepository

HALF_WINDOW = 1_000_000


def build(
    repo: QtlRepository,
    key: str,
    window: pairdata.Window,
    phenotype: str | None = None,
) -> dict[str, Any]:
    kind, dataset_id = pairdata.parse_key(key)
    if kind != "qtl":
        raise PairError("fine-mapping is for QTL datasets")
    qtl = next((d for d in repo.datasets() if d.id == dataset_id), None)
    if qtl is None:
        raise PairError(f"unknown QTL dataset: {key}")
    name, qtl_type, _population = qtl.catalog_parts
    if dataset_id not in repo.finemapped_dataset_ids():
        raise PairError(
            f"{name} {qtl.tissue} {qtl_type} has no fine-mapping results"
        )
    summaries = (
        repo.phenotypes_for_gene(window.gene, dataset_id)
        if window.gene is not None
        else repo.phenotype_summaries_in_region(
            window.chrom,
            window.start,
            window.end,
            dataset_id,
            pairdata.MAX_PHENOTYPES,
        )
    )
    ranked = sorted(
        (s for s in summaries if s.phenotype_id),
        key=lambda s: (s.lead_pvalue is None, s.lead_pvalue or 0.0),
    )
    where = "gene" if window.gene else "region"
    if not ranked:
        raise PairError(
            f"{name} {qtl.tissue} has no {qtl_type} phenotype for this {where}"
        )
    mapped = repo.finemapped_phenotypes(
        dataset_id, [s.phenotype_id or "" for s in ranked]
    )
    offered = [s for s in ranked if s.phenotype_id in mapped]
    if not offered:
        raise PairError(
            f"no credible set for this {where} in {name} {qtl.tissue} "
            f"{qtl_type} "
            f"({len(ranked)} phenotype{'s' if len(ranked) != 1 else ''} tested "
            "here)"
        )
    chosen = next(
        (s for s in offered if s.phenotype_id == phenotype), offered[0]
    )
    members = (
        repo.credible_set_members(dataset_id, chosen.phenotype_id or "") or []
    )
    notes = repo.variant_annotations(
        [
            (m.chrom, m.position, m.ref, m.alt)
            for m in members
            if m.position is not None
        ]
    )
    # the genes around the members, for the nearest one of an intergenic member
    placed = [m.position for m in members if m.position is not None]
    genes = (
        repo.gene_spans(
            window.chrom, min(placed) - GENE_SEARCH, max(placed) + GENE_SEARCH
        )
        if placed
        else []
    )
    member_genes = {
        id(m): gene_of(m.position, genes) for m in members
    }  # one dict per member, constraint added below
    add_constraints(repo, list(member_genes.values()))
    sets: dict[str, dict[str, Any]] = {}
    for m in members:
        note = notes.get((m.chrom, m.position or 0, m.ref, m.alt))
        entry = sets.setdefault(
            m.source_id,
            {
                "name": f"CS{len(sets) + 1}",
                "source_id": m.source_id,
                "size": m.size,
                "min_r2": compact(m.min_r2),
                "members": [],
            },
        )
        entry["members"].append(
            {
                "variant_id": m.variant_id,
                "rs_id": m.rs_id,
                "chrom": m.chrom,
                "position": m.position,
                "ref": m.ref,
                "alt": m.alt,
                "pip": m.pip,
                # has an association row (indels have none)
                "in_plot": m.snp_id is not None,
                "gene": member_genes[id(m)],
                "annotation": describe(note),
            }
        )
    for entry in sets.values():
        entry["cumulative_pip"] = compact(
            sum(x["pip"] for x in entry["members"])
        )
    return {
        "display": "finemapping",
        "window": window.as_dict(),
        "dataset": {
            "key": key,
            "dataset_id": dataset_id,
            "dataset": name,
            "source_project_id": qtl.source_project_id or name,
            "qtl_type": qtl_type,
            "context": qtl.tissue,
        },
        "phenotype": chosen.phenotype_id,
        "gene_id": chosen.gene_id,
        "phenotypes": [s.phenotype_id for s in offered],
        "n_phenotypes_tested": len(ranked),
        "credible_sets": list(sets.values()),
        "annotation_sources": SOURCES,
    }
