"""Shared step of the Explore displays: two datasets over one window, variants
lined up.

A dataset is named by a key: ``gwas:<id>`` for a GWAS trait, ``qtl:<id>`` for a
QTL context. A QTL context holds many phenotypes; one is plotted (the caller's
choice, else the one with the smallest lead p-value for the gene or window; for
the second dataset, the first dataset's phenotype when it has it, so two QTL
contexts are compared on the same gene). The window is a gene's start +/-
``half_window``, or an explicit region.

Variants are matched on position and alleles. Where the second dataset lists the
alleles the other way round, its beta is negated so both betas refer to the
first dataset's alt allele. Variants that do not match (different alleles, or
alleles missing) are counted and left out.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any

from locusview.requestinfo import (
    CHROMS,
    EqtlAssociation,
    Gene,
    GwasAssociation,
    QtlRepository,
)

HALF_WINDOW = 1_000_000  # the Data Browser's default 2 Mb window
MAX_SPAN = 10_000_000  # the API's cap on a window
MAX_PHENOTYPES = 200  # phenotypes listed for a QTL context in a region


class PairError(ValueError):
    """A request the Explore displays cannot answer; the message is shown to the
    user."""


@dataclass
class Window:
    chrom: str
    start: int
    end: int
    gene: Gene | None = None
    half_window: int | None = (
        None  # set when the window is a gene's start (or a variant) +/- this
    )
    variant: dict[str, Any] | None = (
        None  # set when the window is a variant's position +/- half_window
    )

    def as_dict(self) -> dict[str, Any]:
        return {
            "chrom": self.chrom,
            "start": self.start,
            "end": self.end,
            "half_window": self.half_window,
            "variant": self.variant,
            "gene": None
            if self.gene is None
            else {
                "symbol": self.gene.symbol,
                "ensembl_id": self.gene.ensembl_id,
            },
        }


@dataclass
class Side:
    """One dataset's variants in the window, keyed by (position, ref, alt)."""

    key: str
    kind: str
    dataset_id: int
    label: str
    detail: str
    phenotype: str | None = None
    phenotypes: list[str] = field(default_factory=list)
    # The Data Browser's y-axis title lines: QTL ["<phenotype>", "<context>
    # (<dataset>)"] and measure "<QTL type>"; GWAS ["<trait> (<population>)",
    # "GWAS"] and no measure.
    axis: list[str] = field(default_factory=list)
    measure: str = ""
    variants: dict[tuple[int, str, str], EqtlAssociation | GwasAssociation] = (
        field(default_factory=dict)
    )
    without_alleles: int = 0

    def as_dict(self) -> dict[str, Any]:
        return {
            "key": self.key,
            "kind": self.kind,
            "label": self.label,
            "detail": self.detail,
            "phenotype": self.phenotype,
            "phenotypes": self.phenotypes,
            "axis": self.axis,
            "measure": self.measure,
            "n_variants": len(self.variants) + self.without_alleles,
        }


def compact(value: float | None, digits: int = 4) -> float | None:
    """A number rounded to ``digits`` significant digits, to keep the plot data
    small."""
    if value is None or value == 0:
        return value
    return float(f"{value:.{digits}g}")


def point_name(row: dict[str, Any]) -> int | str:
    """How a point is named in the plot data: its rs number, else its variant
    id."""
    return row["rs_id"] if row["rs_id"] is not None else row["variant_id"]


def parse_key(key: str) -> tuple[str, int]:
    kind, _, number = key.partition(":")
    if kind not in ("qtl", "gwas") or not number.isdigit():
        raise PairError(f"dataset must be qtl:<id> or gwas:<id>, not {key!r}")
    return kind, int(number)


_RSID = re.compile(r"^rs(\d+)$", re.IGNORECASE)
# chr16_53767042_T_C (LC2's variant_id; also 16_..., ':' separators, a trailing
# _b38)
_VARIANT_ID = re.compile(
    r"^(?:chr)?([0-9]{1,2}|X)[_:]([0-9]+)"
    r"[_:]([ACGTN]+)[_:]([ACGTN]+)(?:_b38)?$",
    re.IGNORECASE,
)
_POSITION = re.compile(r"^(?:chr)?([0-9]{1,2}|X)[:_ ]([0-9]+)$", re.IGNORECASE)


def resolve_variant(repo: QtlRepository, text: str) -> dict[str, Any]:
    """A variant given as an rsID (rs1421085), a variant id (chr16_53767042_T_C)
    or a chromosome and 1-based position (chr16:53767042): its chrom, position,
    and rsID / id where known. An rsID is placed by LC2's
    variant_rsid_mapping_raw; the other two carry their position."""
    t = text.strip().replace(",", "")
    if m := _RSID.match(t):
        found = repo.resolve_variant(int(m.group(1)))
        if found is None:
            raise PairError(f"rs{m.group(1)} was not found")
        return {
            "query": t,
            "rsid": f"rs{m.group(1)}",
            "variant_id": None,
            "chrom": found[0],
            "position": found[1],
        }
    if m := _VARIANT_ID.match(t):
        chrom, pos, ref, alt = (
            m.group(1).upper(),
            int(m.group(2)),
            m.group(3).upper(),
            m.group(4).upper(),
        )
        if chrom not in CHROMS:
            raise PairError(f"unknown chromosome: {chrom}")
        vid = f"chr{chrom}_{pos}_{ref}_{alt}"
        rs = repo.rsids_for_variants([vid]).get(vid)
        return {
            "query": t,
            "rsid": f"rs{rs}" if rs else None,
            "variant_id": vid,
            "chrom": chrom,
            "position": pos,
        }
    if m := _POSITION.match(t):
        chrom, pos = m.group(1).upper(), int(m.group(2))
        if chrom not in CHROMS:
            raise PairError(f"unknown chromosome: {chrom}")
        return {
            "query": t,
            "rsid": None,
            "variant_id": None,
            "chrom": chrom,
            "position": pos,
        }
    raise PairError(
        "a variant looks like rs1421085, chr16_53767042_T_C or chr16:53767042"
    )


def variant_window(
    repo: QtlRepository, text: str, half_window: int = HALF_WINDOW
) -> Window:
    """A variant's position +/- half_window (see :func:`resolve_variant`)."""
    v = resolve_variant(repo, text)
    return Window(
        v["chrom"],
        max(0, v["position"] - half_window),
        v["position"] + half_window,
        half_window=half_window,
        variant=v,
    )


def resolve_window(
    repo: QtlRepository,
    gene: str | None,
    chrom: str | None,
    start: int | None,
    end: int | None,
    half_window: int = HALF_WINDOW,
) -> Window:
    """A gene's start +/- half_window, or the region given as chrom / start /
    end."""
    if gene:
        found = repo.resolve_gene(gene)
        if found is None:
            raise PairError(f"gene not found: {gene}")
        return Window(
            found.chrom,
            max(0, found.start - half_window),
            found.start + half_window,
            found,
            half_window,
        )
    if chrom is None or start is None or end is None:
        raise PairError("give a gene, or a region (chrom, start, end)")
    chrom = chrom.removeprefix("chr")
    if end < start or start < 0:
        raise PairError("the region must have 0 <= start <= end")
    if end - start > MAX_SPAN:
        raise PairError(f"the region must span at most {MAX_SPAN:,} base pairs")
    return Window(chrom, start, end)


def load_side(
    repo: QtlRepository, key: str, window: Window, phenotype: str | None = None
) -> Side:
    """The dataset's variants in the window (for a QTL context, those of one
    phenotype)."""
    kind, dataset_id = parse_key(key)
    if kind == "gwas":
        dataset = next(
            (d for d in repo.gwas_datasets() if d.id == dataset_id), None
        )
        if dataset is None:
            raise PairError(f"unknown GWAS dataset: {key}")
        side = Side(
            key,
            kind,
            dataset_id,
            f"{dataset.trait.replace('_', ' ')} ({dataset.population})",
            f"{dataset.source} {dataset.accession}",
        )
        side.axis = [side.label, "GWAS"]
        rows: list[Any] = repo.gwas_associations_in_region(
            window.chrom, window.start, window.end, dataset_id
        )
    else:
        qtl = next((d for d in repo.datasets() if d.id == dataset_id), None)
        if qtl is None:
            raise PairError(f"unknown QTL dataset: {key}")
        name, qtl_type, _population = qtl.catalog_parts
        summaries = (
            repo.phenotypes_for_gene(window.gene, dataset_id)
            if window.gene is not None
            else repo.phenotype_summaries_in_region(
                window.chrom,
                window.start,
                window.end,
                dataset_id,
                MAX_PHENOTYPES,
            )
        )
        ranked = sorted(
            (s for s in summaries if s.phenotype_id),
            key=lambda s: (s.lead_pvalue is None, s.lead_pvalue or 0.0),
        )
        phenotypes = [s.phenotype_id for s in ranked if s.phenotype_id]
        if not phenotypes:
            raise PairError(
                f"{name} {qtl.tissue} has no {qtl_type} phenotype for this "
                f"{'gene' if window.gene else 'region'}"
            )
        chosen = phenotype if phenotype in phenotypes else phenotypes[0]
        project = (
            qtl.source_project_id
            if qtl.source_project_id and qtl.source_project_id != name
            else ""
        )
        side = Side(
            key,
            kind,
            dataset_id,
            f"{qtl.tissue.replace('_', ' ')} ({qtl_type})",
            " ".join(filter(None, (name, project))),
            chosen,
            phenotypes,
        )
        # As the Data Browser's QTL panels: phenotype, then "context (dataset)".

        def words(text: object) -> str:
            return str(text or "").replace("_", " ").strip()

        source = words(qtl.source_project_id or name)
        side.axis = [
            chosen,
            f"{words(qtl.tissue)} ({source})" if qtl.tissue else source,
        ]
        side.measure = qtl_type
        rows = repo.associations_for_phenotype(
            dataset_id, chosen, window.chrom, window.start, window.end
        )
    for r in rows:
        if r.pvalue is None or r.pvalue <= 0:
            continue
        if not (r.ref and r.alt):
            side.without_alleles += 1
            continue
        side.variants[(r.position, r.ref.upper(), r.alt.upper())] = r
    return side


@dataclass
class Pair:
    window: Window
    a: Side
    b: Side
    rows: list[dict[str, Any]]
    allele_mismatch: int

    def summary(self) -> dict[str, Any]:
        return {
            "window": self.window.as_dict(),
            "a": self.a.as_dict(),
            "b": self.b.as_dict(),
            "shared": len(self.rows),
            "only_a": len(self.a.variants)
            - len(self.rows)
            - self.allele_mismatch,
            "only_b": len(self.b.variants)
            - len(self.rows)
            - self.allele_mismatch,
            "allele_mismatch": self.allele_mismatch,
            "without_alleles": self.a.without_alleles + self.b.without_alleles,
        }


def line_up(a: Side, b: Side) -> tuple[list[dict[str, Any]], int]:
    """Shared variants, with b's beta turned to a's alt allele; and the count of
    position matches whose alleles disagree."""
    by_position: dict[int, list[tuple[str, str]]] = {}
    for pos, ref, alt in b.variants:
        by_position.setdefault(pos, []).append((ref, alt))
    rows, mismatch = [], 0
    for (pos, ref, alt), va in sorted(a.variants.items()):
        if (pos, ref, alt) in b.variants:
            vb, sign = b.variants[(pos, ref, alt)], 1.0
        elif (pos, alt, ref) in b.variants:
            vb, sign = b.variants[(pos, alt, ref)], -1.0
        else:
            mismatch += pos in by_position
            continue
        rs_id = va.rs_id if va.rs_id is not None else vb.rs_id
        rows.append(
            {
                "position": pos,
                "ref": ref,
                "alt": alt,
                "rs_id": rs_id,
                "variant_id": f"chr{va.chrom}_{pos}_{ref}_{alt}",
                "p_a": va.pvalue,
                "p_b": vb.pvalue,
                "beta_a": va.beta,
                "se_a": va.se,
                "beta_b": None if vb.beta is None else sign * vb.beta,
                "se_b": vb.se,
                "flipped_b": sign < 0,
            }
        )
    return rows, mismatch


def load_pair(
    repo: QtlRepository,
    a: str,
    b: str,
    *,
    gene: str | None = None,
    chrom: str | None = None,
    start: int | None = None,
    end: int | None = None,
    a_phenotype: str | None = None,
    b_phenotype: str | None = None,
    half_window: int = HALF_WINDOW,
) -> Pair:
    """Both datasets over one window, their variants lined up (see the module
    docstring)."""
    window = resolve_window(repo, gene, chrom, start, end, half_window)
    side_a = load_side(repo, a, window, a_phenotype)
    # Unless chosen, B plots the same phenotype as A when it has it (two QTL
    # contexts, one gene).
    side_b = load_side(repo, b, window, b_phenotype or side_a.phenotype)
    rows, mismatch = line_up(side_a, side_b)
    return Pair(window, side_a, side_b, rows, mismatch)
