"""Read access to QTL data.

Defines the :class:`QtlRepository` interface (a ``Protocol``). Implementations:

* :class:`FakeQtlRepository` — in-memory canned data for tests and offline
  development.
* :class:`~locusview.connectpostgres.PostgresQtlRepository`
  (``connectpostgres.py``) — reads the **new** Postgres locuscompare2 DB
  (superseded the MySQL one below, 2026-08).
* ``LocuscompareRepository`` — reads the **old** shared locuscompare2 **MySQL**
  database (ADR-0008). **Commented out below, not deleted**, 2026-08: kept as a
  fallback pattern in case something the new Postgres DB still lacks needs to
  come back to it. Both gaps this note originally listed (gene-annotation,
  LD-reference) have since landed in the new DB — see ``connectpostgres.py``'s
  module docstring — so nothing currently depends on this path.

**Old locuscompare2 MySQL model (verified against the live DB).** ``eqtl_raw``
is a *catalog* of datasets (one row per tissue; ``id`` -> shard). The
associations live in per-dataset shard tables ``eqtl_snp_{id}`` with
integer-encoded keys (``rs_id``, ``gene_id``, ``chrom``). Gene metadata (symbol
<-> Ensembl id <-> coordinates) lives in ``gencode_v26_hg38``. NOTE: the shards
store no ref/alt/effect_allele or MAF, so ``beta``'s sign is not interpretable
from the DB alone (issue #18).

**New locuscompare2 Postgres model** — see ``connectpostgres.py``'s module
docstring.

Programming to the :class:`QtlRepository` interface lets the app and its tests
run against :class:`FakeQtlRepository` today and swap in a real implementation
unchanged.
"""

from __future__ import annotations

import math
import random
import re
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any, Protocol


class RepositoryTimeoutError(RuntimeError):
    """A real-DB query failed or timed out — not a bug in the query logic.

    Known cause today: the ``eqtl_snp_*`` shards are effectively indexed only by
    ``gene_id`` (the pattern every original query used).
    :meth:`LocuscompareRepository.associations_in_region` (filters by
    chrom/position) and :meth:`LocuscompareRepository.associations_for_rsid`
    (filters by rs_id) can full-scan and time out until a covering index lands —
    a real DDL change on the *shared* DB, routed through
    schema-change-coordination (owner Junbin), same pattern as the already-known
    LD-table index gap. See docs/process/status.md.
    """


@dataclass(frozen=True)
class CatalogStats:
    """Home-page QTL counts from the shared catalog and association shards."""

    publications: int
    tissues: int
    cell_types: int
    associations: int


@dataclass(frozen=True)
class Dataset:
    """A QTL dataset in the catalog (one per tissue), keyed by its integer
    id."""

    id: int
    # Display label for the context: the level-2 context when the dataset has
    # one (e.g. caQTL's "cMono_CD14"), else level 1 (e.g. eQTL's "Whole_Blood")
    # — never both joined. Built in connectpostgres.py's datasets(); see there
    # for why.
    tissue: str
    source: str  # the catalog `type` column, e.g. "gtex-v8"
    source_project_id: str | None = (
        None  # qtl_lists.source_project_id, e.g. "INTERVAL"
    )

    @property
    def catalog_parts(self) -> tuple[str, str, str]:
        """``(dataset, qtl_type, population)`` parsed from ``source``.

        Dataset names may themselves contain hyphens (notably
        ``eQTL-Catalogue``), so the two metadata suffixes must be split from the
        right. Legacy source strings without both suffixes retain their whole
        value as the dataset name.
        """
        parts = self.source.rsplit("-", 2)
        if len(parts) == 2:  # legacy source form such as "gtex-v8"
            return parts[0], "QTL", ""
        if len(parts) != 3:
            return self.source, "QTL", ""
        return parts[0], parts[1], parts[2]


@dataclass(frozen=True)
class Gene:
    """A gene resolved from the GENCODE annotation table."""

    gene_id: int  # integer key used by the eqtl_snp shards (the ENSG number)
    symbol: str
    ensembl_id: str  # versioned, e.g. "ENSG00000141510.16"
    chrom: str
    start: int
    end: int
    strand: str


@dataclass(frozen=True)
class Transcript:
    """A GENCODE v39 transcript (``gencode_v39_transcripts``), 1-based inclusive
    coordinates."""

    transcript_id: str  # versioned, e.g. "ENST00000264834.6"
    name: str  # e.g. "KLF1-201"
    transcript_type: str
    gene_symbol: str
    gene_ensembl_id: str  # versioned, as Gene.ensembl_id
    chrom: str
    start: int
    end: int
    strand: str
    cds_start: int | None
    cds_end: int | None
    is_canonical: bool
    is_mane_select: bool
    exons: tuple[
        tuple[int, int], ...
    ]  # (start, end) in exon-number order (5' to 3')


@dataclass(frozen=True)
class EqtlAssociation:
    """One eQTL association from a dataset shard.

    ``effect_allele`` and MAF are intentionally absent — the source shards do
    not store them (issue #18), so ``beta``'s direction is not interpretable
    from this record alone.
    """

    dataset_id: int
    gene_id: int
    rs_id: int | None
    chrom: int
    position: int
    pvalue: float | None
    beta: float | None
    se: float | None
    # Populated only by :meth:`PostgresQtlRepository.cis_associations`
    # (gene-anchored, bounded — see its docstring); every other association
    # source leaves these ``None``. Together with ``chrom``/``position`` they
    # let a caller derive a ``variant_id`` (``chr{chrom}_{position}_
    # {ref}_{alt}``) without widening this dataclass further.
    ref: str | None = None
    alt: str | None = None
    # Populated by both :meth:`~PostgresQtlRepository.cis_associations` and
    # :meth:`~PostgresQtlRepository.associations_in_region` — which phenotype
    # (gene, splice junction, or caQTL peak) this row was tested under. Lets
    # callers group a locus's variants by phenotype (see ``routers/locus.py``'s
    # ``_group_by_phenotype``), since one genomic window can legitimately
    # contain variants tested against several different phenotypes at once.
    phenotype_id: str | None = None
    median_tpm: float | None = None
    # The shard row's own id, filled by
    # :meth:`~PostgresQtlRepository.associations_for_phenotype` only.
    # Fine-mapping members reference it, so it joins the two without comparing
    # alleles.
    snp_id: int | None = None


@dataclass(frozen=True)
class ExpressionValue:
    """One context's median expression (TPM) of a gene: GTEx's tissue matrix, or
    a QTL phenotype table's ``median_tpm`` column."""

    dataset: str  # e.g. "GTEx_v10", "eQTL-Catalogue"
    context: str  # tissue or cell type label
    value: float
    source_project_id: str | None = (
        None  # e.g. "Alasoo_2018" within eQTL-Catalogue
    )


@dataclass(frozen=True)
class ManhattanSample:
    """A GWAS's points for a genome-wide plot: within each p-value band of
    ``tiers`` (upper bound, share kept) a random share of its variants. ``rows``
    are (chromosome, position, p-value, variant id)."""

    tiers: tuple[tuple[float, float], ...]
    rows: list[tuple[str, int, float, str | None]]


@dataclass(frozen=True)
class RegulatorySet:
    """One regulatory annotation set in LocusCompare2's ``regulatory_sources``:
    a source (e.g. "ABC Nasser 2021") in one biosample; ``kind`` is ``element``
    or ``link``."""

    id: int
    source: str
    kind: str
    assay: str
    biosample: str
    accession: str
    score_name: str
    version: str = ""
    url: str = ""
    biosample_id: int | None = (
        None  # the harmonized biosample (regulatory_biosamples)
    )
    target: str = ""  # ChIP-seq target, e.g. H3K27ac
    file_path: str = ""  # a signal set's bigWig
    # Provenance: the lab that made the data, its project (ENCODE4, Roadmap,
    # GGR, BLUEPRINT ...), the database it was downloaded from, its ENCODE
    # experiment, and the sample as the source describes it (donor, treatment)
    # with its life stage.
    producer: str = ""
    project: str = ""
    distributor: str = ""
    experiment: str = ""
    sample: str = ""
    life_stage: str = ""


@dataclass(frozen=True)
class RegulatoryBiosample:
    """A harmonized cell type, cell line or tissue (LocusCompare2's
    ``regulatory_biosamples``) and the data sets it has: ``datasets`` are (data
    type, number of sets), e.g. ("DNase-seq", 2), ("ENCODE-rE2G", 1)."""

    id: int
    term_id: str
    name: str
    classification: str
    organ_slims: str
    system_slims: str
    datasets: tuple[tuple[str, int], ...] = ()
    color: str = ""  # Roadmap epigenomes: the colour of their Roadmap group


@dataclass(frozen=True)
class RegulatoryLinkRow:
    """A link between two GRCh38 intervals on one chromosome (start1 <=
    start2)."""

    start1: int
    end1: int
    start2: int
    end2: int
    gene_symbol: str | None
    score: float | None


@dataclass(frozen=True)
class CredibleSet:
    """One fine-mapped credible set of a phenotype. ``members`` are ``(snp_id,
    pip)``: ``snp_id`` is the :attr:`EqtlAssociation.snp_id` it belongs to, or
    ``None`` for a member the association table doesn't carry (indels, which the
    QTL import excludes). ``top_position`` is the position of the highest-PIP
    member, whether or not the association table carries it."""

    source_id: str
    size: int
    min_r2: float | None
    members: tuple[tuple[int | None, float], ...]
    top_position: int | None = None


@dataclass(frozen=True)
class CredibleSetMember:
    """One variant of a fine-mapped credible set, as the fine-mapping lists it:
    the set (its source id, size and purity), the variant
    (``chr{chrom}_{position}_{ref}_{alt}``, rsID when known) and its PIP.
    ``snp_id`` is the association row it matches
    (:attr:`EqtlAssociation.snp_id`), or ``None`` for a member the association
    table doesn't carry (indels)."""

    source_id: str
    size: int
    min_r2: float | None
    variant_id: str
    rs_id: str | None
    chrom: str
    position: int | None
    ref: str
    alt: str
    pip: float
    snp_id: int | None = None


@dataclass(frozen=True)
class VariantAnnotation:
    """What the variant annotation tables say about one variant (chrom "1",
    VCF-style position, ref, alt): its Ensembl 105 / GENCODE 39 consequence
    (``variant_annotation_ensembl_vep105``) and its gnomAD v4.1 genomes
    frequency and in silico scores (``variant_annotation_gnomad_v4_1_genomes``;
    all ``None`` when gnomAD doesn't have the variant, ``in_gnomad`` False)."""

    most_severe: str | None = None  # an SO term, e.g. missense_variant
    category: str | None = None  # coding, splice, utr, intron, ...
    impact: str | None = None  # HIGH, MODERATE, LOW, MODIFIER
    consequences: str | None = None  # every SO term, most severe first
    clinical_significance: str | None = None  # Ensembl's ClinVar terms
    in_gnomad: bool = False
    gnomad_filter: str | None = None  # PASS, or e.g. AC0;AS_VQSR
    gnomad_af: float | None = None
    gnomad_grpmax: str | None = None  # the genetic ancestry group of max AF
    gnomad_af_grpmax: float | None = None
    # (group, AF) for each genetic ancestry group (afr, ami, amr, asj, eas,
    # fin, mid, nfe, sas, remaining)
    gnomad_af_groups: tuple[tuple[str, float | None], ...] | None = None
    cadd_phred: float | None = None
    spliceai_ds_max: float | None = None
    revel_max: float | None = None
    pangolin_largest_ds: float | None = None
    # LOFTEE predicted loss-of-function (gnomAD's Ensembl transcripts): the best
    # confidence, HC or LC; its genes; the call on a MANE Select transcript;
    # LOFTEE's filters and flags (comma-separated)
    lof: str | None = None
    lof_genes: str | None = None
    lof_mane: str | None = None
    lof_filter: str | None = None
    lof_flags: str | None = None


@dataclass(frozen=True)
class GeneSpan:
    """A GENCODE v39 gene body (``gencode_v39``) with its gene type."""

    symbol: str
    ensembl_id: str
    gene_type: str  # protein_coding, lncRNA, processed_pseudogene, ...
    start: int
    end: int
    strand: str


@dataclass(frozen=True)
class PhenotypeSummary:
    """Small, database-aggregated summary used to list phenotypes in a
    region."""

    phenotype_id: str | None
    gene_id: int | None
    lead_position: int | None
    lead_pvalue: float | None
    n: int


@dataclass(frozen=True)
class PhenotypeLead:
    """One phenotype's most significant (min-p) variant in one QTL dataset — a
    gene search's row on the Search data tab (see
    :meth:`QtlRepository.gene_phenotype_leads`)."""

    phenotype_id: str
    gene_id: int | None
    chrom: str
    position: int
    ref: str | None
    alt: str | None
    rs_id: int | None
    pvalue: float | None
    beta: float | None
    median_tpm: float | None = None


@dataclass(frozen=True)
class GwasDataset:
    """A GWAS trait/list in the catalog (one per trait x population), keyed by
    its integer id (the ``gwas_snp_{id}`` shard number — same "id = shard
    number" convention as :class:`Dataset` uses for QTL)."""

    id: int
    trait: str
    population: str
    source: str  # the gwas_datasets.dataset column, e.g. "GWAS Catalog"
    accession: str  # e.g. "GCST90002379" (GWAS Catalog study accession)


@dataclass(frozen=True)
class GwasAssociation:
    """One GWAS association from a trait shard. No gene concept (GWAS is trait x
    variant, not gene x variant) — comparison/click-to-pin still isn't available
    for GWAS points (see routers/comparison.py), but ``rs_id``/``ref``/``alt``
    (populated by :meth:`PostgresQtlRepository.gwas_associations_in_region`'s
    ``variant_rsid_mapping_raw`` join) let GWAS locuszoom panels be LD-colored
    client-side the same way QTL panels are."""

    dataset_id: int
    chrom: int
    position: int
    pvalue: float | None
    beta: float | None
    se: float | None
    ref: str | None = None
    alt: str | None = None
    rs_id: int | None = None


@dataclass(frozen=True)
class QtlContextEntry:
    """One row of the body map's underlying data: a QTL dataset's
    tissue/cell-type label, from ``qtl_contexts`` joined back to its dataset.
    ``level_2`` is optional (e.g. a cell type within a tissue); ``qtl_list_id``
    is the dataset id to select in the Data Browser."""

    qtl_list_id: int
    level_1: str
    level_2: str | None
    dataset_label: (
        str  # e.g. "GTEx_v10-eQTL" — "{dataset}-{qtltype}", no population
    )


class QtlRepository(Protocol):
    """Read interface for QTL data. Implementations may be real or fake."""

    def datasets(self) -> list[Dataset]:
        """Return the dataset catalog."""
        ...

    def catalog_stats(self) -> CatalogStats:
        """Return publication, tissue, cell-type, and association counts for
        Home."""
        ...

    def resolve_gene(self, symbol_or_ensembl: str) -> Gene | None:
        """Resolve a gene symbol or Ensembl id to a :class:`Gene`, or ``None``
        if unknown."""
        ...

    def genes_in_region(self, chrom: str, start: int, end: int) -> list[Gene]:
        """Return up to 1001 overlapping GENCODE genes, ordered by genomic
        start."""
        ...

    def transcripts_in_region(
        self, chrom: str, start: int, end: int, canonical_only: bool = True
    ) -> list[Transcript]:
        """GENCODE transcripts overlapping [start, end] (1-based) with their
        exons, ordered by start; only each gene's Ensembl canonical transcript
        when ``canonical_only``. Empty when the transcript table is absent."""
        ...

    def eqtls_for_gene(
        self, gene_id: int, dataset_ids: Sequence[int], limit: int = 100
    ) -> list[EqtlAssociation]:
        """Return eQTL associations for ``gene_id`` within the given
        datasets."""
        ...

    def cis_associations(
        self, gene_id: int, dataset_id: int
    ) -> list[EqtlAssociation]:
        """ALL cis variants for one gene in ONE tissue (the regional-plot set,
        ~thousands)."""
        ...

    def ld_r2(
        self, chrom: str, lead_rs_id: int, population: str
    ) -> dict[int, float]:
        """r² of every partner variant to the lead, from the 1000G LD panel
        (excludes the lead)."""
        ...

    def tissues_with_signal(
        self, gene_id: int, p_threshold: float = 1e-5
    ) -> list[tuple[int, str, float]]:
        """(dataset_id, tissue, min_pvalue) for tissues where the gene has a
        significant eQTL."""
        ...

    def associations_in_region(
        self, chrom: str, start: int, end: int, dataset_id: int
    ) -> list[EqtlAssociation]:
        """All variants in ONE dataset within ``[start, end]`` on ``chrom`` —
        the region-mode locus set (not anchored to a gene)."""
        ...

    def phenotype_summaries_in_region(
        self,
        chrom: str,
        start: int,
        end: int,
        dataset_id: int,
        limit: int = 50,
        *,
        anchor_only: bool = False,
    ) -> list[PhenotypeSummary]:
        """Return phenotypes overlapping the window, or anchored in it when
        ``anchor_only``.

        Anchor mode uses the gene TSS (+ start / - end) or the caQTL peak
        midpoint.

        "Overlaps" is about the phenotype's own coordinates — a caQTL peak, or a
        gene — NOT about where its tested variants fall: a cis window reaches ~1
        Mb past the feature, so matching on variant positions returns
        peaks/genes that sit well outside the region the user typed.

        Implementations should aggregate before transferring rows; this is the
        initial region/variant-mode request and must not materialize the full
        association window.
        """
        ...

    def phenotypes_for_gene(
        self, gene: Gene, dataset_id: int
    ) -> list[PhenotypeSummary]:
        """Return every phenotype matched to a gene, without loading association
        values."""
        ...

    def variant_hits(
        self,
        chrom: str,
        position: int,
        dataset_ids: Sequence[int],
        max_pvalue: float | None = None,
    ) -> list[EqtlAssociation]:
        """Every association at exactly ``chrom:position`` across several QTL
        datasets, in one round trip (each row's ``dataset_id`` says which) —
        only those with ``p < max_pvalue`` when a threshold is given. Backs the
        Search data tab's variant search (``routers/search_data.py``)."""
        ...

    def gwas_variant_hits(
        self,
        chrom: str,
        position: int,
        dataset_ids: Sequence[int],
        max_pvalue: float | None = None,
    ) -> list[GwasAssociation]:
        """:meth:`variant_hits` for GWAS traits: every association at exactly
        ``chrom:position`` across several GWAS shards in one round trip, ``p <
        max_pvalue`` when given. Carries only ``pvalue``/``beta``
        (``se``/``ref``/``alt``/``rs_id`` are ``None``)."""
        ...

    def gene_phenotype_leads(
        self, gene: Gene, dataset_ids: Sequence[int]
    ) -> list[tuple[int, PhenotypeLead]]:
        """``(dataset_id, lead)`` for each of the gene's phenotypes (matched as
        in :meth:`phenotypes_for_gene`) across several QTL datasets: that
        phenotype's most significant variant, with its rsID where one resolves,
        in one round trip. Phenotypes with no p-valued association are omitted.
        Backs the Search data tab's gene search."""
        ...

    def associations_for_phenotype(
        self,
        dataset_id: int,
        phenotype_id: str,
        chrom: str,
        start: int,
        end: int,
    ) -> list[EqtlAssociation]:
        """ALL variants tested for ONE phenotype in one dataset, enriched with
        rs_id/ref/alt where available — the region/variant-mode equivalent of
        :meth:`cis_associations`'s per-gene enrichment (see
        ``connectpostgres.py``'s docstring for why ``associations_in_region``
        itself can't afford this for a whole window at once)."""
        ...

    def credible_sets(
        self, dataset_id: int, phenotype_id: str
    ) -> list[CredibleSet] | None:
        """One phenotype's fine-mapped credible sets, or ``None`` when the
        dataset has no (fully imported) fine-mapping results at all — as opposed
        to ``[]``, fine-mapped but no credible set for this phenotype."""
        ...

    def credible_set_members(
        self, dataset_id: int, phenotype_id: str
    ) -> list[CredibleSetMember] | None:
        """Every member of one phenotype's credible sets with its variant and
        PIP, sets in the order of :meth:`credible_sets` and members by PIP,
        highest first; ``None`` as there."""
        ...

    def finemapped_dataset_ids(self) -> set[int]:
        """The QTL datasets whose fine-mapping results are fully imported."""
        ...

    def variant_annotations(
        self, variants: Sequence[tuple[str, int, str, str]]
    ) -> dict[tuple[str, int, str, str], VariantAnnotation]:
        """The annotation of each (chrom, position, ref, alt) that either
        annotation table holds; the others are left out."""
        ...

    def variant_annotations_at(
        self, chrom: str, position: int
    ) -> list[tuple[str, str, VariantAnnotation]]:
        """(ref, alt, annotation) of every allele pair either annotation table
        holds at one position."""
        ...

    def variant_annotations_in(
        self, chrom: str, start: int, end: int
    ) -> dict[tuple[int, str, str], VariantAnnotation]:
        """Every variant either annotation table holds in [start, end]
        (1-based), by (position, ref, alt)."""
        ...

    def gene_spans(self, chrom: str, start: int, end: int) -> list[GeneSpan]:
        """Every GENCODE v39 gene body (its transcripts' span) overlapping
        [start, end], with its type."""
        ...

    def gene_constraints(
        self, gene_ids: Sequence[str]
    ) -> dict[str, dict[str, Any]]:
        """gnomAD v4.1 constraint of genes by unversioned Ensembl id (``pli``,
        ``loeuf``, ``loeuf_decile``, ``flags``); genes without it are left
        out."""
        ...

    def coloc_info(self, kind: str, dataset_id: int) -> dict[str, Any]:
        """What coloc needs to know of a dataset: ``sample_size``, ``type``
        ("quant" or "cc"), and for a case-control GWAS ``n_case`` /
        ``n_control`` (each None when not recorded)."""
        ...

    def variant_mafs(
        self,
        kind: str,
        dataset_id: int,
        chrom: str,
        start: int,
        end: int,
        phenotype_id: str | None,
    ) -> dict[tuple[int, str, str], float]:
        """The minor allele frequency each variant in [start, end] (1-based) has
        in the dataset (a QTL context: for one phenotype), by (position, ref,
        alt); variants without one are left out."""
        ...

    def finemapped_phenotypes(
        self, dataset_id: int, phenotype_ids: Sequence[str]
    ) -> set[str]:
        """Those of ``phenotype_ids`` that have at least one credible set in the
        dataset."""
        ...

    def gene_expression(self, gene: Gene) -> list[ExpressionValue]:
        """The gene's median TPM in every context that records one; the others
        are left out."""
        ...

    def gwas_manhattan_sample(
        self,
        dataset_id: int,
        tiers: tuple[tuple[float, float], ...],
        seed: float,
    ) -> ManhattanSample:
        """Within each p-value band a random share of the variants (see
        :class:`ManhattanSample`); the same ``seed`` gives the same sample.
        Reads the whole table: callers cache it."""
        ...

    def rsids_for_variants(self, variant_ids: Sequence[str]) -> dict[str, int]:
        """rs numbers of ``chr<chrom>_<pos>_<ref>_<alt>`` variant ids (either
        allele order)."""
        ...

    def gwas_row_version(self, dataset_id: int) -> int:
        """A number that changes when the GWAS table is rewritten (for caching
        its plots)."""
        ...

    def regulatory_sets(self) -> list[RegulatorySet]:
        """The fully loaded regulatory annotation sets (cCREs, enhancer-gene
        links, loops)."""
        ...

    def regulatory_elements(
        self, set_id: int, chrom: str, start: int, end: int
    ) -> list[tuple[int, int, str, str]]:
        """Elements of one set overlapping the window: (start, end, element id,
        class)."""
        ...

    def regulatory_biosamples(self) -> list[RegulatoryBiosample]:
        """Every harmonized biosample that has at least one complete regulatory
        data set."""
        ...

    def signal_bins(
        self,
        set_id: int,
        chrom: str,
        start: int,
        end: int,
        bins: int,
        stat: str = "max",
    ) -> list[float | None]:
        """A signal set's ``stat`` ("max" or "mean") in each of ``bins`` equal
        bins over the window."""
        ...

    def segments(
        self, set_id: int, chrom: str, start: int, end: int
    ) -> list[tuple[int, int, str, str]]:
        """A segments set's (ChromHMM states') segments in the window: (start,
        end, state, rgb)."""
        ...

    def regulatory_links(
        self,
        set_id: int,
        chrom: str,
        start: int,
        end: int,
        limit: int,
        min_score: float | None = None,
    ) -> list[RegulatoryLinkRow]:
        """Links of one set with at least one end in the window and a score of
        at least ``min_score`` (when given), strongest first, at most limit."""
        ...

    def regulatory_link_counts(
        self,
        set_id: int,
        chrom: str,
        start: int,
        end: int,
        min_score: float | None = None,
    ) -> tuple[int, int]:
        """(links with an end in the window, those of them scoring at least
        ``min_score``)."""
        ...

    def regulatory_links_at(
        self,
        set_ids: Sequence[int],
        chrom: str,
        start: int,
        end: int,
        gene_symbol: str | None = None,
        limit: int = 10_000,
    ) -> list[tuple[int, RegulatoryLinkRow]]:
        """Links of many sets at once with an end overlapping [start, end)
        (0-based, half-open), naming ``gene_symbol`` when given
        (case-insensitive): (set id, link), strongest first per source table, at
        most ``limit`` per table."""
        ...

    def regulatory_elements_at(
        self, set_ids: Sequence[int], chrom: str, start: int, end: int
    ) -> list[tuple[int, int, int, str, str]]:
        """Elements of many sets at once overlapping [start, end) (0-based,
        half-open): (set id, start, end, element id, class)."""
        ...

    def gwas_pvalue_histogram(
        self, dataset_id: int, resolution: int
    ) -> list[tuple[int, int]]:
        """Every variant's -log10(P) counted per bin of width 1 /
        ``resolution``: (bin, count), bin = floor(-log10(P) * resolution). A
        p-value reported as 0 falls in the bin of the smallest positive p-value.
        Reads the whole table: callers cache it."""
        ...

    def associations_for_rsid(
        self, rs_id: int, dataset_ids: Sequence[int], gene_id: int | None = None
    ) -> list[EqtlAssociation]:
        """One variant's stats across multiple datasets — resolves a bare rsID's
        position and powers the cross-tissue variant comparison table.

        Pass ``gene_id`` whenever it's known (the shards are effectively indexed
        by gene_id only) — it turns an unindexed, potentially slow
        ``rs_id``-only scan into a fast ``gene_id AND rs_id`` lookup. See
        :class:`RepositoryTimeoutError`.
        """
        ...

    def resolve_variant(self, rs_id: int) -> tuple[str, int] | None:
        """``(chrom, position)`` for a bare rsID, or ``None`` if it doesn't
        resolve to a known variant at all — a standalone existence check,
        independent of any particular QTL/GWAS dataset (unlike
        :meth:`associations_for_rsid`, which needs ``dataset_ids`` up front).
        Powers the Data Browser's variant-mode "does this rsID even exist" step.
        """
        ...

    def gwas_datasets(self) -> list[GwasDataset]:
        """Return the GWAS trait catalog (parallel to :meth:`datasets` for
        QTL)."""
        ...

    def gwas_associations_in_region(
        self, chrom: str, start: int, end: int, dataset_id: int
    ) -> list[GwasAssociation]:
        """All GWAS variants in one trait shard within ``[start, end]`` on
        ``chrom`` — GWAS has no gene concept, so this is the only lookup shape
        (region-anchored, like QTL's :meth:`associations_in_region`)."""
        ...

    def qtl_contexts(self) -> list[QtlContextEntry]:
        """Every QTL dataset's tissue/cell-type label — drives the Home page
        body map."""
        ...


# ── Shared pure helpers ──────────────────────────────────────────────────────

Row = Sequence[Any]
ConnectionFactory = Callable[[], Any]

_ENSG = re.compile(r"^ENSG0*(\d+)$", re.IGNORECASE)


def _parse_peak_id(phenotype_id: str | None) -> tuple[str, int, int] | None:
    """Parse an interval id (``"chr1_628997_629498[:name]"``) into ``(chrom,
    start, end)``.

    Returns ``None`` for anything else — a gene id, an sQTL splice-cluster id,
    or a malformed peak — so callers can fall back to placing the phenotype by
    its gene. ``chrom`` comes back bare (``"1"``), matching :class:`Gene`'s
    form.
    """
    if not phenotype_id:
        return None
    match = re.fullmatch(
        r"(chr)?([0-9]{1,2}|MT|[XYM])_([0-9]+)_([0-9]+)(?::.+)?", phenotype_id
    )
    if match is None:
        return None
    return match.group(2), int(match.group(3)), int(match.group(4))


CHROMS = frozenset([*(str(i) for i in range(1, 23)), "X"])
POPULATIONS = frozenset(
    {"AFR", "AMR", "EAS", "EUR", "SAS"}
)  # LD populations — see note above

# ── Legacy MySQL-only helpers (commented out with LocuscompareRepository below)
# ────────────
#
# _GENCODE_TABLE = "gencode_v26_hg38"  # GTEx v8 uses GENCODE v26 (hg38)
# _RS_PARTNER = re.compile(r"^rs(\d+)$")
#
# # A server-side cap (MySQL optimizer hint, not a client socket timeout) for
# the two queries that # can hit an unindexed full-table-scan:
# associations_in_region (chrom/position) and # associations_for_rsid without a
# gene_id (rs_id alone). The client-side read_timeout doesn't # reliably bound
# this on the shared, NodePort-proxied DB, so the query itself must self-limit.
# _MAX_EXECUTION_TIME_HINT = "/*+ MAX_EXECUTION_TIME(8000) */"
#
#
# def _ld_table(chrom: str, population: str) -> str:
#     """Return the 1000G LD table name for a chromosome + super-population (enum-validated,
#     so the interpolated table name is safe)."""
#     if chrom not in CHROMS:
#         raise ValueError(f"unknown chromosome: {chrom!r}")
#     if population not in POPULATIONS:
#         raise ValueError(f"unknown population: {population!r}")
#     return f"tkg_p3v5a_ld_chr{chrom}_{population}"


def ensembl_number(ensembl_id: str) -> int:
    """Convert an Ensembl gene id to the integer key used by the shards.

    ``"ENSG00000141510.16"`` or ``"ENSG00000141510"`` -> ``141510``.
    """
    core = ensembl_id.split(".", 1)[0]
    m = _ENSG.match(core)
    if not m:
        raise ValueError(f"not an Ensembl gene id: {ensembl_id!r}")
    return int(m.group(1))


# Legacy MySQL-only (commented out with LocuscompareRepository below) — the new
# schema's shard naming (qtl_snp_{id}) and table-safety validation live in
# connectpostgres.py instead.
#
# def _shard_table(dataset_id: int) -> str:
#     """Return the shard table name for a dataset id.
#
#     The id is validated as a non-negative int so it is safe to interpolate into SQL (a table
#     name cannot be parameterised, only values can).
#     """
#     if not isinstance(dataset_id, int) or isinstance(dataset_id, bool) or dataset_id < 0:
#         raise ValueError(f"dataset_id must be a non-negative int, got {dataset_id!r}")
#     return f"eqtl_snp_{dataset_id}"


def _to_float(value: Any) -> float | None:
    """Coerce a raw DB value to ``float``, or ``None`` if it's ``NULL``/not
    numeric."""
    if value is None:
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _to_int(value: Any) -> int | None:
    """Coerce a raw DB value to ``int``, or ``None`` if it's ``NULL``/not
    numeric."""
    if value is None:
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


# Legacy MySQL-only row mappers (commented out with LocuscompareRepository
# below) — shaped for that schema's column order. connectpostgres.py has its
# own, shaped for the new schema.
#
# def _row_to_eqtl(dataset_id: int, row: Row) -> EqtlAssociation:
#     return EqtlAssociation(
#         dataset_id=dataset_id,
#         gene_id=int(row[0]),
#         rs_id=_to_int(row[1]),
#         chrom=int(row[2]),
#         position=int(row[3]),
#         pvalue=_to_float(row[4]),
#         beta=_to_float(row[5]),
#         se=_to_float(row[6]),
#     )
#
#
# def _row_to_gene(row: Row) -> Gene:
#     ensembl_id = str(row[1])
#     return Gene(
#         gene_id=ensembl_number(ensembl_id),
#         symbol=str(row[0]),
#         ensembl_id=ensembl_id,
#         chrom=str(row[2]),
#         start=int(row[3]),
#         end=int(row[4]),
#         strand=str(row[5]),
#     )


# ── Fake (in-memory) ────────────────────────────────────────────────────────


class FakeQtlRepository:
    """In-memory :class:`QtlRepository` for tests and offline development."""

    def __init__(
        self,
        datasets: Sequence[Dataset] | None = None,
        associations: Sequence[EqtlAssociation] | None = None,
        genes: Sequence[Gene] | None = None,
        ld: dict[tuple[str, int, str], dict[int, float]] | None = None,
        gwas_datasets: Sequence[GwasDataset] | None = None,
        gwas_associations: Sequence[GwasAssociation] | None = None,
        qtl_contexts: Sequence[QtlContextEntry] | None = None,
        catalog_stats: CatalogStats | None = None,
        credible_sets: dict[int, dict[str, list[CredibleSet]]] | None = None,
        expression: dict[int, list[ExpressionValue]] | None = None,
        regulatory: dict[RegulatorySet, list[Any]] | None = None,
        biosamples: list[RegulatoryBiosample] | None = None,
    ) -> None:
        """Store the canned rows each method below filters/scans in memory — no
        DB, no network."""
        self._datasets = list(datasets or ())
        self._associations = list(associations or ())
        self._genes = list(genes or ())
        self._ld = dict(ld or {})
        self._gwas_datasets = list(gwas_datasets or ())
        self._gwas_associations = list(gwas_associations or ())
        self._qtl_contexts = list(qtl_contexts or ())
        self._catalog_stats = catalog_stats
        self._credible_sets = dict(credible_sets or {})
        self._expression = dict(expression or {})
        self._regulatory = dict(regulatory or {})
        self._biosamples = list(biosamples or [])

    def datasets(self) -> list[Dataset]:
        """See :meth:`QtlRepository.datasets`."""
        return list(self._datasets)

    def catalog_stats(self) -> CatalogStats:
        """See :meth:`QtlRepository.catalog_stats`."""
        if self._catalog_stats is not None:
            return self._catalog_stats
        return CatalogStats(
            # Fake datasets have no publication metadata; count distinct source
            # labels here.
            publications=len({dataset.source for dataset in self._datasets}),
            tissues=len(
                {
                    context.level_1
                    for context in self._qtl_contexts
                    if context.level_1 and not (context.level_2 or "").strip()
                }
            ),
            cell_types=len(
                {
                    context.level_2.strip()
                    for context in self._qtl_contexts
                    if context.level_2 and context.level_2.strip()
                }
            ),
            associations=len(self._associations),
        )

    def resolve_gene(self, symbol_or_ensembl: str) -> Gene | None:
        """See :meth:`QtlRepository.resolve_gene` — matches by symbol or
        bare/versioned Ensembl id."""
        key = symbol_or_ensembl.strip()
        core = key.split(".", 1)[0].upper()
        for g in self._genes:
            if (
                g.symbol.upper() == key.upper()
                or g.ensembl_id.split(".", 1)[0].upper() == core
            ):
                return g
        return None

    def genes_in_region(self, chrom: str, start: int, end: int) -> list[Gene]:
        """See :meth:`QtlRepository.genes_in_region`."""
        return sorted(
            (
                g
                for g in self._genes
                if g.chrom == chrom and g.start <= end and g.end >= start
            ),
            key=lambda g: (g.start, g.ensembl_id),
        )[:1001]

    def transcripts_in_region(
        self, chrom: str, start: int, end: int, canonical_only: bool = True
    ) -> list[Transcript]:
        """See :meth:`QtlRepository.transcripts_in_region`: each canned gene's
        canonical transcript is its whole body as one exon (two for genes over 2
        kb), no CDS."""
        out = []
        for g in self.genes_in_region(chrom, start, end):
            mid = (g.start + g.end) // 2
            exons = (
                ((g.start, g.end),)
                if g.end - g.start < 2000
                else ((g.start, g.start + 500), (mid, g.end))
            )
            if g.strand == "-":
                exons = tuple(reversed(exons))
            out.append(
                Transcript(
                    f"ENST{g.gene_id:011d}.1",
                    f"{g.symbol}-201",
                    "protein_coding",
                    g.symbol,
                    g.ensembl_id,
                    g.chrom,
                    g.start,
                    g.end,
                    g.strand,
                    None,
                    None,
                    True,
                    True,
                    exons,
                )
            )
        return out

    def eqtls_for_gene(
        self, gene_id: int, dataset_ids: Sequence[int], limit: int = 100
    ) -> list[EqtlAssociation]:
        """See :meth:`QtlRepository.eqtls_for_gene`."""
        wanted = set(dataset_ids)
        hits = [
            a
            for a in self._associations
            if a.gene_id == gene_id and a.dataset_id in wanted
        ]
        return hits[:limit]

    def cis_associations(
        self, gene_id: int, dataset_id: int
    ) -> list[EqtlAssociation]:
        """See :meth:`QtlRepository.cis_associations`."""
        return [
            a
            for a in self._associations
            if a.gene_id == gene_id and a.dataset_id == dataset_id
        ]

    def ld_r2(
        self, chrom: str, lead_rs_id: int, population: str
    ) -> dict[int, float]:
        """See :meth:`QtlRepository.ld_r2`."""
        return dict(self._ld.get((chrom, lead_rs_id, population), {}))

    def tissues_with_signal(
        self, gene_id: int, p_threshold: float = 1e-5
    ) -> list[tuple[int, str, float]]:
        """See :meth:`QtlRepository.tissues_with_signal`."""
        name = {d.id: d.tissue for d in self._datasets}
        best: dict[int, float] = {}
        for a in self._associations:
            if (
                a.gene_id == gene_id
                and a.pvalue is not None
                and a.pvalue < p_threshold
            ):
                best[a.dataset_id] = min(best.get(a.dataset_id, 1.0), a.pvalue)
        return sorted(
            ((ds, name.get(ds, str(ds)), p) for ds, p in best.items()),
            key=lambda t: t[2],
        )

    def associations_in_region(
        self, chrom: str, start: int, end: int, dataset_id: int
    ) -> list[EqtlAssociation]:
        """See :meth:`QtlRepository.associations_in_region`."""
        return [
            a
            for a in self._associations
            if a.dataset_id == dataset_id
            and str(a.chrom) == chrom
            and start <= a.position <= end
        ]

    def _phenotype_overlaps(
        self,
        hit: EqtlAssociation,
        chrom: str,
        start: int,
        end: int,
        *,
        anchor_only: bool = False,
    ) -> bool:
        """Whether this association's PHENOTYPE (not its variant) overlaps
        ``[start, end]``.

        A ``chr_start_end`` phenotype id carries the caQTL peak's own
        coordinates; otherwise the phenotype is a gene, whose coordinates come
        from this fake's ``genes``. With neither available there's nothing to
        place the phenotype by, so it can't match.
        """
        peak = _parse_peak_id(hit.phenotype_id)
        if peak is not None:
            peak_chrom, peak_start, peak_end = peak
            if anchor_only:
                return (
                    peak_chrom == chrom
                    and 2 * start <= peak_start + peak_end <= 2 * end
                )
            return (
                peak_chrom == chrom and peak_start <= end and peak_end >= start
            )
        gene = next((g for g in self._genes if g.gene_id == hit.gene_id), None)
        if gene is None:
            return False
        if anchor_only:
            tss = gene.end if gene.strand == "-" else gene.start
            return gene.chrom == chrom and start <= tss <= end
        return gene.chrom == chrom and gene.start <= end and gene.end >= start

    def phenotype_summaries_in_region(
        self,
        chrom: str,
        start: int,
        end: int,
        dataset_id: int,
        limit: int = 50,
        *,
        anchor_only: bool = False,
    ) -> list[PhenotypeSummary]:
        """See :meth:`QtlRepository.phenotype_summaries_in_region`."""
        groups: dict[str | None, list[EqtlAssociation]] = {}
        for hit in self._associations:
            if hit.dataset_id != dataset_id:
                continue
            if not self._phenotype_overlaps(
                hit, chrom, start, end, anchor_only=anchor_only
            ):
                continue
            groups.setdefault(hit.phenotype_id, []).append(hit)
        summaries = []
        for phenotype_id, group in groups.items():
            ranked = sorted(
                group, key=lambda a: (a.pvalue is None, a.pvalue or 0.0)
            )
            lead = ranked[0]
            summaries.append(
                PhenotypeSummary(
                    phenotype_id,
                    lead.gene_id,
                    lead.position,
                    lead.pvalue,
                    len(group),
                )
            )
        summaries.sort(
            key=lambda s: (s.lead_pvalue is None, s.lead_pvalue or 0.0)
        )
        return summaries[:limit]

    def phenotypes_for_gene(
        self, gene: Gene, dataset_id: int
    ) -> list[PhenotypeSummary]:
        """See :meth:`QtlRepository.phenotypes_for_gene`."""
        groups: dict[str | None, int | None] = {}
        for hit in self._associations:
            matched = (
                hit.dataset_id == dataset_id and hit.gene_id == gene.gene_id
            )
            if not matched and hit.dataset_id == dataset_id:
                peak = _parse_peak_id(hit.phenotype_id)
                # Gene mode's peak rule: the peak CONTAINS the gene's start (see
                # PostgresQtlRepository.cis_associations), not merely overlaps
                # its span.
                matched = peak is not None and (
                    peak[0] == gene.chrom and peak[1] <= gene.start <= peak[2]
                )
            if matched:
                groups[hit.phenotype_id] = hit.gene_id
        return [
            PhenotypeSummary(pid, gid, None, None, 0)
            for pid, gid in groups.items()
        ]

    def variant_hits(
        self,
        chrom: str,
        position: int,
        dataset_ids: Sequence[int],
        max_pvalue: float | None = None,
    ) -> list[EqtlAssociation]:
        """See :meth:`QtlRepository.variant_hits`."""
        out: list[EqtlAssociation] = []
        for dataset_id in dataset_ids:
            for hit in self.associations_in_region(
                chrom, position, position, dataset_id
            ):
                if max_pvalue is None or (
                    hit.pvalue is not None and hit.pvalue < max_pvalue
                ):
                    out.append(hit)
        return out

    def gwas_variant_hits(
        self,
        chrom: str,
        position: int,
        dataset_ids: Sequence[int],
        max_pvalue: float | None = None,
    ) -> list[GwasAssociation]:
        """See :meth:`QtlRepository.gwas_variant_hits`."""
        return [
            GwasAssociation(
                a.dataset_id, a.chrom, a.position, a.pvalue, a.beta, None
            )
            for dataset_id in dataset_ids
            for a in self.gwas_associations_in_region(
                chrom, position, position, dataset_id
            )
            if max_pvalue is None
            or (a.pvalue is not None and a.pvalue < max_pvalue)
        ]

    def gene_phenotype_leads(
        self, gene: Gene, dataset_ids: Sequence[int]
    ) -> list[tuple[int, PhenotypeLead]]:
        """See :meth:`QtlRepository.gene_phenotype_leads`."""
        out: list[tuple[int, PhenotypeLead]] = []
        for dataset_id in dataset_ids:
            wanted = {
                p.phenotype_id
                for p in self.phenotypes_for_gene(gene, dataset_id)
            }
            best: dict[str, EqtlAssociation] = {}
            for a in self._associations:
                if a.dataset_id != dataset_id or a.pvalue is None:
                    continue
                if a.phenotype_id is None or a.phenotype_id not in wanted:
                    continue
                current = best.get(a.phenotype_id)
                if current is None or (
                    current.pvalue is not None and a.pvalue < current.pvalue
                ):
                    best[a.phenotype_id] = a
            out.extend(
                (
                    dataset_id,
                    PhenotypeLead(
                        pid,
                        a.gene_id,
                        str(a.chrom),
                        a.position,
                        a.ref,
                        a.alt,
                        a.rs_id,
                        a.pvalue,
                        a.beta,
                        a.median_tpm,
                    ),
                )
                for pid, a in best.items()
            )
        return out

    def associations_for_phenotype(
        self,
        dataset_id: int,
        phenotype_id: str,
        chrom: str,
        start: int,
        end: int,
    ) -> list[EqtlAssociation]:
        """See :meth:`QtlRepository.associations_for_phenotype`."""
        return [
            a
            for a in self._associations
            if a.dataset_id == dataset_id
            and a.phenotype_id == phenotype_id
            and str(a.chrom) == chrom
            and start <= a.position <= end
        ]

    def gene_expression(self, gene: Gene) -> list[ExpressionValue]:
        """See :meth:`QtlRepository.gene_expression` (canned values, keyed by
        gene_id)."""
        return list(self._expression.get(gene.gene_id, ()))

    def gwas_manhattan_sample(
        self,
        dataset_id: int,
        tiers: tuple[tuple[float, float], ...],
        seed: float,
    ) -> ManhattanSample:
        """See :meth:`QtlRepository.gwas_manhattan_sample` (a deterministic draw
        per variant)."""
        rng = random.Random(seed)
        rows = []
        for a in self._gwas_associations:
            if a.dataset_id != dataset_id or a.pvalue is None:
                continue
            share = next(
                (s for bound, s in tiers if a.pvalue < bound), tiers[-1][1]
            )
            if share >= 1 or rng.random() < share:
                rows.append(
                    (
                        str(a.chrom),
                        a.position,
                        a.pvalue,
                        f"chr{a.chrom}_{a.position}_{a.ref}_{a.alt}"
                        if a.ref and a.alt
                        else None,
                    )
                )
        return ManhattanSample(tiers, rows)

    def gwas_pvalue_histogram(
        self, dataset_id: int, resolution: int
    ) -> list[tuple[int, int]]:
        """See :meth:`QtlRepository.gwas_pvalue_histogram`."""
        ps = [
            a.pvalue
            for a in self._gwas_associations
            if a.dataset_id == dataset_id
            and a.pvalue is not None
            and 0 <= a.pvalue <= 1
        ]
        low = min((p for p in ps if p > 0), default=1.0)
        bins: dict[int, int] = {}
        for p in ps:
            b = int(-math.log10(max(p, low)) * resolution)
            bins[b] = bins.get(b, 0) + 1
        return sorted(bins.items())

    def regulatory_sets(self) -> list[RegulatorySet]:
        """See :meth:`QtlRepository.regulatory_sets`."""
        return list(self._regulatory)

    def regulatory_elements(
        self, set_id: int, chrom: str, start: int, end: int
    ) -> list[tuple[int, int, str, str]]:
        """See :meth:`QtlRepository.regulatory_elements`: canned (chrom, start,
        end, id, class)."""
        rows = next(
            (r for s, r in self._regulatory.items() if s.id == set_id), []
        )
        return [
            (s, e, i, c)
            for ch, s, e, i, c in rows
            if ch == chrom and s <= end and e >= start
        ]

    def regulatory_biosamples(self) -> list[RegulatoryBiosample]:
        """See :meth:`QtlRepository.regulatory_biosamples`."""
        return list(self._biosamples)

    def signal_bins(
        self,
        set_id: int,
        chrom: str,
        start: int,
        end: int,
        bins: int,
        stat: str = "max",
    ) -> list[float | None]:
        """See :meth:`QtlRepository.signal_bins`: canned [(chrom, start, end,
        value)] intervals (the maximum in each bin, whatever ``stat``)."""
        rows = next(
            (r for s, r in self._regulatory.items() if s.id == set_id), []
        )
        span = (end - start) / bins
        out: list[float | None] = [None] * bins
        for ch, s, e, v in rows:
            if ch != chrom or e <= start or s >= end:
                continue
            for i in range(
                max(0, int((s - start) // span)),
                min(bins, int((e - start) // span) + 1),
            ):
                out[i] = max(out[i] or v, v)
        return out

    def segments(
        self, set_id: int, chrom: str, start: int, end: int
    ) -> list[tuple[int, int, str, str]]:
        """See :meth:`QtlRepository.segments`: canned (chrom, start, end, state,
        rgb)."""
        rows = next(
            (r for s, r in self._regulatory.items() if s.id == set_id), []
        )
        return [
            (s, e, n, c)
            for ch, s, e, n, c in rows
            if ch == chrom and s < end and e > start
        ]

    def _links_in(
        self, set_id: int, chrom: str, start: int, end: int
    ) -> list[RegulatoryLinkRow]:
        rows = next(
            (r for s, r in self._regulatory.items() if s.id == set_id), []
        )
        return [
            x
            for ch, x in rows
            if ch == chrom
            and (
                (x.start1 <= end and x.end1 >= start)
                or (x.start2 <= end and x.end2 >= start)
            )
        ]

    def regulatory_links(
        self,
        set_id: int,
        chrom: str,
        start: int,
        end: int,
        limit: int,
        min_score: float | None = None,
    ) -> list[RegulatoryLinkRow]:
        """See :meth:`QtlRepository.regulatory_links`: canned (chrom,
        RegulatoryLinkRow)."""
        hits = [
            x
            for x in self._links_in(set_id, chrom, start, end)
            if min_score is None
            or (x.score is not None and x.score >= min_score)
        ]
        return sorted(hits, key=lambda x: -(x.score or 0))[:limit]

    def regulatory_link_counts(
        self,
        set_id: int,
        chrom: str,
        start: int,
        end: int,
        min_score: float | None = None,
    ) -> tuple[int, int]:
        """See :meth:`QtlRepository.regulatory_link_counts`."""
        hits = self._links_in(set_id, chrom, start, end)
        passing = [
            x
            for x in hits
            if min_score is None
            or (x.score is not None and x.score >= min_score)
        ]
        return len(hits), len(passing)

    def regulatory_links_at(
        self,
        set_ids: Sequence[int],
        chrom: str,
        start: int,
        end: int,
        gene_symbol: str | None = None,
        limit: int = 10_000,
    ) -> list[tuple[int, RegulatoryLinkRow]]:
        """See :meth:`QtlRepository.regulatory_links_at`: canned links,
        half-open overlap."""
        out = []
        for s, rows in self._regulatory.items():
            if s.id not in set_ids or s.kind != "link":
                continue
            for ch, x in rows:
                if ch != chrom or not (
                    (x.start1 < end and x.end1 > start)
                    or (x.start2 < end and x.end2 > start)
                ):
                    continue
                if (
                    gene_symbol
                    and (x.gene_symbol or "").upper() != gene_symbol.upper()
                ):
                    continue
                out.append((s.id, x))
        return sorted(out, key=lambda r: -(r[1].score or 0))[:limit]

    def regulatory_elements_at(
        self, set_ids: Sequence[int], chrom: str, start: int, end: int
    ) -> list[tuple[int, int, int, str, str]]:
        """See :meth:`QtlRepository.regulatory_elements_at`: canned elements,
        half-open overlap."""
        return [
            (s.id, b, e, i, c)
            for s, rows in self._regulatory.items()
            if s.id in set_ids and s.kind == "element"
            for ch, b, e, i, c in rows
            if ch == chrom and b < end and e > start
        ]

    def gwas_row_version(self, dataset_id: int) -> int:
        """See :meth:`QtlRepository.gwas_row_version`."""
        return sum(
            1 for a in self._gwas_associations if a.dataset_id == dataset_id
        )

    def rsids_for_variants(self, variant_ids: Sequence[str]) -> dict[str, int]:
        """See :meth:`QtlRepository.rsids_for_variants`."""
        known = {
            f"chr{a.chrom}_{a.position}_{a.ref}_{a.alt}": a.rs_id
            for a in self._gwas_associations
            if a.ref and a.alt and a.rs_id is not None
        }
        return {v: known[v] for v in variant_ids if v in known}

    def credible_sets(
        self, dataset_id: int, phenotype_id: str
    ) -> list[CredibleSet] | None:
        """See :meth:`QtlRepository.credible_sets`."""
        dataset = self._credible_sets.get(dataset_id)
        return None if dataset is None else list(dataset.get(phenotype_id, ()))

    def credible_set_members(
        self, dataset_id: int, phenotype_id: str
    ) -> list[CredibleSetMember] | None:
        """See :meth:`QtlRepository.credible_set_members`: canned sets, members
        named from the canned associations they match (an unmatched one by its
        snp id)."""
        sets = self.credible_sets(dataset_id, phenotype_id)
        if sets is None:
            return None
        by_snp = {
            a.snp_id: a
            for a in self._associations
            if a.dataset_id == dataset_id and a.snp_id is not None
        }
        out = []
        for cs in sets:
            for snp_id, pip in sorted(cs.members, key=lambda m: -m[1]):
                a = by_snp.get(snp_id)
                out.append(
                    CredibleSetMember(
                        cs.source_id,
                        cs.size,
                        cs.min_r2,
                        f"chr{a.chrom}_{a.position}_{a.ref}_{a.alt}"
                        if a
                        else f"snp{snp_id}",
                        f"rs{a.rs_id}" if a and a.rs_id is not None else None,
                        str(a.chrom) if a else "",
                        a.position if a else None,
                        (a.ref or "") if a else "",
                        (a.alt or "") if a else "",
                        pip,
                        snp_id if a else None,
                    )
                )
        return out

    def finemapped_dataset_ids(self) -> set[int]:
        """See :meth:`QtlRepository.finemapped_dataset_ids`."""
        return set(self._credible_sets)

    def variant_annotations(
        self, variants: Sequence[tuple[str, int, str, str]]
    ) -> dict[tuple[str, int, str, str], VariantAnnotation]:
        """See :meth:`QtlRepository.variant_annotations`: canned
        (``annotations``)."""
        own = getattr(self, "_annotations", {})
        return {v: own[v] for v in variants if v in own}

    def variant_annotations_at(
        self, chrom: str, position: int
    ) -> list[tuple[str, str, VariantAnnotation]]:
        """See :meth:`QtlRepository.variant_annotations_at`: canned
        (``annotations``)."""
        own = getattr(self, "_annotations", {})
        return [
            (k[2], k[3], v)
            for k, v in sorted(own.items())
            if k[0] == chrom and k[1] == position
        ]

    def variant_annotations_in(
        self, chrom: str, start: int, end: int
    ) -> dict[tuple[int, str, str], VariantAnnotation]:
        """See :meth:`QtlRepository.variant_annotations_in`: canned
        (``annotations``)."""
        own = getattr(self, "_annotations", {})
        return {
            k[1:]: v
            for k, v in own.items()
            if k[0] == chrom and start <= k[1] <= end
        }

    def gene_constraints(
        self, gene_ids: Sequence[str]
    ) -> dict[str, dict[str, Any]]:
        """See :meth:`QtlRepository.gene_constraints`: canned
        (``constraints``)."""
        own = getattr(self, "_constraints", {})
        return {g: own[g] for g in gene_ids if g in own}

    def gene_spans(self, chrom: str, start: int, end: int) -> list[GeneSpan]:
        """See :meth:`QtlRepository.gene_spans`: the canned genes, as protein
        coding."""
        return [
            GeneSpan(
                g.symbol,
                g.ensembl_id,
                "protein_coding",
                g.start,
                g.end,
                g.strand,
            )
            for g in self._genes
            if g.chrom == chrom and g.start <= end and g.end >= start
        ]

    def coloc_info(self, kind: str, dataset_id: int) -> dict[str, Any]:
        """See :meth:`QtlRepository.coloc_info`: canned (``coloc``), else a
        quantitative trait of 500 samples."""
        return dict(
            getattr(self, "_coloc", {}).get(
                (kind, dataset_id), {"sample_size": 500, "type": "quant"}
            )
        )

    def variant_mafs(
        self,
        kind: str,
        dataset_id: int,
        chrom: str,
        start: int,
        end: int,
        phenotype_id: str | None,
    ) -> dict[tuple[int, str, str], float]:
        """See :meth:`QtlRepository.variant_mafs`: canned (``mafs``), keyed
        (kind, id)."""
        own = getattr(self, "_mafs", {}).get((kind, dataset_id), {})
        return {k: v for k, v in own.items() if start <= k[0] <= end}

    def finemapped_phenotypes(
        self, dataset_id: int, phenotype_ids: Sequence[str]
    ) -> set[str]:
        """See :meth:`QtlRepository.finemapped_phenotypes`."""
        own = self._credible_sets.get(dataset_id, {})
        return {p for p in phenotype_ids if own.get(p)}

    def associations_for_rsid(
        self, rs_id: int, dataset_ids: Sequence[int], gene_id: int | None = None
    ) -> list[EqtlAssociation]:
        """See :meth:`QtlRepository.associations_for_rsid`."""
        wanted = set(dataset_ids)
        return [
            a
            for a in self._associations
            if a.rs_id == rs_id
            and a.dataset_id in wanted
            and (gene_id is None or a.gene_id == gene_id)
        ]

    def resolve_variant(self, rs_id: int) -> tuple[str, int] | None:
        """See :meth:`QtlRepository.resolve_variant`."""
        for a in self._associations:
            if a.rs_id == rs_id:
                return str(a.chrom), a.position
        return None

    def gwas_datasets(self) -> list[GwasDataset]:
        """See :meth:`QtlRepository.gwas_datasets`."""
        return list(self._gwas_datasets)

    def gwas_associations_in_region(
        self, chrom: str, start: int, end: int, dataset_id: int
    ) -> list[GwasAssociation]:
        """See :meth:`QtlRepository.gwas_associations_in_region`."""
        return [
            a
            for a in self._gwas_associations
            if a.dataset_id == dataset_id
            and str(a.chrom) == chrom
            and start <= a.position <= end
        ]

    def qtl_contexts(self) -> list[QtlContextEntry]:
        """See :meth:`QtlRepository.qtl_contexts`."""
        return list(self._qtl_contexts)


# ── Legacy: real (old locuscompare2 MySQL) ──────────────────────────────────
#
# Superseded 2026-08 by PostgresQtlRepository (connectpostgres.py), which reads
# the new, better- indexed Postgres locuscompare2 DB (which has since gained
# both a gene-annotation table and an LD-reference table too — see
# connectpostgres.py's module docstring). Commented out rather than deleted in
# case something it still doesn't cover needs a fallback, or a hybrid with the
# new repository. See docs/process/status.md's "Scope note".
#
# class LocuscompareRepository:
#     """:class:`QtlRepository` backed by the shared locuscompare2 MySQL database.
#
#     Takes a *connection factory* (a callable returning a DB-API connection) so it can be
#     unit-tested with a fake connection and used with pymysql in production.
#     """
#
#     def __init__(self, connection_factory: ConnectionFactory) -> None:
#         self._connect = connection_factory
#
#     @staticmethod
#     def _run(conn: Any, sql: str, params: Sequence[Any]) -> list[Row]:
#         cur = conn.cursor()
#         cur.execute(sql, params)
#         return list(cur.fetchall())
#
#     def _query(self, sql: str, params: Sequence[Any]) -> list[Row]:
#         conn = self._connect()
#         try:
#             return self._run(conn, sql, params)
#         finally:
#             conn.close()
#
#     def datasets(self) -> list[Dataset]:
#         rows = self._query("SELECT id, tissue, type FROM eqtl_raw", ())
#         return [Dataset(id=int(r[0]), tissue=str(r[1]), source=str(r[2])) for r in rows]
#
#     def resolve_gene(self, symbol_or_ensembl: str) -> Gene | None:
#         key = symbol_or_ensembl.strip()
#         select = f"SELECT gene_name, gene_id, chr, start, end, strand FROM {_GENCODE_TABLE} "
#         if key.upper().startswith("ENSG"):
#             core = key.split(".", 1)[0]
#             rows = self._query(select + "WHERE gene_id LIKE %s LIMIT 1", (f"{core}%",))
#         else:
#             rows = self._query(select + "WHERE gene_name = %s LIMIT 1", (key,))
#         return _row_to_gene(rows[0]) if rows else None
#
#     def eqtls_for_gene(
#         self, gene_id: int, dataset_ids: Sequence[int], limit: int = 100
#     ) -> list[EqtlAssociation]:
#         if not dataset_ids:
#             return []
#         conn = self._connect()  # one connection for the whole fan-out
#         try:
#             out: list[EqtlAssociation] = []
#             for dataset_id in dataset_ids:
#                 table = _shard_table(dataset_id)
#                 rows = self._run(
#                     conn,
#                     f"SELECT gene_id, rs_id, chrom, position, pvalue, beta, se "
#                     f"FROM {table} WHERE gene_id = %s LIMIT %s",
#                     (gene_id, limit),
#                 )
#                 out.extend(_row_to_eqtl(dataset_id, r) for r in rows)
#             return out
#         finally:
#             conn.close()
#
#     def cis_associations(self, gene_id: int, dataset_id: int) -> list[EqtlAssociation]:
#         table = _shard_table(dataset_id)
#         rows = self._query(
#             f"SELECT gene_id, rs_id, chrom, position, pvalue, beta, se "
#             f"FROM {table} WHERE gene_id = %s",
#             (gene_id,),
#         )
#         return [_row_to_eqtl(dataset_id, r) for r in rows]
#
#     def ld_r2(self, chrom: str, lead_rs_id: int, population: str) -> dict[int, float]:
#         table = _ld_table(chrom, population)
#         lead = f"rs{lead_rs_id}"
#         # LD pairs are stored one-directional, so union both directions and dedupe with MAX.
#         rows = self._query(
#             f"SELECT partner, MAX(R2) AS r2 FROM ("
#             f" SELECT SNP_B AS partner, R2 FROM {table} WHERE SNP_A = %s"
#             f" UNION ALL"
#             f" SELECT SNP_A AS partner, R2 FROM {table} WHERE SNP_B = %s"
#             f") u GROUP BY partner",
#             (lead, lead),
#         )
#         out: dict[int, float] = {}
#         for partner, r2 in rows:
#             m = _RS_PARTNER.match(str(partner))
#             if m is None or r2 is None:  # skip non-rs ids (esv/ss/…) and NULLs
#                 continue
#             out[int(m.group(1))] = max(0.0, min(1.0, float(r2)))
#         out.pop(lead_rs_id, None)  # exclude self; the caller sets the lead's own r² = 1.0
#         return out
#
#     def tissues_with_signal(
#         self, gene_id: int, p_threshold: float = 1e-5
#     ) -> list[tuple[int, str, float]]:
#         # Fan-out across dataset shards. NOTE: O(#tissues) queries — a candidate for a
#         # per-gene summary table (schema-change-coordination) if it gets hot.
#         out: list[tuple[int, str, float]] = []
#         for dataset in self.datasets():
#             table = _shard_table(dataset.id)
#             # pvalue is stored as text; `+ 0.0` forces numeric MIN (handles decimal + scientific).
#             rows = self._query(
#                 f"SELECT MIN(pvalue + 0.0) FROM {table} WHERE gene_id = %s", (gene_id,)
#             )
#             min_p = rows[0][0] if rows else None
#             if min_p is not None and float(min_p) < p_threshold:
#                 out.append((dataset.id, dataset.tissue, float(min_p)))
#         return sorted(out, key=lambda t: t[2])
#
#     def associations_in_region(
#         self, chrom: str, start: int, end: int, dataset_id: int
#     ) -> list[EqtlAssociation]:
#         table = _shard_table(dataset_id)
#         try:
#             rows = self._query(
#                 f"SELECT {_MAX_EXECUTION_TIME_HINT} gene_id, rs_id, chrom, position, pvalue, "
#                 f"beta, se FROM {table} WHERE chrom = %s AND position BETWEEN %s AND %s",
#                 (chrom, start, end),
#             )
#         except Exception as exc:  # pragma: no cover - needs a live, slow/unindexed DB
#             raise RepositoryTimeoutError(
#                 f"region query on {table} failed or timed out (see RepositoryTimeoutError)"
#             ) from exc
#         return [_row_to_eqtl(dataset_id, r) for r in rows]
#
#     def associations_for_rsid(
#         self, rs_id: int, dataset_ids: Sequence[int], gene_id: int | None = None
#     ) -> list[EqtlAssociation]:
#         if not dataset_ids:
#             return []
#         # gene_id turns this into a fast, gene_id-indexed lookup; without it, rs_id alone can
#         # full-scan an unindexed shard — hence the MAX_EXECUTION_TIME hint either way (see
#         # RepositoryTimeoutError): the client-side socket read_timeout doesn't reliably bound a
#         # slow query on this shared, NodePort-proxied DB, so the cap has to be server-side.
#         where: str
#         params: tuple[int, ...]
#         if gene_id is None:
#             where, params = "rs_id = %s", (rs_id,)
#         else:
#             where, params = "gene_id = %s AND rs_id = %s", (gene_id, rs_id)
#         conn = self._connect()  # one connection for the whole fan-out
#         try:
#             out: list[EqtlAssociation] = []
#             for dataset_id in dataset_ids:
#                 table = _shard_table(dataset_id)
#                 try:
#                     rows = self._run(
#                         conn,
#                         f"SELECT {_MAX_EXECUTION_TIME_HINT} gene_id, rs_id, chrom, position, "
#                         f"pvalue, beta, se FROM {table} WHERE {where}",
#                         params,
#                     )
#                 except Exception as exc:  # pragma: no cover - needs a live, slow/unindexed DB
#                     raise RepositoryTimeoutError(
#                         f"rsid query on {table} failed or timed out (see RepositoryTimeoutError)"
#                     ) from exc
#                 out.extend(_row_to_eqtl(dataset_id, r) for r in rows)
#             return out
#         finally:
#             conn.close()
#
#
# def pymysql_connection_factory() -> ConnectionFactory:
#     """Build a factory that opens a read-only pymysql connection from ``LOCUSCOMPARE2_DB_*``
#     settings. The password must come from the secret store / ``.env`` — never source."""
#
#     def _connect() -> Any:  # pragma: no cover - needs a live DB + network
#         import pymysql
#
#         from locusview.config import get_db_settings
#
#         settings = get_db_settings()
#         return pymysql.connect(
#             host=settings.host,
#             port=settings.port,
#             user=settings.user,
#             password=settings.password,
#             database=settings.name,
#             connect_timeout=8,
#             read_timeout=30,
#         )
#
#     return _connect
