"""``PostgresQtlRepository``: reads the new Postgres locuscompare2 DB
(superseded the old MySQL one, 2026-08 — see ``requestinfo.py``'s module
docstring and ``docs/process/status.md``).

**Schema (verified against the live DB via Adminer, 2026-08).**

- ``qtl_datasets`` — catalog: ``(id, dataset, qtl_type, population,
  description)``, e.g. ``(1, "GTEx_v10", "eQTL", "ALL")``.
- ``qtl_lists`` — one row per (dataset, context): ``(id, qtl_dataset_id,
  context, ...)``. **``qtl_lists.id`` is the shard-table number** —
  ``qtl_lists.id = 1`` means the association data lives in ``qtl_snp_1`` /
  ``qtl_snp_1_phenotype``. Not every ``qtl_lists`` row has a shard yet
  (ingestion in progress); :meth:`PostgresQtlRepository.datasets` only lists
  ones that do.
- ``qtl_contexts`` — ``(id, qtl_list_id, level_1_context, level_2_context)``,
  e.g. tissue + optional cell type. Joined to ``qtl_lists`` for the display
  label.
- ``qtl_snp_{id}`` — the association shard: ``(id, chrom, position, ref, alt,
  beta, se, pval, phenotype_key, maf)``. Indexed on ``(chrom, position)`` and
  ``(phenotype_key, pval)`` — unlike the old MySQL shards, region-mode queries
  don't need a timeout hint here.
- ``qtl_snp_{id}_phenotype`` — ``(id, phenotype_id, gene_id[, median_tpm])``.
  The optional ``median_tpm`` column is present on newer eQTL-Catalogue shards;
  older shards lack it, so Search data reads it through JSONB for both layouts.
  For **eQTL/sQTL-style** datasets ``gene_id`` is the truncated numeric Ensembl
  id (e.g. ``"287265"``), one row per (usually) several phenotypes per gene. For
  **caQTL-style** datasets (e.g. CIMA) ``gene_id`` is ``NULL`` on *every* row
  instead — phenotypes there are chromatin peaks, not genes, and
  ``phenotype_id`` is shaped ``"chr_start_end"`` (e.g.
  ``"chr1_628997_629498"``). :meth:`_is_peak_dataset` tells which mode a given
  dataset is in — peak-shaped when the catalog's ``gene_id_mode`` is empty;
  :meth:`cis_associations` branches on it (matching by ``gene_id``, or by the
  gene's start falling inside the peak's range — see its docstring).
  ``phenotype_key`` on the shard is this table's ``id``. The **caQTL** shards'
  companions were rebuilt (2026-08) with the peak coordinates as real columns —
  ``(id, phenotype_id, gene_id, chrom, start, end)``, ``chrom`` in ``"chr1"``
  form — plus an ``ix_qtl_snp_{id}_phenotype_locus`` index on ``(chrom, start,
  "end")``. Peak lookups go through :meth:`_peak_phenotypes`, which filters
  **chromosome first, then the peak range**, so they ride that index instead of
  parsing ``phenotype_id`` with ``split_part`` (unindexable — it scanned every
  peak row). **Gene-keyed types (``gene_id_mode`` set) keep the original three
  columns** and must never take that branch — they resolve phenotypes purely
  through ``gencode_v39`` -> ``gene_id``. That's why the branch is keyed on
  ``gene_id_mode`` (:meth:`_is_peak_dataset`) and not on ``gene_id`` being NULL:
  a non-caQTL dataset ingested with an empty ``gene_id`` column would otherwise
  be sent down the peak path, querying columns its table doesn't have.
- ``gencode_v39`` — the real gene-annotation table: ``(gene_id_key, gene_name,
  gene_id, chr, start, "end", strand)``, indexed on
  ``gene_id``/``gene_id_key``/``gene_name``/``(chr, start, end)``.
  ``gene_id_key`` is the bare numeric id matching the phenotype tables'
  ``gene_id`` (e.g. ``"141510"``); ``gene_id`` is versioned
  (``"ENSG00000141510.18"``) — there is no separate version-less-Ensembl-id
  column, so :meth:`resolve_gene` strips the version off ``gene_id`` itself
  (``split_part(gene_id, '.', 1)``) to also accept a bare ``"ENSG00000141510"``,
  alongside a symbol or the exact versioned id, all in one query.
  :meth:`_gene_by_key` looks a gene up by ``gene_id_key`` (used by
  :meth:`cis_associations`'s caQTL branch).
- ``variant_rsid_mapping_raw`` — ``(variant_id, chrom, pos, ref, alt, rsid)``,
  indexed on ``rsid`` *and* ``variant_id`` (``variant_id`` =
  ``"chr{chrom}_{pos}_{ref}_{alt}"``). The primary rsID lookup path (see
  :meth:`associations_for_rsid`); also joined per-row by
  :meth:`cis_associations` — confirmed index-only-scan fast at that
  (gene-bounded) scale, see its docstring for the query-shape pitfall to avoid.
- ``finemapping_lists`` — one row per QTL list with fine-mapping registered;
  results count only when ``import_complete``. ``qtl_snp_{id}_finemapping_cs``
  holds one row per credible set (``phenotype_key`` -> the phenotype companion's
  ``id``) and ``qtl_snp_{id}_finemapping`` one row per member
  (``credible_set_key``, ``snp_key`` -> the shard's ``id``, ``pip``). Both
  tables exist only for fine-mapped lists. See :meth:`credible_sets`.
- ``gwas_datasets`` -> ``gwas_lists`` -> ``gwas_snp_{id}`` — the GWAS side, same
  shard-per-id convention as the QTL tables above, but trait/population-keyed
  instead of gene-keyed: no ``_phenotype`` companion table, no gene concept at
  all. ``gwas_snp_{id}`` columns: ``(id, chrom, position, ref, alt, beta, se,
  pval, maf, manh_plot_used)``, indexed on ``(chrom, position)`` and ``pval`` —
  see :meth:`gwas_datasets` / :meth:`gwas_associations_in_region`. Unlike
  ``associations_in_region`` (QTL), ``gwas_associations_in_region`` *does*
  enrich every row with ``rs_id`` via a ``variant_rsid_mapping_raw`` join —
  confirmed live at gene/variant-mode window scale (~2 Mb, ~28k rows: ~2s) and
  still linear (not catastrophic) at 10 Mb (~147k rows: ~7s), so it's affordable
  for the fixed-size windows the multi-track plot actually uses; a user-typed
  region-mode window has no upper bound today (same pre-existing condition as
  the unenriched QTL path), so very large custom regions will be proportionally
  slower.
- ``tkg_p3v5a_ld_chr{chrom}_{population}`` (e.g. ``tkg_p3v5a_ld_chr17_EUR``) —
  the 1000G phase 3 LD reference, re-hosted here from the old MySQL DB (2026-08,
  landed after the initial schema pass — see :meth:`ld_r2`). ``(id, SNP_A,
  SNP_B, R2)``, PLINK ``--r2`` output shape: one row per variant pair with r² >=
  0.2 (PLINK's default window floor — see ``viz.py``'s ``LD_R2_FLOOR``), indexed
  on both ``SNP_A`` and ``SNP_B`` (pairs are stored once, so a lookup unions
  both directions). Table/column names are mixed-case and must be double-quoted
  in SQL.

**Per-variant ``rs_id``/``ref``/``alt``** on the QTL side are only populated by
:meth:`cis_associations` (gene-anchored, bounded — see its docstring for why
that's affordable there but not on :meth:`associations_in_region` /
:meth:`eqtls_for_gene`, which stay ``rs_id=None``, so their points can't be
LD-colored client-side either — no rsID to look up against ``ld_r2``). A
user-provided rsID (variant-mode search) still resolves anywhere, via
:meth:`associations_for_rsid`, which only needs one indexed lookup. The GWAS
side has no such restriction — :meth:`gwas_associations_in_region` always
enriches (see its docstring for the live-tested performance envelope).
"""

from __future__ import annotations

import re
from collections.abc import Iterator, Sequence
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from typing import Any

from locusview.requestinfo import (
    CHROMS,
    POPULATIONS,
    CatalogStats,
    ConnectionFactory,
    CredibleSet,
    CredibleSetMember,
    Dataset,
    EqtlAssociation,
    ExpressionValue,
    Gene,
    GeneSpan,
    GwasAssociation,
    GwasDataset,
    ManhattanSample,
    PhenotypeLead,
    PhenotypeSummary,
    QtlContextEntry,
    RegulatoryBiosample,
    RegulatoryLinkRow,
    RegulatorySet,
    RepositoryTimeoutError,
    Row,
    Transcript,
    VariantAnnotation,
    _to_float,
    _to_int,
)

# gnomAD v4.1 genetic ancestry groups, as its AF_<group> fields
_GNOMAD_GROUPS = (
    "afr",
    "ami",
    "amr",
    "asj",
    "eas",
    "fin",
    "mid",
    "nfe",
    "sas",
    "remaining",
)
_RS_PARTNER = re.compile(r"^rs(\d+)$")


def _shard_table(qtl_list_id: int) -> str:
    """Return the association-shard table name for a ``qtl_lists.id`` (safe to
    interpolate: a non-negative int, table names can't be parameterised)."""
    if (
        not isinstance(qtl_list_id, int)
        or isinstance(qtl_list_id, bool)
        or qtl_list_id < 0
    ):
        raise ValueError(
            f"qtl_list_id must be a non-negative int, got {qtl_list_id!r}"
        )
    return f"qtl_snp_{qtl_list_id}"


# QTL types mapped per gene even when an old row has no ``gene_id_mode``.
_GENE_QTL_TYPES = frozenset({"eqtl", "sqtl", "pqtl"})


def _has_peaks(qtl_type: object, gene_id_mode: object) -> bool:
    """Whether phenotypes are genomic intervals (``chr_start_end[:name]``)
    rather than genes: the rule the LocusCompare2 loader stores them by. Only
    their ``_phenotype`` companion carries chrom/start/end; a gene-keyed type
    (``gene_id_mode`` set) goes through gencode_v39 instead."""
    return (
        not gene_id_mode
        and str(qtl_type).strip().lower() not in _GENE_QTL_TYPES
    )


def _gene_key(gene_id: int) -> str:
    """The text form of a numeric gene id as stored in
    ``gencode_v39.gene_id_key`` and every phenotype table's ``gene_id``:
    zero-padded to 6 digits (``ENSG00000012048`` -> ``"012048"``; confirmed live
    on all 146 phenotype tables, 2026-09). ``str(12048)`` silently matches
    nothing, which hid every gene numbered below 100000 (e.g. BRCA1)."""
    return f"{gene_id:06d}"


def _phenotype_table(qtl_list_id: int) -> str:
    """Return the phenotype-companion table name for a ``qtl_lists.id``."""
    return f"{_shard_table(qtl_list_id)}_phenotype"


def _rs_number(rsid: Any) -> int | None:
    """``"rs12345"`` -> ``12345``; ``None`` for a variant without an rsID, which
    the mapping table stores as ``"."`` (e.g. indels registered by the
    fine-mapping import)."""
    match = _RS_PARTNER.match(str(rsid))
    return int(match.group(1)) if match else None


def _sqlstate(exc: Exception) -> str | None:
    """The SQLSTATE of a pg8000 database error, if it carries one."""
    detail = exc.args[0] if exc.args else None
    code = detail.get("C") if isinstance(detail, dict) else None
    return str(code) if code is not None else None


def _credible_set_order(source_id: str) -> tuple[int, str]:
    """Sort key of a source credible-set id by its trailing number: GTEx
    ``"2"``, eQTL Catalogue ``"ENSG00000122477_L2"``."""
    match = re.search(r"(\d+)$", source_id)
    return (int(match.group(1)) if match else 0, source_id)


def _gwas_shard_table(gwas_list_id: int) -> str:
    """Return the GWAS association-shard table name for a ``gwas_lists.id`` —
    same "id = shard number" convention as :func:`_shard_table`, on the
    ``gwas_snp_{id}`` tables instead."""
    if (
        not isinstance(gwas_list_id, int)
        or isinstance(gwas_list_id, bool)
        or gwas_list_id < 0
    ):
        raise ValueError(
            f"gwas_list_id must be a non-negative int, got {gwas_list_id!r}"
        )
    return f"gwas_snp_{gwas_list_id}"


def _ld_table(chrom: str, population: str) -> str:
    """Return the 1000G phase 3 LD table name for a chromosome +
    super-population — enum- validated against
    :data:`CHROMS`/:data:`POPULATIONS`, so interpolating it into SQL is safe (a
    table name can't be parameterised, only values can). Double-quoted: the
    table's own name has a mixed-case population suffix (``_EUR``, not ``_eur``)
    and Postgres folds unquoted identifiers to lowercase."""
    if chrom not in CHROMS:
        raise ValueError(f"unknown chromosome: {chrom!r}")
    if population not in POPULATIONS:
        raise ValueError(f"unknown population: {population!r}")
    return f'"tkg_p3v5a_ld_chr{chrom}_{population}"'


def _row_to_eqtl(dataset_id: int, row: Row) -> EqtlAssociation:
    """``row`` = ``(chrom, position, pval, beta, se, gene_id[, phenotype_id])``.
    ``rs_id`` isn't looked up per row here (see module docstring) — callers that
    need it use :meth:`associations_for_rsid`. The optional 7th column is only
    selected by :meth:`associations_in_region`'s query —
    :meth:`eqtls_for_gene`'s doesn't include it."""
    return EqtlAssociation(
        dataset_id=dataset_id,
        gene_id=_to_int(row[5]) or 0,
        rs_id=None,
        chrom=int(row[0]),
        position=int(row[1]),
        pvalue=_to_float(row[2]),
        beta=_to_float(row[3]),
        se=_to_float(row[4]),
        phenotype_id=str(row[6])
        if len(row) > 6 and row[6] is not None
        else None,
    )


def _row_to_eqtl_enriched(
    dataset_id: int, gene_id: int, phenotype_map: dict[int, str], row: Row
) -> EqtlAssociation:
    """``row`` = ``(chrom, position, pval, beta, se, ref, alt, rsid,
    phenotype_key)`` — the :meth:`PostgresQtlRepository.cis_associations` shape,
    which (unlike :func:`_row_to_eqtl`) is gene-bounded enough to afford the
    ``variant_rsid_mapping_raw`` join. ``phenotype_map`` maps each matched
    ``phenotype_key`` back to its ``phenotype_id`` (built in
    ``cis_associations``'s first step, avoiding a second join here)."""
    rsid = row[7]
    rs_id = _rs_number(rsid)
    return EqtlAssociation(
        dataset_id=dataset_id,
        gene_id=gene_id,
        rs_id=rs_id,
        chrom=int(row[0]),
        position=int(row[1]),
        pvalue=_to_float(row[2]),
        beta=_to_float(row[3]),
        se=_to_float(row[4]),
        ref=str(row[5]) if row[5] is not None else None,
        alt=str(row[6]) if row[6] is not None else None,
        phenotype_id=phenotype_map.get(row[8]),
    )


def _row_to_eqtl_phenotype(
    dataset_id: int, gene_id: int, phenotype_id: str, row: Row
) -> EqtlAssociation:
    """``row`` = ``(chrom, position, pval, beta, se, ref, alt, rsid[, id])`` —
    same enrichment shape as :func:`_row_to_eqtl_enriched`, for
    :meth:`PostgresQtlRepository.associations_for_phenotype`. No
    ``phenotype_map`` needed here (unlike that function): every row belongs to
    the one already-resolved ``phenotype_id`` the caller asked for."""
    rsid = row[7]
    rs_id = _rs_number(rsid)
    return EqtlAssociation(
        dataset_id=dataset_id,
        gene_id=gene_id,
        rs_id=rs_id,
        chrom=int(row[0]),
        position=int(row[1]),
        pvalue=_to_float(row[2]),
        beta=_to_float(row[3]),
        se=_to_float(row[4]),
        ref=str(row[5]) if row[5] is not None else None,
        alt=str(row[6]) if row[6] is not None else None,
        phenotype_id=phenotype_id,
        snp_id=_to_int(row[8]) if len(row) > 8 else None,
    )


class PostgresQtlRepository:
    """:class:`~locusview.repository.QtlRepository` backed by the new Postgres
    locuscompare2 DB.

    Takes a *connection factory* (a callable returning a DB-API connection),
    same pattern as the old (commented-out) ``LocuscompareRepository`` —
    unit-testable with a fake connection, real with
    :func:`postgres_connection_factory` / pg8000 in production.
    """

    def __init__(self, connection_factory: ConnectionFactory) -> None:
        """Store the connection factory; no connection is opened until a query
        actually runs."""
        self._connect = connection_factory

    @staticmethod
    def _run(conn: Any, sql: str, params: Sequence[Any]) -> list[Row]:
        """Execute one query on an already-open connection and return all
        rows."""
        cur = conn.cursor()
        cur.execute(sql, params)
        return list(cur.fetchall())

    @contextmanager
    def _session(self) -> Iterator[Any]:
        """One connection for one or more queries, with database timeouts
        converted to :class:`RepositoryTimeoutError`."""
        try:
            conn = self._connect()
        except (TimeoutError, OSError) as exc:
            raise RepositoryTimeoutError(
                "database connection timed out"
            ) from exc
        try:
            try:
                yield conn
            except (TimeoutError, OSError) as exc:
                # pg8000 exposes socket read failures as built-in
                # TimeoutError/OSError. Convert them to the repository boundary
                # the HTTP routes already handle; never reuse a connection whose
                # protocol stream may now be out of sync.
                raise RepositoryTimeoutError(
                    "database query timed out"
                ) from exc
            except Exception as exc:
                # PostgreSQL's statement_timeout arrives through pg8000 as a
                # database error (SQLSTATE 57014), not as a Python TimeoutError.
                if _sqlstate(exc) == "57014":
                    raise RepositoryTimeoutError(
                        "database query timed out"
                    ) from exc
                raise
        finally:
            conn.close()

    def _query(self, sql: str, params: Sequence[Any]) -> list[Row]:
        """Open a connection, run one query, close the connection — the one-shot
        path most methods use (multi-query methods use :meth:`_session`, or open
        their own connection, and call :meth:`_run` directly instead, to reuse
        it across queries)."""
        with self._session() as conn:
            return self._run(conn, sql, params)

    def catalog_stats(self) -> CatalogStats:
        """Read Home counts without scanning every multi-billion-row QTL shard.

        QTL shards are append-only COPY tables whose id sequence starts at one
        and has cache size one. A successful rebuild truncates and restarts the
        sequence. The sequence's last value therefore tracks the row count for
        these shards. This avoids a full scan of roughly 9 TB on every Home
        request.
        """
        row = self._query(
            "SELECT "
            "(SELECT count(DISTINCT nullif(trim(publication), '')) FROM "
            "qtl_lists), "
            "(SELECT count(DISTINCT level_1_context) FROM qtl_contexts "
            "WHERE nullif(trim(level_1_context), '') IS NOT NULL "
            "AND nullif(trim(level_2_context), '') IS NULL), "
            "(SELECT count(DISTINCT nullif(trim(level_2_context), '')) "
            "FROM qtl_contexts), "
            "(SELECT coalesce(sum(last_value), 0) FROM pg_sequences "
            "WHERE schemaname = 'public' "
            "AND sequencename ~ '^qtl_snp_[0-9]+_id_seq$' "
            "AND to_regclass('public.' || regexp_replace(sequencename, "
            "'_id_seq$', '')) "
            "IS NOT NULL)",
            (),
        )[0]
        return CatalogStats(
            publications=int(row[0]),
            tissues=int(row[1]),
            cell_types=int(row[2]),
            associations=int(row[3]),
        )

    def datasets(self) -> list[Dataset]:
        """The QTL dataset catalog: one row per (dataset, context) whose shard
        is ready to query. Only list qtl_lists rows whose association shard has
        actually been created — ingestion registers the
        qtl_lists/qtl_datasets/qtl_contexts rows before the shard table exists,
        so this filters out "not ready yet" datasets (e.g. CIMA in dev,
        2026-08)."""
        rows = self._query(
            "SELECT ql.id, qd.dataset, qd.qtl_type, qd.population, "
            "coalesce(qc.level_1_context, ql.context) AS level_1, "
            "qc.level_2_context, "
            "ql.source_project_id "
            "FROM qtl_lists ql "
            "JOIN qtl_datasets qd ON qd.id = ql.qtl_dataset_id "
            "LEFT JOIN qtl_contexts qc ON qc.qtl_list_id = ql.id "
            "WHERE to_regclass('qtl_snp_' || ql.id) IS NOT NULL "
            "ORDER BY ql.id",
            (),
        )
        out = []
        for r in rows:
            (
                list_id,
                dataset,
                qtl_type,
                population,
                level_1,
                level_2,
                source_project_id,
            ) = r
            # The context label is level 2 when there is one, else level 1 — NOT
            # both joined (2026-08, by request): eQTL-style rows have only a
            # tissue ("Whole_Blood"), while caQTL-style rows add a cell type
            # ("cMono_CD14") that's already the distinguishing part — level 1 is
            # the same "Whole_Blood" across many of them, so prefixing it just
            # made every label longer without adding information. NOTE: the Home
            # page's body map deliberately still matches on level 1 (via
            # QtlContextEntry.level_1, a separate query — see qtl_contexts()),
            # because a cell type like "cMono_CD14" has no anatomogram organ to
            # point at; only "Whole_Blood" does.
            tissue = str(level_2) if level_2 else str(level_1)
            out.append(
                Dataset(
                    id=int(list_id),
                    tissue=tissue,
                    source=f"{dataset}-{qtl_type}-{population}",
                    source_project_id=str(source_project_id)
                    if source_project_id is not None
                    else None,
                )
            )
        return out

    def resolve_gene(self, symbol_or_ensembl: str) -> Gene | None:
        """Resolve a gene symbol or Ensembl id (versioned or bare) against
        ``gencode_v39`` — the DB's real gene-annotation table (see module
        docstring). One query tries all three forms; whichever matches wins.
        Real chrom/start/end/strand, not derived from variant positions."""
        key = symbol_or_ensembl.strip()
        if not key:
            return None
        rows = self._query(
            'SELECT gene_id_key, gene_name, gene_id, chr, start, "end", strand '
            "FROM gencode_v39 "
            "WHERE gene_id = %s OR split_part(gene_id, '.', 1) = %s "
            "OR upper(gene_name) = upper(%s) "
            "LIMIT 1",
            (key, key, key),
        )
        if not rows:
            return None
        gene_id_key, gene_name, ensembl_id, chrom, start, end, strand = rows[0]
        return Gene(
            gene_id=int(gene_id_key),
            symbol=str(gene_name),
            ensembl_id=str(ensembl_id),
            chrom=str(chrom).removeprefix(
                "chr"
            ),  # gencode's "chr17" -> the shards' bare "17"
            start=int(start),
            end=int(end),
            strand=str(strand),
        )

    def genes_in_region(self, chrom: str, start: int, end: int) -> list[Gene]:
        """Return overlapping gene bodies, including genes crossing either
        window boundary."""
        rows = self._query(
            'SELECT gene_id_key, gene_name, gene_id, chr, start, "end", strand '
            'FROM gencode_v39 WHERE chr = %s AND start <= %s AND "end" >= %s '
            "ORDER BY start, gene_id LIMIT 1001",
            (f"chr{chrom}", end, start),
        )
        return [
            Gene(
                int(r[0]),
                str(r[1]),
                str(r[2]),
                str(r[3]).removeprefix("chr"),
                int(r[4]),
                int(r[5]),
                str(r[6]),
            )
            for r in rows
        ]

    def transcripts_in_region(
        self, chrom: str, start: int, end: int, canonical_only: bool = True
    ) -> list[Transcript]:
        """See :meth:`QtlRepository.transcripts_in_region`
        (``gencode_v39_transcripts`` and ``gencode_v39_exons``, loaded by LC2's
        scripts/load_gencode_transcripts.py)."""
        if not self._query(
            "SELECT to_regclass('gencode_v39_transcripts') IS NOT NULL", ()
        )[0][0]:
            return []
        rows = self._query(
            "SELECT t.transcript_id, coalesce(t.transcript_name, ''), "
            "t.transcript_type, "
            "coalesce(t.gene_name, ''), t.gene_id, t.start, t.\"end\", "
            "t.strand, t.cds_start, t.cds_end, "
            "t.is_canonical, t.is_mane_select, "
            'array_agg(e.start ORDER BY e.exon_number), array_agg(e."end" '
            "ORDER BY e.exon_number) "
            "FROM gencode_v39_transcripts t JOIN gencode_v39_exons e ON "
            "e.transcript_id = t.transcript_id "
            'WHERE t.chr = %s AND t.start <= %s AND t."end" >= %s'
            + (" AND t.is_canonical" if canonical_only else "")
            + " GROUP BY t.id ORDER BY t.start, t.transcript_id LIMIT 5001",
            (f"chr{chrom}", end, start),
        )
        return [
            Transcript(
                str(r[0]),
                str(r[1]),
                str(r[2]),
                str(r[3]),
                str(r[4]),
                chrom,
                int(r[5]),
                int(r[6]),
                str(r[7]),
                int(r[8]) if r[8] is not None else None,
                int(r[9]) if r[9] is not None else None,
                bool(r[10]),
                bool(r[11]),
                # exon starts and ends: one array_agg each, the same length
                tuple(
                    zip(
                        (int(x) for x in r[12]),
                        (int(x) for x in r[13]),
                        strict=True,
                    )
                ),
            )
            for r in rows
        ]

    def _gene_by_key(self, gene_id: int) -> Gene | None:
        """Look up a gene by its integer ``gene_id_key`` (e.g. ``141510``) —
        used by :meth:`cis_associations`'s caQTL-style branch to get the gene's
        genomic start."""
        rows = self._query(
            'SELECT gene_id_key, gene_name, gene_id, chr, start, "end", strand '
            "FROM gencode_v39 WHERE gene_id_key = %s LIMIT 1",
            (_gene_key(gene_id),),
        )
        if not rows:
            return None
        gene_id_key, gene_name, ensembl_id, chrom, start, end, strand = rows[0]
        return Gene(
            gene_id=int(gene_id_key),
            symbol=str(gene_name),
            ensembl_id=str(ensembl_id),
            chrom=str(chrom).removeprefix(
                "chr"
            ),  # gencode's "chr17" -> the shards' bare "17"
            start=int(start),
            end=int(end),
            strand=str(strand),
        )

    def _is_peak_dataset(self, dataset_id: int) -> bool:
        """Whether this shard's phenotypes are genomic intervals (peaks, CpGs)
        rather than genes.

        Decided by the catalog (:func:`_has_peaks`), *not* by whether
        ``gene_id`` happens to be NULL: only interval companions have
        ``chrom``/``start``/``end`` columns.
        """
        rows = self._query(
            "SELECT d.qtl_type, l.gene_id_mode FROM qtl_lists l "
            "JOIN qtl_datasets d ON d.id = l.qtl_dataset_id WHERE l.id = %s "
            "LIMIT 1",
            (dataset_id,),
        )
        return bool(rows) and _has_peaks(*rows[0])

    def _peak_phenotypes(
        self,
        dataset_id: int,
        chrom: str,
        start: int,
        end: int,
        limit: int | None = None,
        *,
        center_in_region: bool = False,
    ) -> list[Row]:
        """``(id, phenotype_id, gene_id)`` for every caQTL peak **overlapping**
        ``[start, end]``.

        Chromosome first, then the peak's range: that's exactly the ``(chrom,
        start, "end")`` index the rebuilt ``qtl_snp_{id}_phenotype`` tables
        carry (2026-08), so Postgres seeks straight to the one chromosome's
        peaks instead of reading the table. The columns replace the old
        ``split_part(phenotype_id, '_', n)`` parse of the ``chr_start_end`` peak
        ID, which no index could serve — every caQTL lookup used to scan all
        ~115k-440k peak rows.

        Overlap is the standard half-open-free test ``peak.start <= end AND
        peak.end >= start``. Gene mode passes ``start == end == gene.start``,
        which collapses to "the peak contains this gene's start" — the semantics
        :meth:`cis_associations` has always used.

        Ordered by position, not by ``phenotype_id``: the IDs are strings, so
        ordering by them sorts ``chr17_9...`` before ``chr17_10...`` and, worse,
        makes a ``LIMIT`` return an arbitrary slice of the window rather than
        its left edge.
        """
        sql = (
            "SELECT id, phenotype_id, gene_id FROM "
            f"{_phenotype_table(dataset_id)} "
            f'WHERE chrom = %s AND start <= %s AND "end" >= %s '
        )
        params: tuple[Any, ...] = (
            f"chr{chrom}",
            end,
            start,
        )  # peak chrom uses the "chr1" form
        if center_in_region:
            # Doubling the bounds preserves half-base midpoints without integer
            # truncation.
            sql += 'AND (start::bigint + "end"::bigint) BETWEEN %s AND %s '
            params += (2 * start, 2 * end)
        sql += 'ORDER BY start, "end"'
        if limit is not None:
            sql += " LIMIT %s"
            params += (limit,)
        return self._query(sql, params)

    def eqtls_for_gene(
        self, gene_id: int, dataset_ids: Sequence[int], limit: int = 100
    ) -> list[EqtlAssociation]:
        """eQTL associations for one gene across several datasets, capped at
        ``limit`` rows per dataset — the Gene page's own eQTL table (not the
        regional plot, which uses :meth:`cis_associations` instead)."""
        if not dataset_ids:
            return []
        conn = self._connect()
        try:
            out: list[EqtlAssociation] = []
            for dataset_id in dataset_ids:
                shard, pheno = (
                    _shard_table(dataset_id),
                    _phenotype_table(dataset_id),
                )
                rows = self._run(
                    conn,
                    "SELECT s.chrom, s.position, s.pval, s.beta, s.se, "
                    "p.gene_id "
                    f"FROM {shard} s JOIN {pheno} p ON p.id = s.phenotype_key "
                    f"WHERE p.gene_id = %s LIMIT %s",
                    (_gene_key(gene_id), limit),
                )
                out.extend(_row_to_eqtl(dataset_id, r) for r in rows)
            return out
        finally:
            conn.close()

    def cis_associations(
        self, gene_id: int, dataset_id: int
    ) -> list[EqtlAssociation]:
        """ALL variants tied to this gene in one QTL dataset (the regional-plot
        / multi-track set) — gene-anchored and bounded, so (unlike
        :meth:`associations_in_region` etc.) this affords enriching every row
        with ``rs_id``/``ref``/``alt``.

        Two branches, decided by :meth:`_is_peak_dataset`:

        - **caQTL** (peaks, not genes): ``phenotype_id`` is a ``chr_start_end``
          peak; match wherever this gene's start (from ``gencode_v39``, via
          :meth:`_gene_by_key`) falls inside that range, chromosome first — see
          :meth:`_peak_phenotypes`.
        - **every other QTL type** (eQTL/sQTL/pQTL/...): the gene resolved from
          ``gencode_v39`` is all that's needed — match ``phenotype.gene_id ==
          gene_id`` directly. These tables have no peak coordinates to match on.

        Both resolve matching ``phenotype_key``s *first*, then fetch shard rows
        bounded by that (small) key set via ``phenotype_key = ANY(...)`` —
        resolving a inline gene_id/position filter straight into a query that
        also joins the ~9M-row ``variant_rsid_mapping_raw`` table defeats the
        planner's row-count estimate and it picks a full seq scan/hash join
        instead of the indexed nested loop (confirmed: this literally times
        out). Keeping the two steps separate keeps every step index-backed —
        confirmed fast (~100-200ms) either way.
        """
        shard, pheno = _shard_table(dataset_id), _phenotype_table(dataset_id)
        if self._is_peak_dataset(dataset_id):
            gene = self._gene_by_key(gene_id)
            if gene is None:
                return []
            key_rows = self._peak_phenotypes(
                dataset_id, gene.chrom, gene.start, gene.start
            )
        else:
            key_rows = self._query(
                f"SELECT id, phenotype_id FROM {pheno} WHERE gene_id = %s",
                (_gene_key(gene_id),),
            )
        phenotype_map = {int(r[0]): str(r[1]) for r in key_rows}
        if not phenotype_map:
            return []

        rows = self._query(
            f"SELECT s.chrom, s.position, s.pval, s.beta, s.se, s.ref, s.alt, "
            f"COALESCE(v.rsid, vr.rsid), "
            f"s.phenotype_key "
            f"FROM {shard} s "
            f"LEFT JOIN variant_rsid_mapping_raw v "
            "ON v.variant_id = 'chr' || s.chrom || '_' || s.position || '_' "
            "|| s.ref || '_' "
            f"|| s.alt "
            f"LEFT JOIN variant_rsid_mapping_raw vr "
            "ON vr.variant_id = 'chr' || s.chrom || '_' || s.position || '_' "
            "|| s.alt || '_' "
            f"|| s.ref "
            f"WHERE s.phenotype_key = ANY(%s)",
            (list(phenotype_map.keys()),),
        )
        return [
            _row_to_eqtl_enriched(dataset_id, gene_id, phenotype_map, r)
            for r in rows
        ]

    @staticmethod
    def _row_to_gwas(dataset_id: int, row: Row) -> GwasAssociation:
        """``row`` = ``(chrom, position, pval, beta, se, ref, alt, rsid)`` —
        same ``variant_rsid_mapping_raw`` join shape as
        :func:`_row_to_eqtl_enriched`, applied unconditionally by
        :meth:`gwas_associations_in_region` (see its docstring)."""
        rsid = row[7]
        rs_id = _rs_number(rsid)
        return GwasAssociation(
            dataset_id=dataset_id,
            chrom=int(row[0]),
            position=int(row[1]),
            pvalue=_to_float(row[2]),
            beta=_to_float(row[3]),
            se=_to_float(row[4]),
            ref=str(row[5]) if row[5] is not None else None,
            alt=str(row[6]) if row[6] is not None else None,
            rs_id=rs_id,
        )

    def ld_r2(
        self, chrom: str, lead_rs_id: int, population: str
    ) -> dict[int, float]:
        """r² of every variant paired with the lead in the 1000G phase 3
        reference panel (``tkg_p3v5a_ld_chr{chrom}_{population}`` —
        population-specific, re-hosted from the old MySQL DB; see module
        docstring). Pairs are stored one-directional (``SNP_A``/``SNP_B``), so
        this unions both directions and de-dupes with ``MAX`` — confirmed fast
        (~0.2s) via the indexes on both columns."""
        try:
            table = _ld_table(chrom, population)
        except ValueError:
            return {}
        lead = f"rs{lead_rs_id}"
        rows = self._query(
            f'SELECT partner, MAX("R2") AS r2 FROM ('
            f' SELECT "SNP_B" AS partner, "R2" FROM {table} WHERE "SNP_A" = %s'
            f" UNION ALL"
            f' SELECT "SNP_A" AS partner, "R2" FROM {table} WHERE "SNP_B" = %s'
            f") u GROUP BY partner",
            (lead, lead),
        )
        out: dict[int, float] = {}
        for partner, r2 in rows:
            m = _RS_PARTNER.match(str(partner))
            if m is None or r2 is None:  # skip non-rs ids (esv/ss/…) and NULLs
                continue
            out[int(m.group(1))] = max(0.0, min(1.0, float(r2)))
        out.pop(
            lead_rs_id, None
        )  # exclude self; the caller sets the lead's own r² = 1.0
        return out

    def tissues_with_signal(
        self, gene_id: int, p_threshold: float = 1e-5
    ) -> list[tuple[int, str, float]]:
        """Which datasets have at least one significant (p < ``p_threshold``)
        eQTL for this gene, sorted by significance — one MIN(p) query per
        dataset (not currently used by any live page, kept for ad-hoc/future
        "which tissues show signal" views)."""
        out: list[tuple[int, str, float]] = []
        for dataset in self.datasets():
            shard, pheno = (
                _shard_table(dataset.id),
                _phenotype_table(dataset.id),
            )
            rows = self._query(
                f"SELECT MIN(s.pval) FROM {shard} s JOIN {pheno} p ON p.id = "
                "s.phenotype_key "
                f"WHERE p.gene_id = %s",
                (_gene_key(gene_id),),
            )
            min_p = rows[0][0] if rows else None
            if min_p is not None and float(min_p) < p_threshold:
                out.append((dataset.id, dataset.tissue, float(min_p)))
        return sorted(out, key=lambda t: t[2])

    def associations_in_region(
        self, chrom: str, start: int, end: int, dataset_id: int
    ) -> list[EqtlAssociation]:
        """All variants in one dataset within a genomic window, not anchored to
        a gene — backs region/variant-mode locus queries. Deliberately not
        rs_id-enriched (see :meth:`associations_for_phenotype`'s docstring for
        why a whole window can't afford that the way a single phenotype can)."""
        shard = _shard_table(dataset_id)
        rows = self._query(
            "SELECT s.chrom, s.position, s.pval, s.beta, s.se, p.gene_id, "
            "p.phenotype_id "
            f"FROM {shard} s JOIN {_phenotype_table(dataset_id)} p ON p.id = "
            "s.phenotype_key "
            f"WHERE s.chrom = %s AND s.position BETWEEN %s AND %s",
            (chrom, start, end),
        )
        return [_row_to_eqtl(dataset_id, r) for r in rows]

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
        """Return phenotype IDs without association values.

        Region mode sets ``anchor_only``: gene TSS (start on +, end on -), or
        peak midpoint, must lie inside the user's original, inclusive query
        interval. The default overlap rule is retained for variant-mode position
        queries.
        """
        pheno = _phenotype_table(dataset_id)
        if self._is_peak_dataset(dataset_id):
            rows: list[Row] = [
                (r[1], r[2])
                for r in self._peak_phenotypes(
                    dataset_id,
                    chrom,
                    start,
                    end,
                    limit,
                    center_in_region=anchor_only,
                )
            ]
        else:
            gene_sql = (
                "SELECT gene_id_key FROM gencode_v39 "
                'WHERE chr = %s AND start <= %s AND "end" >= %s '
            )
            gene_params: tuple[Any, ...] = (f"chr{chrom}", end, start)
            if anchor_only:
                gene_sql += (
                    "AND (CASE WHEN strand = '-' THEN \"end\" ELSE "
                    "start END) BETWEEN %s AND %s "
                )
                gene_params += (start, end)
            gene_sql += "ORDER BY start"
            gene_keys = [str(r[0]) for r in self._query(gene_sql, gene_params)]
            if not gene_keys:
                return []
            rows = self._query(
                f"SELECT phenotype_id, gene_id FROM {pheno} WHERE gene_id = "
                "ANY(%s) "
                f"ORDER BY phenotype_id LIMIT %s",
                (gene_keys, limit),
            )
        return [
            PhenotypeSummary(
                phenotype_id=str(r[0]) if r[0] is not None else None,
                gene_id=int(r[1]) if r[1] is not None else None,
                lead_position=None,
                lead_pvalue=None,
                n=0,
            )
            for r in rows
        ]

    def phenotypes_for_gene(
        self, gene: Gene, dataset_id: int
    ) -> list[PhenotypeSummary]:
        """Resolve a gene to phenotype IDs only; association values are fetched
        after selection.

        Only **caQTL** tables hold peaks: their ``chr_start_end`` phenotype IDs
        are matched when the GENCODE gene start lies inside the peak
        (:meth:`_peak_phenotypes`). Every other QTL type (eQTL/sQTL/pQTL/...)
        just matches the GENCODE gene's numeric ``gene_id_key`` against the
        phenotype table's ``gene_id``. No shard rows are touched either way.
        """
        pheno = _phenotype_table(dataset_id)
        rows: list[Row]
        if self._is_peak_dataset(dataset_id):
            # _peak_phenotypes selects (id, phenotype_id, gene_id); drop the
            # shard key here.
            peaks = self._peak_phenotypes(
                dataset_id, gene.chrom, gene.start, gene.start
            )
            rows = [(r[1], r[2]) for r in peaks]
        else:
            rows = self._query(
                f"SELECT phenotype_id, gene_id FROM {pheno} WHERE gene_id = %s "
                "ORDER BY phenotype_id",
                (_gene_key(gene.gene_id),),
            )
        return [
            PhenotypeSummary(
                phenotype_id=str(r[0]),
                gene_id=_to_int(r[1]),
                lead_position=None,
                lead_pvalue=None,
                n=0,
            )
            for r in rows
        ]

    # The two batched lookups below each answer many shards in ONE query
    # (``UNION ALL`` of one indexed branch per shard). Per-shard calls cost a
    # fresh connection each, and pg8000's pure-Python handshake holds the GIL,
    # so ~150 of them serialize to ~3-7 s no matter how many threads issue them
    # (measured live, 2026-09); one statement per batch avoids that entirely.

    def variant_hits(
        self,
        chrom: str,
        position: int,
        dataset_ids: Sequence[int],
        max_pvalue: float | None = None,
    ) -> list[EqtlAssociation]:
        """See :meth:`QtlRepository.variant_hits` — one ``(chrom, position)``
        index seek per shard, joined to its phenotype table for
        ``phenotype_id``/``gene_id``. The p-value threshold is applied in SQL: a
        well-studied variant has ~35k rows across all shards, most of them far
        from significant. Only the columns Search data shows are fetched — no
        ``se`` (always ``None`` on the returned rows)."""
        if not dataset_ids:
            return []
        p_filter = " AND s.pval < %s" if max_pvalue is not None else ""
        branches = [
            f"SELECT {int(did)}, s.chrom, s.position, s.pval, s.beta, "
            "p.gene_id, p.phenotype_id, "
            "to_jsonb(p)->>'median_tpm' "
            f"FROM {_shard_table(did)} s JOIN {_phenotype_table(did)} p ON "
            "p.id = s.phenotype_key "
            f"WHERE s.chrom = %s AND s.position = %s{p_filter}"
            for did in dataset_ids
        ]
        one: tuple[Any, ...] = (chrom, position) + (
            (max_pvalue,) if max_pvalue is not None else ()
        )
        params: tuple[Any, ...] = one * len(dataset_ids)
        rows = self._query(" UNION ALL ".join(branches), params)
        return [
            EqtlAssociation(
                dataset_id=int(r[0]),
                gene_id=_to_int(r[5]) or 0,
                rs_id=None,
                chrom=int(r[1]),
                position=int(r[2]),
                pvalue=_to_float(r[3]),
                beta=_to_float(r[4]),
                se=None,
                phenotype_id=str(r[6]) if r[6] is not None else None,
                median_tpm=_to_float(r[7]),
            )
            for r in rows
        ]

    def gwas_variant_hits(
        self,
        chrom: str,
        position: int,
        dataset_ids: Sequence[int],
        max_pvalue: float | None = None,
    ) -> list[GwasAssociation]:
        """See :meth:`QtlRepository.gwas_variant_hits` — :meth:`variant_hits`'
        GWAS twin: one ``(chrom, position)`` index seek per trait shard in a
        single ``UNION ALL``, the threshold in SQL, and only ``pval``/``beta``
        fetched. Unlike :meth:`gwas_associations_in_region` (the Data Browser's
        window lookup) there's no ``variant_rsid_mapping_raw`` join: Search data
        already knows the variant, and doesn't show ``se``/``ref``/``alt``/rsID
        per GWAS row."""
        if not dataset_ids:
            return []
        p_filter = " AND s.pval < %s" if max_pvalue is not None else ""
        branches = [
            f"SELECT {int(did)}, s.chrom, s.position, s.pval, s.beta "
            f"FROM {_gwas_shard_table(did)} s "
            f"WHERE s.chrom = %s AND s.position = %s{p_filter}"
            for did in dataset_ids
        ]
        one: tuple[Any, ...] = (chrom, position) + (
            (max_pvalue,) if max_pvalue is not None else ()
        )
        rows = self._query(" UNION ALL ".join(branches), one * len(dataset_ids))
        return [
            GwasAssociation(
                dataset_id=int(r[0]),
                chrom=int(r[1]),
                position=int(r[2]),
                pvalue=_to_float(r[3]),
                beta=_to_float(r[4]),
                se=None,
            )
            for r in rows
        ]

    def gene_phenotype_leads(
        self, gene: Gene, dataset_ids: Sequence[int]
    ) -> list[tuple[int, PhenotypeLead]]:
        """See :meth:`QtlRepository.gene_phenotype_leads`. Each shard's branch
        matches the gene's phenotypes the :meth:`phenotypes_for_gene` way
        (caQTL: the peak contains the gene start; everything else: ``gene_id``),
        then takes each phenotype's lead with a ``LATERAL ... ORDER BY pval
        LIMIT 1`` served straight from the shard's ``(phenotype_key, pval)``
        index — ~10 ms per shard (confirmed live) versus ~200 ms for a
        ``DISTINCT ON`` over every tested variant. The lead's rsID comes from
        one ``variant_rsid_mapping_raw.variant_id`` index probe per lead (either
        allele order), the same mapping :meth:`cis_associations` joins.
        """
        if not dataset_ids:
            return []
        peak_ids = {
            int(r[0])
            for r in self._query(
                "SELECT l.id, d.qtl_type, l.gene_id_mode FROM qtl_lists l "
                "JOIN qtl_datasets d ON d.id = l.qtl_dataset_id WHERE l.id = "
                "ANY(%s)",
                (list(dataset_ids),),
            )
            if _has_peaks(r[1], r[2])
        }
        branches: list[str] = []
        params: list[Any] = []
        for did in dataset_ids:
            if did in peak_ids:
                match = 'p.chrom = %s AND p.start <= %s AND p."end" >= %s'
                params += [f"chr{gene.chrom}", gene.start, gene.start]
            else:
                match = "p.gene_id = %s"
                params.append(_gene_key(gene.gene_id))
            branches.append(
                f"SELECT {int(did)}, p.phenotype_id, p.gene_id, l.chrom, "
                "l.position, l.ref, "
                f"l.alt, r.rsid, l.pval, l.beta, to_jsonb(p)->>'median_tpm' "
                f"FROM {_phenotype_table(did)} p "
                "CROSS JOIN LATERAL (SELECT s.chrom, s.position, s.ref, "
                "s.alt, s.pval, s.beta "
                f"FROM {_shard_table(did)} s "
                f"WHERE s.phenotype_key = p.id AND s.pval IS NOT NULL "
                f"ORDER BY s.pval LIMIT 1) l "
                "LEFT JOIN LATERAL (SELECT v.rsid FROM "
                "variant_rsid_mapping_raw v "
                "WHERE v.variant_id IN ('chr' || l.chrom || '_' || l.position "
                "|| '_' || l.ref "
                "|| '_' || l.alt, 'chr' || l.chrom || '_' || l.position || "
                "'_' || l.alt || '_' "
                f"|| l.ref) LIMIT 1) r ON true "
                f"WHERE {match}"
            )
        rows = self._query(" UNION ALL ".join(branches), tuple(params))
        return [
            (
                int(r[0]),
                PhenotypeLead(
                    phenotype_id=str(r[1]),
                    gene_id=_to_int(r[2]),
                    chrom=str(r[3]),
                    position=int(r[4]),
                    ref=str(r[5]) if r[5] is not None else None,
                    alt=str(r[6]) if r[6] is not None else None,
                    rs_id=_rs_number(r[7]),
                    pvalue=_to_float(r[8]),
                    beta=_to_float(r[9]),
                    median_tpm=_to_float(r[10]),
                ),
            )
            for r in rows
        ]

    def associations_for_phenotype(
        self,
        dataset_id: int,
        phenotype_id: str,
        chrom: str,
        start: int,
        end: int,
    ) -> list[EqtlAssociation]:
        """ALL variants tested for ONE phenotype (a gene's cis window, an sQTL
        splice cluster, or a caQTL peak), bounded to the displayed genomic
        window and enriched with ``rs_id``/``ref``/``alt``.

        Backs the Data Browser's region/variant-mode locus tabs' per-phenotype
        locuszoom panel. :meth:`associations_in_region` itself deliberately
        stays unenriched — a region/variant window can span 100+ phenotypes at
        once (see ``routers/locus.py``'s ``_group_by_phenotype``), and enriching
        all of them up front hits the same catastrophic- join risk
        :meth:`cis_associations`'s docstring warns about (confirmed live: a 1 Mb
        region here is 300k+ rows before any join, times out). But once the user
        checks *one* phenotype row to plot, that phenotype alone is the same
        order of magnitude as a gene's cis window (confirmed live: ~9k rows,
        ~2.4s enriched) — safe to fetch fresh here, on demand, giving
        region/variant-mode panels the same rs_id-driven LD coloring gene-mode
        panels already get from :meth:`cis_associations`."""
        pheno = _phenotype_table(dataset_id)
        shard = _shard_table(dataset_id)
        key_rows = self._query(
            f"SELECT id, gene_id FROM {pheno} WHERE phenotype_id = %s",
            (phenotype_id,),
        )
        if not key_rows:
            return []
        phenotype_key, gene_id_raw = key_rows[0]
        gene_id = _to_int(gene_id_raw) or 0
        rows = self._query(
            # Materialize the phenotype first. On large shards Postgres
            # otherwise combines the phenotype index with a region-wide bitmap
            # (millions of entries), timing out even when this phenotype has
            # only a few thousand variants.
            f"WITH phenotype_rows AS MATERIALIZED ("
            "SELECT id, chrom, position, pval, beta, se, ref, alt FROM "
            f"{shard} "
            f"WHERE phenotype_key = %s) "
            f"SELECT s.chrom, s.position, s.pval, s.beta, s.se, s.ref, s.alt, "
            f"COALESCE(v.rsid, vr.rsid), s.id "
            f"FROM phenotype_rows s "
            f"LEFT JOIN variant_rsid_mapping_raw v "
            "ON v.variant_id = 'chr' || s.chrom || '_' || s.position || '_' "
            "|| s.ref || '_' "
            f"|| s.alt "
            f"LEFT JOIN variant_rsid_mapping_raw vr "
            "ON vr.variant_id = 'chr' || s.chrom || '_' || s.position || '_' "
            "|| s.alt || '_' "
            f"|| s.ref "
            f"WHERE s.chrom = %s "
            f"AND s.position BETWEEN %s AND %s",
            (phenotype_key, chrom, start, end),
        )
        return [
            _row_to_eqtl_phenotype(dataset_id, gene_id, phenotype_id, r)
            for r in rows
        ]

    def gene_expression(self, gene: Gene) -> list[ExpressionValue]:
        """GTEx's median TPM matrix (``gene_median_tpm`` + ``gtex_tissues``),
        then every eQTL list that ``expression_dataset`` marks as having median
        TPM (one query each). Contexts with no value are left out."""
        key = _gene_key(gene.gene_id)
        out = [
            ExpressionValue(str(r[0]), str(r[1]), float(r[2]))
            for r in self._query(
                "SELECT t.dataset_version, t.tissue_name, r.value FROM "
                "gene_median_tpm g "
                "JOIN gene_median_tpm_tissue_relation r ON r.tpm_id = g.id "
                "JOIN gtex_tissues t ON t.id = r.tissue_id WHERE g.gene_id_key "
                "= %s "
                "ORDER BY t.dataset_version, t.tissue_name",
                (key,),
            )
            if r[2] is not None
        ]
        # Which eQTL lists record median TPM comes from LocusCompare2's
        # expression_dataset table, kept up to date by the QTL importer
        # (scripts/update_expression_datasets.py fills it for older lists). Read
        # per request: it is tiny, and new imports then show without a restart.
        tpm_lists = (
            [
                int(r[0])
                for r in self._query(
                    "SELECT e.qtl_list_id FROM expression_dataset e "
                    "JOIN qtl_lists l ON l.id = e.qtl_list_id "
                    "JOIN qtl_datasets d ON d.id = l.qtl_dataset_id "
                    "WHERE e.has_tpm AND d.qtl_type = 'eQTL' AND "
                    "l.import_complete "
                    "ORDER BY e.qtl_list_id",
                    (),
                )
            ]
            if self._query(
                "SELECT to_regclass('expression_dataset') IS NOT NULL", ()
            )[0][0]
            else []
        )
        if tpm_lists:
            sql = " UNION ALL ".join(
                f"SELECT {i}, max(median_tpm::double precision) FROM "
                f"{_phenotype_table(i)} "
                "WHERE gene_id = %s"
                for i in tpm_lists
            )
            by_id = {d.id: d for d in self.datasets()}
            for list_id, value in self._query(
                sql, tuple(key for _ in tpm_lists)
            ):
                d = by_id.get(int(list_id))
                if value is None or d is None:
                    continue
                name = d.catalog_parts[0]
                project = (
                    d.source_project_id if d.source_project_id != name else None
                )
                out.append(
                    ExpressionValue(name, d.tissue, float(value), project)
                )
        return out

    def gwas_manhattan_sample(
        self,
        dataset_id: int,
        tiers: tuple[tuple[float, float], ...],
        seed: float,
    ) -> ManhattanSample:
        """One pass over the table keeping, per p-value band, a random share of
        its rows (``random()`` after ``setseed``, so a seed repeats the draw on
        the same table). It may take minutes on a cold, very large table: the
        usual time limits are lifted for it."""
        table = _gwas_shard_table(dataset_id)
        with self._session() as conn:
            sock = getattr(
                conn, "_usock", None
            )  # the client socket timeout would drop the scan
            if sock is not None:
                sock.settimeout(1900)
            conn.run(
                "SET statement_timeout = '1800s'"
            )  # no result rows: not through _run
            conn.run(
                "SET max_parallel_workers_per_gather = 0"
            )  # one scan: the seed repeats
            self._run(conn, "SELECT setseed(%s)", (seed,))
            # Bands are tested in order, so each row is drawn only against its
            # own band's share.
            case = " ".join(
                f"WHEN pval < {float(b)!r} THEN {float(sh)!r}"
                for b, sh in tiers
            )
            rows = self._run(
                conn,
                f"SELECT chrom, position, pval, ref, alt FROM {table} "
                f"WHERE pval >= 0 AND pval <= 1 AND random() < (CASE {case} "
                "ELSE 0 END)",
                (),
            )
        return ManhattanSample(
            tiers,
            [
                (
                    str(r[0]),
                    int(r[1]),
                    float(r[2]),
                    f"chr{r[0]}_{r[1]}_{r[3]}_{r[4]}"
                    if r[3] and r[4]
                    else None,
                )
                for r in rows
            ],
        )

    def gwas_pvalue_histogram(
        self, dataset_id: int, resolution: int
    ) -> list[tuple[int, int]]:
        """One aggregate over the whole table (only the occupied bins travel);
        the usual time limits are lifted for it, as for
        :meth:`gwas_manhattan_sample`."""
        table = _gwas_shard_table(dataset_id)
        with self._session() as conn:
            sock = getattr(conn, "_usock", None)
            if sock is not None:
                sock.settimeout(1900)
            conn.run("SET statement_timeout = '1800s'")
            low = self._run(
                conn, f"SELECT min(pval) FROM {table} WHERE pval > 0", ()
            )[0][0]
            rows = self._run(
                conn,
                "SELECT floor(-ln(greatest(pval, %s)) / ln(10) * "
                f"{int(resolution)})::int AS b, "
                f"count(*) FROM {table} WHERE pval >= 0 AND pval <= 1 GROUP BY "
                "1 ORDER BY 1",
                (float(low) if low else 1.0,),
            )
        return [(int(r[0]), int(r[1])) for r in rows]

    def regulatory_sets(self) -> list[RegulatorySet]:
        """LocusCompare2's ``regulatory_sources`` rows marked complete (none
        before it exists)."""
        if not self._query(
            "SELECT to_regclass('regulatory_sources') IS NOT NULL", ()
        )[0][0]:
            return []
        rows = self._query(
            "SELECT id, source, kind, coalesce(assay, ''), biosample, "
            "accession, "
            "coalesce(score_name, ''), coalesce(version, ''), coalesce(url, "
            "''), biosample_id, "
            "coalesce(target, ''), coalesce(file_path, ''), coalesce(producer, "
            "''), "
            "coalesce(project, ''), coalesce(distributor, ''), "
            "coalesce(experiment, ''), "
            "coalesce(sample, ''), coalesce(life_stage, '') "
            "FROM regulatory_sources WHERE import_complete "
            "ORDER BY source, biosample",
            (),
        )
        return [
            RegulatorySet(
                int(r[0]),
                *(str(v) for v in r[1:9]),
                biosample_id=int(r[9]) if r[9] is not None else None,
                target=str(r[10]),
                file_path=str(r[11]),
                producer=str(r[12]),
                project=str(r[13]),
                distributor=str(r[14]),
                experiment=str(r[15]),
                sample=str(r[16]),
                life_stage=str(r[17]),
            )
            for r in rows
        ]

    def regulatory_biosamples(self) -> list[RegulatoryBiosample]:
        """Biosamples with their complete data sets counted by data type (a
        ChIP-seq set by its target, a signal by its assay, other sets by their
        source)."""
        if not self._query(
            "SELECT to_regclass('regulatory_biosamples') IS NOT NULL", ()
        )[0][0]:
            return []
        rows = self._query(
            "SELECT b.id, b.term_id, b.term_name, coalesce(b.classification, "
            "''), "
            "coalesce(b.organ_slims, ''), coalesce(b.system_slims, ''), "
            "coalesce(b.color, ''), "
            "CASE WHEN s.kind = 'signal' THEN coalesce(nullif(s.target, ''), "
            "s.assay) "
            "ELSE s.source END, count(*) FROM regulatory_biosamples b "
            "JOIN regulatory_sources s ON s.biosample_id = b.id "
            "WHERE s.import_complete GROUP BY 1, 2, 3, 4, 5, 6, 7, 8 ORDER BY "
            "b.term_name",
            (),
        )
        out: dict[int, RegulatoryBiosample] = {}
        for bid, term_id, name, cls, organ, system, color, what, n in rows:
            b = out.get(int(bid)) or RegulatoryBiosample(
                int(bid),
                str(term_id),
                str(name),
                str(cls),
                str(organ),
                str(system),
                color=str(color),
            )
            out[int(bid)] = RegulatoryBiosample(
                b.id,
                b.term_id,
                b.name,
                b.classification,
                b.organ_slims,
                b.system_slims,
                (*b.datasets, (str(what), int(n))),
                color=b.color,
            )
        return list(out.values())

    def signal_bins(
        self,
        set_id: int,
        chrom: str,
        start: int,
        end: int,
        bins: int,
        stat: str = "max",
    ) -> list[float | None]:
        """Reads the registered bigWig (see :mod:`locusview.explore.bigwig`)."""
        from locusview.explore.bigwig import read_bins

        rows = self._query(
            "SELECT file_path FROM regulatory_sources WHERE id = %s AND kind = "
            "'signal' "
            "AND import_complete",
            (set_id,),
        )
        if not rows or not rows[0][0]:
            return [None] * bins
        return read_bins(str(rows[0][0]), chrom, start, end, bins, stat)

    def segments(
        self, set_id: int, chrom: str, start: int, end: int
    ) -> list[tuple[int, int, str, str]]:
        """Reads the registered bigBed (see :mod:`locusview.explore.bigwig`)."""
        from locusview.explore.bigwig import read_segments

        rows = self._query(
            "SELECT file_path FROM regulatory_sources WHERE id = %s AND kind = "
            "'segments' "
            "AND import_complete",
            (set_id,),
        )
        if not rows or not rows[0][0]:
            return []
        return read_segments(str(rows[0][0]), chrom, start, end)

    # A set's rows are in one table per download source, each row a row of the
    # original file; ``regulatory_sources.data_view`` names the view giving them
    # in one layout (LC2's scripts/load_regulatory_tables.py). Only names of
    # that form are put into a query.
    _VIEW = re.compile(r"^regulatory_[a-z0-9_]+_(links|elements|tested)$")

    def _view(self, set_id: int) -> str | None:
        rows = self._query(
            "SELECT data_view FROM regulatory_sources WHERE id = %s", (set_id,)
        )
        view = str(rows[0][0] or "") if rows else ""
        return view if self._VIEW.match(view) else None

    def regulatory_elements(
        self, set_id: int, chrom: str, start: int, end: int
    ) -> list[tuple[int, int, str, str]]:
        """Elements overlapping [start, end) (half-open), through the
        (source_id, chrom, start) index: elements are short, so one overlapping
        the window starts at most 10 kb before it."""
        view = self._view(set_id)
        if view is None:
            return []
        rows = self._query(
            f'SELECT start, "end", element_id, element_class FROM {view} '
            "WHERE source_id = %s AND chrom = %s AND start >= %s AND start < "
            '%s AND "end" > %s '
            "ORDER BY start",
            (set_id, chrom, max(0, start - 10_000), end, start),
        )
        return [
            (int(r[0]), int(r[1]), str(r[2] or ""), str(r[3] or ""))
            for r in rows
        ]

    # Links with either end in the window, through the two end indexes (an end
    # starts at most 1 Mb before the window: ends are at most a few hundred kb,
    # a gene's TSS 1 bp).
    _LINKS_IN_WINDOW = (
        "WHERE source_id = %s AND chrom = %s AND ("
        # an end overlaps the window [start, end) (half-open)
        " (start1 >= %s AND start1 < %s AND end1 > %s)"
        " OR (start2 >= %s AND start2 < %s AND end2 > %s))"
    )

    @staticmethod
    def _window_params(
        set_id: int, chrom: str, start: int, end: int
    ) -> tuple[Any, ...]:
        lo = max(0, start - 1_000_000)
        return (set_id, chrom, lo, end, start, lo, end, start)

    def regulatory_links(
        self,
        set_id: int,
        chrom: str,
        start: int,
        end: int,
        limit: int,
        min_score: float | None = None,
    ) -> list[RegulatoryLinkRow]:
        """See :meth:`QtlRepository.regulatory_links`."""
        view = self._view(set_id)
        if view is None:
            return []
        floor = "" if min_score is None else " AND score >= %s"
        rows = self._query(
            "SELECT start1, end1, start2, end2, gene_symbol, score FROM "
            f"{view} "
            + self._LINKS_IN_WINDOW
            + floor
            + " ORDER BY score DESC NULLS LAST LIMIT %s",
            (
                *self._window_params(set_id, chrom, start, end),
                *(() if min_score is None else (float(min_score),)),
                int(limit),
            ),
        )
        return [
            RegulatoryLinkRow(
                int(r[0]),
                int(r[1]),
                int(r[2]),
                int(r[3]),
                str(r[4]) if r[4] else None,
                float(r[5]) if r[5] is not None else None,
            )
            for r in rows
        ]

    def regulatory_link_counts(
        self,
        set_id: int,
        chrom: str,
        start: int,
        end: int,
        min_score: float | None = None,
    ) -> tuple[int, int]:
        """See :meth:`QtlRepository.regulatory_link_counts`."""
        view = self._view(set_id)
        if view is None:
            return 0, 0
        passing = (
            "count(*)"
            if min_score is None
            else "count(*) FILTER (WHERE score >= %s)"
        )
        row = self._query(
            f"SELECT count(*), {passing} FROM {view} " + self._LINKS_IN_WINDOW,
            (
                *(() if min_score is None else (float(min_score),)),
                *self._window_params(set_id, chrom, start, end),
            ),
        )[0]
        return int(row[0]), int(row[1])

    # Queries over many sets at once (the external API): one query per view,
    # with ``source_id = ANY(...)`` on the (source_id, chrom, start) indexes. An
    # end overlapping a position starts at most the view's longest end before it
    # (``regulatory_view_stats``, written by LC2's
    # scripts/load_regulatory_tables.py; 1 Mb when it is missing), so that is
    # how far back the index range reaches.
    _FALLBACK_LOOKBACK = 1_000_000

    def _lookback(self) -> dict[str, int]:
        cached = getattr(self, "_lookback_cache", None)
        if cached is not None:
            return cached
        if not self._query(
            "SELECT to_regclass('regulatory_view_stats') IS NOT NULL", ()
        )[0][0]:
            return {}
        rows = self._query(
            "SELECT view, max_end_bp FROM regulatory_view_stats", ()
        )
        stats = {str(r[0]): int(r[1]) for r in rows}
        self._lookback_cache = stats
        return stats

    def _views_of(
        self, set_ids: Sequence[int], suffixes: tuple[str, ...]
    ) -> dict[str, list[int]]:
        rows = self._query(
            "SELECT data_view, array_agg(id) FROM regulatory_sources WHERE id "
            "= ANY(%s) "
            "AND import_complete GROUP BY 1",
            (list(set_ids),),
        )
        return {
            str(v): [int(i) for i in ids]
            for v, ids in rows
            if v and self._VIEW.match(str(v)) and str(v).endswith(suffixes)
        }

    def regulatory_links_at(
        self,
        set_ids: Sequence[int],
        chrom: str,
        start: int,
        end: int,
        gene_symbol: str | None = None,
        limit: int = 10_000,
    ) -> list[tuple[int, RegulatoryLinkRow]]:
        """See :meth:`QtlRepository.regulatory_links_at`."""
        lookback = self._lookback()

        def links_in_view(
            view: str, ids: list[int]
        ) -> list[tuple[int, RegulatoryLinkRow]]:
            lo = max(0, start - lookback.get(view, self._FALLBACK_LOOKBACK))
            gene = (
                "" if not gene_symbol else " AND upper(gene_symbol) = upper(%s)"
            )
            rows = self._query(
                "SELECT source_id, start1, end1, start2, end2, gene_symbol, "
                f"score FROM {view} "
                "WHERE source_id = ANY(%s) AND chrom = %s AND ("
                " (start1 >= %s AND start1 < %s AND end1 > %s)"
                " OR (start2 >= %s AND start2 < %s AND end2 > %s))"
                + gene
                + " ORDER BY score DESC NULLS LAST LIMIT %s",
                (
                    ids,
                    chrom,
                    lo,
                    end,
                    start,
                    lo,
                    end,
                    start,
                    *((gene_symbol,) if gene_symbol else ()),
                    int(limit),
                ),
            )
            return [
                (
                    int(r[0]),
                    RegulatoryLinkRow(
                        int(r[1]),
                        int(r[2]),
                        int(r[3]),
                        int(r[4]),
                        str(r[5]) if r[5] else None,
                        float(r[6]) if r[6] is not None else None,
                    ),
                )
                for r in rows
            ]

        views = self._views_of(set_ids, ("_links",))
        with ThreadPoolExecutor(max_workers=6) as pool:
            parts = list(pool.map(lambda kv: links_in_view(*kv), views.items()))
        return [x for part in parts for x in part]

    def regulatory_elements_at(
        self, set_ids: Sequence[int], chrom: str, start: int, end: int
    ) -> list[tuple[int, int, int, str, str]]:
        """See :meth:`QtlRepository.regulatory_elements_at`."""
        lookback = self._lookback()

        def elements_in_view(
            view: str, ids: list[int]
        ) -> list[tuple[int, int, int, str, str]]:
            lo = max(0, start - lookback.get(view, self._FALLBACK_LOOKBACK))
            rows = self._query(
                'SELECT source_id, start, "end", element_id, element_class '
                f"FROM {view} "
                "WHERE source_id = ANY(%s) AND chrom = %s "
                'AND start >= %s AND start < %s AND "end" > %s ORDER BY '
                "source_id, start",
                (ids, chrom, lo, end, start),
            )
            return [
                (
                    int(r[0]),
                    int(r[1]),
                    int(r[2]),
                    str(r[3] or ""),
                    str(r[4] or ""),
                )
                for r in rows
            ]

        views = self._views_of(set_ids, ("_elements", "_tested"))
        with ThreadPoolExecutor(max_workers=6) as pool:
            parts = list(
                pool.map(lambda kv: elements_in_view(*kv), views.items())
            )
        return [x for part in parts for x in part]

    def gwas_row_version(self, dataset_id: int) -> int:
        """The table's id sequence: a rewrite restarts it, so the value
        changes."""
        rows = self._query(
            "SELECT last_value FROM pg_sequences WHERE sequencename = %s",
            (f"{_gwas_shard_table(dataset_id)}_id_seq",),
        )
        return int(rows[0][0] or 0) if rows else 0

    def rsids_for_variants(self, variant_ids: Sequence[str]) -> dict[str, int]:
        """Looked up in ``variant_rsid_mapping_raw`` (either allele order)."""
        wanted: dict[str, str] = {}
        for v in variant_ids:
            parts = v.split("_")
            if len(parts) == 4:
                wanted[v] = v
                wanted["_".join((parts[0], parts[1], parts[3], parts[2]))] = v
        if not wanted:
            return {}
        rows = self._query(
            "SELECT variant_id, rsid FROM variant_rsid_mapping_raw WHERE "
            "variant_id = ANY(%s)",
            (list(wanted),),
        )
        out: dict[str, int] = {}
        for variant_id, rsid in rows:
            m = _RS_PARTNER.match(str(rsid))
            if m and wanted[variant_id] not in out:
                out[wanted[variant_id]] = int(m.group(1))
        return out

    def credible_sets(
        self, dataset_id: int, phenotype_id: str
    ) -> list[CredibleSet] | None:
        """See :meth:`QtlRepository.credible_sets`.

        ``finemapping_lists.import_complete`` decides whether results may be
        shown — the member tables only exist for fine-mapped lists, and hold
        partial data until it is true. Members are then read by index alone: the
        unique ``phenotype_id``, the credible-set table's unique
        ``(phenotype_key, source_cs_id)``, and the member table's primary key,
        which starts with ``credible_set_key``. ``snp_key`` is the association
        shard's own ``id``, so members need no variant table; it is NULL for
        members that shard doesn't carry (indels). Only each set's top member is
        looked up there, for its position (it may be such an indel): the
        ``CASE`` makes that one primary-key probe per set instead of one per
        member.
        """
        shard = _shard_table(dataset_id)
        with self._session() as conn:
            try:
                status = self._run(
                    conn,
                    "SELECT import_complete FROM finemapping_lists WHERE "
                    "qtl_list_id = %s",
                    (dataset_id,),
                )
                if not status or not status[0][0]:
                    return None
                rows = self._run(
                    conn,
                    f"WITH members AS MATERIALIZED ("
                    "SELECT c.source_cs_id, c.cs_size, c.cs_min_r2, "
                    "m.snp_key, m.pip, "
                    f"m.variant_key, row_number() OVER "
                    "(PARTITION BY c.id ORDER BY m.pip DESC, m.variant_key) "
                    "AS rank "
                    f"FROM {_phenotype_table(dataset_id)} p "
                    f"JOIN {shard}_finemapping_cs c ON c.phenotype_key = p.id "
                    f"JOIN {shard}_finemapping m ON m.credible_set_key = c.id "
                    f"WHERE p.phenotype_id = %s) "
                    "SELECT m.source_cs_id, m.cs_size, m.cs_min_r2, "
                    "m.snp_key, m.pip, v.pos "
                    f"FROM members m LEFT JOIN variant_rsid_mapping_raw v "
                    f"ON v.id = CASE WHEN m.rank = 1 THEN m.variant_key END "
                    f"ORDER BY m.pip DESC, m.rank",
                    (phenotype_id,),
                )
            except Exception as exc:
                if (
                    _sqlstate(exc) == "42P01"
                ):  # undefined_table: no fine-mapping schema here
                    return None
                raise
        sets: dict[
            str, tuple[int, float | None, list[tuple[int | None, float]]]
        ] = {}
        tops: dict[str, int | None] = {}
        for source_id, size, min_r2, snp_key, pip, top_position in rows:
            entry = sets.setdefault(
                str(source_id), (int(size), _to_float(min_r2), [])
            )
            entry[2].append((_to_int(snp_key), float(pip)))
            if top_position is not None:
                tops[str(source_id)] = _to_int(top_position)
        return [
            CredibleSet(
                source_id,
                *sets[source_id][:2],
                tuple(sets[source_id][2]),
                tops.get(source_id),
            )
            for source_id in sorted(sets, key=_credible_set_order)
        ]

    def credible_set_members(
        self, dataset_id: int, phenotype_id: str
    ) -> list[CredibleSetMember] | None:
        """See :meth:`QtlRepository.credible_set_members`. As
        :meth:`credible_sets`, but every member's variant is read from
        ``variant_rsid_mapping_raw`` (one primary-key probe each)."""
        shard = _shard_table(dataset_id)
        with self._session() as conn:
            try:
                status = self._run(
                    conn,
                    "SELECT import_complete FROM finemapping_lists WHERE "
                    "qtl_list_id = %s",
                    (dataset_id,),
                )
                if not status or not status[0][0]:
                    return None
                rows = self._run(
                    conn,
                    "SELECT c.source_cs_id, c.cs_size, c.cs_min_r2, "
                    "m.snp_key, m.pip, "
                    f"v.variant_id, v.rsid, v.chrom, v.pos, v.ref, v.alt "
                    f"FROM {_phenotype_table(dataset_id)} p "
                    f"JOIN {shard}_finemapping_cs c ON c.phenotype_key = p.id "
                    f"JOIN {shard}_finemapping m ON m.credible_set_key = c.id "
                    "LEFT JOIN variant_rsid_mapping_raw v ON v.id = "
                    "m.variant_key "
                    "WHERE p.phenotype_id = %s ORDER BY m.pip DESC, "
                    "m.variant_key",
                    (phenotype_id,),
                )
            except Exception as exc:
                if (
                    _sqlstate(exc) == "42P01"
                ):  # undefined_table: no fine-mapping schema here
                    return None
                raise
        members = [
            CredibleSetMember(
                str(r[0]),
                int(r[1]),
                _to_float(r[2]),
                str(r[5] or ""),
                str(r[6])
                if r[6] and r[6] != "."
                else None,  # "." : no rsID (an indel)
                str(r[7] or "").removeprefix("chr"),
                _to_int(r[8]),
                str(r[9] or ""),
                str(r[10] or ""),
                float(r[4]),
                _to_int(r[3]),
            )
            for r in rows
        ]
        ids = sorted({m.source_id for m in members}, key=_credible_set_order)
        order = {s: i for i, s in enumerate(ids)}
        return sorted(members, key=lambda m: (order[m.source_id], -m.pip))

    # The annotation columns of both tables (e: Ensembl VEP 105, g: gnomAD
    # v4.1 genomes), read by _annotation_of
    _ANNOTATION_COLUMNS = (
        "e.most_severe, e.category, e.impact, e.consequences, "
        "e.clinical_significance, g.id IS NOT NULL, g.filter, g.af, g.grpmax, "
        "g.af_grpmax, g.cadd_phred, g.spliceai_ds_max, g.revel_max, "
        "g.pangolin_largest_ds, g.lof, "
        "g.lof_genes, g.lof_mane, g.lof_filter, g.lof_flags, "
        + ", ".join(f"g.af_{grp}" for grp in _GNOMAD_GROUPS)
    )

    @staticmethod
    def _annotation_of(r: Sequence[Any]) -> VariantAnnotation:
        groups = tuple(
            (grp, _to_float(v))
            for grp, v in zip(_GNOMAD_GROUPS, r[19:], strict=True)
        )
        return VariantAnnotation(
            most_severe=r[0],
            category=r[1],
            impact=r[2],
            consequences=r[3],
            clinical_significance=r[4],
            in_gnomad=bool(r[5]),
            gnomad_filter=r[6],
            gnomad_af=_to_float(r[7]),
            gnomad_grpmax=r[8],
            gnomad_af_grpmax=_to_float(r[9]),
            gnomad_af_groups=groups if r[5] else None,
            cadd_phred=_to_float(r[10]),
            spliceai_ds_max=_to_float(r[11]),
            revel_max=_to_float(r[12]),
            pangolin_largest_ds=_to_float(r[13]),
            lof=r[14],
            lof_genes=r[15],
            lof_mane=r[16],
            lof_filter=r[17],
            lof_flags=r[18],
        )

    def variant_annotations(
        self, variants: Sequence[tuple[str, int, str, str]]
    ) -> dict[tuple[str, int, str, str], VariantAnnotation]:
        """See :meth:`QtlRepository.variant_annotations`: one query, the
        variants as arrays joined to both tables on their unique (chrom, pos,
        ref, alt) keys. No annotation tables (an older database): none."""
        keys = list(dict.fromkeys(variants))
        if not keys:
            return {}
        try:
            rows = self._query(
                "SELECT k.chrom, k.pos, k.ref, k.alt, "
                f"{self._ANNOTATION_COLUMNS} "
                "FROM unnest(%s::text[], %s::bigint[], %s::text[], %s::text[]) "
                "AS k(chrom, pos, ref, alt) "
                "LEFT JOIN variant_annotation_ensembl_vep105 e ON "
                "e.chrom = k.chrom AND e.pos = k.pos AND e.ref = k.ref "
                "AND e.alt = k.alt "
                "LEFT JOIN variant_annotation_gnomad_v4_1_genomes g ON "
                "g.chrom = k.chrom AND g.pos = k.pos AND g.ref = k.ref "
                "AND g.alt = k.alt "
                "WHERE e.id IS NOT NULL OR g.id IS NOT NULL",
                (
                    [k[0] for k in keys],
                    [k[1] for k in keys],
                    [k[2] for k in keys],
                    [k[3] for k in keys],
                ),
            )
        except Exception as exc:
            if _sqlstate(exc) == "42P01":  # undefined_table
                return {}
            raise
        return {
            (str(r[0]), int(r[1]), str(r[2]), str(r[3])): self._annotation_of(
                r[4:]
            )
            for r in rows
        }

    def variant_annotations_at(
        self, chrom: str, position: int
    ) -> list[tuple[str, str, VariantAnnotation]]:
        """See :meth:`QtlRepository.variant_annotations_at`: both tables at the
        position, joined on their alleles."""
        try:
            rows = self._query(
                "SELECT coalesce(e.ref, g.ref), coalesce(e.alt, g.alt), "
                f"{self._ANNOTATION_COLUMNS} "
                "FROM (SELECT * FROM variant_annotation_ensembl_vep105 "
                "WHERE chrom = %s AND pos = %s) e "
                "FULL JOIN (SELECT * FROM "
                "variant_annotation_gnomad_v4_1_genomes "
                "WHERE chrom = %s AND pos = %s) g "
                "ON g.ref = e.ref AND g.alt = e.alt "
                "ORDER BY 1, 2",
                (chrom, position, chrom, position),
            )
        except Exception as exc:
            if _sqlstate(exc) == "42P01":  # undefined_table
                return []
            raise
        return [
            (str(r[0]), str(r[1]), self._annotation_of(r[2:])) for r in rows
        ]

    def variant_annotations_in(
        self, chrom: str, start: int, end: int
    ) -> dict[tuple[int, str, str], VariantAnnotation]:
        """See :meth:`QtlRepository.variant_annotations_in`: both tables over
        the range (their (chrom, pos, ref, alt) indexes), joined on the
        variant."""
        try:
            rows = self._query(
                "SELECT coalesce(e.pos, g.pos), coalesce(e.ref, g.ref), "
                f"coalesce(e.alt, g.alt), {self._ANNOTATION_COLUMNS} "
                "FROM (SELECT * FROM variant_annotation_ensembl_vep105 "
                "WHERE chrom = %s AND pos BETWEEN %s AND %s) e "
                "FULL JOIN (SELECT * FROM "
                "variant_annotation_gnomad_v4_1_genomes "
                "WHERE chrom = %s AND pos BETWEEN %s AND %s) g "
                "ON g.pos = e.pos AND g.ref = e.ref AND g.alt = e.alt",
                (chrom, start, end, chrom, start, end),
            )
        except Exception as exc:
            if _sqlstate(exc) == "42P01":  # undefined_table
                return {}
            raise
        return {
            (int(r[0]), str(r[1]), str(r[2])): self._annotation_of(r[3:])
            for r in rows
        }

    def gene_constraints(
        self, gene_ids: Sequence[str]
    ) -> dict[str, dict[str, Any]]:
        """See :meth:`QtlRepository.gene_constraints`
        (``gene_constraint_gnomad_v4_1``, loaded by LC2's
        scripts/load_gnomad_constraint.py). No table: none."""
        ids = sorted(set(gene_ids))
        if not ids:
            return {}
        try:
            rows = self._query(
                "SELECT gene_id, pli, loeuf, loeuf_decile, constraint_flags "
                "FROM gene_constraint_gnomad_v4_1 WHERE gene_id = ANY(%s)",
                (ids,),
            )
        except Exception as exc:
            if _sqlstate(exc) == "42P01":  # undefined_table
                return {}
            raise
        return {
            str(r[0]): {
                "pli": _to_float(r[1]),
                "loeuf": _to_float(r[2]),
                "loeuf_decile": _to_int(r[3]),
                "flags": r[4],
            }
            for r in rows
        }

    def gene_spans(self, chrom: str, start: int, end: int) -> list[GeneSpan]:
        """See :meth:`QtlRepository.gene_spans`: each gene's span over its
        transcripts in ``gencode_v39_transcripts`` (every GENCODE 39 gene, the
        transcripts Ensembl 105's consequences use; ``gencode_v39`` lacks some
        of them)."""
        rows = self._query(
            'SELECT gene_name, gene_id, gene_type, min(start), max("end"), '
            "min(strand) FROM gencode_v39_transcripts WHERE chr = %s AND "
            'start <= %s AND "end" >= %s '
            "GROUP BY gene_id, gene_name, gene_type",
            (f"chr{chrom}", end, start),
        )
        return [
            GeneSpan(
                str(r[0]), str(r[1]), str(r[2]), int(r[3]), int(r[4]), str(r[5])
            )
            for r in rows
        ]

    def coloc_info(self, kind: str, dataset_id: int) -> dict[str, Any]:
        """See :meth:`QtlRepository.coloc_info`: ``qtl_lists.sample_size`` (QTL
        traits are quantitative), or ``gwas_lists`` type, sample size and case /
        control counts."""
        if kind == "gwas":
            rows = self._query(
                "SELECT sample_size, type, n_case, n_control FROM gwas_lists "
                "WHERE id = %s",
                (dataset_id,),
            )
            if not rows:
                return {}
            size, kind_text, n_case, n_control = rows[0]
            trait = str(kind_text or "").strip().lower()
            return {
                "sample_size": _to_int(size),
                "type": "cc"
                if trait in ("cc", "case-control", "case_control", "binary")
                else "quant"
                if trait in ("quant", "quantitative", "continuous")
                else None,
                "n_case": _to_int(n_case),
                "n_control": _to_int(n_control),
            }
        rows = self._query(
            "SELECT sample_size FROM qtl_lists WHERE id = %s", (dataset_id,)
        )
        return {
            "sample_size": _to_int(rows[0][0]) if rows else None,
            "type": "quant",
        }

    def variant_mafs(
        self,
        kind: str,
        dataset_id: int,
        chrom: str,
        start: int,
        end: int,
        phenotype_id: str | None,
    ) -> dict[tuple[int, str, str], float]:
        """See :meth:`QtlRepository.variant_mafs`: the shard's ``maf`` column,
        read as the variants themselves are (one phenotype's rows first, for a
        QTL context)."""
        if kind == "gwas":
            rows = self._query(
                "SELECT position, ref, alt, maf FROM "
                f"{_gwas_shard_table(dataset_id)} "
                "WHERE chrom = %s AND position BETWEEN %s AND %s AND maf IS "
                "NOT NULL",
                (chrom, start, end),
            )
        else:
            key = self._query(
                f"SELECT id FROM {_phenotype_table(dataset_id)} WHERE "
                "phenotype_id = %s",
                (phenotype_id,),
            )
            if not key:
                return {}
            rows = self._query(
                f"WITH phenotype_rows AS MATERIALIZED ("
                "SELECT chrom, position, ref, alt, maf FROM "
                f"{_shard_table(dataset_id)} "
                f"WHERE phenotype_key = %s) "
                f"SELECT position, ref, alt, maf FROM phenotype_rows "
                "WHERE chrom = %s AND position BETWEEN %s AND %s AND maf IS "
                "NOT NULL",
                (key[0][0], chrom, start, end),
            )
        return {(int(r[0]), str(r[1]), str(r[2])): float(r[3]) for r in rows}

    def finemapped_dataset_ids(self) -> set[int]:
        """See :meth:`QtlRepository.finemapped_dataset_ids`."""
        if not self._query(
            "SELECT to_regclass('finemapping_lists') IS NOT NULL", ()
        )[0][0]:
            return set()
        rows = self._query(
            "SELECT qtl_list_id FROM finemapping_lists WHERE import_complete",
            (),
        )
        return {int(r[0]) for r in rows}

    def finemapped_phenotypes(
        self, dataset_id: int, phenotype_ids: Sequence[str]
    ) -> set[str]:
        """See :meth:`QtlRepository.finemapped_phenotypes`: by the phenotype
        table's unique ``phenotype_id`` and the credible-set table's
        ``(phenotype_key, ...)`` index."""
        if not phenotype_ids:
            return set()
        try:
            rows = self._query(
                "SELECT DISTINCT p.phenotype_id FROM "
                f"{_phenotype_table(dataset_id)} p "
                f"JOIN {_shard_table(dataset_id)}_finemapping_cs c ON "
                "c.phenotype_key = p.id "
                f"WHERE p.phenotype_id = ANY(%s)",
                (list(phenotype_ids),),
            )
        except Exception as exc:
            if _sqlstate(exc) == "42P01":
                return set()
            raise
        return {str(r[0]) for r in rows}

    def associations_for_rsid(
        self, rs_id: int, dataset_ids: Sequence[int], gene_id: int | None = None
    ) -> list[EqtlAssociation]:
        """Resolve ``rs{rs_id}`` -> ``(chrom, pos, ref, alt)`` via the indexed
        ``variant_rsid_mapping_raw`` table, then look that exact variant up per
        dataset (chrom/position is indexed on every shard)."""
        if not dataset_ids:
            return []
        mapped = self._query(
            "SELECT chrom, pos, ref, alt FROM variant_rsid_mapping_raw WHERE "
            "rsid = %s LIMIT 1",
            (f"rs{rs_id}",),
        )
        if not mapped:
            return []
        chrom, pos, ref, alt = mapped[0]

        conn = self._connect()
        try:
            out: list[EqtlAssociation] = []
            for dataset_id in dataset_ids:
                shard = _shard_table(dataset_id)
                rows = self._run(
                    conn,
                    "SELECT s.chrom, s.position, s.pval, s.beta, s.se, "
                    "p.gene_id "
                    f"FROM {shard} s JOIN {_phenotype_table(dataset_id)} p "
                    f"ON p.id = s.phenotype_key "
                    "WHERE s.chrom = %s AND s.position = %s AND s.ref = %s "
                    "AND s.alt = %s",
                    (chrom, pos, ref, alt),
                )
                out.extend(
                    EqtlAssociation(
                        dataset_id=dataset_id,
                        gene_id=_to_int(r[5]) or 0,
                        rs_id=rs_id,
                        chrom=int(r[0]),
                        position=int(r[1]),
                        pvalue=_to_float(r[2]),
                        beta=_to_float(r[3]),
                        se=_to_float(r[4]),
                    )
                    for r in rows
                )
            return out
        finally:
            conn.close()

    def resolve_variant(self, rs_id: int) -> tuple[str, int] | None:
        """A standalone "does this rsID exist at all" check — lighter than
        :meth:`associations_for_rsid` (which also fetches ``ref``/``alt`` for
        its own per-dataset exact-variant shard lookups)."""
        rows = self._query(
            "SELECT chrom, pos FROM variant_rsid_mapping_raw WHERE rsid = %s "
            "LIMIT 1",
            (f"rs{rs_id}",),
        )
        if not rows:
            return None
        return str(rows[0][0]), int(rows[0][1])

    def gwas_datasets(self) -> list[GwasDataset]:
        """The GWAS trait catalog: one row per (dataset, trait) whose shard is
        ready to query — same "only list ready shards" filter as
        :meth:`datasets`, a gwas_lists row can exist before its gwas_snp_{id}
        shard has been ingested."""
        rows = self._query(
            "SELECT gl.id, gl.trait, gl.population, gd.dataset, gl.accession "
            "FROM gwas_lists gl "
            "JOIN gwas_datasets gd ON gd.id = gl.gwas_dataset_id "
            "WHERE to_regclass('gwas_snp_' || gl.id) IS NOT NULL "
            "ORDER BY gl.id",
            (),
        )
        return [
            GwasDataset(
                id=int(r[0]),
                trait=str(r[1]),
                population=str(r[2]),
                source=str(r[3]),
                accession=str(r[4]) if r[4] is not None else "",
            )
            for r in rows
        ]

    def gwas_associations_in_region(
        self, chrom: str, start: int, end: int, dataset_id: int
    ) -> list[GwasAssociation]:
        """All GWAS variants in one trait within a genomic window,
        rs_id-enriched unconditionally (see the module docstring's performance
        note on why GWAS can afford this where QTL's
        :meth:`associations_in_region` can't)."""
        shard = _gwas_shard_table(dataset_id)
        rows = self._query(
            "SELECT s.chrom, s.position, s.pval, s.beta, s.se, s.ref, s.alt, "
            "v.rsid "
            f"FROM {shard} s "
            f"LEFT JOIN variant_rsid_mapping_raw v "
            "ON v.variant_id = 'chr' || s.chrom || '_' || s.position || '_' "
            "|| s.ref || '_' "
            f"|| s.alt "
            f"WHERE s.chrom = %s AND s.position BETWEEN %s AND %s",
            (chrom, start, end),
        )
        return [self._row_to_gwas(dataset_id, r) for r in rows]

    def qtl_contexts(self) -> list[QtlContextEntry]:
        """Every ready (tissue, dataset) context, for the Home page's body map —
        see ``routers/home.py``'s ``_body_map_regions``."""
        rows = self._query(
            "SELECT ql.id, qc.level_1_context, qc.level_2_context, qd.dataset, "
            "qd.qtl_type, "
            "qd.population "
            "FROM qtl_contexts qc "
            "JOIN qtl_lists ql ON ql.id = qc.qtl_list_id "
            "JOIN qtl_datasets qd ON qd.id = ql.qtl_dataset_id "
            "WHERE to_regclass('qtl_snp_' || ql.id) IS NOT NULL "
            "ORDER BY ql.id",
            (),
        )
        return [
            QtlContextEntry(
                qtl_list_id=int(r[0]),
                level_1=str(r[1]),
                level_2=str(r[2]) if r[2] is not None else None,
                dataset_label=f"{r[3]}-{r[4]}",
            )
            for r in rows
        ]


def postgres_connection_factory() -> ConnectionFactory:
    """Build a factory that opens a read-only pg8000 connection from
    ``LOCUSCOMPARE2_PG_*`` settings. The password must come from the secret
    store / ``.env`` — never source."""

    def _connect() -> Any:  # pragma: no cover - needs a live DB + network
        """Open one new pg8000 connection using the current settings."""
        import pg8000

        from locusview.config import get_pg_settings

        settings = get_pg_settings()
        conn = pg8000.connect(
            host=settings.host,
            port=settings.port,
            user=settings.user,
            password=settings.password,
            database=settings.name,
            # Longer than the server-side limit, so the server's cancellation
            # arrives first.
            timeout=settings.query_timeout_seconds + 5,
        )
        conn.run(f"SET search_path TO {settings.db_schema}")
        # Match the client socket timeout server-side, so a query the client
        # gave up on is cancelled instead of scanning on (and saturating the
        # disks) after the request is gone.
        conn.run(
            f"SET statement_timeout = '{int(settings.query_timeout_seconds)}s'"
        )
        return conn

    return _connect
