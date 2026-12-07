"""``PostgresQtlRepository``: reads the new Postgres locuscompare2 DB (superseded the old MySQL
one, 2026-08 — see ``requestinfo.py``'s module docstring and ``docs/process/status.md``).

**Schema (verified against the live DB via Adminer, 2026-08).**

- ``qtl_datasets`` — catalog: ``(id, dataset, qtl_type, population, description)``, e.g.
  ``(1, "GTEx_v10", "eQTL", "ALL")``.
- ``qtl_lists`` — one row per (dataset, context): ``(id, qtl_dataset_id, context, ...)``.
  **``qtl_lists.id`` is the shard-table number** — ``qtl_lists.id = 1`` means the association
  data lives in ``qtl_snp_1`` / ``qtl_snp_1_phenotype``. Not every ``qtl_lists`` row has a shard
  yet (ingestion in progress); :meth:`PostgresQtlRepository.datasets` only lists ones that do.
- ``qtl_contexts`` — ``(id, qtl_list_id, level_1_context, level_2_context)``, e.g. tissue +
  optional cell type. Joined to ``qtl_lists`` for the display label.
- ``qtl_snp_{id}`` — the association shard: ``(id, chrom, position, ref, alt, beta, se, pval,
  phenotype_key, maf)``. Indexed on ``(chrom, position)`` and ``(phenotype_key, pval)`` — unlike
  the old MySQL shards, region-mode queries don't need a timeout hint here.
- ``qtl_snp_{id}_phenotype`` — ``(id, phenotype_id, gene_id[, median_tpm])``. The optional
  ``median_tpm`` column is present on newer eQTL-Catalogue shards; older shards lack it, so
  Search data reads it through JSONB for both layouts. For **eQTL/sQTL-style** datasets
  ``gene_id`` is the truncated numeric Ensembl id (e.g. ``"287265"``), one row per (usually)
  several phenotypes per gene. For **caQTL-style** datasets (e.g. CIMA) ``gene_id`` is ``NULL`` on
  *every* row instead — phenotypes there are chromatin peaks, not genes, and ``phenotype_id`` is
  shaped ``"chr_start_end"`` (e.g. ``"chr1_628997_629498"``). :meth:`_is_peak_dataset` tells which
  mode a given dataset is in — peak-shaped when the catalog's ``gene_id_mode`` is empty;
  :meth:`cis_associations` branches on it (matching by ``gene_id``, or by the gene's start falling
  inside the peak's range — see its docstring). ``phenotype_key`` on the shard is this table's
  ``id``.
  The **caQTL** shards' companions were rebuilt (2026-08) with the peak coordinates as real
  columns — ``(id, phenotype_id, gene_id, chrom, start, end)``, ``chrom`` in ``"chr1"`` form —
  plus an ``ix_qtl_snp_{id}_phenotype_locus`` index on ``(chrom, start, "end")``. Peak lookups go
  through :meth:`_peak_phenotypes`, which filters **chromosome first, then the peak range**, so
  they ride that index instead of parsing ``phenotype_id`` with ``split_part`` (unindexable — it
  scanned every peak row). **Gene-keyed types (``gene_id_mode`` set) keep the original three
  columns**
  and must never take that branch — they resolve phenotypes purely through ``gencode_v39`` ->
  ``gene_id``. That's why the branch is keyed on ``gene_id_mode`` (:meth:`_is_peak_dataset`) and not
  on ``gene_id`` being NULL: a non-caQTL dataset ingested with an empty ``gene_id`` column would
  otherwise be sent down the peak path, querying columns its table doesn't have.
- ``gencode_v39`` — the real gene-annotation table: ``(gene_id_key, gene_name, gene_id, chr,
  start, "end", strand)``, indexed on ``gene_id``/``gene_id_key``/``gene_name``/``(chr, start,
  end)``. ``gene_id_key`` is the bare numeric id matching the phenotype tables' ``gene_id`` (e.g.
  ``"141510"``); ``gene_id`` is versioned (``"ENSG00000141510.18"``) — there is no separate
  version-less-Ensembl-id column, so :meth:`resolve_gene` strips the version off ``gene_id``
  itself (``split_part(gene_id, '.', 1)``) to also accept a bare ``"ENSG00000141510"``, alongside
  a symbol or the exact versioned id, all in one query. :meth:`_gene_by_key` looks a gene up by
  ``gene_id_key`` (used by :meth:`cis_associations`'s caQTL branch).
- ``variant_rsid_mapping_raw`` — ``(variant_id, chrom, pos, ref, alt, rsid)``, indexed on
  ``rsid`` *and* ``variant_id`` (``variant_id`` = ``"chr{chrom}_{pos}_{ref}_{alt}"``). The primary
  rsID lookup path (see :meth:`associations_for_rsid`); also joined per-row by
  :meth:`cis_associations` — confirmed index-only-scan fast at that (gene-bounded) scale, see its
  docstring for the query-shape pitfall to avoid.
- ``finemapping_lists`` — one row per QTL list with fine-mapping registered; results count only
  when ``import_complete``. ``qtl_snp_{id}_finemapping_cs`` holds one row per credible set
  (``phenotype_key`` -> the phenotype companion's ``id``) and ``qtl_snp_{id}_finemapping`` one row
  per member (``credible_set_key``, ``snp_key`` -> the shard's ``id``, ``pip``). Both tables exist
  only for fine-mapped lists. See :meth:`credible_sets`.
- ``gwas_datasets`` -> ``gwas_lists`` -> ``gwas_snp_{id}`` — the GWAS side, same shard-per-id
  convention as the QTL tables above, but trait/population-keyed instead of gene-keyed: no
  ``_phenotype`` companion table, no gene concept at all. ``gwas_snp_{id}`` columns: ``(id, chrom,
  position, ref, alt, beta, se, pval, maf, manh_plot_used)``, indexed on ``(chrom, position)`` and
  ``pval`` — see :meth:`gwas_datasets` / :meth:`gwas_associations_in_region`. Unlike
  ``associations_in_region`` (QTL), ``gwas_associations_in_region`` *does* enrich every row with
  ``rs_id`` via a ``variant_rsid_mapping_raw`` join — confirmed live at gene/variant-mode window
  scale (~2 Mb, ~28k rows: ~2s) and still linear (not catastrophic) at 10 Mb (~147k rows: ~7s), so
  it's affordable for the fixed-size windows the multi-track plot actually uses; a user-typed
  region-mode window has no upper bound today (same pre-existing condition as the unenriched QTL
  path), so very large custom regions will be proportionally slower.
- ``tkg_p3v5a_ld_chr{chrom}_{population}`` (e.g. ``tkg_p3v5a_ld_chr17_EUR``) — the 1000G phase 3
  LD reference, re-hosted here from the old MySQL DB (2026-08, landed after the initial schema
  pass — see :meth:`ld_r2`). ``(id, SNP_A, SNP_B, R2)``, PLINK ``--r2`` output shape: one row per
  variant pair with r² >= 0.2 (PLINK's default window floor — see ``viz.py``'s ``LD_R2_FLOOR``),
  indexed on both ``SNP_A`` and ``SNP_B`` (pairs are stored once, so a lookup unions both
  directions). Table/column names are mixed-case and must be double-quoted in SQL.

**Per-variant ``rs_id``/``ref``/``alt``** on the QTL side are only populated by
:meth:`cis_associations` (gene-anchored, bounded — see its docstring for why that's affordable
there but not on :meth:`associations_in_region` / :meth:`eqtls_for_gene`, which stay
``rs_id=None``, so their points can't be LD-colored client-side either — no rsID to look up
against ``ld_r2``). A user-provided rsID (variant-mode search) still resolves anywhere, via
:meth:`associations_for_rsid`, which only needs one indexed lookup. The GWAS side has no such
restriction — :meth:`gwas_associations_in_region` always enriches (see its docstring for the
live-tested performance envelope).
"""

from __future__ import annotations

import re
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from typing import Any

from locusview.requestinfo import (
    CHROMS,
    POPULATIONS,
    CatalogStats,
    ConnectionFactory,
    CredibleSet,
    Dataset,
    EqtlAssociation,
    Gene,
    GwasAssociation,
    GwasDataset,
    PhenotypeLead,
    PhenotypeSummary,
    QtlContextEntry,
    RepositoryTimeoutError,
    Row,
    _to_float,
    _to_int,
)

_RS_PARTNER = re.compile(r"^rs(\d+)$")


def _shard_table(qtl_list_id: int) -> str:
    """Return the association-shard table name for a ``qtl_lists.id`` (safe to interpolate: a
    non-negative int, table names can't be parameterised)."""
    if not isinstance(qtl_list_id, int) or isinstance(qtl_list_id, bool) or qtl_list_id < 0:
        raise ValueError(f"qtl_list_id must be a non-negative int, got {qtl_list_id!r}")
    return f"qtl_snp_{qtl_list_id}"


# QTL types mapped per gene even when an old row has no ``gene_id_mode``.
_GENE_QTL_TYPES = frozenset({"eqtl", "sqtl", "pqtl"})


def _has_peaks(qtl_type: object, gene_id_mode: object) -> bool:
    """Whether phenotypes are genomic intervals (``chr_start_end[:name]``) rather than genes: the
    rule the LocusCompare2 loader stores them by. Only their ``_phenotype`` companion carries
    chrom/start/end; a gene-keyed type (``gene_id_mode`` set) goes through gencode_v39 instead."""
    return not gene_id_mode and str(qtl_type).strip().lower() not in _GENE_QTL_TYPES


def _gene_key(gene_id: int) -> str:
    """The text form of a numeric gene id as stored in ``gencode_v39.gene_id_key`` and every
    phenotype table's ``gene_id``: zero-padded to 6 digits (``ENSG00000012048`` -> ``"012048"``;
    confirmed live on all 146 phenotype tables, 2026-09). ``str(12048)`` silently matches nothing,
    which hid every gene numbered below 100000 (e.g. BRCA1)."""
    return f"{gene_id:06d}"


def _phenotype_table(qtl_list_id: int) -> str:
    """Return the phenotype-companion table name for a ``qtl_lists.id``."""
    return f"{_shard_table(qtl_list_id)}_phenotype"


def _rs_number(rsid: Any) -> int | None:
    """``"rs12345"`` -> ``12345``; ``None`` for a variant without an rsID, which the mapping table
    stores as ``"."`` (e.g. indels registered by the fine-mapping import)."""
    match = _RS_PARTNER.match(str(rsid))
    return int(match.group(1)) if match else None


def _sqlstate(exc: Exception) -> str | None:
    """The SQLSTATE of a pg8000 database error, if it carries one."""
    detail = exc.args[0] if exc.args else None
    code = detail.get("C") if isinstance(detail, dict) else None
    return str(code) if code is not None else None


def _credible_set_order(source_id: str) -> tuple[int, str]:
    """Sort key of a source credible-set id by its trailing number: GTEx ``"2"``, eQTL Catalogue
    ``"ENSG00000122477_L2"``."""
    match = re.search(r"(\d+)$", source_id)
    return (int(match.group(1)) if match else 0, source_id)


def _gwas_shard_table(gwas_list_id: int) -> str:
    """Return the GWAS association-shard table name for a ``gwas_lists.id`` — same "id = shard
    number" convention as :func:`_shard_table`, on the ``gwas_snp_{id}`` tables instead."""
    if not isinstance(gwas_list_id, int) or isinstance(gwas_list_id, bool) or gwas_list_id < 0:
        raise ValueError(f"gwas_list_id must be a non-negative int, got {gwas_list_id!r}")
    return f"gwas_snp_{gwas_list_id}"


def _ld_table(chrom: str, population: str) -> str:
    """Return the 1000G phase 3 LD table name for a chromosome + super-population — enum-
    validated against :data:`CHROMS`/:data:`POPULATIONS`, so interpolating it into SQL is safe (a
    table name can't be parameterised, only values can). Double-quoted: the table's own name has
    a mixed-case population suffix (``_EUR``, not ``_eur``) and Postgres folds unquoted
    identifiers to lowercase."""
    if chrom not in CHROMS:
        raise ValueError(f"unknown chromosome: {chrom!r}")
    if population not in POPULATIONS:
        raise ValueError(f"unknown population: {population!r}")
    return f'"tkg_p3v5a_ld_chr{chrom}_{population}"'


def _row_to_eqtl(dataset_id: int, row: Row) -> EqtlAssociation:
    """``row`` = ``(chrom, position, pval, beta, se, gene_id[, phenotype_id])``. ``rs_id`` isn't
    looked up per row here (see module docstring) — callers that need it use
    :meth:`associations_for_rsid`. The optional 7th column is only selected by
    :meth:`associations_in_region`'s query — :meth:`eqtls_for_gene`'s doesn't include it."""
    return EqtlAssociation(
        dataset_id=dataset_id,
        gene_id=_to_int(row[5]) or 0,
        rs_id=None,
        chrom=int(row[0]),
        position=int(row[1]),
        pvalue=_to_float(row[2]),
        beta=_to_float(row[3]),
        se=_to_float(row[4]),
        phenotype_id=str(row[6]) if len(row) > 6 and row[6] is not None else None,
    )


def _row_to_eqtl_enriched(
    dataset_id: int, gene_id: int, phenotype_map: dict[int, str], row: Row
) -> EqtlAssociation:
    """``row`` = ``(chrom, position, pval, beta, se, ref, alt, rsid, phenotype_key)`` — the
    :meth:`PostgresQtlRepository.cis_associations` shape, which (unlike :func:`_row_to_eqtl`) is
    gene-bounded enough to afford the ``variant_rsid_mapping_raw`` join. ``phenotype_map`` maps
    each matched ``phenotype_key`` back to its ``phenotype_id`` (built in ``cis_associations``'s
    first step, avoiding a second join here)."""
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
    """``row`` = ``(chrom, position, pval, beta, se, ref, alt, rsid[, id])`` — same enrichment shape
    as :func:`_row_to_eqtl_enriched`, for :meth:`PostgresQtlRepository.associations_for_phenotype`.
    No ``phenotype_map`` needed here (unlike that function): every row belongs to the one
    already-resolved ``phenotype_id`` the caller asked for."""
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
    """:class:`~locusview.repository.QtlRepository` backed by the new Postgres locuscompare2 DB.

    Takes a *connection factory* (a callable returning a DB-API connection), same pattern as the
    old (commented-out) ``LocuscompareRepository`` — unit-testable with a fake connection, real
    with :func:`postgres_connection_factory` / pg8000 in production.
    """

    def __init__(self, connection_factory: ConnectionFactory) -> None:
        """Store the connection factory; no connection is opened until a query actually runs."""
        self._connect = connection_factory

    @staticmethod
    def _run(conn: Any, sql: str, params: Sequence[Any]) -> list[Row]:
        """Execute one query on an already-open connection and return all rows."""
        cur = conn.cursor()
        cur.execute(sql, params)
        return list(cur.fetchall())

    @contextmanager
    def _session(self) -> Iterator[Any]:
        """One connection for one or more queries, with database timeouts converted to
        :class:`RepositoryTimeoutError`."""
        try:
            conn = self._connect()
        except (TimeoutError, OSError) as exc:
            raise RepositoryTimeoutError("database connection timed out") from exc
        try:
            try:
                yield conn
            except (TimeoutError, OSError) as exc:
                # pg8000 exposes socket read failures as built-in TimeoutError/OSError.  Convert
                # them to the repository boundary the HTTP routes already handle; never reuse a
                # connection whose protocol stream may now be out of sync.
                raise RepositoryTimeoutError("database query timed out") from exc
            except Exception as exc:
                # PostgreSQL's statement_timeout arrives through pg8000 as a database error
                # (SQLSTATE 57014), not as a Python TimeoutError.
                if _sqlstate(exc) == "57014":
                    raise RepositoryTimeoutError("database query timed out") from exc
                raise
        finally:
            conn.close()

    def _query(self, sql: str, params: Sequence[Any]) -> list[Row]:
        """Open a connection, run one query, close the connection — the one-shot path most
        methods use (multi-query methods use :meth:`_session`, or open their own connection,
        and call :meth:`_run` directly instead, to reuse it across queries)."""
        with self._session() as conn:
            return self._run(conn, sql, params)

    def catalog_stats(self) -> CatalogStats:
        """Read Home counts without scanning every multi-billion-row QTL shard.

        QTL shards are append-only COPY tables whose id sequence starts at one and has cache size
        one. A successful rebuild truncates and restarts the sequence. The sequence's last value
        therefore tracks the row count for these shards. This avoids a full scan of roughly 9 TB
        on every Home request.
        """
        row = self._query(
            "SELECT "
            "(SELECT count(DISTINCT nullif(trim(publication), '')) FROM qtl_lists), "
            "(SELECT count(DISTINCT level_1_context) FROM qtl_contexts "
            "WHERE nullif(trim(level_1_context), '') IS NOT NULL "
            "AND nullif(trim(level_2_context), '') IS NULL), "
            "(SELECT count(DISTINCT nullif(trim(level_2_context), '')) "
            "FROM qtl_contexts), "
            "(SELECT coalesce(sum(last_value), 0) FROM pg_sequences "
            "WHERE schemaname = 'public' "
            "AND sequencename ~ '^qtl_snp_[0-9]+_id_seq$' "
            "AND to_regclass('public.' || regexp_replace(sequencename, '_id_seq$', '')) "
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
        """The QTL dataset catalog: one row per (dataset, context) whose shard is ready to query.
        Only list qtl_lists rows whose association shard has actually been created —
        ingestion registers the qtl_lists/qtl_datasets/qtl_contexts rows before the shard table
        exists, so this filters out "not ready yet" datasets (e.g. CIMA in dev, 2026-08)."""
        rows = self._query(
            "SELECT ql.id, qd.dataset, qd.qtl_type, qd.population, "
            "coalesce(qc.level_1_context, ql.context) AS level_1, qc.level_2_context, "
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
            list_id, dataset, qtl_type, population, level_1, level_2, source_project_id = r
            # The context label is level 2 when there is one, else level 1 — NOT both joined
            # (2026-08, by request): eQTL-style rows have only a tissue ("Whole_Blood"), while
            # caQTL-style rows add a cell type ("cMono_CD14") that's already the distinguishing
            # part — level 1 is the same "Whole_Blood" across many of them, so prefixing it just
            # made every label longer without adding information.
            # NOTE: the Home page's body map deliberately still matches on level 1 (via
            # QtlContextEntry.level_1, a separate query — see qtl_contexts()), because a cell type
            # like "cMono_CD14" has no anatomogram organ to point at; only "Whole_Blood" does.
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
        """Resolve a gene symbol or Ensembl id (versioned or bare) against ``gencode_v39`` — the
        DB's real gene-annotation table (see module docstring). One query tries all three forms;
        whichever matches wins. Real chrom/start/end/strand, not derived from variant positions."""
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
            chrom=str(chrom).removeprefix("chr"),  # gencode's "chr17" -> the shards' bare "17"
            start=int(start),
            end=int(end),
            strand=str(strand),
        )

    def genes_in_region(self, chrom: str, start: int, end: int) -> list[Gene]:
        """Return overlapping gene bodies, including genes crossing either window boundary."""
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

    def _gene_by_key(self, gene_id: int) -> Gene | None:
        """Look up a gene by its integer ``gene_id_key`` (e.g. ``141510``) — used by
        :meth:`cis_associations`'s caQTL-style branch to get the gene's genomic start."""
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
            chrom=str(chrom).removeprefix("chr"),  # gencode's "chr17" -> the shards' bare "17"
            start=int(start),
            end=int(end),
            strand=str(strand),
        )

    def _is_peak_dataset(self, dataset_id: int) -> bool:
        """Whether this shard's phenotypes are genomic intervals (peaks, CpGs) rather than genes.

        Decided by the catalog (:func:`_has_peaks`), *not* by whether ``gene_id`` happens to be
        NULL: only interval companions have ``chrom``/``start``/``end`` columns.
        """
        rows = self._query(
            "SELECT d.qtl_type, l.gene_id_mode FROM qtl_lists l "
            "JOIN qtl_datasets d ON d.id = l.qtl_dataset_id WHERE l.id = %s LIMIT 1",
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
        """``(id, phenotype_id, gene_id)`` for every caQTL peak **overlapping** ``[start, end]``.

        Chromosome first, then the peak's range: that's exactly the ``(chrom, start, "end")``
        index the rebuilt ``qtl_snp_{id}_phenotype`` tables carry (2026-08), so Postgres seeks
        straight to the one chromosome's peaks instead of reading the table. The columns replace
        the old ``split_part(phenotype_id, '_', n)`` parse of the ``chr_start_end`` peak ID, which
        no index could serve — every caQTL lookup used to scan all ~115k-440k peak rows.

        Overlap is the standard half-open-free test ``peak.start <= end AND peak.end >= start``.
        Gene mode passes ``start == end == gene.start``, which collapses to "the peak contains this
        gene's start" — the semantics :meth:`cis_associations` has always used.

        Ordered by position, not by ``phenotype_id``: the IDs are strings, so ordering by them
        sorts ``chr17_9...`` before ``chr17_10...`` and, worse, makes a ``LIMIT`` return an
        arbitrary slice of the window rather than its left edge.
        """
        sql = (
            f"SELECT id, phenotype_id, gene_id FROM {_phenotype_table(dataset_id)} "
            f'WHERE chrom = %s AND start <= %s AND "end" >= %s '
        )
        params: tuple[Any, ...] = (f"chr{chrom}", end, start)  # peak chrom uses the "chr1" form
        if center_in_region:
            # Doubling the bounds preserves half-base midpoints without integer truncation.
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
        """eQTL associations for one gene across several datasets, capped at ``limit`` rows per
        dataset — the Gene page's own eQTL table (not the regional plot, which uses
        :meth:`cis_associations` instead)."""
        if not dataset_ids:
            return []
        conn = self._connect()
        try:
            out: list[EqtlAssociation] = []
            for dataset_id in dataset_ids:
                shard, pheno = _shard_table(dataset_id), _phenotype_table(dataset_id)
                rows = self._run(
                    conn,
                    f"SELECT s.chrom, s.position, s.pval, s.beta, s.se, p.gene_id "
                    f"FROM {shard} s JOIN {pheno} p ON p.id = s.phenotype_key "
                    f"WHERE p.gene_id = %s LIMIT %s",
                    (_gene_key(gene_id), limit),
                )
                out.extend(_row_to_eqtl(dataset_id, r) for r in rows)
            return out
        finally:
            conn.close()

    def cis_associations(self, gene_id: int, dataset_id: int) -> list[EqtlAssociation]:
        """ALL variants tied to this gene in one QTL dataset (the regional-plot / multi-track
        set) — gene-anchored and bounded, so (unlike :meth:`associations_in_region` etc.) this
        affords enriching every row with ``rs_id``/``ref``/``alt``.

        Two branches, decided by :meth:`_is_peak_dataset`:

        - **caQTL** (peaks, not genes): ``phenotype_id`` is a ``chr_start_end`` peak; match
          wherever this gene's start (from ``gencode_v39``, via :meth:`_gene_by_key`) falls inside
          that range, chromosome first — see :meth:`_peak_phenotypes`.
        - **every other QTL type** (eQTL/sQTL/pQTL/...): the gene resolved from ``gencode_v39`` is
          all that's needed — match ``phenotype.gene_id == gene_id`` directly. These tables have
          no peak coordinates to match on.

        Both resolve matching ``phenotype_key``s *first*, then fetch shard rows bounded by that
        (small) key set via ``phenotype_key = ANY(...)`` — resolving a inline gene_id/position
        filter straight into a query that also joins the ~9M-row ``variant_rsid_mapping_raw``
        table defeats the planner's row-count estimate and it picks a full seq scan/hash join
        instead of the indexed nested loop (confirmed: this literally times out). Keeping the two
        steps separate keeps every step index-backed — confirmed fast (~100-200ms) either way.
        """
        shard, pheno = _shard_table(dataset_id), _phenotype_table(dataset_id)
        if self._is_peak_dataset(dataset_id):
            gene = self._gene_by_key(gene_id)
            if gene is None:
                return []
            key_rows = self._peak_phenotypes(dataset_id, gene.chrom, gene.start, gene.start)
        else:
            key_rows = self._query(
                f"SELECT id, phenotype_id FROM {pheno} WHERE gene_id = %s", (_gene_key(gene_id),)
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
            f"ON v.variant_id = 'chr' || s.chrom || '_' || s.position || '_' || s.ref || '_' "
            f"|| s.alt "
            f"LEFT JOIN variant_rsid_mapping_raw vr "
            f"ON vr.variant_id = 'chr' || s.chrom || '_' || s.position || '_' || s.alt || '_' "
            f"|| s.ref "
            f"WHERE s.phenotype_key = ANY(%s)",
            (list(phenotype_map.keys()),),
        )
        return [_row_to_eqtl_enriched(dataset_id, gene_id, phenotype_map, r) for r in rows]

    @staticmethod
    def _row_to_gwas(dataset_id: int, row: Row) -> GwasAssociation:
        """``row`` = ``(chrom, position, pval, beta, se, ref, alt, rsid)`` — same
        ``variant_rsid_mapping_raw`` join shape as :func:`_row_to_eqtl_enriched`, applied
        unconditionally by :meth:`gwas_associations_in_region` (see its docstring)."""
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

    def ld_r2(self, chrom: str, lead_rs_id: int, population: str) -> dict[int, float]:
        """r² of every variant paired with the lead in the 1000G phase 3 reference panel
        (``tkg_p3v5a_ld_chr{chrom}_{population}`` — population-specific, re-hosted from the old
        MySQL DB; see module docstring). Pairs are stored one-directional (``SNP_A``/``SNP_B``),
        so this unions both directions and de-dupes with ``MAX`` — confirmed fast (~0.2s) via the
        indexes on both columns."""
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
        out.pop(lead_rs_id, None)  # exclude self; the caller sets the lead's own r² = 1.0
        return out

    def tissues_with_signal(
        self, gene_id: int, p_threshold: float = 1e-5
    ) -> list[tuple[int, str, float]]:
        """Which datasets have at least one significant (p < ``p_threshold``) eQTL for this gene,
        sorted by significance — one MIN(p) query per dataset (not currently used by any live
        page, kept for ad-hoc/future "which tissues show signal" views)."""
        out: list[tuple[int, str, float]] = []
        for dataset in self.datasets():
            shard, pheno = _shard_table(dataset.id), _phenotype_table(dataset.id)
            rows = self._query(
                f"SELECT MIN(s.pval) FROM {shard} s JOIN {pheno} p ON p.id = s.phenotype_key "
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
        """All variants in one dataset within a genomic window, not anchored to a gene — backs
        region/variant-mode locus queries. Deliberately not rs_id-enriched (see
        :meth:`associations_for_phenotype`'s docstring for why a whole window can't afford that
        the way a single phenotype can)."""
        shard = _shard_table(dataset_id)
        rows = self._query(
            f"SELECT s.chrom, s.position, s.pval, s.beta, s.se, p.gene_id, p.phenotype_id "
            f"FROM {shard} s JOIN {_phenotype_table(dataset_id)} p ON p.id = s.phenotype_key "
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

        Region mode sets ``anchor_only``: gene TSS (start on +, end on -), or peak
        midpoint, must lie inside the user's original, inclusive query interval.
        The default overlap rule is retained for variant-mode position queries.
        """
        pheno = _phenotype_table(dataset_id)
        if self._is_peak_dataset(dataset_id):
            rows: list[Row] = [
                (r[1], r[2])
                for r in self._peak_phenotypes(
                    dataset_id, chrom, start, end, limit, center_in_region=anchor_only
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
                    "AND (CASE WHEN strand = '-' THEN \"end\" ELSE start END) BETWEEN %s AND %s "
                )
                gene_params += (start, end)
            gene_sql += "ORDER BY start"
            gene_keys = [str(r[0]) for r in self._query(gene_sql, gene_params)]
            if not gene_keys:
                return []
            rows = self._query(
                f"SELECT phenotype_id, gene_id FROM {pheno} WHERE gene_id = ANY(%s) "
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

    def phenotypes_for_gene(self, gene: Gene, dataset_id: int) -> list[PhenotypeSummary]:
        """Resolve a gene to phenotype IDs only; association values are fetched after selection.

        Only **caQTL** tables hold peaks: their ``chr_start_end`` phenotype IDs are matched when
        the GENCODE gene start lies inside the peak (:meth:`_peak_phenotypes`). Every other QTL
        type (eQTL/sQTL/pQTL/...) just matches the GENCODE gene's numeric ``gene_id_key`` against
        the phenotype table's ``gene_id``. No shard rows are touched either way.
        """
        pheno = _phenotype_table(dataset_id)
        rows: list[Row]
        if self._is_peak_dataset(dataset_id):
            # _peak_phenotypes selects (id, phenotype_id, gene_id); drop the shard key here.
            peaks = self._peak_phenotypes(dataset_id, gene.chrom, gene.start, gene.start)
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

    # The two batched lookups below each answer many shards in ONE query (``UNION ALL`` of one
    # indexed branch per shard). Per-shard calls cost a fresh connection each, and pg8000's
    # pure-Python handshake holds the GIL, so ~150 of them serialize to ~3-7 s no matter how many
    # threads issue them (measured live, 2026-09); one statement per batch avoids that entirely.

    def variant_hits(
        self,
        chrom: str,
        position: int,
        dataset_ids: Sequence[int],
        max_pvalue: float | None = None,
    ) -> list[EqtlAssociation]:
        """See :meth:`QtlRepository.variant_hits` — one ``(chrom, position)`` index seek per
        shard, joined to its phenotype table for ``phenotype_id``/``gene_id``. The p-value
        threshold is applied in SQL: a well-studied variant has ~35k rows across all shards, most
        of them far from significant. Only the columns Search data shows are fetched — no ``se``
        (always ``None`` on the returned rows)."""
        if not dataset_ids:
            return []
        p_filter = " AND s.pval < %s" if max_pvalue is not None else ""
        branches = [
            f"SELECT {int(did)}, s.chrom, s.position, s.pval, s.beta, p.gene_id, p.phenotype_id, "
            "to_jsonb(p)->>'median_tpm' "
            f"FROM {_shard_table(did)} s JOIN {_phenotype_table(did)} p ON p.id = s.phenotype_key "
            f"WHERE s.chrom = %s AND s.position = %s{p_filter}"
            for did in dataset_ids
        ]
        one: tuple[Any, ...] = (chrom, position) + ((max_pvalue,) if max_pvalue is not None else ())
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
        """See :meth:`QtlRepository.gwas_variant_hits` — :meth:`variant_hits`' GWAS twin: one
        ``(chrom, position)`` index seek per trait shard in a single ``UNION ALL``, the threshold
        in SQL, and only ``pval``/``beta`` fetched. Unlike :meth:`gwas_associations_in_region`
        (the Data Browser's window lookup) there's no ``variant_rsid_mapping_raw`` join: Search data
        already knows the variant, and doesn't show ``se``/``ref``/``alt``/rsID per GWAS row."""
        if not dataset_ids:
            return []
        p_filter = " AND s.pval < %s" if max_pvalue is not None else ""
        branches = [
            f"SELECT {int(did)}, s.chrom, s.position, s.pval, s.beta "
            f"FROM {_gwas_shard_table(did)} s "
            f"WHERE s.chrom = %s AND s.position = %s{p_filter}"
            for did in dataset_ids
        ]
        one: tuple[Any, ...] = (chrom, position) + ((max_pvalue,) if max_pvalue is not None else ())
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
        """See :meth:`QtlRepository.gene_phenotype_leads`. Each shard's branch matches the gene's
        phenotypes the :meth:`phenotypes_for_gene` way (caQTL: the peak contains the gene start;
        everything else: ``gene_id``), then takes each phenotype's lead with a ``LATERAL ... ORDER
        BY pval LIMIT 1`` served straight from the shard's ``(phenotype_key, pval)`` index — ~10 ms
        per shard (confirmed live) versus ~200 ms for a ``DISTINCT ON`` over every tested variant.
        The lead's rsID comes from one ``variant_rsid_mapping_raw.variant_id`` index probe per lead
        (either allele order), the same mapping :meth:`cis_associations` joins.
        """
        if not dataset_ids:
            return []
        peak_ids = {
            int(r[0])
            for r in self._query(
                "SELECT l.id, d.qtl_type, l.gene_id_mode FROM qtl_lists l "
                "JOIN qtl_datasets d ON d.id = l.qtl_dataset_id WHERE l.id = ANY(%s)",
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
                f"SELECT {int(did)}, p.phenotype_id, p.gene_id, l.chrom, l.position, l.ref, "
                f"l.alt, r.rsid, l.pval, l.beta, to_jsonb(p)->>'median_tpm' "
                f"FROM {_phenotype_table(did)} p "
                f"CROSS JOIN LATERAL (SELECT s.chrom, s.position, s.ref, s.alt, s.pval, s.beta "
                f"FROM {_shard_table(did)} s "
                f"WHERE s.phenotype_key = p.id AND s.pval IS NOT NULL "
                f"ORDER BY s.pval LIMIT 1) l "
                f"LEFT JOIN LATERAL (SELECT v.rsid FROM variant_rsid_mapping_raw v "
                f"WHERE v.variant_id IN ('chr' || l.chrom || '_' || l.position || '_' || l.ref "
                f"|| '_' || l.alt, 'chr' || l.chrom || '_' || l.position || '_' || l.alt || '_' "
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
        self, dataset_id: int, phenotype_id: str, chrom: str, start: int, end: int
    ) -> list[EqtlAssociation]:
        """ALL variants tested for ONE phenotype (a gene's cis window, an sQTL splice cluster, or
        a caQTL peak), bounded to the displayed genomic window and enriched with
        ``rs_id``/``ref``/``alt``.

        Backs the Data Browser's region/variant-mode locus tabs' per-phenotype locuszoom panel.
        :meth:`associations_in_region` itself deliberately stays unenriched — a region/variant
        window can span 100+ phenotypes at once (see ``routers/locus.py``'s
        ``_group_by_phenotype``), and enriching all of them up front hits the same catastrophic-
        join risk :meth:`cis_associations`'s docstring warns about (confirmed live: a 1 Mb region
        here is 300k+ rows before any join, times out). But once the user checks *one* phenotype
        row to plot, that phenotype alone is the same order of magnitude as a gene's cis window
        (confirmed live: ~9k rows, ~2.4s enriched) — safe to fetch fresh here, on demand, giving
        region/variant-mode panels the same rs_id-driven LD coloring gene-mode panels already get
        from :meth:`cis_associations`."""
        pheno = _phenotype_table(dataset_id)
        shard = _shard_table(dataset_id)
        key_rows = self._query(
            f"SELECT id, gene_id FROM {pheno} WHERE phenotype_id = %s", (phenotype_id,)
        )
        if not key_rows:
            return []
        phenotype_key, gene_id_raw = key_rows[0]
        gene_id = _to_int(gene_id_raw) or 0
        rows = self._query(
            # Materialize the phenotype first. On large shards Postgres otherwise combines the
            # phenotype index with a region-wide bitmap (millions of entries), timing out even
            # when this phenotype has only a few thousand variants.
            f"WITH phenotype_rows AS MATERIALIZED ("
            f"SELECT id, chrom, position, pval, beta, se, ref, alt FROM {shard} "
            f"WHERE phenotype_key = %s) "
            f"SELECT s.chrom, s.position, s.pval, s.beta, s.se, s.ref, s.alt, "
            f"COALESCE(v.rsid, vr.rsid), s.id "
            f"FROM phenotype_rows s "
            f"LEFT JOIN variant_rsid_mapping_raw v "
            f"ON v.variant_id = 'chr' || s.chrom || '_' || s.position || '_' || s.ref || '_' "
            f"|| s.alt "
            f"LEFT JOIN variant_rsid_mapping_raw vr "
            f"ON vr.variant_id = 'chr' || s.chrom || '_' || s.position || '_' || s.alt || '_' "
            f"|| s.ref "
            f"WHERE s.chrom = %s "
            f"AND s.position BETWEEN %s AND %s",
            (phenotype_key, chrom, start, end),
        )
        return [_row_to_eqtl_phenotype(dataset_id, gene_id, phenotype_id, r) for r in rows]

    def credible_sets(self, dataset_id: int, phenotype_id: str) -> list[CredibleSet] | None:
        """See :meth:`QtlRepository.credible_sets`.

        ``finemapping_lists.import_complete`` decides whether results may be shown — the member
        tables only exist for fine-mapped lists, and hold partial data until it is true. Members
        are then read by index alone: the unique ``phenotype_id``, the credible-set table's unique
        ``(phenotype_key, source_cs_id)``, and the member table's primary key, which starts with
        ``credible_set_key``. ``snp_key`` is the association shard's own ``id``, so members need no
        variant table; it is NULL for members that shard doesn't carry (indels). Only each set's
        top member is looked up there, for its position (it may be such an indel): the ``CASE``
        makes that one primary-key probe per set instead of one per member.
        """
        shard = _shard_table(dataset_id)
        with self._session() as conn:
            try:
                status = self._run(
                    conn,
                    "SELECT import_complete FROM finemapping_lists WHERE qtl_list_id = %s",
                    (dataset_id,),
                )
                if not status or not status[0][0]:
                    return None
                rows = self._run(
                    conn,
                    f"WITH members AS MATERIALIZED ("
                    f"SELECT c.source_cs_id, c.cs_size, c.cs_min_r2, m.snp_key, m.pip, "
                    f"m.variant_key, row_number() OVER "
                    f"(PARTITION BY c.id ORDER BY m.pip DESC, m.variant_key) AS rank "
                    f"FROM {_phenotype_table(dataset_id)} p "
                    f"JOIN {shard}_finemapping_cs c ON c.phenotype_key = p.id "
                    f"JOIN {shard}_finemapping m ON m.credible_set_key = c.id "
                    f"WHERE p.phenotype_id = %s) "
                    f"SELECT m.source_cs_id, m.cs_size, m.cs_min_r2, m.snp_key, m.pip, v.pos "
                    f"FROM members m LEFT JOIN variant_rsid_mapping_raw v "
                    f"ON v.id = CASE WHEN m.rank = 1 THEN m.variant_key END "
                    f"ORDER BY m.pip DESC, m.rank",
                    (phenotype_id,),
                )
            except Exception as exc:
                if _sqlstate(exc) == "42P01":  # undefined_table: no fine-mapping schema here
                    return None
                raise
        sets: dict[str, tuple[int, float | None, list[tuple[int | None, float]]]] = {}
        tops: dict[str, int | None] = {}
        for source_id, size, min_r2, snp_key, pip, top_position in rows:
            entry = sets.setdefault(str(source_id), (int(size), _to_float(min_r2), []))
            entry[2].append((_to_int(snp_key), float(pip)))
            if top_position is not None:
                tops[str(source_id)] = _to_int(top_position)
        return [
            CredibleSet(
                source_id, *sets[source_id][:2], tuple(sets[source_id][2]), tops.get(source_id)
            )
            for source_id in sorted(sets, key=_credible_set_order)
        ]

    def associations_for_rsid(
        self, rs_id: int, dataset_ids: Sequence[int], gene_id: int | None = None
    ) -> list[EqtlAssociation]:
        """Resolve ``rs{rs_id}`` -> ``(chrom, pos, ref, alt)`` via the indexed
        ``variant_rsid_mapping_raw`` table, then look that exact variant up per dataset
        (chrom/position is indexed on every shard)."""
        if not dataset_ids:
            return []
        mapped = self._query(
            "SELECT chrom, pos, ref, alt FROM variant_rsid_mapping_raw WHERE rsid = %s LIMIT 1",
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
                    f"SELECT s.chrom, s.position, s.pval, s.beta, s.se, p.gene_id "
                    f"FROM {shard} s JOIN {_phenotype_table(dataset_id)} p "
                    f"ON p.id = s.phenotype_key "
                    f"WHERE s.chrom = %s AND s.position = %s AND s.ref = %s AND s.alt = %s",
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
        :meth:`associations_for_rsid` (which also fetches ``ref``/``alt`` for its own per-dataset
        exact-variant shard lookups)."""
        rows = self._query(
            "SELECT chrom, pos FROM variant_rsid_mapping_raw WHERE rsid = %s LIMIT 1",
            (f"rs{rs_id}",),
        )
        if not rows:
            return None
        return str(rows[0][0]), int(rows[0][1])

    def gwas_datasets(self) -> list[GwasDataset]:
        """The GWAS trait catalog: one row per (dataset, trait) whose shard is ready to query —
        same "only list ready shards" filter as :meth:`datasets`, a gwas_lists row can exist
        before its gwas_snp_{id} shard has been ingested."""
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
        """All GWAS variants in one trait within a genomic window, rs_id-enriched unconditionally
        (see the module docstring's performance note on why GWAS can afford this where QTL's
        :meth:`associations_in_region` can't)."""
        shard = _gwas_shard_table(dataset_id)
        rows = self._query(
            f"SELECT s.chrom, s.position, s.pval, s.beta, s.se, s.ref, s.alt, v.rsid "
            f"FROM {shard} s "
            f"LEFT JOIN variant_rsid_mapping_raw v "
            f"ON v.variant_id = 'chr' || s.chrom || '_' || s.position || '_' || s.ref || '_' "
            f"|| s.alt "
            f"WHERE s.chrom = %s AND s.position BETWEEN %s AND %s",
            (chrom, start, end),
        )
        return [self._row_to_gwas(dataset_id, r) for r in rows]

    def qtl_contexts(self) -> list[QtlContextEntry]:
        """Every ready (tissue, dataset) context, for the Home page's body map — see
        ``routers/home.py``'s ``_body_map_regions``."""
        rows = self._query(
            "SELECT ql.id, qc.level_1_context, qc.level_2_context, qd.dataset, qd.qtl_type, "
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
    """Build a factory that opens a read-only pg8000 connection from ``LOCUSCOMPARE2_PG_*``
    settings. The password must come from the secret store / ``.env`` — never source."""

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
            # A little longer than the server-side limit, so the server's cancellation arrives first.
            timeout=settings.query_timeout_seconds + 5,
        )
        conn.run(f"SET search_path TO {settings.db_schema}")
        # Match the client socket timeout server-side, so a query the client gave up on is
        # cancelled instead of scanning on (and saturating the disks) after the request is gone.
        conn.run(f"SET statement_timeout = '{int(settings.query_timeout_seconds)}s'")
        return conn

    return _connect
