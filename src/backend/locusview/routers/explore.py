"""Explore multiple displays: the gallery page, one page per display, and their
data APIs.

The router only parses requests; each display's data comes from its own module
in :mod:`locusview.explore` (``locuscompare.py``, ``correlation.py``,
``heatmap.py``, ``manhattan.py``, ``qqplot.py``, ``expression.py``).
"""

from __future__ import annotations

import dataclasses
import hashlib
import json
import re
from collections.abc import Callable
from concurrent.futures import Future, ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
from typing import Any

from fastapi import APIRouter, Response
from fastapi.responses import HTMLResponse, JSONResponse

from locusview.config import get_settings
from locusview.explore import (
    DISPLAYS,
    coloc,
    correlation,
    expression,
    finemapping,
    heatmap,
    locuscompare,
    manhattan,
    pairdata,
    qqplot,
    regulatory,
)
from locusview.requestinfo import (
    CHROMS,
    POPULATIONS,
    QtlRepository,
    RepositoryTimeoutError,
)
from locusview.templating import render as _render

_TIMEOUT = (
    "This query exceeded the database time limit. Try a smaller region "
    "or another phenotype."
)


def router(repo: QtlRepository) -> APIRouter:
    router = APIRouter()
    by_slug = {d.slug: d for d in DISPLAYS}
    shown = tuple(d for d in DISPLAYS if not d.hidden)

    @router.get("/explore", response_class=HTMLResponse)
    def gallery() -> HTMLResponse:
        """The gallery: one tile per display."""
        return _render("explore.html", active="explore", displays=shown)

    @router.get("/explore/{slug}", response_class=HTMLResponse)
    def display_page(slug: str) -> Response:
        """One display: its controls and plot area (drawn by
        static/js/explore-<slug>.js)."""
        display = by_slug.get(slug)
        if display is None or display.hidden:
            return _render("not_found.html", status_code=404)
        return _render(
            "explore_display.html",
            active="explore",
            display=display,
            displays=shown,
            populations=sorted(POPULATIONS),
        )

    def answer(make: Callable[[], dict[str, Any]]) -> Response:
        try:
            return JSONResponse(make())
        except pairdata.PairError as exc:
            return JSONResponse({"error": str(exc)}, status_code=400)
        except RepositoryTimeoutError:
            return JSONResponse({"error": _TIMEOUT}, status_code=503)

    def pair(
        a: str,
        b: str,
        gene: str | None,
        chrom: str | None,
        start: int | None,
        end: int | None,
        a_phenotype: str | None,
        b_phenotype: str | None,
        slug: str,
    ) -> pairdata.Pair:
        if chrom is not None and chrom.removeprefix("chr") not in CHROMS:
            raise pairdata.PairError(f"unknown chromosome: {chrom}")
        return pairdata.load_pair(
            repo,
            a,
            b,
            gene=gene or None,
            chrom=chrom,
            start=start,
            end=end,
            a_phenotype=a_phenotype or None,
            b_phenotype=b_phenotype or None,
            half_window=by_slug[slug].half_window,
        )

    @router.get("/api/explore/dataset")
    def dataset_choice(key: str) -> Response:
        """A dataset key (qtl:<id> or gwas:<id>) as the page's picker choices,
        so a link that names two datasets opens with them selected."""
        kind, _, number = key.partition(":")
        if kind == "qtl" and number.isdigit():
            d = next((x for x in repo.datasets() if x.id == int(number)), None)
            if d is not None:
                name, qtl_type, _ = d.catalog_parts
                return JSONResponse(
                    {
                        "kind": "qtl",
                        "dataset": name,
                        "project": d.source_project_id or "",
                        "type": qtl_type,
                        "context": d.id,
                    }
                )
        if kind == "gwas" and number.isdigit():
            g = next(
                (x for x in repo.gwas_datasets() if x.id == int(number)), None
            )
            if g is not None:
                return JSONResponse(
                    {"kind": "gwas", "dataset": g.source, "trait": g.id}
                )
        return JSONResponse(
            {"error": f"unknown dataset: {key}"}, status_code=404
        )

    @router.get("/api/explore/coloc")
    def coloc_data(
        a: str,
        b: str,
        chrom: str,
        start: int,
        end: int,
        a_phenotype: str | None = None,
        b_phenotype: str | None = None,
        p1: float = coloc.P1,
        p2: float = coloc.P2,
        p12: float = coloc.P12,
    ) -> Response:
        """coloc.abf of a LocusCompare plot's two datasets over the range shown
        (see locusview.explore.coloc); computed only when asked."""

        def make() -> dict[str, Any]:
            for name, value in (("p1", p1), ("p2", p2), ("p12", p12)):
                if not 0 < value < 1:
                    raise pairdata.PairError(f"{name} must be between 0 and 1")
            got = pair(
                a,
                b,
                None,
                chrom,
                start,
                end,
                a_phenotype,
                b_phenotype,
                "locuscompare",
            )
            # the phenotypes shown, not another the narrower range would pick by
            # default
            for side, wanted in ((got.a, a_phenotype), (got.b, b_phenotype)):
                if wanted and side.kind == "qtl" and side.phenotype != wanted:
                    raise pairdata.PairError(
                        f"{wanted} has no variant in this range"
                    )
            return coloc.run(repo, got, p1, p2, p12)

        return answer(make)

    @router.get("/api/explore/finemapping")
    def finemapping_data(
        key: str,
        gene: str | None = None,
        chrom: str | None = None,
        start: int | None = None,
        end: int | None = None,
        phenotype: str | None = None,
    ) -> Response:
        """A fine-mapped dataset's credible sets in a window (see
        locusview.explore.finemapping)."""

        def make() -> dict[str, Any]:
            if chrom is not None and chrom.removeprefix("chr") not in CHROMS:
                raise pairdata.PairError(f"unknown chromosome: {chrom}")
            window = pairdata.resolve_window(
                repo,
                gene or None,
                chrom,
                start,
                end,
                by_slug["finemapping"].half_window,
            )
            return finemapping.build(repo, key, window, phenotype or None)

        return answer(make)

    @router.get("/api/explore/locuscompare")
    def locuscompare_data(
        a: str,
        b: str,
        gene: str | None = None,
        chrom: str | None = None,
        start: int | None = None,
        end: int | None = None,
        a_phenotype: str | None = None,
        b_phenotype: str | None = None,
        population: str = "EUR",
        lead: int | None = None,
    ) -> Response:
        """Data for the LocusCompare plot (see
        locusview.explore.locuscompare)."""
        if population not in POPULATIONS:
            return JSONResponse(
                {"error": f"unknown population: {population}"}, status_code=400
            )
        return answer(
            lambda: locuscompare.build(
                repo,
                pair(
                    a,
                    b,
                    gene,
                    chrom,
                    start,
                    end,
                    a_phenotype,
                    b_phenotype,
                    "locuscompare",
                ),
                population,
                lead,
            )
        )

    @router.get("/api/explore/correlation")
    def correlation_data(
        a: str,
        b: str,
        gene: str | None = None,
        chrom: str | None = None,
        start: int | None = None,
        end: int | None = None,
        a_phenotype: str | None = None,
        b_phenotype: str | None = None,
        p_threshold: float | None = None,
    ) -> Response:
        """Data for the correlation plot (see locusview.explore.correlation)."""
        if p_threshold is not None and not 0 < p_threshold <= 1:
            return JSONResponse(
                {"error": "p_threshold must be in (0, 1]"}, status_code=400
            )
        return answer(
            lambda: correlation.build(
                pair(
                    a,
                    b,
                    gene,
                    chrom,
                    start,
                    end,
                    a_phenotype,
                    b_phenotype,
                    "correlation",
                ),
                p_threshold,
            )
        )

    @router.get("/api/explore/heatmap")
    def heatmap_data(
        keys: str,
        gene: str | None = None,
        chrom: str | None = None,
        start: int | None = None,
        end: int | None = None,
        phenotype: str | None = None,
        rsids: str | None = None,
    ) -> Response:
        """Data for the heatmap across contexts (see locusview.explore.heatmap);
        ``keys`` is a comma-separated list of qtl:<id>, ``rsids`` optional
        variants to show."""
        if chrom is not None and chrom.removeprefix("chr") not in CHROMS:
            return JSONResponse(
                {"error": f"unknown chromosome: {chrom}"}, status_code=400
            )
        return answer(
            lambda: heatmap.build(
                repo,
                keys.split(","),
                gene=gene or None,
                chrom=chrom,
                start=start,
                end=end,
                phenotype=phenotype or None,
                rsids=rsids or None,
                half_window=by_slug["heatmap"].half_window,
            )
        )

    @router.get("/api/explore/regulatory")
    def regulatory_data(
        gene: str | None = None,
        chrom: str | None = None,
        start: int | None = None,
        end: int | None = None,
        qtl: str = "",
        set_ids: str | None = None,
        gwas: str | None = None,
        focus: int | None = None,
        eqtl_p: float = regulatory.EQTL_P,
        context_gene: str | None = None,
        min_score: str = "",
        roadmap: str = "",
        transcripts: str = "canonical",
        variant: str | None = None,
    ) -> Response:
        """Data for the regulatory landscape (see locusview.explore.regulatory):
        ``qtl`` is a comma-separated list of qtl:<id>, ``set_ids`` of the
        regulatory data sets to draw (absent: the genome-wide tracks only),
        ``gwas`` one gwas:<id>, ``focus`` the position to mark."""
        if chrom is not None and chrom.removeprefix("chr") not in CHROMS:
            return JSONResponse(
                {"error": f"unknown chromosome: {chrom}"}, status_code=400
            )
        if not 0 < eqtl_p <= 1:
            return JSONResponse(
                {"error": "eqtl_p must be in (0, 1]"}, status_code=400
            )
        try:
            # "none": nothing chosen (an empty value would be dropped from the
            # query string)
            ids = (
                None
                if set_ids is None
                else []
                if set_ids == "none"
                else [int(x) for x in set_ids.split(",") if x.strip()]
            )
        except ValueError:
            return JSONResponse(
                {"error": "set_ids must be numbers"}, status_code=400
            )
        # Per data type: the lowest link score kept, min_score=abc:0.05,hic:10
        try:
            floors = {
                k: float(v)
                for k, _, v in (
                    x.partition(":") for x in min_score.split(",") if x
                )
            }
        except ValueError:
            return JSONResponse(
                {"error": "min_score takes type:number pairs, comma-separated"},
                status_code=400,
            )
        eids = [e for e in roadmap.split(",") if e]
        if any(not re.fullmatch(r"E\d{3}", e) for e in eids):
            return JSONResponse(
                {"error": "roadmap takes Roadmap epigenome ids such as E116"},
                status_code=400,
            )
        if variant and gene:
            return JSONResponse(
                {"error": "give a gene or a variant, not both"}, status_code=400
            )
        if transcripts not in ("canonical", "all"):
            return JSONResponse(
                {"error": "transcripts is canonical or all"}, status_code=400
            )
        unknown = set(floors) - set(regulatory.TYPES)
        if unknown:
            return JSONResponse(
                {"error": f"unknown data types: {', '.join(sorted(unknown))}"},
                status_code=400,
            )
        return answer(
            lambda: regulatory.build(
                repo,
                qtl=qtl.split(","),
                set_ids=ids,
                gwas=gwas or None,
                focus=focus,
                gene=gene or None,
                chrom=chrom,
                start=start,
                end=end,
                eqtl_p=eqtl_p,
                context_gene=context_gene or None,
                roadmap=eids,
                min_scores=floors,
                all_transcripts=transcripts == "all",
                variant=variant or None,
                half_window=by_slug["regulatory"].half_window,
            )
        )

    @router.get("/api/explore/regulatory/roadmap")
    def regulatory_roadmap() -> Response:
        """Roadmap epigenomes with data: Roadmap id, name, anatomy, type and
        data sets."""
        return JSONResponse(regulatory.roadmap_table(repo))

    @router.get("/api/explore/regulatory/sources")
    def regulatory_sources() -> Response:
        """Every set the page can draw, one block per data source, under the
        source's own names."""
        return JSONResponse(regulatory.source_table(repo))

    @router.get("/api/explore/regulatory/locate")
    def regulatory_locate(q: str = "") -> Response:
        """Where a gene (its TSS), a variant or a chrom:position is: for the
        guide line."""
        try:
            return JSONResponse(regulatory.locate(repo, q))
        except pairdata.PairError as exc:
            return JSONResponse({"error": str(exc)}, status_code=404)

    @router.get("/api/explore/regulatory/types")
    def regulatory_types() -> Response:
        """The data types a figure can draw (key, label, category, kind, default
        sets, note): the "Data shown, per type" table, before any figure is
        drawn."""
        return JSONResponse(
            [dataclasses.asdict(t) for t in regulatory.DATA_TYPES]
        )

    @router.get("/api/explore/regulatory/biosamples")
    def regulatory_biosamples() -> Response:
        """The big table: every biosample with regulatory data and what it has,
        by data type."""
        return JSONResponse(regulatory.biosample_table(repo))

    # The Manhattan sample and the QQ plot's histogram read every variant of a
    # GWAS once (minutes for tens of millions of rows), so each is computed in
    # the background on first request and kept on disk, keyed by the table's row
    # version and the display's settings, so a re-imported GWAS or new settings
    # are computed again. Meanwhile the API answers 202 "preparing".
    cache_dir = Path(get_settings().data_dir) / "explore-cache"
    jobs: dict[str, Future] = {}
    pool = ThreadPoolExecutor(max_workers=2)

    def compute_to(path: Path, compute: Callable[[], dict[str, Any]]) -> None:
        result = compute()
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(result))
        tmp.replace(path)

    @lru_cache(maxsize=16)
    def read_cached(path: Path) -> dict[str, Any]:
        return json.loads(path.read_text())

    def whole_table(
        gwas: str,
        kind: str,
        settings: object,
        compute: Callable[[int], dict[str, Any]],
        build: Callable[[int, dict[str, Any]], dict[str, Any]],
    ) -> Response:
        """Answer from the cached whole-table result, or start computing it and
        answer 202."""
        name, _, number = gwas.partition(":")
        if name != "gwas" or not number.isdigit():
            return JSONResponse(
                {"error": "gwas must be gwas:<id>"}, status_code=400
            )
        gwas_id = int(number)
        if not any(d.id == gwas_id for d in repo.gwas_datasets()):
            return JSONResponse(
                {"error": f"unknown GWAS dataset: {gwas}"}, status_code=400
            )
        version = repo.gwas_row_version(gwas_id)
        tag = hashlib.sha1(repr(settings).encode()).hexdigest()[:8]
        path = cache_dir / f"{kind}-gwas{gwas_id}-v{version}-{tag}.json"
        if not path.exists():
            job = jobs.get(path.name)
            if job is None:
                jobs[path.name] = pool.submit(
                    compute_to, path, lambda: compute(gwas_id)
                )
            elif job.done():
                jobs.pop(path.name)
                if job.exception() is not None:
                    return JSONResponse(
                        {
                            "error": "reading every variant failed: "
                            f"{job.exception()}"
                        },
                        status_code=503,
                    )
            if not path.exists():
                return JSONResponse(
                    {
                        "status": "preparing",
                        "message": "First view of this GWAS: reading every "
                        "variant to draw "
                        "it (one to a few minutes; the result is kept for next "
                        "time)…",
                    },
                    status_code=202,
                )
        return answer(lambda: build(gwas_id, read_cached(path)))

    @router.get("/api/explore/manhattan")
    def manhattan_data(
        gwas: str, threshold: float = manhattan.GENOME_WIDE
    ) -> Response:
        """Data for the Manhattan plot (see locusview.explore.manhattan);
        ``gwas`` is gwas:<id>. ``threshold``: every variant below it is drawn,
        the rest sampled by order of magnitude. Answers 202 with a message while
        the variants are being drawn."""
        if not 0 < threshold < 1:
            return JSONResponse(
                {"error": "threshold must be between 0 and 1"}, status_code=400
            )
        return whole_table(
            gwas,
            "manhattan",
            (manhattan.tiers(threshold), manhattan.SEED),
            lambda i: manhattan.sample(repo, i, threshold),
            lambda i, d: manhattan.build(repo, i, d),
        )

    @router.get("/api/explore/qqplot")
    def qqplot_data(gwas: str) -> Response:
        """Data for the QQ plot (see locusview.explore.qqplot); ``gwas`` is
        gwas:<id>. Answers 202 with a message while every variant is being
        counted."""
        return whole_table(
            gwas,
            "qqplot",
            qqplot.RESOLUTION,
            lambda i: qqplot.histogram(repo, i),
            lambda i, d: qqplot.build(repo, i, d),
        )

    @router.get("/api/explore/expression")
    def expression_data(gene: str = "") -> Response:
        """Data for the gene expression display (see
        locusview.explore.expression)."""
        if not gene.strip():
            return JSONResponse({"error": "give a gene"}, status_code=400)
        return answer(lambda: expression.build(repo, gene))

    return router
