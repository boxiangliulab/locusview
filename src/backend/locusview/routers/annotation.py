"""Variant annotation and gene constraint APIs (see locusview.annotation).

``/api/variant-annotation?q=...`` returns each variant's annotations: region
and consequences (Ensembl VEP 105), gene with its gnomAD constraint, ClinVar,
gnomAD v4.1 frequencies (overall and by genetic ancestry), CADD, SpliceAI,
Pangolin, REVEL and LOFTEE pLoF, with every field's source.
``/api/gene-constraint?gene=...`` returns genes' pLI and LOEUF. Both take
several queries, comma-separated or repeated, up to ``MAX_QUERIES``.
"""

from __future__ import annotations

from typing import Annotated

from fastapi import APIRouter, Query
from fastapi.responses import JSONResponse

from locusview import annotation
from locusview.requestinfo import QtlRepository, RepositoryTimeoutError


def router(repo: QtlRepository) -> APIRouter:
    router = APIRouter()

    def answer(values: list[str], lookup, extra: dict) -> JSONResponse:
        queries = annotation.split_queries(values)
        if not queries:
            return JSONResponse({"error": "no query given"}, status_code=400)
        if len(queries) > annotation.MAX_QUERIES:
            return JSONResponse(
                {"error": f"at most {annotation.MAX_QUERIES} queries a call"},
                status_code=400,
            )
        try:
            results = [lookup(repo, q) for q in queries]
        except RepositoryTimeoutError:
            return JSONResponse(
                {"error": "the database took too long; try fewer queries"},
                status_code=503,
            )
        return JSONResponse({"results": results, **extra})

    @router.get("/api/variant-annotation")
    def variant_annotation(
        q: Annotated[list[str] | None, Query()] = None,
    ) -> JSONResponse:
        """Each variant's annotations (``q``: rsID, ``chr:position`` or
        ``chr_position_ref_alt``; comma-separated or repeated)."""
        return answer(
            q or [],
            annotation.variant_lookup,
            {"annotation_sources": annotation.SOURCES},
        )

    @router.get("/api/gene-constraint")
    def gene_constraint(
        gene: Annotated[list[str] | None, Query()] = None,
    ) -> JSONResponse:
        """Each gene's gnomAD v4.1 constraint (``gene``: symbol or Ensembl id;
        comma-separated or repeated)."""
        return answer(
            gene or [],
            annotation.gene_lookup,
            {"source": annotation.SOURCES["constraint"]},
        )

    return router
