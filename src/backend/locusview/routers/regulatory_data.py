"""``/api/regulatory-data``: a gene's links, or a variant's links, elements and
associations, as JSON for scripts (:mod:`locusview.regulatory_data`; the
Tutorial page describes it)."""

from __future__ import annotations

from fastapi import APIRouter
from fastapi.responses import JSONResponse

from locusview import regulatory_data
from locusview.requestinfo import QtlRepository, RepositoryTimeoutError
from locusview.routers.search_data import DEFAULT_P


def router(repo: QtlRepository) -> APIRouter:
    router = APIRouter()

    @router.get("/api/regulatory-data")
    def regulatory_data_api(
        q: str = "",
        p: str = DEFAULT_P,
        sources: str = "",
        limit: int = regulatory_data.DEFAULT_LIMIT,
    ) -> JSONResponse:
        """``q`` a gene symbol / Ensembl id, or an rsID / variant id /
        ``chr:position``; ``p`` the p-value threshold for a variant's
        associations (default 1e-4); ``sources`` a comma-separated subset of
        re2g, abc, sce2g, screen, crispr, pchic, hic, chiapet (default: all);
        ``limit`` the most links returned (default 5,000)."""
        try:
            return JSONResponse(
                regulatory_data.lookup(
                    repo, q, p.strip() or DEFAULT_P, sources, limit
                )
            )
        except regulatory_data.RegulatoryDataError as exc:
            return JSONResponse(
                {"query": q.strip(), "error": str(exc)}, status_code=exc.status
            )
        except RepositoryTimeoutError:
            return JSONResponse(
                {
                    "query": q.strip(),
                    "error": "The query exceeded the database time limit; try "
                    "again.",
                },
                status_code=503,
            )

    return router
