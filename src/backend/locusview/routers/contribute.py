"""Contribute page: people submit their own GWAS or QTL summary statistics.

``GET /contribute`` shows the form: a data type, then one field per column of
LocusCompare2's manifest for that type (``content/submission_fields.py``), the
file and the contact details. The page submits in two steps, so a file of many
GB is streamed rather than held in memory:

- ``POST /api/submissions`` with the fields as JSON: checked, saved, and
  answered with ``{"id", "token"}`` (or 422 with ``{"errors": {field: why}}``)
- ``PUT /api/submissions/{id}/file`` with the file as the request body and the
  token in ``X-Upload-Token``: stored, its header checked against the column
  fields, and answered with the submission ID (``LHS-20261223-0001``), which
  the page shows as the confirmation, and what was received
- ``DELETE /api/submissions/{id}`` with the token: withdraws a submission
  whose file was refused, before the user submits the corrected one

Submissions are kept on disk for review (``locusview.submissions``); nothing
is written to the database.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from fastapi import APIRouter, Header, Request
from fastapi.responses import HTMLResponse, JSONResponse

from locusview import submissions
from locusview.config import get_settings
from locusview.content.submission_fields import (
    CONTACT_FIELDS,
    DATA_TYPES,
    GENE_MODE_DEFAULTS,
    GWAS_FIELDS,
    QTL_FIELDS,
)
from locusview.requestinfo import QtlRepository
from locusview.templating import render as _render


def submissions_root() -> Path:
    settings = get_settings()
    if settings.submission_dir:
        return Path(settings.submission_dir)
    return Path(settings.data_dir) / "submissions"


def router(_repo: QtlRepository) -> APIRouter:
    """``_repo`` is unused (submissions go to disk, not the database)."""
    router = APIRouter()

    @router.get("/contribute", response_class=HTMLResponse)
    def contribute() -> HTMLResponse:
        """The submission form."""
        # A field both types ask (the same object) is shown once for both;
        # one they ask differently (population, sample size) once for each.
        items: list[dict[str, Any]] = [
            {"field": f, "gwas": True,
             "qtl": any(f is q for q in QTL_FIELDS)} for f in GWAS_FIELDS]
        items += [{"field": f, "gwas": False, "qtl": True} for f in QTL_FIELDS
                  if not any(f is g for g in GWAS_FIELDS)]
        for item in items:
            both = item["gwas"] and item["qtl"]
            kind = "b" if both else "g" if item["gwas"] else "q"
            item["uid"] = f"{kind}-{item['field'].key}"

        def section(item: dict[str, Any]) -> str:
            f = item["field"]
            if f.key in ("url", "publication"):
                return "links"
            if f.is_column or f.key in ("delimiter", "gene_id_mode"):
                return "file"
            return "about"

        sections = {name: [i for i in items if section(i) == name]
                    for name in ("about", "file", "links")}
        return _render(
            "contribute.html", active="contribute", data_types=DATA_TYPES,
            sections=sections, contact_fields=CONTACT_FIELDS,
            gene_modes=GENE_MODE_DEFAULTS,
            max_gb=get_settings().submission_max_gb)

    @router.post("/api/submissions")
    def create(payload: dict[str, Any], request: Request) -> JSONResponse:
        """Check and save a submission's fields; the file follows. Where the
        request came from is kept with them, for tracing."""
        client = {
            "ip": request.client.host if request.client else "",
            "forwarded_for": request.headers.get("x-forwarded-for", ""),
            "user_agent": request.headers.get("user-agent", ""),
        }
        try:
            created = submissions.create(submissions_root(), payload, client)
        except submissions.SubmissionError as err:
            return JSONResponse({"errors": err.errors}, status_code=422)
        return JSONResponse({"id": created.id, "token": created.token},
                            status_code=201)

    @router.put("/api/submissions/{submission_id}/file")
    async def upload(submission_id: str, request: Request,
                     x_upload_token: str = Header("")) -> JSONResponse:
        """Store a submission's file and complete the submission."""
        max_bytes = int(get_settings().submission_max_gb * 1e9)
        try:
            record = await submissions.receive_file(
                submissions_root(), submission_id, x_upload_token,
                request.stream(), max_bytes)
        except PermissionError:
            return JSONResponse({"errors": {"token": "wrong upload token"}},
                                status_code=403)
        except submissions.SubmissionError as err:
            return JSONResponse({"errors": err.errors}, status_code=422)
        file_info = record["file"]
        assert isinstance(file_info, dict)
        contact = record["contact"]
        assert isinstance(contact, dict)
        return JSONResponse({"id": record["id"], "status": record["status"],
                             "data_type": record["data_type"],
                             "folder": record["folder"],
                             "received": record["received"],
                             "name": contact["name"],
                             "affiliation": contact["affiliation"],
                             "email": contact["email"],
                             "bytes": file_info["bytes"],
                             "sha256": file_info["sha256"]})

    @router.delete("/api/submissions/{submission_id}")
    def withdraw(submission_id: str,
                 x_upload_token: str = Header("")) -> JSONResponse:
        """Withdraw a submission whose file was refused or never sent."""
        try:
            submissions.discard(submissions_root(), submission_id,
                                x_upload_token)
        except PermissionError:
            return JSONResponse({"errors": {"token": "wrong upload token"}},
                                status_code=403)
        except submissions.SubmissionError as err:
            return JSONResponse({"errors": err.errors}, status_code=422)
        return JSONResponse({"id": submission_id, "status": "withdrawn"})

    return router
