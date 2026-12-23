"""Gene expression across contexts: a gene's median TPM in every context that
records one.

Reproduce a figure with :func:`build` on the same request:

    figure = expression.build(repo, "TP53")

Values come from GTEx's median TPM matrix and from the ``median_tpm`` column of
QTL phenotype tables (eQTL Catalogue); contexts with no value are left out (see
``QtlRepository.gene_expression``). Contexts are grouped by dataset, one panel
per dataset, and listed alphabetically, as on the GTEx portal's gene page. These
are medians only: there is no per-sample distribution to draw.
"""

from __future__ import annotations

from typing import Any

from locusview.explore.pairdata import PairError, compact
from locusview.requestinfo import QtlRepository


def build(repo: QtlRepository, gene: str) -> dict[str, Any]:
    """The figure's data: one group per dataset, each a list of contexts with a
    median TPM."""
    found = repo.resolve_gene(gene.strip())
    if found is None:
        raise PairError(f"gene not found: {gene}")
    groups: dict[str, list[dict[str, Any]]] = {}
    for v in repo.gene_expression(found):
        context = v.context.replace("_", " ")
        label = (
            f"{v.source_project_id.replace('_', ' ')}: {context}"
            if v.source_project_id
            else context
        )
        groups.setdefault(v.dataset, []).append(
            {
                "label": label,
                "context": context,
                "project": v.source_project_id or "",
                "value": compact(v.value),
            }
        )
    order = sorted(
        groups, key=lambda name: (not name.startswith("GTEx"), name.lower())
    )
    return {
        "display": "expression",
        "gene": {"symbol": found.symbol, "ensembl_id": found.ensembl_id},
        "unit": "TPM",
        "groups": [
            {
                "dataset": name,
                "contexts": sorted(
                    groups[name], key=lambda c: c["label"].lower()
                ),
            }
            for name in order
        ],
    }
