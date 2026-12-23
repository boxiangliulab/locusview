"""/api/variant-annotation and /api/gene-constraint."""

from __future__ import annotations

from fastapi.testclient import TestClient
from tests.test_explore import _repo

from locusview.requestinfo import VariantAnnotation
from locusview.web import create_app

STOP = VariantAnnotation(
    most_severe="stop_gained",
    category="coding",
    impact="HIGH",
    consequences="stop_gained",
    in_gnomad=True,
    gnomad_filter="PASS",
    gnomad_af=0.05,
    cadd_phred=32.0,
    pangolin_largest_ds=0.09,
    lof="HC",
)
TP53 = {"pli": 0.998, "loeuf": 0.449, "loeuf_decile": 1, "flags": None}


def _client() -> TestClient:
    repo = _repo()
    repo._annotations = {("17", 7_670_000, "A", "G"): STOP}
    repo._constraints = {"ENSG00000141510": TP53}
    return TestClient(create_app(repository=repo))


def test_variants_are_looked_up_by_position_id_or_either_allele_order() -> None:
    body = (
        _client()
        .get(
            "/api/variant-annotation",
            params={
                "q": "chr17:7670000,chr17_7670000_A_G,17:7670000:G:A",
            },
        )
        .json()
    )
    assert set(body["annotation_sources"]) >= {"region", "lof", "constraint"}
    for r in body["results"]:
        (a,) = r["annotations"]
        assert (a["ref"], a["alt"], a["region_detail"]) == (
            "A",
            "G",
            "stop gained",
        )
        assert a["lof"] == "HC" and a["pangolin_largest_ds"] == 0.09
        assert a["gene"]["symbols"] == ["TP53"]
        assert a["gene"]["constraint"] == TP53


def test_bad_variant_queries_are_reported_one_by_one() -> None:
    client = _client()
    body = client.get(
        "/api/variant-annotation", params={"q": ["TP53", "chr17:7670001"]}
    ).json()
    assert "error" in body["results"][0]
    assert body["results"][1]["annotations"] == []
    assert client.get("/api/variant-annotation").status_code == 400
    many = ",".join(f"chr17:{i}" for i in range(1, 202))
    assert (
        client.get("/api/variant-annotation", params={"q": many}).status_code
        == 400
    )


def test_genes_come_with_their_constraint() -> None:
    body = (
        _client()
        .get("/api/gene-constraint", params={"gene": "TP53,NOSUCH"})
        .json()
    )
    tp53, missing = body["results"]
    assert tp53["gene"]["ensembl_id"] == "ENSG00000141510"
    assert tp53["constraint"] == TP53
    assert "error" in missing and "gnomAD v4.1" in body["source"]
