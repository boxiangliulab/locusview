"""/api/regulatory-data: a gene's links, a variant's links, elements and
associations."""

from __future__ import annotations

from fastapi.testclient import TestClient
from tests.test_explore import _regulatory_repo

from locusview.web import create_app


def _get(**params: object) -> tuple[int, dict]:
    client = TestClient(create_app(repository=_regulatory_repo()))
    r = client.get("/api/regulatory-data", params=params)
    return r.status_code, r.json()


def test_a_gene_gets_its_canonical_transcript_and_every_link_naming_it() -> (
    None
):
    status, body = _get(q="TP53")
    assert status == 200 and body["type"] == "gene"
    gene = body["gene"]
    assert (gene["symbol"], gene["strand"], gene["tss"]) == (
        "TP53",
        "-",
        7_687_550,
    )  # - strand: its end
    assert gene["canonical_transcript"]["name"] == "TP53-201"
    # two ABC links and one rE2G link name TP53 (one ABC element is far, its
    # gene end is at the TSS); the ABC link to gene X is left out
    assert body["n_links"] == 3 and body["links_by_source"] == {
        "ENCODE-rE2G": 1,
        "ABC Nasser 2021": 2,
    }
    first = body["links"][0]
    assert (
        first["source"] == "ENCODE-rE2G"
        and first["kind"] == "enhancer-gene prediction"
    )
    assert (first["biosample"], first["cell"], first["accession"]) == (
        "K562",
        "K562",
        "ENCFF1",
    )
    assert (
        first["start1"],
        first["end1"],
        first["gene_end"],
        first["gene"],
    ) == (7_670_000, 7_670_400, "end2", "TP53")
    abc = [
        r["score"] for r in body["links"] if r["source"] == "ABC Nasser 2021"
    ]
    assert abc == [0.2, 0.05]  # strongest first within a source


def test_sources_and_limit_choose_what_comes_back() -> None:
    status, body = _get(q="TP53", sources="abc")
    assert status == 200 and body["links_by_source"] == {"ABC Nasser 2021": 2}
    status, body = _get(q="TP53", limit=1)
    assert body["n_links"] == 1 and body["links_truncated"] is True
    assert (
        body["n_links_found"] == 3
        and sum(body["links_by_source"].values()) == 3
    )  # counted before the limit
    status, body = _get(q="TP53", sources="abc,nope")
    assert status == 400 and "unknown source nope" in body["error"]


def test_a_position_gets_the_links_and_elements_on_its_base() -> None:
    status, body = _get(q="chr17:7670021")
    assert status == 200 and body["type"] == "variant"
    assert body["variant"] == {
        "rsid": None,
        "chrom": "17",
        "position": 7_670_021,
    }
    # base 7,670,021 is [7670020, 7670021): inside the rE2G element and the
    # GATA1 peak
    assert [r["source"] for r in body["links"]] == ["ENCODE-rE2G"]
    assert body["tfs"] == ["GATA1"]
    tf = next(e for e in body["elements"] if e["element"] == "TF ChIP-seq peak")
    assert (tf["tf"], tf["tf_cells"], tf["start"], tf["end"]) == (
        "GATA1",
        "K562",
        7_669_950,
        7_670_050,
    )
    assert body["associations"] == []  # nothing tested at that base


def test_a_variant_id_is_looked_up_as_its_position() -> None:
    status, body = _get(q="chr17_7670021_A_G")
    assert (
        status == 200
        and body["variant"]["position"] == 7_670_021
        and body["tfs"] == ["GATA1"]
    )


def test_an_rsid_gets_its_associations_in_every_significant_context() -> None:
    status, body = _get(q="rs11")
    assert status == 200 and body["variant"] == {
        "rsid": "rs11",
        "chrom": "17",
        "position": 7_670_000,
    }
    rows = body["associations"]
    # p < 1e-4: Whole_Blood 1e-20 and Lung 1e-8 (QTL), the GWAS 1e-12; best
    # first
    assert [r["pvalue"] for r in rows] == [1e-20, 1e-12, 1e-8]
    assert {r["type"] for r in rows} == {"eQTL", "GWAS"}
    status, body = _get(q="rs11", p="1e-10")
    assert [r["pvalue"] for r in body["associations"]] == [1e-20, 1e-12]


def test_bad_input_gets_a_message_and_status() -> None:
    assert _get(q="")[0] == 400
    assert _get(q="NOSUCHGENE")[0] == 404
    assert _get(q="rs999999")[0] == 404
    status, body = _get(q="chr17:7000000-8000000")
    assert status == 400 and "region" in body["error"]
    assert _get(q="TP53", limit=0)[0] == 400
    assert _get(q="rs11", p="2")[0] == 400
