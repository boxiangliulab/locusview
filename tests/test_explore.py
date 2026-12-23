"""Explore multiple displays: gallery and display pages, the shared pair step
and both plots."""

from __future__ import annotations

import math

import pytest
from fastapi.testclient import TestClient

from locusview.explore import correlation, pairdata
from locusview.requestinfo import (
    Dataset,
    EqtlAssociation,
    FakeQtlRepository,
    Gene,
    GwasAssociation,
    GwasDataset,
)
from locusview.web import create_app

PHEN = "ENSG00000141510.18"


def _qtl(
    dataset: int,
    pos: int,
    ref: str,
    alt: str,
    p: float,
    beta: float,
    rs: int | None,
) -> EqtlAssociation:
    return EqtlAssociation(
        dataset,
        141510,
        rs,
        17,
        pos,
        p,
        beta,
        0.05,
        ref=ref,
        alt=alt,
        phenotype_id=PHEN,
    )


def _repo() -> FakeQtlRepository:
    return FakeQtlRepository(
        datasets=[
            Dataset(1, "Whole_Blood", "GTEx_v10-eQTL-ALL"),
            Dataset(2, "Lung", "GTEx_v10-eQTL-ALL"),
        ],
        genes=[
            Gene(
                141510,
                "TP53",
                "ENSG00000141510.16",
                "17",
                7_661_779,
                7_687_550,
                "-",
            )
        ],
        associations=[
            _qtl(1, 7_670_000, "A", "G", 1e-20, 0.5, 11),
            _qtl(1, 7_671_000, "C", "T", 1e-5, 0.2, 12),
            _qtl(1, 7_672_000, "G", "A", 0.3, -0.1, 13),
            _qtl(1, 7_673_000, "T", "C", 0.5, 0.05, None),
            _qtl(
                1, 7_674_000, "A", "C", 0.01, 0.3, 15
            ),  # B has A>T here: different alleles
            _qtl(2, 7_670_000, "A", "G", 1e-8, 0.4, 11),
            _qtl(
                2, 7_671_000, "T", "C", 1e-3, -0.15, 12
            ),  # swapped alleles: beta is negated
            _qtl(2, 7_672_000, "G", "A", 0.2, -0.05, 13),
            _qtl(2, 7_673_000, "T", "C", 0.9, 0.0, None),
            _qtl(2, 7_674_000, "A", "T", 0.5, 0.1, 15),
        ],
        gwas_datasets=[
            GwasDataset(
                1, "Basophil_count", "EUR", "GWAS Catalog", "GCST90002379"
            )
        ],
        gwas_associations=[
            GwasAssociation(
                1, 17, 7_670_000, 1e-12, 0.2, 0.03, ref="A", alt="G", rs_id=11
            ),
            GwasAssociation(
                1, 17, 7_671_000, 1e-2, 0.05, 0.03, ref="C", alt="T", rs_id=12
            ),
            GwasAssociation(
                1, 17, 9_500_000, 1e-9, 0.1, 0.03, ref="C", alt="T", rs_id=99
            ),  # outside the window
        ],
        ld={("17", 11, "EUR"): {12: 0.85, 13: 0.3}},
    )


def _client() -> TestClient:
    return TestClient(create_app(repository=_repo()))


def test_gallery_lists_both_displays_and_the_nav_has_explore() -> None:
    html = _client().get("/explore").text
    assert "Explore multiple displays" in html and 'href="/explore"' in html
    assert (
        'href="/explore/locuscompare"' in html
        and 'href="/explore/correlation"' in html
    )
    assert "LocusCompare plot" in html and "Correlation plot" in html
    # the heatmap is set aside: no tile and no page, its API stays
    assert 'href="/explore/heatmap"' not in html
    assert _client().get("/explore/heatmap").status_code == 404


def test_display_pages_load_their_own_script_and_unknown_ones_are_404() -> None:
    client = _client()
    assert (
        "js/explore-locuscompare.js" in client.get("/explore/locuscompare").text
    )
    assert (
        "js/explore-correlation.js" in client.get("/explore/correlation").text
    )
    assert client.get("/explore/nothing").status_code == 404


def test_pair_lines_up_variants_and_turns_b_to_a_alt_allele() -> None:
    pair = pairdata.load_pair(_repo(), "qtl:1", "qtl:2", gene="TP53")
    rows = {r["position"]: r for r in pair.rows}
    assert sorted(rows) == [7_670_000, 7_671_000, 7_672_000, 7_673_000]
    assert rows[7_671_000]["beta_b"] == 0.15 and rows[7_671_000]["flipped_b"]
    assert rows[7_670_000]["beta_b"] == 0.4 and not rows[7_670_000]["flipped_b"]
    assert pair.allele_mismatch == 1
    assert (
        pair.window.start == 7_661_779 - 1_000_000 and pair.a.phenotype == PHEN
    )


def test_locuscompare_colors_by_ld_with_the_strongest_shared_variant() -> None:
    body = (
        _client()
        .get(
            "/api/explore/locuscompare",
            params={"a": "gwas:1", "b": "qtl:1", "gene": "TP53"},
        )
        .json()
    )
    assert (
        body["shared"] == 2
        and body["lead"]["rs_id"] == 11
        and body["ld_available"]
    )
    P = body["points"]  # one array per field
    at = {name: i for i, name in enumerate(P["name"])}
    assert (
        body["lead_index"] == at[11]
        and body["palette"][P["color"][at[11]]] == "#f97316"
    )
    assert (
        P["r2"][at[12]] == 0.85
        and body["palette"][P["color"][at[12]]] == "#DB3D11"
    )
    assert math.isclose(P["log_p_a"][at[11]], 12) and math.isclose(
        P["log_p_b"][at[11]], 20
    )
    assert (
        body["stats"]["method"] == "spearman" and body["stats"]["n"] == 2
    )  # too few for a rho


def test_locuscompare_without_ld_still_draws_and_says_why() -> None:
    body = (
        _client()
        .get(
            "/api/explore/locuscompare",
            params={
                "a": "gwas:1",
                "b": "qtl:1",
                "gene": "TP53",
                "population": "AFR",
            },
        )
        .json()
    )
    assert (
        not body["ld_available"]
        and "not in the 1000 Genomes AFR panel" in body["ld_note"]
    )
    assert len(body["points"]["position"]) == 2


def test_correlation_and_its_threshold() -> None:
    client = _client()
    body = client.get(
        "/api/explore/correlation",
        params={"a": "qtl:1", "b": "qtl:2", "gene": "TP53"},
    ).json()
    assert (
        body["n"] == 4
        and body["stats"]["rho"] > 0.7
        and body["stats"]["method"] == "spearman"
    )
    strict = client.get(
        "/api/explore/correlation",
        params={
            "a": "qtl:1",
            "b": "qtl:2",
            "gene": "TP53",
            "p_threshold": 1e-4,
        },
    ).json()
    assert (
        strict["n"] == 2 and strict["stats"]["rho"] is None
    )  # too few variants for a correlation


def test_pearson_matches_a_known_value() -> None:
    s = correlation.pearson([1, 2, 3, 4, 5], [2, 4, 5, 4, 5])
    assert math.isclose(s["r"], 0.7745966, rel_tol=1e-6)
    assert s["ci_low"] < s["r"] < s["ci_high"] and math.isclose(s["slope"], 0.6)


@pytest.mark.parametrize(
    "params,error",
    [
        ({"a": "qtl:1", "b": "qtl:2", "gene": "NOPE"}, "gene not found"),
        ({"a": "qtl:1", "b": "x:2", "gene": "TP53"}, "qtl:<id> or gwas:<id>"),
        (
            {
                "a": "qtl:1",
                "b": "qtl:2",
                "chrom": "17",
                "start": 1,
                "end": 20_000_000,
            },
            "at most",
        ),
        ({"a": "qtl:1", "b": "qtl:2"}, "give a gene"),
    ],
)
def test_bad_requests_get_a_message(
    params: dict[str, object], error: str
) -> None:
    response = _client().get("/api/explore/correlation", params=params)
    assert response.status_code == 400 and error in response.json()["error"]


def test_in_a_region_b_plots_the_same_phenotype_as_a_when_it_has_it() -> None:
    other = "ENSG00000999999.1"
    repo = _repo()
    repo._genes.append(
        Gene(999999, "OTHER", other, "17", 7_670_000, 7_690_000, "+")
    )
    repo._associations += [  # B's best phenotype in the window is another gene
        EqtlAssociation(
            2,
            999999,
            21,
            17,
            7_670_500,
            1e-30,
            1.0,
            0.1,
            ref="C",
            alt="T",
            phenotype_id=other,
        ),
    ]
    pair = pairdata.load_pair(
        repo, "qtl:1", "qtl:2", chrom="17", start=7_600_000, end=7_700_000
    )
    assert (
        pair.a.phenotype == PHEN
        and pair.b.phenotype == PHEN
        and other in pair.b.phenotypes
    )
    chosen = pairdata.load_pair(
        repo,
        "qtl:1",
        "qtl:2",
        chrom="17",
        start=7_600_000,
        end=7_700_000,
        b_phenotype=other,
    )
    assert chosen.b.phenotype == other


def _heatmap_repo() -> FakeQtlRepository:
    """Three contexts: 1 and 2 agree, 3 has the opposite sign."""
    repo = _repo()
    repo._datasets.append(Dataset(3, "Liver", "GTEx_v10-eQTL-ALL"))
    for pos, beta in (
        (7_670_000, -0.5),
        (7_671_000, -0.2),
        (7_672_000, 0.1),
        (7_673_000, -0.05),
    ):
        repo._associations.append(
            _qtl(
                3,
                pos,
                "A" if pos != 7_671_000 else "C",
                "G" if pos != 7_671_000 else "T",
                1e-3,
                beta,
                None,
            )
        )
    return repo


def test_heatmap_lead_variants_in_every_context_aligned() -> None:
    client = TestClient(create_app(repository=_heatmap_repo()))
    keys = "qtl:1,qtl:2,qtl:3"
    body = client.get(
        "/api/explore/heatmap", params={"keys": keys, "gene": "TP53"}
    ).json()
    assert [c["key"] for c in body["contexts"]] == ["qtl:1", "qtl:2", "qtl:3"]
    # Every context's lead is the same variant here, so one row by default.
    assert [v["position"] for v in body["variants"]] == [7_670_000]
    assert (
        body["z"][0][0] == 10.0
        and body["log_p"][0][0] == 20.0
        and body["phenotype"] == PHEN
    )
    both = client.get(
        "/api/explore/heatmap",
        params={"keys": keys, "gene": "TP53", "rsids": "rs11 rs12"},
    ).json()
    r = [v["rs_id"] for v in both["variants"]].index(12)
    assert (
        both["beta"][r][0] == 0.2 and both["beta"][r][1] == 0.15
    )  # context 2 lists T/C: negated


def test_heatmap_takes_requested_rs_ids_and_lists_what_is_left_out() -> None:
    repo = _heatmap_repo()
    repo._datasets.append(
        Dataset(4, "Brain", "GTEx_v10-eQTL-ALL")
    )  # no rows at all
    client = TestClient(create_app(repository=repo))
    body = client.get(
        "/api/explore/heatmap",
        params={
            "keys": "qtl:1,qtl:2,qtl:4",
            "gene": "TP53",
            "rsids": "rs12, rs999",
        },
    ).json()
    assert [v["rs_id"] for v in body["variants"]] == [12]
    assert {x["key"] for x in body["left_out"]} == {"qtl:4", "rs999"}
    for params, error in (
        ({"keys": "qtl:1", "gene": "TP53"}, "at least two"),
        ({"keys": "qtl:1,gwas:1", "gene": "TP53"}, "QTL contexts only"),
        (
            {"keys": "qtl:1,qtl:2", "gene": "TP53", "rsids": "abc"},
            "not an rs id",
        ),
    ):
        response = client.get("/api/explore/heatmap", params=params)
        assert (
            response.status_code == 400 and error in response.json()["error"]
        ), params


def test_axis_lines_follow_the_data_browser_and_correlation_uses_500_kb() -> (
    None
):
    client = _client()
    body = client.get(
        "/api/explore/correlation",
        params={"a": "qtl:1", "b": "gwas:1", "gene": "TP53"},
    ).json()
    assert (
        body["a"]["axis"] == [PHEN, "Whole Blood (GTEx v10)"]
        and body["a"]["measure"] == "eQTL"
    )
    assert (
        body["b"]["axis"] == ["Basophil count (EUR)", "GWAS"]
        and body["b"]["measure"] == ""
    )
    w = body["window"]
    assert (w["start"], w["end"], w["half_window"]) == (
        7_561_779,
        7_761_779,
        100_000,
    )
    lc = client.get(
        "/api/explore/locuscompare",
        params={"a": "gwas:1", "b": "qtl:1", "gene": "TP53"},
    ).json()
    assert lc["window"]["half_window"] == 1_000_000
    assert "start &plusmn;100 kb" in " ".join(
        client.get("/explore/correlation").text.split()
    )
    assert "start &plusmn;1 Mb" in " ".join(
        client.get("/explore/locuscompare").text.split()
    )


def _gwas_repo() -> FakeQtlRepository:
    from locusview.requestinfo import ExpressionValue

    repo = _repo()
    repo._gwas_associations += [
        GwasAssociation(
            1, 17, 7_670_800, 1e-15, 0.3, 0.03, ref="T", alt="C", rs_id=55
        ),  # within 1 Mb of rs11
        GwasAssociation(
            1, 2, 1_000_000, 1e-9, 0.1, 0.02, ref="G", alt="A", rs_id=77
        ),
        GwasAssociation(
            1, 2, 5_000_000, 0.4, 0.1, 0.02, ref="G", alt="A", rs_id=78
        ),
        GwasAssociation(
            1, 3, 2_000_000, 0.0, 0.5, 0.02, ref="C", alt="T", rs_id=88
        ),  # p underflowed
    ]
    repo._expression = {
        141510: [
            ExpressionValue("GTEx_v10", "Whole_Blood", 12.5),
            ExpressionValue("GTEx_v10", "Adipose_Subcutaneous", 22.6),
            ExpressionValue(
                "eQTL-Catalogue", "macrophage_naive", 44.9, "Alasoo_2018"
            ),
        ]
    }
    return repo


def test_manhattan_draws_all_significant_and_a_share_of_the_rest(
    tmp_path, monkeypatch
) -> None:
    import time

    from locusview.config import get_settings
    from locusview.explore import manhattan

    monkeypatch.setenv("LOCUSVIEW_DATA_DIR", str(tmp_path))
    get_settings.cache_clear()
    repo = _gwas_repo()
    # 400 extra weak variants on chr4: about 1% of them are drawn
    repo._gwas_associations += [
        GwasAssociation(1, 4, 1_000 + k, 0.5, 0.01, 0.02, ref="A", alt="G")
        for k in range(400)
    ]
    try:
        client = TestClient(create_app(repository=repo))
        first = client.get("/api/explore/manhattan", params={"gwas": "gwas:1"})
        assert (
            first.status_code == 202
            and "every variant" in first.json()["message"]
        )
        for _ in range(100):  # drawn in the background
            response = client.get(
                "/api/explore/manhattan", params={"gwas": "gwas:1"}
            )
            if response.status_code == 200:
                break
            time.sleep(0.05)
        body = response.json()
        assert (
            body["chroms"][:2] == ["1", "2"]
            and body["offsets"][1] == 248_956_422
        )
        assert body["tiers"][0] == [5e-8, 1.0] and body["n_total"] == 407
        assert list(tmp_path.glob("explore-cache/manhattan-gwas1-v407-*.json"))
        P = body["points"]
        strong = [lp for lp in P["log_p"] if lp > 7.3]
        assert (
            len(strong) == 4
        )  # every p < 5e-8 variant; the one reported as 0 is left out
        weak = sum(1 for c in P["chrom"] if body["chroms"][c] == "4")
        assert 0 < weak < 20  # a ~1% share of the 400
        assert (
            body["n_zero_p"] == 1 and "zero_p" not in P and "leads" not in body
        )  # no labels
        assert 2_000_000 not in [
            p for c, p in zip(P["chrom"], P["position"], strict=True) if c == 2
        ]
        again = manhattan.sample(repo, 1)  # the seeded draw repeats
        assert [
            x
            for x, z in zip(again["position"], again["zero_p"], strict=True)
            if not z
        ] == P["position"]
        assert (
            client.get(
                "/api/explore/manhattan", params={"gwas": "qtl:1"}
            ).status_code
            == 400
        )
        assert (
            client.get(
                "/api/explore/manhattan", params={"gwas": "gwas:9"}
            ).status_code
            == 400
        )
    finally:
        get_settings.cache_clear()


def test_expression_groups_by_dataset_with_gtex_first_and_skips_missing() -> (
    None
):
    client = TestClient(create_app(repository=_gwas_repo()))
    body = client.get("/api/explore/expression", params={"gene": "TP53"}).json()
    assert [g["dataset"] for g in body["groups"]] == [
        "GTEx_v10",
        "eQTL-Catalogue",
    ]
    gtex = body["groups"][0]["contexts"]
    assert [c["label"] for c in gtex] == ["Adipose Subcutaneous", "Whole Blood"]
    assert (
        body["groups"][1]["contexts"][0]["label"]
        == "Alasoo 2018: macrophage naive"
    )
    assert (
        client.get(
            "/api/explore/expression", params={"gene": "NOPE"}
        ).status_code
        == 400
    )
    assert client.get("/api/explore/expression").status_code == 400
    html = client.get("/explore").text
    assert (
        'href="/explore/manhattan"' in html
        and 'href="/explore/expression"' in html
    )


def test_qqplot_uses_every_variant_and_lambda_is_one_under_the_null(
    tmp_path, monkeypatch
) -> None:
    import time

    from locusview.config import get_settings
    from locusview.explore import qqplot

    monkeypatch.setenv("LOCUSVIEW_DATA_DIR", str(tmp_path))
    get_settings.cache_clear()
    repo = _repo()
    repo._gwas_associations = [  # 1,000 null p-values, evenly spread
        GwasAssociation(
            1, 5, 1_000 + k, (k + 0.5) / 1000, 0.0, 0.1, ref="A", alt="G"
        )
        for k in range(1000)
    ]
    try:
        client = TestClient(create_app(repository=repo))
        assert (
            client.get(
                "/api/explore/qqplot", params={"gwas": "gwas:1"}
            ).status_code
            == 202
        )
        for _ in range(100):
            response = client.get(
                "/api/explore/qqplot", params={"gwas": "gwas:1"}
            )
            if response.status_code == 200:
                break
            time.sleep(0.05)
        body = response.json()
        assert body["n"] == 1000 and abs(body["lambda"] - 1.0) < 0.01
        # Under the null, observed follows expected: the strongest point sits
        # near the diagonal.
        assert abs(body["observed"][0] - body["expected"][0]) < 0.1
        assert list(tmp_path.glob("explore-cache/qqplot-gwas1-v1000-*.json"))
        assert math.isclose(qqplot.chi2_from_p(0.05), 3.8415, rel_tol=1e-3)
        assert "js/explore-qqplot.js" in client.get("/explore/qqplot").text
    finally:
        get_settings.cache_clear()


def test_manhattan_bands_follow_orders_of_magnitude_below_the_threshold() -> (
    None
):
    from locusview.explore import manhattan

    assert manhattan.tiers() == (
        (5e-8, 1.0),
        (5e-7, 0.10),
        (5e-6, 0.05),
        (1.0 + 1e-9, 0.01),
    )
    assert manhattan.tiers(0.01) == (
        (0.01, 1.0),
        (0.1, 0.10),
        (1.0 + 1e-9, 0.01),
    )


def test_manhattan_with_a_user_threshold_draws_everything_below_it(
    tmp_path, monkeypatch
) -> None:
    import time

    from locusview.config import get_settings

    monkeypatch.setenv("LOCUSVIEW_DATA_DIR", str(tmp_path))
    get_settings.cache_clear()
    try:
        client = TestClient(create_app(repository=_gwas_repo()))
        params = {"gwas": "gwas:1", "threshold": 0.02}
        for _ in range(100):
            response = client.get("/api/explore/manhattan", params=params)
            if response.status_code == 200:
                break
            time.sleep(0.05)
        body = response.json()
        assert body["threshold"] == 0.02 and body["tiers"][0] == [0.02, 1.0]
        # every p < 0.02 variant, rs12 (p = 0.01) too; the one reported as 0 is
        # not drawn
        assert (
            len(body["points"]["position"]) >= 5
            and 7_671_000 in body["points"]["position"]
        )
        bad = client.get(
            "/api/explore/manhattan", params={"gwas": "gwas:1", "threshold": 2}
        )
        assert bad.status_code == 400
    finally:
        get_settings.cache_clear()


def test_spearman_uses_ranks_with_ties_and_matches_a_known_value() -> None:
    assert correlation.ranks([10, 20, 20, 5]) == [2.0, 3.5, 3.5, 1.0]
    s = correlation.spearman([1, 2, 3, 4, 5], [2, 4, 5, 4, 5])
    assert math.isclose(s["rho"], 7 / math.sqrt(90), rel_tol=1e-9)  # 0.7379
    assert s["ci_low"] < s["rho"] < s["ci_high"]
    # Ranks make it robust to one huge effect that drives Pearson's r.
    xs, ys = [1, 2, 3, 4, 100], [5, 4, 3, 2, 100]
    assert (
        correlation.pearson(xs, ys)["r"] > 0.9
        and correlation.spearman(xs, ys)["rho"] < 0.1
    )


def test_dataset_keys_turn_back_into_picker_choices_for_links() -> None:
    client = _client()
    assert client.get(
        "/api/explore/dataset", params={"key": "qtl:2"}
    ).json() == {
        "kind": "qtl",
        "dataset": "GTEx_v10",
        "project": "",
        "type": "eQTL",
        "context": 2,
    }
    assert client.get(
        "/api/explore/dataset", params={"key": "gwas:1"}
    ).json() == {
        "kind": "gwas",
        "dataset": "GWAS Catalog",
        "trait": 1,
    }
    assert (
        client.get("/api/explore/dataset", params={"key": "qtl:99"}).status_code
        == 404
    )


def _regulatory_repo() -> FakeQtlRepository:
    from locusview.requestinfo import (
        RegulatoryBiosample,
        RegulatoryLinkRow,
        RegulatorySet,
    )

    repo = _repo()
    ccre = RegulatorySet(
        1, "ENCODE cCRE V4", "element", "SCREEN", "", "", "", "V4", "u"
    )
    abc = RegulatorySet(
        2,
        "ABC Nasser 2021",
        "link",
        "ABC",
        "K562",
        "K562",
        "ABC score",
        "V3",
        "u",
        biosample_id=7,
    )
    re2g = RegulatorySet(
        3,
        "ENCODE-rE2G",
        "link",
        "rE2G",
        "K562",
        "ENCFF1",
        "score",
        "E1",
        "u",
        biosample_id=7,
    )
    dnase = RegulatorySet(
        4,
        "DNase-seq signal (ENCODE portal)",
        "signal",
        "DNase-seq",
        "K562",
        "ENCFF2",
        "",
        "D1",
        "u",
        biosample_id=7,
        file_path="/x.bw",
    )
    tf = RegulatorySet(
        5, "ReMap 2022 TF peaks", "element", "TF ChIP", "", "", "", "R", "u"
    )
    repo._regulatory = {
        ccre: [
            ("17", 7_668_000, 7_668_300, "EH38E1", "dELS"),
            ("17", 9_900_000, 9_900_300, "EH38E2", "PLS"),
        ],
        abc: [
            (
                "17",
                RegulatoryLinkRow(
                    7_668_000, 7_668_300, 7_687_549, 7_687_550, "TP53", 0.2
                ),
            ),
            (
                "17",
                RegulatoryLinkRow(
                    7_100_000, 7_100_500, 7_687_549, 7_687_550, "TP53", 0.05
                ),
            ),
            (
                "17",
                RegulatoryLinkRow(
                    9_000_000, 9_000_500, 9_100_000, 9_100_001, "X", 0.9
                ),
            ),
        ],
        re2g: [
            (
                "17",
                RegulatoryLinkRow(
                    7_670_000, 7_670_400, 7_687_549, 7_687_550, "TP53", 0.6
                ),
            )
        ],
        dnase: [("17", 7_669_900, 7_670_100, 12.5)],
        tf: [
            ("17", 7_669_950, 7_670_050, "K562", "GATA1"),
            ("17", 7_700_000, 7_700_100, "K562", "CTCF"),
        ],
    }
    repo._biosamples = [
        RegulatoryBiosample(
            7,
            "EFO:0002067",
            "K562",
            "cell line",
            "blood",
            "immune system",
            (("DNase-seq", 1), ("ENCODE-rE2G", 1)),
        )
    ]
    return repo


def test_regulatory_one_block_per_source_around_focus() -> None:
    from locusview.explore import regulatory

    # 1 cCRE V4 (genome-wide), 2 ABC, 3 rE2G, 4 DNase, 5 ReMap; 99 does not
    # exist
    data = regulatory.build(
        _regulatory_repo(),
        qtl=["qtl:1"],
        set_ids=[2, 3, 4, 1, 5, 99],
        gene="TP53",
    )
    (q,) = data["qtl"]
    # Only p < 1e-5 (1e-5 itself is not below); TP53 is on the minus strand, so
    # its TSS is its end.
    assert q["variant"] == [7_670_000] and q["target"] == [7_687_550]
    assert data["focus"] == 7_670_000  # the first QTL context's lead variant
    assert [t["tf"] for t in data["tfs"]] == [
        "GATA1"
    ]  # peaks covering the focus only
    assert [t["source"] for t in data["annotation"]] == ["ENCODE cCRE V4"]
    # one block per source, in the page's order, each set under the source's own
    # sample name
    assert [g["block"]["key"] for g in data["groups"]] == [
        "encode_signal",
        "re2g",
        "abc",
    ]
    assert [
        (t["kind"], t["band"]) for g in data["groups"] for t in g["tracks"]
    ] == [("signal", "K562"), ("links", "K562"), ("links", "K562")]
    signal = data["groups"][0]["tracks"][0]["values"]
    assert len(signal) == data["bins"] and max(v or 0 for v in signal) == 12.5
    assert data["groups"][2]["tracks"][0]["score"] == [
        0.2,
        0.05,
    ]  # strongest first, in the window only
    assert data["left_out"] == [{"key": "set:99", "reason": "unknown data set"}]
    assert data["genes"]["symbol"] == ["TP53"]
    # without set_ids: the genome-wide tracks, no source block
    plain = regulatory.build(_regulatory_repo(), qtl=["qtl:1"], gene="TP53")
    assert plain["groups"] == [] and [
        t["source"] for t in plain["annotation"]
    ] == ["ENCODE cCRE V4"]


def test_regulatory_api_lists_sources_refuses_bad_input() -> None:
    client = TestClient(create_app(repository=_regulatory_repo()))
    table = client.get("/api/explore/regulatory/biosamples").json()
    assert table[0]["name"] == "K562" and table[0]["datasets"] == {
        "DNase-seq": 1,
        "ENCODE-rE2G": 1,
    }
    blocks = {
        b["key"]: b
        for b in client.get("/api/explore/regulatory/sources").json()
    }
    assert [s["source"] for s in blocks["genome_wide"]["sets"]] == [
        "ENCODE cCRE V4",
        "ReMap 2022 TF peaks",
    ]
    assert (
        blocks["encode_signal"]["types"][:2] == ["dnase", "atac"]
        and blocks["genome_wide"]["types"] == []
    )
    (dnase,) = blocks["encode_signal"]["sets"]
    assert (
        dnase["id"],
        dnase["sample"],
        dnase["type"],
        dnase["cell_id"],
        dnase["rank"],
    ) == (4, "K562", "dnase", 7, 0)
    bad = client.get(
        "/api/explore/regulatory", params={"gene": "TP53", "set_ids": "x"}
    )
    assert bad.status_code == 400
    bad = client.get(
        "/api/explore/regulatory", params={"gene": "TP53", "eqtl_p": 2}
    )
    assert bad.status_code == 400
    ok = client.get(
        "/api/explore/regulatory", params={"gene": "TP53", "set_ids": "4"}
    )
    assert (
        ok.status_code == 200
        and ok.json()["groups"][0]["block"]["key"] == "encode_signal"
    )
    assert "js/explore-regulatory.js" in client.get("/explore/regulatory").text


def test_a_zoomed_region_keeps_the_gene_it_came_from() -> None:
    from locusview.explore import regulatory

    region = dict(chrom="17", start=7_600_000, end=7_700_000)
    plain = regulatory.build(_regulatory_repo(), qtl=["qtl:1"], **region)
    zoomed = regulatory.build(
        _regulatory_repo(), qtl=["qtl:1"], context_gene="TP53", **region
    )
    assert plain["window"]["gene"] is None
    assert (
        zoomed["window"]["gene"]["symbol"] == "TP53"
        and zoomed["window"]["start"] == 7_600_000
    )
    assert zoomed["qtl"][0]["target"] == [7_687_550]  # still TP53's TSS


def test_regulatory_filters_links_by_score_with_counts() -> None:
    from locusview.explore import regulatory

    repo = _regulatory_repo()
    data = regulatory.build(
        repo, set_ids=[2, 4], gene="TP53", min_scores={"abc": 0.1}
    )
    tracks = {t["type"]: t for g in data["groups"] for t in g["tracks"]}
    assert set(tracks) == {"dnase", "abc"}  # only the chosen sets
    abc = tracks["abc"]
    assert (
        abc["category"] == "Enhancer-gene predictions"
        and abc["type_label"] == "ABC (Nasser 2021)"
    )
    assert abc["score"] == [0.2] and (abc["n_window"], abc["n_pass"]) == (
        2,
        1,
    )  # 0.05 < 0.1
    assert any(t["key"] == "screen_crispr" for t in data["types"])
    client = TestClient(create_app(repository=repo))
    bad = client.get(
        "/api/explore/regulatory",
        params={"gene": "TP53", "min_score": "nonsense:1"},
    )
    assert (
        bad.status_code == 400 and "unknown data types" in bad.json()["error"]
    )
    bad = client.get(
        "/api/explore/regulatory", params={"gene": "TP53", "min_score": "abc:x"}
    )
    assert bad.status_code == 400


def test_locate_places_a_gene_variant_or_position_for_the_guide_line() -> None:
    client = TestClient(create_app(repository=_regulatory_repo()))
    tp53 = client.get(
        "/api/explore/regulatory/locate", params={"q": "TP53"}
    ).json()
    assert tp53 == {
        "chrom": "17",
        "position": 7_687_550,
        "label": "TP53 TSS",
    }  # minus strand: its end
    rs = client.get(
        "/api/explore/regulatory/locate", params={"q": "rs11"}
    ).json()
    assert (rs["chrom"], rs["position"], rs["label"]) == (
        "17",
        7_670_000,
        "rs11",
    )
    pos = client.get(
        "/api/explore/regulatory/locate", params={"q": "chr17:7,669,000"}
    ).json()
    assert (pos["chrom"], pos["position"]) == ("17", 7_669_000)
    assert (
        client.get(
            "/api/explore/regulatory/locate", params={"q": "nothing here"}
        ).status_code
        == 404
    )


def test_roadmap_epigenomes_are_a_block_of_their_own_under_roadmap_names() -> (
    None
):
    from locusview.explore import regulatory
    from locusview.requestinfo import RegulatoryBiosample, RegulatorySet

    repo = _regulatory_repo()
    states = RegulatorySet(
        9,
        "ChromHMM Roadmap 25-state",
        "segments",
        "ChromHMM",
        "GM12878 Lymphoblastoid Cells",
        "E116",
        "state",
        "Roadmap E116",
        "u",
        biosample_id=50,
        file_path="/x.bb",
    )
    repo._regulatory[states] = [
        ("17", 7_660_000, 7_670_000, "1_TssA", "255,0,0")
    ]
    repo._biosamples.append(
        RegulatoryBiosample(
            50,
            "Roadmap:E116",
            "GM12878 Lymphoblastoid Cells",
            "PrimaryCulture",
            "BLOOD",
            "",
            (("ChromHMM Roadmap 25-state", 1),),
        )
    )
    assert [b["name"] for b in regulatory.biosample_table(repo)] == [
        "K562"
    ]  # no Roadmap names
    assert regulatory.roadmap_table(repo)[0]["eid"] == "E116"
    data = regulatory.build(
        repo, set_ids=[4], roadmap=["E116", "E999"], gene="TP53"
    )
    (block,) = data["roadmap"]
    assert block["name"] == "GM12878 Lymphoblastoid Cells"
    assert (
        block["tracks"][0]["state"] == ["1_TssA"]
        and block["tracks"][0]["type_label"] == "ChromHMM 25-state"
    )
    assert all(
        t["source"] != states.source
        for g in data["groups"]
        for t in g["tracks"]
    )
    assert {
        "key": "roadmap:E999",
        "reason": "no Roadmap epigenome with this id",
    } in data["left_out"]
    client = TestClient(create_app(repository=repo))
    assert (
        client.get(
            "/api/explore/regulatory", params={"gene": "TP53", "roadmap": "x1"}
        ).status_code
        == 400
    )


def test_regulatory_gene_track_carries_transcript_models() -> None:
    from locusview.explore import regulatory

    data = regulatory.build(_regulatory_repo(), qtl=["qtl:1"], gene="TP53")
    tx = data["transcripts"]
    assert tx["mode"] == "canonical" and tx["n_window"] == len(tx["items"]) == 1
    (t,) = tx["items"]
    assert t["gene"] == "TP53" and t["canonical"] and t["strand"] == "-"
    # exons 5' to 3': on the minus strand the first exon is the one at the
    # gene's end
    assert t["exons"][0][1] == t["end"] and t["exons"][-1][0] == t["start"]
    every = regulatory.build(
        _regulatory_repo(), qtl=["qtl:1"], gene="TP53", all_transcripts=True
    )
    assert every["transcripts"]["mode"] == "all"


def test_regulatory_api_takes_canonical_or_all_transcripts() -> None:
    client = TestClient(create_app(repository=_regulatory_repo()))
    ok = client.get(
        "/api/explore/regulatory",
        params={"gene": "TP53", "qtl": "qtl:1", "transcripts": "all"},
    )
    assert ok.status_code == 200 and ok.json()["transcripts"]["mode"] == "all"
    bad = client.get(
        "/api/explore/regulatory",
        params={"gene": "TP53", "qtl": "qtl:1", "transcripts": "some"},
    )
    assert bad.status_code == 400


def test_biosample_table_counts_only_drawn_data() -> None:
    from locusview.explore import regulatory
    from locusview.requestinfo import RegulatoryBiosample

    class Repo:
        def regulatory_biosamples(self):
            return [
                RegulatoryBiosample(
                    1,
                    "EFO:1",
                    "K562",
                    "cell line",
                    "",
                    "",
                    (("DNase-seq", 2), ("ChromHMM EpiMap 18-state", 1)),
                ),
                RegulatoryBiosample(
                    2,
                    "UBERON:2",
                    "chorion",
                    "tissue",
                    "",
                    "",
                    (("ChromHMM EpiMap 18-state", 2),),
                ),
                RegulatoryBiosample(
                    3,
                    "Roadmap:E116",
                    "GM12878 Lymphoblastoid Cells",
                    "",
                    "",
                    "",
                    (("ChromHMM Roadmap 25-state", 1),),
                ),
            ]

    table = regulatory.biosample_table(Repo())
    # chorion has only a ChromHMM model the page does not draw; Roadmap
    # epigenomes are listed apart
    assert [b["name"] for b in table] == ["K562"] and table[0]["datasets"] == {
        "DNase-seq": 2
    }


def test_regulatory_window_around_a_variant_in_three_spellings() -> None:
    from locusview.explore import regulatory

    for text, rsid, vid in (
        ("rs11", "rs11", None),
        ("chr17_7670000_A_G", "rs11", "chr17_7670000_A_G"),
        ("chr17:7,670,000", None, None),
    ):
        data = regulatory.build(
            _regulatory_repo(), qtl=["qtl:1"], variant=text, half_window=500_000
        )
        w = data["window"]
        assert (w["chrom"], w["start"], w["end"], w["half_window"]) == (
            "17",
            7_170_000,
            8_170_000,
            500_000,
        ), text
        assert (
            w["variant"]["position"] == 7_670_000
            and w["variant"]["rsid"] == rsid
            and w["variant"]["variant_id"] == vid
        )
        assert (
            data["focus"] == 7_670_000
        )  # the variant is the focus: TFs at its base
        assert [t["tf"] for t in data["tfs"]] == ["GATA1"]


def test_regulatory_api_refuses_unknown_or_malformed_variants() -> None:
    client = TestClient(create_app(repository=_regulatory_repo()))
    ok = client.get(
        "/api/explore/regulatory", params={"variant": "rs11", "qtl": "qtl:1"}
    )
    assert (
        ok.status_code == 200
        and ok.json()["window"]["variant"]["rsid"] == "rs11"
    )
    for bad in ("rs999999", "chrZ:100", "17-100-A"):
        r = client.get(
            "/api/explore/regulatory", params={"variant": bad, "qtl": "qtl:1"}
        )
        assert r.status_code >= 400 and r.json()["error"], bad
    both = client.get(
        "/api/explore/regulatory",
        params={"variant": "rs11", "gene": "TP53", "qtl": "qtl:1"},
    )
    assert both.status_code == 400
