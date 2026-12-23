"""Tests for the multi-track stacked-plot endpoint (routers/locus.py's
/api/locus/multi-track)."""

from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from locusview.requestinfo import (
    CredibleSet,
    Dataset,
    EqtlAssociation,
    FakeQtlRepository,
    Gene,
    GwasAssociation,
    GwasDataset,
    RepositoryTimeoutError,
)
from locusview.web import create_app


def _client() -> TestClient:
    repo = FakeQtlRepository(
        datasets=[
            Dataset(1, "Whole_Blood", "GTEx_v10-eQTL-ALL"),
            Dataset(2, "Liver", "GTEx_v10-eQTL-ALL"),
        ],
        genes=[
            Gene(
                141510,
                "TP53",
                "ENSG00000141510.16",
                "17",
                7_661_779,
                7_687_550,
                "?",
            )
        ],
        associations=[
            EqtlAssociation(
                1,
                141510,
                None,
                17,
                7_670_000,
                1e-30,
                0.5,
                0.05,
                phenotype_id="ENSG00000141510.18",
            ),
            EqtlAssociation(
                1,
                141510,
                None,
                17,
                7_671_000,
                1e-3,
                0.1,
                0.05,
                phenotype_id="ENSG00000141510.18",
            ),
            EqtlAssociation(
                2,
                141510,
                None,
                17,
                7_670_000,
                0.5,
                0.1,
                0.05,
                phenotype_id="ENSG00000141510.18",
            ),
        ],
        gwas_datasets=[
            GwasDataset(
                1, "Basophil_count", "EUR", "GWAS Catalog", "GCST90002379"
            )
        ],
        gwas_associations=[
            GwasAssociation(
                1, 17, 7_670_500, 1e-10, 0.2, 0.03
            ),  # in window, lead
            GwasAssociation(
                1, 17, 9_000_000, 0.5, 0.1, 0.05
            ),  # outside gene window
        ],
    )
    return TestClient(create_app(repository=repo))


def test_multi_track_gene_mode_qtl_and_gwas() -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "gene",
            "gene": "TP53",
            "datasets": "qtl:1,gwas:1",
        },
    )
    assert response.status_code == 200
    body = response.json()
    assert body["label"] == "TP53"
    assert body["gene"] == {
        "symbol": "TP53",
        "ensembl_id": "ENSG00000141510.16",
    }
    assert body["region"]["chrom"] == "17"
    keys = [t["key"] for t in body["tracks"]]
    assert keys == ["qtl:1", "gwas:1"]

    qtl_track = body["tracks"][0]
    assert qtl_track["kind"] == "qtl"
    assert "Whole_Blood" in qtl_track["label"]
    assert qtl_track["lead"] is None
    assert qtl_track["variants"] == []
    assert [p["phenotype_id"] for p in qtl_track["phenotypes"]] == [
        "ENSG00000141510.18"
    ]

    gwas_track = body["tracks"][1]
    assert gwas_track["kind"] == "gwas"
    assert (
        "Basophil count" in gwas_track["label"] and "EUR" in gwas_track["label"]
    )
    assert gwas_track["lead"]["position"] == 7_670_500
    assert (
        len(gwas_track["variants"]) == 1
    )  # the out-of-window point is dropped


def test_multi_track_non_gene_mode_has_no_external_gene_target() -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "region",
            "chrom": "17",
            "start": 7_660_000,
            "end": 7_690_000,
            "datasets": "qtl:1",
        },
    )
    assert response.status_code == 200
    assert response.json()["gene"] is None


def test_multi_track_gene_mode_window_is_start_plus_minus_1mb() -> None:
    """The Data Browser's gene-mode window is the gene's *start* +/-1 MB, not
    its own span."""
    response = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "qtl:1"},
    )
    region = response.json()["region"]
    assert region["start"] == 7_661_779 - 1_000_000
    assert region["end"] == 7_661_779 + 1_000_000


def test_multi_track_gene_mode_defers_variants_to_selection() -> None:
    repo = FakeQtlRepository(
        datasets=[Dataset(1, "Whole_Blood", "GTEx_v10-eQTL-ALL")],
        genes=[
            Gene(
                141510,
                "TP53",
                "ENSG00000141510.16",
                "17",
                7_661_779,
                7_687_550,
                "?",
            )
        ],
        associations=[
            EqtlAssociation(
                1, 141510, None, 17, 7_670_000, 1e-9, 0.5, 0.05
            ),  # in window
            EqtlAssociation(
                1, 141510, None, 17, 9_000_000, 1e-30, 0.5, 0.05
            ),  # far outside
        ],
    )
    response = TestClient(create_app(repository=repo)).get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "qtl:1"},
    )
    variants = response.json()["tracks"][0]["variants"]
    assert variants == []


def test_multi_track_gene_mode_does_not_eagerly_send_enriched_variants() -> (
    None
):
    repo = FakeQtlRepository(
        datasets=[Dataset(1, "Whole_Blood", "GTEx_v10-eQTL-ALL")],
        genes=[
            Gene(
                141510,
                "TP53",
                "ENSG00000141510.16",
                "17",
                7_661_779,
                7_687_550,
                "?",
            )
        ],
        associations=[
            EqtlAssociation(
                1, 141510, 12345, 17, 7_670_000, 1e-9, 0.5, 0.05, "C", "T"
            ),
        ],
    )
    response = TestClient(create_app(repository=repo)).get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "qtl:1"},
    )
    assert response.json()["tracks"][0]["variants"] == []


def test_multi_track_gene_mode_returns_phenotype_id_before_variant_data() -> (
    None
):
    repo = FakeQtlRepository(
        datasets=[Dataset(1, "Whole_Blood", "GTEx_v10-eQTL-ALL")],
        genes=[
            Gene(
                141510,
                "TP53",
                "ENSG00000141510.16",
                "17",
                7_661_779,
                7_687_550,
                "?",
            )
        ],
        associations=[
            EqtlAssociation(
                1,
                141510,
                None,
                17,
                7_670_000,
                1e-9,
                0.5,
                0.05,
                phenotype_id="ENSG00000141510.18",
            ),
        ],
    )
    response = TestClient(create_app(repository=repo)).get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "qtl:1"},
    )
    track = response.json()["tracks"][0]
    assert track["variants"] == []
    assert track["phenotypes"][0]["phenotype_id"] == "ENSG00000141510.18"


def test_multi_track_qtl_track_carries_dataset_metadata() -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "qtl:1"},
    )
    qtl_track = response.json()["tracks"][0]
    assert qtl_track["dataset_id"] == 1
    assert qtl_track["dataset"] == "GTEx_v10"
    assert qtl_track["qtl_type"] == "eQTL"
    assert qtl_track["population"] == "ALL"
    assert qtl_track["context"] == "Whole_Blood"
    assert qtl_track["source_project_id"] == ""


def test_multi_track_qtl_track_carries_source_project_id() -> None:
    repo = FakeQtlRepository(
        datasets=[Dataset(5, "Blood", "eQTL-Catalogue-eQTL-EUR", "INTERVAL")],
        genes=[
            Gene(
                141510,
                "TP53",
                "ENSG00000141510.16",
                "17",
                7_661_779,
                7_687_550,
                "?",
            )
        ],
    )
    response = TestClient(create_app(repository=repo)).get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "qtl:5"},
    )
    assert response.json()["tracks"][0]["source_project_id"] == "INTERVAL"


def test_multi_track_qtl_track_groups_variants_by_phenotype() -> None:
    """Two associations tested against different phenotypes in the same window
    each get their own row in "phenotypes", with the lead (min-p) variant per
    group."""
    repo = FakeQtlRepository(
        datasets=[Dataset(1, "Whole_Blood", "GTEx_v10-eQTL-ALL")],
        genes=[
            Gene(
                141510,
                "TP53",
                "ENSG00000141510.16",
                "17",
                7_661_779,
                7_687_550,
                "?",
            )
        ],
        associations=[
            # sQTL-style: the same gene can have multiple splice-junction
            # phenotypes.
            EqtlAssociation(
                1,
                141510,
                None,
                17,
                7_670_000,
                1e-9,
                0.5,
                0.05,
                phenotype_id="chr17:7670000:7671000:clu_1:ENSG00000141510.18",
            ),
            EqtlAssociation(
                1,
                141510,
                None,
                17,
                7_671_000,
                1e-3,
                0.1,
                0.05,
                phenotype_id="chr17:7671000:7672000:clu_2:ENSG00000141510.18",
            ),
        ],
    )
    response = TestClient(create_app(repository=repo)).get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "qtl:1"},
    )
    phenotypes = response.json()["tracks"][0]["phenotypes"]
    assert {p["phenotype_id"] for p in phenotypes} == {
        "chr17:7670000:7671000:clu_1:ENSG00000141510.18",
        "chr17:7671000:7672000:clu_2:ENSG00000141510.18",
    }
    lead = next(
        p
        for p in phenotypes
        if p["phenotype_id"] == "chr17:7670000:7671000:clu_1:ENSG00000141510.18"
    )
    assert lead["lead_position"] is None and lead["lead_pvalue"] is None


def test_multi_track_gwas_track_has_no_phenotypes_key() -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "gwas:1"},
    )
    assert "phenotypes" not in response.json()["tracks"][0]


def test_multi_track_gwas_variants_carry_rs_id_key_even_when_unresolved() -> (
    None
):
    """The fixture's GwasAssociation rows don't set rs_id/ref/alt (no rsID
    mapping in the test data) — the key is still present (mirroring QTL's
    rs_id=None case), just null."""
    response = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "gwas:1"},
    )
    variant = response.json()["tracks"][0]["variants"][0]
    assert variant["rs_id"] is None and variant["variant_id"] is None


def test_multi_track_gwas_variants_carry_rs_and_variant_id() -> None:
    repo = FakeQtlRepository(
        datasets=[],
        genes=[
            Gene(
                141510,
                "TP53",
                "ENSG00000141510.16",
                "17",
                7_661_779,
                7_687_550,
                "?",
            )
        ],
        gwas_datasets=[
            GwasDataset(
                1, "Basophil_count", "EUR", "GWAS Catalog", "GCST90002379"
            )
        ],
        gwas_associations=[
            GwasAssociation(
                1,
                17,
                7_670_000,
                1e-10,
                0.2,
                0.03,
                ref="C",
                alt="T",
                rs_id=12345,
            ),
        ],
    )
    response = TestClient(create_app(repository=repo)).get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "gwas:1"},
    )
    variant = response.json()["tracks"][0]["variants"][0]
    assert variant["rs_id"] == 12345
    assert variant["variant_id"] == "chr17_7670000_C_T"


def test_multi_track_qtl_track_is_gene_scoped_not_window_scoped() -> None:
    """Dataset 2 has an association at the same position but it's not
    significant relative to dataset 1's — each track should still only include
    ITS OWN dataset's rows."""
    response = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": "qtl:2"},
    )
    body = response.json()
    assert len(body["tracks"]) == 1
    assert body["tracks"][0]["lead"] is None
    assert (
        body["tracks"][0]["phenotypes"][0]["phenotype_id"]
        == "ENSG00000141510.18"
    )


def test_multi_track_empty_datasets_is_400() -> None:
    r = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "TP53", "datasets": ""},
    )
    assert r.status_code == 400


def test_multi_track_unknown_gene_is_404() -> None:
    r = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "gene": "NOPE", "datasets": "qtl:1"},
    )
    assert r.status_code == 404


def test_multi_track_missing_gene_is_400() -> None:
    r = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "gene", "datasets": "qtl:1"},
    )
    assert r.status_code == 400


def test_multi_track_unknown_dataset_is_silently_skipped() -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "gene",
            "gene": "TP53",
            "datasets": "qtl:999,qtl:1",
        },
    )
    body = response.json()
    assert [t["key"] for t in body["tracks"]] == ["qtl:1"]


def test_multi_track_deduplicates_dataset_keys() -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "gene",
            "gene": "TP53",
            "datasets": "qtl:1,qtl:1",
        },
    )
    assert response.status_code == 200
    assert [t["key"] for t in response.json()["tracks"]] == ["qtl:1"]


def test_multi_track_rejects_more_than_twelve_dataset_keys() -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "gene",
            "gene": "TP53",
            "datasets": ",".join(f"qtl:{i}" for i in range(1, 14)),
        },
    )
    assert response.status_code == 400
    assert (
        response.json()["error"] == "at most 12 dataset keys may be requested"
    )


def test_multi_track_region_mode() -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "region",
            "chrom": "17",
            "start": 7_660_000,
            "end": 7_665_000,
            "datasets": "qtl:1",
        },
    )
    body = response.json()
    assert body["label"] == "chr17:7660000-7665000"
    # Region mode's variants aren't sent (see _qtl_track's docstring:
    # associations_in_region is never rs_id-enriched and a window's raw variant
    # set can be huge — the frontend re-fetches a checked phenotype's own
    # enriched variants from /api/locus/qtl-phenotype instead). The (small,
    # already-grouped) phenotypes summary is what the results table actually
    # uses.
    assert body["tracks"][0]["variants"] == []
    assert len(body["tracks"][0]["phenotypes"]) == 1


def test_multi_track_region_mode_bad_chrom_is_400() -> None:
    r = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "region",
            "chrom": "99",
            "start": 1,
            "end": 2,
            "datasets": "qtl:1",
        },
    )
    assert r.status_code == 400


@pytest.mark.parametrize(
    ("start", "end"),
    [(-1, 2), (2, 1), (1, 10_000_002)],
)
def test_multi_track_region_mode_rejects_unsafe_bounds(
    start: int, end: int
) -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "region",
            "chrom": "17",
            "start": start,
            "end": end,
            "datasets": "qtl:1",
        },
    )
    assert response.status_code == 400


def test_multi_track_region_mode_missing_params_is_400() -> None:
    r = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "region", "chrom": "17", "datasets": "qtl:1"},
    )
    assert r.status_code == 400


def test_multi_track_unknown_dataset_kind_is_skipped() -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "gene",
            "gene": "TP53",
            "datasets": "foo:1,qtl:1",
        },
    )
    assert [t["key"] for t in response.json()["tracks"]] == ["qtl:1"]


def test_multi_track_variant_mode_by_position() -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "variant",
            "chrom": "17",
            "position": 7_670_000,
            "datasets": "qtl:1,gwas:1",
        },
    )
    body = response.json()
    assert body["region"]["chrom"] == "17"
    assert (
        body["region"]["start"] == 7_670_000 - 1_000_000
    )  # +/-1 MB, _VARIANT_WINDOW
    assert body["region"]["end"] == 7_670_000 + 1_000_000
    keys = [t["key"] for t in body["tracks"]]
    assert keys == ["qtl:1", "gwas:1"]
    assert body["query_variant"] == {
        "chrom": "17",
        "position": 7_670_000,
        "rs_id": None,
    }


def test_multi_track_non_variant_mode_has_no_query_variant() -> None:
    body = (
        _client()
        .get(
            "/api/locus/multi-track",
            params={"locus_mode": "gene", "gene": "TP53", "datasets": "qtl:1"},
        )
        .json()
    )
    assert body["query_variant"] is None


def test_multi_track_variant_mode_missing_locator_is_400() -> None:
    r = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "variant", "datasets": "qtl:1"},
    )
    assert r.status_code == 400


def test_multi_track_unknown_mode_is_400() -> None:
    r = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "wat", "datasets": "qtl:1"},
    )
    assert r.status_code == 400


def test_multi_track_variant_mode_by_rsid_resolves_via_qtl_dataset() -> None:
    repo = FakeQtlRepository(
        datasets=[Dataset(1, "Whole_Blood", "GTEx_v10-eQTL-ALL")],
        associations=[
            EqtlAssociation(1, 141510, 12345, 17, 7_670_000, 1e-9, 0.5, 0.05)
        ],
    )
    response = TestClient(create_app(repository=repo)).get(
        "/api/locus/multi-track",
        params={"locus_mode": "variant", "rsid": 12345, "datasets": "qtl:1"},
    )
    assert response.status_code == 200
    assert response.json()["region"]["chrom"] == "17"
    assert response.json()["query_variant"] == {
        "chrom": "17",
        "position": 7_670_000,
        "rs_id": 12345,
    }


def test_multi_track_rsid_variant_mode_without_qtl_dataset() -> None:
    """resolve_variant is a standalone existence check (see requestinfo.py's
    docstring) — no longer needs a QTL dataset selected, unlike the old
    associations_for_rsid-based lookup this replaced."""
    repo = FakeQtlRepository(
        datasets=[Dataset(1, "Whole_Blood", "GTEx_v10-eQTL-ALL")],
        associations=[
            EqtlAssociation(1, 141510, 12345, 17, 7_670_000, 1e-9, 0.5, 0.05)
        ],
        gwas_datasets=[
            GwasDataset(
                1, "Basophil_count", "EUR", "GWAS Catalog", "GCST90002379"
            )
        ],
        gwas_associations=[GwasAssociation(1, 17, 7_670_000, 1e-10, 0.2, 0.03)],
    )
    response = TestClient(create_app(repository=repo)).get(
        "/api/locus/multi-track",
        params={"locus_mode": "variant", "rsid": 12345, "datasets": "gwas:1"},
    )
    assert response.status_code == 200
    keys = [t["key"] for t in response.json()["tracks"]]
    assert keys == [
        "gwas:1"
    ]  # only the requested track — qtl:1 has the rsid but wasn't asked for


def test_multi_track_variant_mode_unknown_rsid_is_404() -> None:
    r = _client().get(
        "/api/locus/multi-track",
        params={"locus_mode": "variant", "rsid": 999999, "datasets": "qtl:1"},
    )
    assert r.status_code == 404


def test_multi_track_variant_mode_by_position_bad_chrom_is_400() -> None:
    r = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "variant",
            "chrom": "99",
            "position": 1,
            "datasets": "qtl:1",
        },
    )
    assert r.status_code == 400


# ── /api/locus/qtl-phenotype (per-phenotype LD enrichment for
# region/variant-mode panels) ──────


def test_qtl_phenotype_enriches_and_clips_to_window() -> None:
    repo = FakeQtlRepository(
        associations=[
            EqtlAssociation(
                1,
                141510,
                123,
                17,
                7_670_000,
                1e-9,
                0.5,
                0.05,
                "C",
                "T",
                phenotype_id="ENSG00000141510.18",
            ),
            EqtlAssociation(
                1,
                141510,
                None,
                17,
                9_000_000,
                1e-3,
                0.1,
                0.05,
                # same phenotype, outside the window
                phenotype_id="ENSG00000141510.18",
            ),
        ],
    )
    response = TestClient(create_app(repository=repo)).get(
        "/api/locus/qtl-phenotype",
        params={
            "dataset_id": 1,
            "phenotype_id": "ENSG00000141510.18",
            "chrom": "17",
            "start": 7_000_000,
            "end": 8_000_000,
        },
    )
    assert response.status_code == 200
    variants = response.json()["variants"]
    assert [v["position"] for v in variants] == [
        7_670_000
    ]  # the out-of-window row is clipped
    assert variants[0]["rs_id"] == 123
    assert variants[0]["is_lead"] is True


def test_qtl_phenotype_bad_chrom_is_400() -> None:
    r = TestClient(create_app(repository=FakeQtlRepository())).get(
        "/api/locus/qtl-phenotype",
        params={
            "dataset_id": 1,
            "phenotype_id": "x",
            "chrom": "99",
            "start": 0,
            "end": 1,
        },
    )
    assert r.status_code == 400


@pytest.mark.parametrize(
    ("start", "end"),
    [(-1, 2), (2, 1), (1, 10_000_002)],
)
def test_qtl_phenotype_rejects_unsafe_bounds(start: int, end: int) -> None:
    response = TestClient(create_app(repository=FakeQtlRepository())).get(
        "/api/locus/qtl-phenotype",
        params={
            "dataset_id": 1,
            "phenotype_id": "x",
            "chrom": "17",
            "start": start,
            "end": end,
        },
    )
    assert response.status_code == 400


def test_region_filters_original_interval_by_tss_and_peak_center() -> None:
    genes = [
        Gene(1, "POS", "ENSG1", "1", 10001, 50000, "+"),
        Gene(2, "NEG", "ENSG2", "1", 5000, 10001, "-"),
        Gene(3, "OVERLAP_ONLY", "ENSG3", "1", 5000, 30000, "+"),
        Gene(4, "NEG_OUT", "ENSG4", "1", 10001, 30000, "-"),
        Gene(5, "DISPLAY_ONLY", "ENSG5", "1", 1000000, 1000100, "+"),
        Gene(6, "LEFT_EDGE", "ENSG6", "1", 10000, 10001, "+"),
        Gene(7, "RIGHT_EDGE", "ENSG7", "1", 19999, 20000, "-"),
        Gene(8, "OTHER_CHROM", "ENSG8", "2", 10001, 10002, "+"),
    ]
    peaks = [
        "chr1_10000_10040",
        "chr1_0_50000",
        "chr1_19999_20002",
        "chr2_10000_10040",
    ]
    repo = FakeQtlRepository(
        datasets=[
            Dataset(1, "Blood", "Test-eQTL-ALL"),
            Dataset(2, "Blood", "Test-caQTL-ALL"),
        ],
        genes=genes,
        associations=[
            EqtlAssociation(
                1,
                g.gene_id,
                None,
                int(g.chrom),
                15000,
                0.01,
                0.1,
                0.05,
                phenotype_id=g.ensembl_id,
            )
            for g in genes
        ]
        + [
            EqtlAssociation(
                2, None, None, 1, 15000, 0.01, 0.1, 0.05, phenotype_id=peak
            )
            for peak in peaks
        ],
        gwas_datasets=[GwasDataset(1, "Trait", "EUR", "Test", "TEST")],
        gwas_associations=[
            GwasAssociation(1, 1, 1900000, 1e-9, 0.1, 0.05),
            GwasAssociation(1, 1, 3000001, 1e-9, 0.1, 0.05),
        ],
    )
    client = TestClient(create_app(repository=repo))
    response = client.get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "region",
            "chrom": "1",
            "start": 10000,
            "end": 20000,
            "datasets": "qtl:1,qtl:2,gwas:1",
        },
    )
    assert response.status_code == 200
    body = response.json()
    assert body["query_region"] == {"chrom": "1", "start": 10000, "end": 20000}
    assert body["region"] == {"chrom": "1", "start": 0, "end": 2000000}
    tracks = {t["key"]: t for t in body["tracks"]}
    assert {p["phenotype_id"] for p in tracks["qtl:1"]["phenotypes"]} == {
        "ENSG1",
        "ENSG2",
        "ENSG6",
        "ENSG7",
    }
    assert [p["phenotype_id"] for p in tracks["qtl:2"]["phenotypes"]] == [
        "chr1_10000_10040"
    ]
    assert [v["position"] for v in tracks["gwas:1"]["variants"]] == [1900000]


@pytest.mark.parametrize(
    "start,end,expected",
    [
        (10000, 20000, (0, 2000000)),
        (10000000, 12000000, (10000000, 12000000)),
        (1500000, 1500000, (500000, 2500000)),
        (500000, 500000, (0, 2000000)),
    ],
)
def test_region_display_is_two_mb(
    start: int, end: int, expected: tuple[int, int]
) -> None:
    body = (
        _client()
        .get(
            "/api/locus/multi-track",
            params={
                "locus_mode": "region",
                "chrom": "17",
                "start": start,
                "end": end,
                "datasets": "qtl:1",
            },
        )
        .json()
    )
    assert (body["region"]["start"], body["region"]["end"]) == expected


# ── /api/locus/qtl-finemapping (credible sets of one phenotype)
# ─────────────────────────────────


def _finemapping_client() -> TestClient:
    sets = [CredibleSet("L1", 3, 0.9, ((11, 0.7), (None, 0.2), (12, 0.1)), 123)]
    return TestClient(
        create_app(
            repository=FakeQtlRepository(credible_sets={1: {"ENSG1.2": sets}})
        )
    )


def _finemapping(dataset_id: int, phenotype_id: str) -> dict[str, object]:
    response = _finemapping_client().get(
        "/api/locus/qtl-finemapping",
        params={"dataset_id": dataset_id, "phenotype_id": phenotype_id},
    )
    assert response.status_code == 200
    payload: dict[str, object] = response.json()
    return payload


def test_qtl_finemapping_returns_members_by_association_id() -> None:
    assert _finemapping(1, "ENSG1.2") == {
        "available": True,
        "credible_sets": [
            {
                "source_id": "L1",
                "size": 3,
                "min_r2": 0.9,
                "top_position": 123,
                "unplotted": 1,
                "members": [[11, 0.7], [12, 0.1]],
            }
        ],
    }


def test_qtl_finemapping_distinguishes_no_data_from_no_credible_set() -> None:
    assert _finemapping(1, "other") == {"available": True, "credible_sets": []}
    assert _finemapping(2, "ENSG1.2") == {
        "available": False,
        "credible_sets": [],
    }


def test_qtl_finemapping_rejects_bad_dataset_and_reports_timeouts() -> None:
    params = {"dataset_id": -1, "phenotype_id": "x"}
    assert (
        _finemapping_client()
        .get("/api/locus/qtl-finemapping", params=params)
        .status_code
        == 400
    )

    class SlowRepository(FakeQtlRepository):
        def credible_sets(
            self, dataset_id: int, phenotype_id: str
        ) -> list[CredibleSet] | None:
            raise RepositoryTimeoutError("slow")

    response = TestClient(create_app(repository=SlowRepository())).get(
        "/api/locus/qtl-finemapping",
        params={"dataset_id": 1, "phenotype_id": "x"},
    )
    assert response.status_code == 503


def test_qtl_phenotype_variants_carry_the_association_id() -> None:
    association = EqtlAssociation(
        1, 1, 5, 17, 100, 1e-9, 0.5, 0.1, "C", "T", phenotype_id="P", snp_id=42
    )
    response = TestClient(
        create_app(repository=FakeQtlRepository(associations=[association]))
    ).get(
        "/api/locus/qtl-phenotype",
        params={
            "dataset_id": 1,
            "phenotype_id": "P",
            "chrom": "17",
            "start": 1,
            "end": 200,
        },
    )
    assert response.json()["variants"][0]["id"] == 42


def test_browser_script_loads_finemapping() -> None:
    script = TestClient(create_app(repository=FakeQtlRepository())).get(
        "/static/js/multi-track-plot.js"
    )
    assert "/api/locus/qtl-finemapping" in script.text
    assert "No fine-mapping data" in script.text


@pytest.mark.parametrize(
    "params,expected",
    [
        (
            {
                "locus_mode": "region",
                "chrom": "17",
                "start": 10000000,
                "end": 12000000,
            },
            (10750000, 11250000),
        ),
        (
            {
                "locus_mode": "region",
                "chrom": "17",
                "start": 10000,
                "end": 20000,
            },
            (0, 500000),
        ),
        (
            {"locus_mode": "variant", "chrom": "17", "position": 7676154},
            (7426154, 7926154),
        ),
    ],
)
def test_zoom_half_window_sets_the_display_window(
    params: dict[str, object], expected: tuple[int, int]
) -> None:
    body = (
        _client()
        .get(
            "/api/locus/multi-track",
            params={**params, "datasets": "qtl:1", "half_window": 250000},
        )
        .json()
    )
    assert (body["region"]["start"], body["region"]["end"]) == expected


@pytest.mark.parametrize("half_window", [100, 5_000_001])
def test_zoom_half_window_outside_limits_is_rejected(half_window: int) -> None:
    response = _client().get(
        "/api/locus/multi-track",
        params={
            "locus_mode": "variant",
            "chrom": "17",
            "position": 7676154,
            "datasets": "qtl:1",
            "half_window": half_window,
        },
    )
    assert (
        response.status_code == 400
        and "half_window" in response.json()["error"]
    )
