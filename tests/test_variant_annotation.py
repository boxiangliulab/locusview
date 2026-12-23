"""Variant annotations shown across pages: the plot hovers' window summary,
one variant's annotation (coloc's top variant) and the regulatory focus."""

from __future__ import annotations

from fastapi.testclient import TestClient
from tests.test_explore import _repo

from locusview import annotation
from locusview.explore.regulatory import _focus_annotations
from locusview.requestinfo import VariantAnnotation
from locusview.web import create_app

MISSENSE = VariantAnnotation(
    most_severe="missense_variant",
    category="coding",
    impact="MODERATE",
    consequences="missense_variant",
    in_gnomad=True,
    gnomad_filter="PASS",
    gnomad_af=0.123456,
    lof=None,
)


def _annotated():
    repo = _repo()
    repo._annotations = {("17", 7_670_000, "A", "G"): MISSENSE}
    return repo


def test_a_window_summary_names_region_gene_and_frequency() -> None:
    client = TestClient(create_app(repository=_annotated()))
    r = client.get(
        "/api/locus/annotations",
        params={"chrom": "17", "start": 7_600_000, "end": 7_700_000},
    )
    assert r.status_code == 200
    body = r.json()
    assert body["fields"] == ["region", "detail", "gene", "gnomad_af", "lof"]
    assert body["variants"] == {
        "7670000_A_G": ["Coding", "missense", "TP53", 0.123, None]
    }
    bad = client.get(
        "/api/locus/annotations",
        params={"chrom": "17", "start": 1, "end": 50_000_000},
    )
    assert bad.status_code == 400  # wider than the Data Browser's 10 Mb


def test_one_variant_is_found_with_its_alleles_either_way_round() -> None:
    repo = _annotated()
    direct = annotation.of_variant(repo, "17", 7_670_000, "A", "G")
    swapped = annotation.of_variant(repo, "17", 7_670_000, "G", "A")
    assert direct["region"] == swapped["region"] == "Coding"
    assert direct["gene"]["symbols"] == ["TP53"]
    assert annotation.of_variant(repo, "17", 7_670_001, "A", "G") is None


def test_the_regulatory_focus_carries_its_annotations() -> None:
    repo = _annotated()
    (note,) = _focus_annotations(repo, "17", 7_670_000)
    assert (note["ref"], note["alt"], note["region_detail"]) == (
        "A",
        "G",
        "missense",
    )
    assert _focus_annotations(repo, "17", None) == []
