"""Explore fine-mapping: fine-mapped datasets only, phenotypes with credible
sets, every member."""

from __future__ import annotations

import dataclasses

from fastapi.testclient import TestClient
from tests.test_explore import PHEN, _repo

from locusview.requestinfo import CredibleSet, VariantAnnotation
from locusview.web import create_app


def _client(
    annotations: dict | None = None, constraints: dict | None = None
) -> TestClient:
    repo = _repo()
    repo._annotations = annotations or {}
    repo._constraints = constraints or {}
    # association rows carry their shard ids, which credible-set members point
    # to
    repo._associations = [
        dataclasses.replace(a, snp_id=100 + i)
        for i, a in enumerate(repo._associations)
    ]
    repo._credible_sets = {
        1: {
            PHEN: [
                # set "1": the 7,670,000 variant (snp 100) and the 7,671,000 one
                # (snp 101); set "2": one member without an association row (an
                # indel)
                CredibleSet("1", 2, 0.91, ((101, 0.25), (100, 0.7)), 7_670_000),
                CredibleSet("2", 1, None, ((None, 0.99),), None),
            ]
        }
    }
    return TestClient(create_app(repository=repo))


def test_a_fine_mapped_phenotype_gets_every_set_with_its_variants_by_pip() -> (
    None
):
    r = _client().get(
        "/api/explore/finemapping", params={"key": "qtl:1", "gene": "TP53"}
    )
    assert r.status_code == 200
    data = r.json()
    assert data["phenotype"] == PHEN and data["phenotypes"] == [PHEN]
    assert (
        data["dataset"]["dataset_id"] == 1
        and data["dataset"]["context"] == "Whole_Blood"
    )
    first, second = data["credible_sets"]
    assert (
        first["name"],
        first["source_id"],
        first["size"],
        first["min_r2"],
    ) == ("CS1", "1", 2, 0.91)
    # highest PIP first, named by the association row each matches
    assert [m["variant_id"] for m in first["members"]] == [
        "chr17_7670000_A_G",
        "chr17_7671000_C_T",
    ]
    assert [m["rs_id"] for m in first["members"]] == ["rs11", "rs12"]
    assert [m["pip"] for m in first["members"]] == [0.7, 0.25] and first[
        "cumulative_pip"
    ] == 0.95
    assert second["name"] == "CS2" and second["members"][0]["in_plot"] is False


def test_only_fine_mapped_datasets_and_phenotypes_with_sets_are_offered() -> (
    None
):
    client = _client()
    r = client.get(
        "/api/explore/finemapping", params={"key": "qtl:2", "gene": "TP53"}
    )
    assert (
        r.status_code == 400 and "no fine-mapping results" in r.json()["error"]
    )
    all_contexts = client.get(
        "/api/browser/qtl/contexts",
        params={"dataset": "GTEx_v10", "qtl_type": "eQTL"},
    ).json()
    fm = client.get(
        "/api/browser/qtl/contexts",
        params={
            "dataset": "GTEx_v10",
            "qtl_type": "eQTL",
            "finemapped": "true",
        },
    ).json()
    assert len(all_contexts) == 2 and [c["label"] for c in fm] == [
        "Whole_Blood"
    ]


def test_a_window_without_credible_sets_says_so() -> None:
    client = _client()
    r = client.get(
        "/api/explore/finemapping",
        params={
            "key": "qtl:1",
            "chrom": "17",
            "start": 9_000_000,
            "end": 9_100_000,
        },
    )
    assert r.status_code == 400  # no phenotype tested there


def test_the_gallery_and_page_list_fine_mapping() -> None:
    client = _client()
    assert "/explore/finemapping" in client.get("/explore").text
    page = client.get("/explore/finemapping").text
    assert (
        "multi-track-plot.js" in page
        and "explore-finemapping.js" in page
        and 'id="ex-sets"' in page
    )


def test_members_carry_their_consequence_and_gnomad_annotation() -> None:
    missense = VariantAnnotation(
        most_severe="missense_variant",
        category="coding",
        impact="MODERATE",
        consequences="missense_variant,intron_variant,regulatory_region_variant",
        clinical_significance="benign,likely pathogenic",
        in_gnomad=True,
        gnomad_filter="PASS",
        gnomad_af=0.0123456,
        gnomad_grpmax="afr",
        gnomad_af_grpmax=0.0456789,
        cadd_phred=23.1,
        spliceai_ds_max=0.02,
        revel_max=0.51,
        lof="LC",
        lof_genes="TP53",
        lof_mane=None,
        lof_filter="END_TRUNC",
    )
    # the 7,670,000 variant is annotated; the 7,671,000 one is in neither table
    tp53 = {"pli": 0.998, "loeuf": 0.449, "loeuf_decile": 1, "flags": None}
    client = _client(
        {("17", 7_670_000, "A", "G"): missense},
        {"ENSG00000141510": tp53},
    )
    data = client.get(
        "/api/explore/finemapping", params={"key": "qtl:1", "gene": "TP53"}
    ).json()
    top, other = data["credible_sets"][0]["members"]
    assert top["annotation"] == {
        "region": "Coding",
        "region_detail": "missense",
        "region_meaning": "Changes one amino acid of the protein.",
        "elements": ["regulatory element"],
        "most_severe": "missense_variant",
        "consequences": (
            "missense_variant,intron_variant,regulatory_region_variant"
        ),
        "category": "coding",
        "impact": "MODERATE",
        "clinvar": "benign,likely pathogenic",
        "in_gnomad": True,
        "gnomad_filter": "PASS",
        "gnomad_af": 0.01235,  # 4 significant digits
        "gnomad_grpmax": "afr",
        "gnomad_af_grpmax": 0.04568,
        "gnomad_af_groups": None,
        "cadd_phred": 23.1,
        "spliceai_ds_max": 0.02,
        "revel_max": 0.51,
        "pangolin_largest_ds": None,
        "lof": "LC",
        "lof_genes": "TP53",
        "lof_mane": None,
        "lof_filter": "END_TRUNC",
        "lof_flags": None,
    }
    assert other["annotation"] is None
    # both lie in TP53, a protein-coding gene body, with its gnomAD constraint
    assert top["gene"] == {
        "symbols": ["TP53"],
        "ensembl_id": "ENSG00000141510",
        "type": "protein_coding",
        "relation": "in",
        "constraint": tp53,
    }
    # the member without a position (an indel off the association table) too
    assert data["credible_sets"][1]["members"][0]["annotation"] is None


def test_regions_name_coding_splice_and_non_coding_places() -> None:
    from locusview.annotation import region_of

    assert region_of("stop_gained") == ("Coding", "stop gained")
    assert region_of("splice_acceptor_variant")[0] == "Splice site"
    assert region_of("splice_region_variant")[0] == "Splice region"
    assert region_of("3_prime_UTR_variant") == ("3′ UTR", None)
    assert region_of("intron_variant") == ("Intron", None)
    # outside transcripts the regulatory feature is a tag, not the detail
    assert region_of("regulatory_region_variant") == ("Intergenic", None)
    assert region_of(None) == (None, None)


def test_a_member_outside_genes_gets_the_nearest_protein_coding_one() -> None:
    from locusview.annotation import gene_of
    from locusview.requestinfo import GeneSpan

    genes = [
        GeneSpan("A", "ENSG1", "protein_coding", 1_000, 2_000, "+"),
        GeneSpan("B", "ENSG2", "lncRNA", 5_000, 6_000, "+"),
        GeneSpan("P", "ENSG3", "processed_pseudogene", 9_000, 9_500, "+"),
    ]
    assert gene_of(1_500, genes)["relation"] == "in"
    assert gene_of(5_500, genes) == {
        "symbols": ["B"],
        "ensembl_id": "ENSG2",
        "type": "lncRNA",
        "relation": "in",
    }
    # in a pseudogene only: that one, its type shown
    assert gene_of(9_200, genes)["symbols"] == ["P"]
    # outside every gene: the nearest protein-coding one
    assert gene_of(12_000, genes) == {
        "symbols": ["A"],
        "ensembl_id": "ENSG1",
        "type": "protein_coding",
        "relation": "near",
        "distance": 10_000,
    }


def test_a_gene_without_constraint_gets_none() -> None:
    from locusview import annotation

    repo = _repo()
    repo._constraints = {"ENSG1": {"pli": 0.1, "loeuf": 1.2}}
    genes = [{"ensembl_id": "ENSG1"}, {"ensembl_id": "ENSG9"}, None]
    annotation.add_constraints(repo, genes)
    assert genes[0]["constraint"] == {"pli": 0.1, "loeuf": 1.2}
    assert genes[1]["constraint"] is None and genes[2] is None
