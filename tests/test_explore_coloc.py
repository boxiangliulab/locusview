"""coloc beside the LocusCompare plot: coloc.abf as coloc 5.2.3 computes it, and
its endpoint."""

from __future__ import annotations

import math
import random

from fastapi.testclient import TestClient
from tests.test_explore import _repo

from locusview.explore import coloc
from locusview.web import create_app


def _synthetic() -> tuple[dict, dict]:
    """A case-control and a quantitative dataset sharing a causal variant (index
    40)."""
    rng = random.Random(3)
    n = 120
    maf = [rng.uniform(0.02, 0.5) for _ in range(n)]
    se1 = [rng.uniform(0.02, 0.06) for _ in range(n)]
    se2 = [rng.uniform(0.05, 0.12) for _ in range(n)]
    b1 = [rng.gauss(0, s) for s in se1]
    b2 = [rng.gauss(0, s) for s in se2]
    b1[40], b2[40], b1[41], b2[41] = 0.35, 0.9, 0.25, 0.6
    d1 = {
        "beta": b1,
        "varbeta": [s * s for s in se1],
        "maf": maf,
        "type": "cc",
        "n": 20000,
    }
    d2 = {
        "beta": b2,
        "varbeta": [s * s for s in se2],
        "maf": maf,
        "type": "quant",
        "n": 600,
    }
    return d1, d2


def test_abf_matches_r_coloc_5_2_3() -> None:
    # R: coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-2, p12 = 1e-2) on the same numbers
    # (coloc 5.2.3)
    d1, d2 = _synthetic()
    res = coloc.abf(d1, d2, 1e-4, 1e-2, 1e-2)
    expected = [5.51775e-23, 1.32102e-18, 3.33131e-08, 0.00069763, 0.999302]
    assert all(
        math.isclose(a, b, rel_tol=1e-5)
        for a, b in zip(res["pp"], expected, strict=True)
    )
    # p2 and p12 * 120 SNPs >= 1, so coloc's adjust_prior sets them to 1 / 121
    assert res["priors"][1] == res["priors"][2] == 1 / 121
    assert math.isclose(sum(res["pp"]), 1) and math.isclose(
        sum(res["snp_pp_h4"]), 1
    )
    assert max(range(120), key=lambda i: res["snp_pp_h4"][i]) == 40


def _client(with_maf: bool = True) -> TestClient:
    repo = _repo()
    if (
        with_maf
    ):  # shared variants of GWAS 1 and QTL 1 at 7,670,000 and 7,671,000
        repo._mafs = {
            ("gwas", 1): {
                (7_670_000, "A", "G"): 0.3,
                (7_671_000, "C", "T"): 0.2,
            },
            ("qtl", 1): {
                (7_670_000, "A", "G"): 0.31,
                (7_671_000, "C", "T"): 0.18,
            },
        }
    return TestClient(create_app(repository=repo))


def test_coloc_runs_on_the_range_shown_and_reports_it() -> None:
    params = {
        "a": "gwas:1",
        "b": "qtl:1",
        "chrom": "17",
        "start": 7_600_000,
        "end": 7_700_000,
        "b_phenotype": "ENSG00000141510.18",
    }
    r = _client().get("/api/explore/coloc", params=params)
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["range"] == {
        "chrom": "17",
        "start": 7_600_000,
        "end": 7_700_000,
    }
    assert body["nsnps"] == 2 and math.isclose(
        sum(body["pp"].values()), 1, rel_tol=1e-5
    )
    assert (
        body["datasets"][0]["type"] == "quant"
        and body["datasets"][0]["sample_size"] == 500
    )
    assert body["top_snp"]["position"] in (7_670_000, 7_671_000)


def test_coloc_refuses_what_it_cannot_compute() -> None:
    params = {
        "a": "gwas:1",
        "b": "qtl:1",
        "chrom": "17",
        "start": 7_600_000,
        "end": 7_700_000,
    }
    r = _client(with_maf=False).get("/api/explore/coloc", params=params)
    assert (
        r.status_code == 400 and "MAF" in r.json()["error"]
    )  # no MAF: no variant can enter
    r = _client().get("/api/explore/coloc", params={**params, "p12": "2"})
    assert r.status_code == 400 and "p12" in r.json()["error"]


def test_the_locuscompare_page_has_the_coloc_panel() -> None:
    page = _client().get("/explore/locuscompare").text
    assert 'id="ex-coloc-run"' in page and 'id="ex-coloc-range"' in page
