"""Tests for the Contribute page and its submission API
(routers/contribute.py, submissions.py)."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import subprocess
import sys
from collections.abc import Iterator
from datetime import UTC, datetime
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from locusview.config import get_settings
from locusview.content.submission_fields import (
    GWAS_MANIFEST_COLUMNS,
    QTL_MANIFEST_COLUMNS,
)
from locusview.requestinfo import FakeQtlRepository
from locusview.submissions import USER_COLUMNS
from locusview.web import create_app

GWAS_FILE = (b"chromosome\tposition\tother_allele\teffect_allele\tbeta\t"
             b"standard_error\tp_value\trsid\tvariant_id\n"
             b"1\t1000\tA\tG\t0.1\t0.02\t0.01\trs1\tchr1_1000_A_G\n")
QTL_FILE = (b"#peak_region\tvariant_id\tchr\tpos\tref\talt\tpval_nominal\t"
            b"slope\tslope_se\trsid\n"
            b"chr1_1_500\tchr1_100_A_G\t1\t100\tA\tG\t0.5\t0.1\t0.2\t"
            b"rs1\n")


@pytest.fixture
def client(tmp_path: Path, monkeypatch: pytest.MonkeyPatch
           ) -> Iterator[TestClient]:
    monkeypatch.setenv("LOCUSVIEW_DATA_DIR", str(tmp_path))
    get_settings.cache_clear()
    yield TestClient(create_app(repository=FakeQtlRepository()))
    get_settings.cache_clear()


def contact() -> dict[str, str]:
    return {"name": "A Researcher", "email": "a@example.org",
            "affiliation": "A Lab"}


def gwas_payload(**fields: str) -> dict[str, object]:
    base = {"accession": "", "trait": "Height", "datasource": "In-house",
            "population": "EUR", "type": "quant", "sample_size": "1000",
            "delimiter": "\\t", "chrom_col": "chromosome",
            "position_col": "position", "ref_col": "other_allele",
            "alt_col": "effect_allele", "beta_col": "beta",
            "se_col": "standard_error", "pval_col": "p_value",
            "rsid_col": "rsid", "variant_id_col": "variant_id"}
    base.update(fields)
    return {"data_type": "GWAS", "file_name": "height.tsv", "fields": base,
            "contact": contact()}


def qtl_payload(**fields: str) -> dict[str, object]:
    base = {"dataset": "In-house", "level_1_context": "Heart",
            "level_2_context": "SMC",
            "population": "ALL", "sample_size": "79", "delimiter": "\\t",
            "chrom_col": "chr", "position_col": "pos", "ref_col": "ref",
            "alt_col": "alt", "pval_col": "pval_nominal",
            "beta_col": "slope", "se_col": "slope_se", "rsid_col": "rsid",
            "variant_id_col": "variant_id", "phenotype_id_col": "peak_region",
            "gene_id_mode": ""}
    base.update(fields)
    return {"data_type": "caQTL", "file_name": "smc.tsv.gz", "fields": base,
            "contact": contact()}


def submit(client: TestClient, payload: dict[str, object],
           body: bytes) -> tuple[dict[str, object], object]:
    created = client.post("/api/submissions", json=payload)
    assert created.status_code == 201, created.text
    ids = created.json()
    sent = client.put(f"/api/submissions/{ids['id']}/file", content=body,
                      headers={"X-Upload-Token": ids["token"]})
    return ids, sent


def folder_of(tmp_path: Path, submission_id: str) -> Path:
    (folder,) = [p.parent for p in
                 (tmp_path / "submissions").glob("*/*/submission.json")
                 if json.loads(p.read_text())["id"] == submission_id]
    return folder


def manifest_row(tmp_path: Path, submission_id: str) -> dict[str, str]:
    path = folder_of(tmp_path, submission_id) / "manifest.tsv"
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 1
    return rows[0]


def test_page_shows_the_fields_of_both_manifests(client: TestClient) -> None:
    text = client.get("/contribute").text
    assert "Contribute your data" in text
    assert 'href="/contribute" class="active"' in " ".join(text.split())
    hidden = {"use_in_lc2", "qtl_type", "biocontext", "file_path"}
    for key in QTL_MANIFEST_COLUMNS:
        assert (f"<code>{key}</code>" in text) == (key not in hidden), key
    for key in GWAS_MANIFEST_COLUMNS:
        assert (f"<code>{key}</code>" in text) == (key != "file_path"), key
    # asked by trait type: sample size for quantitative traits, else counts
    joined = " ".join(text.split())
    assert 'data-show-key="type" data-show-value="cc"' in joined
    assert joined.count('data-show-key="type"') == 3
    for label in ("GWAS", "eQTL", "sQTL", "pQTL", "caQTL", "haQTL", "mQTL"):
        assert f">{label}" in text
    assert "meQTL" not in text
    # column fields are typed in, with the file's names as suggestions
    assert 'name="chrom_col" type="text" list="ct-columns"' in " ".join(
        text.split())
    assert 'value="In-house"' in text
    # phenotype, gene, mode, TPM; the GWAS trait type
    assert text.count('class="ct-q"') == 5


def test_gwas_submission_is_stored_as_a_manifest_row(
        client: TestClient, tmp_path: Path) -> None:
    ids, sent = submit(client, gwas_payload(), GWAS_FILE)
    assert sent.status_code == 200, sent.text
    assert sent.json()["sha256"] == hashlib.sha256(GWAS_FILE).hexdigest()
    day = datetime.now(UTC).strftime("%Y%m%d")
    assert ids["id"] == f"LHS-{day}-0001"
    folder = tmp_path / "submissions" / "GWAS" / f"a_Height_{day}"
    answer = sent.json()
    assert answer["id"] == f"LHS-{day}-0001"
    assert answer["folder"] == f"GWAS/a_Height_{day}"
    assert (answer["name"], answer["affiliation"], answer["email"]) == (
        "A Researcher", "A Lab", "a@example.org")
    assert (folder / "height.tsv").read_bytes() == GWAS_FILE
    row = manifest_row(tmp_path, str(ids["id"]))
    assert list(row) == [*GWAS_MANIFEST_COLUMNS, *USER_COLUMNS]
    assert row["trait"] == "Height"
    assert row["accession"] == f"LHS-{day}-0001"  # left empty: the ID
    assert row["submission_id"] == f"LHS-{day}-0001"
    assert row["file_sha256"] == hashlib.sha256(GWAS_FILE).hexdigest()
    assert (row["type"], row["sample_size"], row["n_case"]) == (
        "quant", "1000", "")
    assert (row["beta_col"], row["rsid_col"]) == ("beta", "rsid")
    assert row["datasource"] == "In-house"
    assert row["delimiter"] == "\\t"
    assert row["file_path"] == str((folder / "height.tsv").resolve())
    record = json.loads((folder / "submission.json").read_text())
    assert record["status"] == "received"
    assert record["contact"]["email"] == "a@example.org"
    assert "token" not in record


def test_gzipped_qtl_submission_reads_the_header(
        client: TestClient, tmp_path: Path) -> None:
    ids, sent = submit(client, qtl_payload(), gzip.compress(QTL_FILE))
    assert sent.status_code == 200, sent.text
    folder = folder_of(tmp_path, str(ids["id"]))
    assert (folder.parent.name, folder.name[:6]) == ("caQTL", "a_SMC_")
    row = manifest_row(tmp_path, str(ids["id"]))
    assert list(row) == [*QTL_MANIFEST_COLUMNS, *USER_COLUMNS]
    assert row["qtl_type"] == "caQTL"
    assert row["biocontext"] == "SMC"  # the cell type, as it was given
    assert row["source_project_id"] == "In-house"  # empty: the dataset
    assert row["use_in_lc2"] == "FALSE"
    assert row["phenotype_id_col"] == "peak_region"
    assert row["sample_size"] == "79"


def test_tissue_only_is_the_context_and_ids_stay_unique(
        client: TestClient, tmp_path: Path) -> None:
    first, _ = submit(client, qtl_payload(level_2_context=""),
                      gzip.compress(QTL_FILE))
    second, _ = submit(client, qtl_payload(level_2_context=""),
                       gzip.compress(QTL_FILE))
    assert manifest_row(tmp_path, str(first["id"]))["biocontext"] == "Heart"
    assert int(str(second["id"])[-4:]) == int(str(first["id"])[-4:]) + 1
    assert folder_of(tmp_path, str(second["id"])).name == \
        folder_of(tmp_path, str(first["id"])).name + "_2"


def test_who_and_where_from_are_kept(
        client: TestClient, tmp_path: Path) -> None:
    ids, _ = submit(client, gwas_payload(), GWAS_FILE)
    record = json.loads((folder_of(tmp_path, str(ids["id"]))
                         / "submission.json").read_text())
    assert record["id"] == ids["id"]
    assert record["contact"] == {**contact(), "notes": ""}
    assert record["client"]["ip"] == "testclient"
    assert record["client"]["user_agent"] == "testclient"
    assert record["created"] <= record["received"]
    page = client.get("/contribute").text
    assert "Submission successful" in page
    assert 'id="ct-done-id"' in page


def test_case_control_gwas_needs_its_counts(
        client: TestClient, tmp_path: Path) -> None:
    payload = gwas_payload(type="cc", sample_size="5000")
    errors = client.post("/api/submissions", json=payload).json()["errors"]
    assert errors == {"n_case": "required", "n_control": "required"}
    payload = gwas_payload(type="cc", sample_size="5000", n_case="100",
                           n_control="900")
    ids, sent = submit(client, payload, GWAS_FILE)
    assert sent.status_code == 200
    row = manifest_row(tmp_path, str(ids["id"]))
    # as in gwas_manifest.tsv: a case-control row has no sample_size
    assert (row["type"], row["sample_size"], row["n_case"],
            row["n_control"]) == ("cc", "", "100", "900")
    errors = client.post("/api/submissions",
                         json=gwas_payload(type="")).json()["errors"]
    assert errors == {"type": "required"}


def test_missing_required_fields_are_named(client: TestClient) -> None:
    payload = qtl_payload(dataset="", sample_size="0", se_col="")
    payload["contact"] = {"name": "", "email": "not-an-email"}
    errors = client.post("/api/submissions", json=payload).json()["errors"]
    assert errors == {"dataset": "required",
                      "sample_size": "a whole number of 1 or more",
                      "se_col": "required",
                      "name": "required", "email": "not an email address",
                      "affiliation": "required"}


def test_unknown_choices_are_refused(client: TestClient) -> None:
    payload = qtl_payload(population="Martian")
    errors = client.post("/api/submissions", json=payload).json()["errors"]
    assert errors == {"population": "not one of the choices"}
    assert client.post("/api/submissions",
                       json={"data_type": "rnaQTL"}).status_code == 422


def test_other_qtl_type_needs_a_qtl_name(
        client: TestClient, tmp_path: Path) -> None:
    payload = qtl_payload()
    payload.update(data_type="other", other_type="histone")
    errors = client.post("/api/submissions", json=payload).json()["errors"]
    assert errors == {"other_type": "a name ending in QTL, such as hQTL"}
    payload["other_type"] = "hQTL"
    ids, sent = submit(client, payload, gzip.compress(QTL_FILE))
    assert sent.status_code == 200
    assert manifest_row(tmp_path, str(ids["id"]))["qtl_type"] == "hQTL"


def test_a_file_without_the_chosen_columns_is_refused(
        client: TestClient, tmp_path: Path) -> None:
    ids, sent = submit(client, gwas_payload(pval_col="P"), GWAS_FILE)
    assert sent.status_code == 422
    assert sent.json()["errors"] == {"pval_col": "the file has no column 'P'"}
    folder = folder_of(tmp_path, str(ids["id"]))
    assert sorted(p.name for p in folder.iterdir()) == ["submission.json"]
    url = f"/api/submissions/{ids['id']}"
    assert client.delete(url, headers={"X-Upload-Token": "x"}
                         ).status_code == 403
    withdrawn = client.delete(url, headers={"X-Upload-Token": ids["token"]})
    assert withdrawn.json()["status"] == "withdrawn"
    assert not folder.exists()


def test_upload_needs_the_token_and_happens_once(client: TestClient) -> None:
    created = client.post("/api/submissions", json=gwas_payload()).json()
    url = f"/api/submissions/{created['id']}/file"
    wrong = client.put(url, content=GWAS_FILE,
                       headers={"X-Upload-Token": "guess"})
    assert wrong.status_code == 403
    right = {"X-Upload-Token": created["token"]}
    assert client.put(url, content=GWAS_FILE, headers=right).status_code == 200
    again = client.put(url, content=GWAS_FILE, headers=right)
    assert again.status_code == 422
    kept = client.delete(f"/api/submissions/{created['id']}", headers=right)
    assert kept.status_code == 422


def test_bad_names_ids_and_contents_are_refused(client: TestClient) -> None:
    payload = gwas_payload()
    payload["file_name"] = "run.exe"
    assert client.post("/api/submissions", json=payload).status_code == 422
    bad_id = client.put("/api/submissions/..%2Fetc/file", content=b"x",
                        headers={"X-Upload-Token": "t"})
    assert bad_id.status_code in (404, 422)
    payload = qtl_payload()
    _ids, sent = submit(client, payload, QTL_FILE)  # named .gz, not gzipped
    assert sent.status_code == 422
    assert "not gzipped" in sent.json()["errors"]["file_path"]


def test_files_over_the_limit_are_refused(
        client: TestClient, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("LOCUSVIEW_SUBMISSION_MAX_GB", "0.00000001")  # 10 B
    get_settings.cache_clear()
    _ids, sent = submit(client, gwas_payload(), GWAS_FILE)
    assert sent.status_code == 422
    assert "larger than" in sent.json()["errors"]["file_path"]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_received_submissions_make_the_two_manifests(
        client: TestClient, tmp_path: Path) -> None:
    root = tmp_path / "submissions"
    gwas, _ = submit(client, gwas_payload(), GWAS_FILE)
    qtl, _ = submit(client, qtl_payload(), gzip.compress(QTL_FILE))
    client.post("/api/submissions", json=qtl_payload())  # file never sent
    gwas_rows = read_tsv(root / "gwas_manifest.tsv")
    qtl_rows = read_tsv(root / "qtl_manifest.tsv")
    assert [r["submission_id"] for r in gwas_rows] == [gwas["id"]]
    assert [r["submission_id"] for r in qtl_rows] == [qtl["id"]]
    row = qtl_rows[0]
    assert list(row) == [*QTL_MANIFEST_COLUMNS, *USER_COLUMNS]
    assert (row["submitter_name"], row["submitter_email"],
            row["submitter_affiliation"]) == (
        "A Researcher", "a@example.org", "A Lab")
    assert row["submitted_at"].startswith(datetime.now(UTC).strftime("%Y-"))
    assert row["biocontext"] == "SMC"
    assert row["file_path"].endswith("/smc.tsv.gz")


def test_the_script_rebuilds_the_manifests(
        client: TestClient, tmp_path: Path) -> None:
    root = tmp_path / "submissions"
    first, _ = submit(client, qtl_payload(), gzip.compress(QTL_FILE))
    second, _ = submit(client, qtl_payload(level_2_context="EC"),
                       gzip.compress(QTL_FILE))
    folder_of(tmp_path, str(first["id"])).joinpath("submission.json").unlink()
    (root / "qtl_manifest.tsv").unlink()
    script = Path(__file__).parents[1] / "scripts" / \
        "write_submission_manifests.py"
    done = subprocess.run([sys.executable, str(script), "--root", str(root)],
                          capture_output=True, text=True, check=True)
    assert "1 QTL submission(s)" in done.stdout
    rows = read_tsv(root / "qtl_manifest.tsv")
    assert [r["submission_id"] for r in rows] == [second["id"]]
    assert read_tsv(root / "gwas_manifest.tsv") == []

