"""Data people submit on the Contribute page, kept on disk for review.

Nothing is written to the database, and no one registers: each submission
gets a submission ID, ``LHS-<date>-<number of the day>`` such as
``LHS-20261223-0001``, shown to the submitter and kept with who they say they
are and where the upload came from, so every row can be traced. It is a
folder ``<root>/<data type>/<email's local part>_<trait or context>_<date>/``,
such as ``caQTL/jdoe_SMC_20261223`` (``_2``, ``_3`` ... when taken). ``root``
is ``LOCUSVIEW_SUBMISSION_DIR``, else ``<data_dir>/submissions``. It holds:

- ``submission.json``: the submission ID, the data type, the manifest fields,
  the contact details, the client (IP address, forwarded-for chain, browser),
  the file's name, size and SHA-256, the times, and the status
  (``awaiting_file``, then ``received``)
- ``manifest.tsv``: its row of the manifests below
- the uploaded file, under its own (sanitized) name

From every received submission :func:`write_manifests` makes
``<root>/gwas_manifest.tsv`` and ``<root>/qtl_manifest.tsv``, in the layout of
LocusCompare2's ``scripts/gwas_manifest.tsv`` and ``scripts/qtl_manifest.tsv``
(each row's ``file_path`` the stored file) followed by who submitted it
(:data:`USER_COLUMNS`), which ``load_gwas_qtl_catalog.py`` reads as they are
(it ignores the added columns). They are rewritten whenever a submission is
received, and by ``scripts/write_submission_manifests.py``.

A submission is made in two steps: :func:`create` checks the fields and returns
an ID with a token, and :func:`receive_file` streams the file to disk, checks
that its header has every column the fields name, and completes it.
"""

from __future__ import annotations

import csv
import fcntl
import hashlib
import json
import re
import secrets
import shutil
import zlib
from collections.abc import AsyncIterator, Mapping
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

from locusview.content.submission_fields import (
    CONTACT_FIELDS,
    DATA_TYPES,
    GWAS_MANIFEST_COLUMNS,
    QTL_MANIFEST_COLUMNS,
    Field,
    fields_for,
)

ALLOWED_SUFFIXES = (".tsv", ".txt", ".csv", ".tsv.gz", ".txt.gz", ".csv.gz",
                    ".tsv.bgz", ".txt.bgz", ".gz", ".bgz")
_ID = re.compile(r"^LHS-\d{8}-\d{4,}$")
_OTHER_QTL = re.compile(r"^[A-Za-z][A-Za-z0-9]{0,15}QTL$")
_EMAIL = re.compile(r"^[^@\s]+@[^@\s]+\.[^@\s]+$")
# Who submitted each manifest row, after the manifest's own columns
USER_COLUMNS = ("submission_id", "submitter_name", "submitter_email",
                "submitter_affiliation", "submitted_at", "file_sha256")
MANIFEST_NAMES = {"GWAS": "gwas_manifest.tsv", "QTL": "qtl_manifest.tsv"}
_MAX_TEXT = 500
_MAX_NOTES = 5000


class SubmissionError(ValueError):
    """A submission the server will not take; ``errors`` maps a field key to
    what is wrong with it."""

    def __init__(self, errors: Mapping[str, str]) -> None:
        super().__init__("; ".join(f"{k}: {v}" for k, v in errors.items()))
        self.errors = dict(errors)


@dataclass(frozen=True)
class Created:
    id: str
    token: str


def _now() -> datetime:
    return datetime.now(UTC)


def _folder(root: Path, submission_id: str) -> Path:
    """The folder of a submission ID, in whichever data type it is."""
    if not _ID.match(submission_id):
        raise SubmissionError({"id": "not a submission ID"})
    for path in root.glob("*/*/submission.json"):
        if json.loads(path.read_text()).get("id") == submission_id:
            return path.parent
    raise SubmissionError({"id": "no such submission"})


def _next_id(root: Path, day: datetime) -> str:
    """The next submission ID of the day; call it holding the ID lock."""
    prefix = f"LHS-{day:%Y%m%d}-"
    numbers = [0]
    for path in root.glob("*/*/submission.json"):
        found = str(json.loads(path.read_text()).get("id", ""))
        if found.startswith(prefix) and found[len(prefix):].isdigit():
            numbers.append(int(found[len(prefix):]))
    return f"{prefix}{max(numbers) + 1:04d}"


def _slug(text: str, limit: int) -> str:
    return re.sub(r"[^A-Za-z0-9-]+", "_", text).strip("_")[:limit]


def _new_folder(root: Path, data_type: str, email: str, label: str,
                day: datetime) -> Path:
    """A new folder for a submission, its name not used by any other."""
    stem = "_".join(p for p in (_slug(email.split("@")[0], 40),
                                _slug(label, 50), f"{day:%Y%m%d}") if p)
    (root / data_type).mkdir(parents=True, exist_ok=True)
    taken = {p.name for p in root.glob("*/*")}
    name, n = stem, 1
    while name in taken:
        n += 1
        name = f"{stem}_{n}"
    folder = root / data_type / name
    folder.mkdir()
    return folder


def _text(value: object, limit: int) -> str:
    return str(value if value is not None else "").strip()[:limit]


def _check_field(f: Field, value: str, errors: dict[str, str]) -> None:
    if not value:
        if f.required and f.kind != "auto":
            errors[f.key] = "required"
        return
    if f.kind == "select" and value not in {v for v, _ in f.options}:
        errors[f.key] = "not one of the choices"
    elif f.kind == "number" and (not value.isdigit() or int(value) < 1):
        errors[f.key] = "a whole number of 1 or more"
    elif f.kind == "email" and not _EMAIL.match(value):
        errors[f.key] = "not an email address"
    elif f.kind in ("text", "column") and ("\t" in value or "\n" in value):
        errors[f.key] = "may not contain tabs or line breaks"


def create(root: Path, payload: Mapping[str, object],
           client: Mapping[str, str] | None = None) -> Created:
    """Check a submission's fields and save them, awaiting the file.
    ``client`` is where the request came from (ip, forwarded_for,
    user_agent), kept for tracing."""
    data_type = _text(payload.get("data_type"), 40)
    errors: dict[str, str] = {}
    if data_type not in {v for v, _ in DATA_TYPES}:
        raise SubmissionError({"data_type": "choose a data type"})
    if data_type == "other":
        data_type = _text(payload.get("other_type"), 20)
        if not _OTHER_QTL.match(data_type):
            errors["other_type"] = "a name ending in QTL, such as hQTL"
    raw_fields = payload.get("fields")
    raw_contact = payload.get("contact")
    given = raw_fields if isinstance(raw_fields, Mapping) else {}
    contact_given = raw_contact if isinstance(raw_contact, Mapping) else {}

    asked = fields_for(data_type)
    values = {f.key: _text(given.get(f.key), _MAX_TEXT) for f in asked}
    for f in asked:
        if f.show_if and values.get(f.show_if[0]) != f.show_if[1]:
            values[f.key] = ""  # not asked, as for a GWAS's other trait type
            continue
        _check_field(f, values[f.key], errors)
    contact: dict[str, str] = {}
    for f in CONTACT_FIELDS:
        limit = _MAX_NOTES if f.kind == "textarea" else _MAX_TEXT
        contact[f.key] = _text(contact_given.get(f.key), limit)
        _check_field(f, contact[f.key], errors)
    file_name = _safe_name(_text(payload.get("file_name"), 200))
    if not file_name:
        errors["file_path"] = "choose a .tsv, .txt or .csv file, gzipped or not"
    if errors:
        raise SubmissionError(errors)

    now = _now()
    if data_type == "GWAS":
        label = values["trait"]
    else:
        # The detailed context names the file, else the tissue.
        values["biocontext"] = (values["level_2_context"]
                                or values["level_1_context"])
        values["source_project_id"] = (values["source_project_id"]
                                       or values["dataset"])
        values["qtl_type"] = data_type
        values["use_in_lc2"] = "FALSE"  # set once the data is reviewed
        label = values["biocontext"]
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".ids.lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)  # one new ID at a time
        submission_id = _next_id(root, now)
        folder = _new_folder(root, data_type, contact["email"], label, now)
        if data_type == "GWAS" and not values["accession"]:
            values["accession"] = submission_id
        created = Created(submission_id, secrets.token_urlsafe(24))
        _write_record(folder, {
            "id": submission_id,
            "folder": f"{data_type}/{folder.name}",
            "created": now.isoformat(timespec="seconds"),
            "status": "awaiting_file",
            "data_type": data_type,
            "fields": values,
            "contact": contact,
            "client": {k: _text(v, _MAX_TEXT)
                       for k, v in (client or {}).items()},
            "file": {"name": file_name},
            "token_sha256": hashlib.sha256(
                created.token.encode()).hexdigest(),
        })
    return created


def _safe_name(name: str) -> str:
    """The file's base name with only safe characters, or "" if its type is
    not one the page takes."""
    base = re.sub(r"[^A-Za-z0-9._-]", "_", Path(name).name).lstrip(".")
    if not base.lower().endswith(ALLOWED_SUFFIXES):
        return ""
    return base[:150]


def _write_record(folder: Path, record: Mapping[str, object]) -> None:
    tmp = folder / "submission.json.tmp"
    tmp.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    tmp.replace(folder / "submission.json")


def read_record(root: Path, submission_id: str) -> dict[str, object]:
    path = _folder(root, submission_id) / "submission.json"
    if not path.exists():
        raise SubmissionError({"id": "no such submission"})
    record: dict[str, object] = json.loads(path.read_text())
    return record


def header_of(head: bytes, gzipped: bool, delimiter: str) -> list[str]:
    """The column names in the first line of a file that starts with
    ``head``; a leading ``#`` is dropped. ``head`` may end mid-file, and a
    gzipped (or bgzipped) file is read as far as it goes."""
    data = head
    if gzipped:
        unzip = zlib.decompressobj(16 + zlib.MAX_WBITS)
        try:
            data = unzip.decompress(head, 1 << 20)
        except zlib.error:
            return []
    text = data.decode("utf-8", errors="replace")
    for line in text.splitlines():
        if line.strip():
            line = line.lstrip("#")
            sep = "\t" if delimiter == "\\t" else delimiter
            names = line.split() if sep == " " else line.split(sep)
            return [n.strip().strip('"') for n in names]
    return []


async def receive_file(root: Path, submission_id: str, token: str,
                       chunks: AsyncIterator[bytes],
                       max_bytes: int) -> dict[str, object]:
    """Stream a submission's file to disk, check its header against the
    column fields, and complete the submission."""
    folder = _folder(root, submission_id)
    record = read_record(root, submission_id)
    expected = str(record.get("token_sha256", ""))
    if not secrets.compare_digest(
            hashlib.sha256(token.encode()).hexdigest(), expected):
        raise PermissionError("wrong upload token")
    if record.get("status") != "awaiting_file":
        raise SubmissionError({"file_path": "this submission has its file"})
    file_info = record["file"]
    assert isinstance(file_info, dict)
    name = str(file_info["name"])
    part = folder / (name + ".part")
    digest = hashlib.sha256()
    size = 0
    head = b""
    with part.open("wb") as out:
        async for chunk in chunks:
            size += len(chunk)
            if size > max_bytes:
                out.close()
                part.unlink(missing_ok=True)
                raise SubmissionError({"file_path": "the file is larger than "
                                       f"{max_bytes / 1e9:.0f} GB"})
            if len(head) < (1 << 20):
                head += chunk[: (1 << 20) - len(head)]
            digest.update(chunk)
            out.write(chunk)
    if size == 0:
        part.unlink(missing_ok=True)
        raise SubmissionError({"file_path": "the file is empty"})

    fields = record["fields"]
    assert isinstance(fields, dict)
    gzipped = head[:2] == b"\x1f\x8b"
    if name.lower().endswith((".gz", ".bgz")) and not gzipped:
        part.unlink(missing_ok=True)
        raise SubmissionError({"file_path": "named .gz but not gzipped"})
    columns = header_of(head, gzipped, str(fields.get("delimiter", "\\t")))
    data_type = str(record["data_type"])
    missing = {
        f.key: f"the file has no column {fields[f.key]!r}"
        for f in fields_for(data_type)
        if f.is_column and fields.get(f.key)
        and fields[f.key] not in columns
    }
    if missing:
        part.unlink(missing_ok=True)
        raise SubmissionError(missing)

    stored = folder / name
    part.replace(stored)
    fields["file_path"] = str(stored.resolve())
    record["file"] = {"name": name, "bytes": size,
                      "sha256": digest.hexdigest(), "columns": columns}
    record["status"] = "received"
    record["received"] = _now().isoformat(timespec="seconds")
    _write_record(folder, record)
    _, manifest, row = manifest_row(record)
    _write_tsv(folder / "manifest.tsv", manifest, [row])
    write_manifests(root)
    return record


def manifest_row(record: Mapping[str, object]
                 ) -> tuple[str, tuple[str, ...], list[str]]:
    """A received submission as a manifest row: its kind (``GWAS`` or
    ``QTL``), the columns, and the values, the user's last."""
    fields = record["fields"]
    contact = record["contact"]
    assert isinstance(fields, dict) and isinstance(contact, dict)
    kind = "GWAS" if record["data_type"] == "GWAS" else "QTL"
    manifest = GWAS_MANIFEST_COLUMNS if kind == "GWAS" \
        else QTL_MANIFEST_COLUMNS
    file_info = record.get("file")
    sha256 = file_info.get("sha256", "") if isinstance(file_info, dict) \
        else ""
    user = {"submission_id": record["id"],
            "submitter_name": contact.get("name", ""),
            "submitter_email": contact.get("email", ""),
            "submitter_affiliation": contact.get("affiliation", ""),
            "submitted_at": record.get("received", ""),
            "file_sha256": sha256}
    row = [str(fields.get(c, "")) for c in manifest]
    row += [str(user[c]) for c in USER_COLUMNS]
    return kind, manifest + USER_COLUMNS, row


def _write_tsv(path: Path, columns: tuple[str, ...],
               rows: list[list[str]]) -> None:
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n",
                            quoting=csv.QUOTE_NONE, escapechar=None)
        writer.writerow(columns)
        writer.writerows(rows)
    tmp.replace(path)


def write_manifests(root: Path) -> dict[str, int]:
    """Write ``gwas_manifest.tsv`` and ``qtl_manifest.tsv`` in ``root`` from
    every received submission, oldest first; returns the rows of each."""
    rows: dict[str, list[tuple[str, list[str]]]] = {"GWAS": [], "QTL": []}
    for path in sorted(root.glob("*/*/submission.json")):
        record = json.loads(path.read_text())
        if record.get("status") != "received":
            continue
        kind, _, row = manifest_row(record)
        rows[kind].append((str(record.get("received", "")), row))
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".manifests.lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)  # one writer at a time
        for kind, name in MANIFEST_NAMES.items():
            manifest = GWAS_MANIFEST_COLUMNS if kind == "GWAS" \
                else QTL_MANIFEST_COLUMNS
            ordered = [r for _, r in sorted(rows[kind], key=lambda t: t[0])]
            _write_tsv(root / name, manifest + USER_COLUMNS, ordered)
    return {kind: len(found) for kind, found in rows.items()}


def discard(root: Path, submission_id: str, token: str) -> None:
    """Withdraw a submission whose file was refused or never sent."""
    folder = _folder(root, submission_id)
    record = read_record(root, submission_id)
    if not secrets.compare_digest(
            hashlib.sha256(token.encode()).hexdigest(),
            str(record.get("token_sha256", ""))):
        raise PermissionError("wrong upload token")
    if record.get("status") != "awaiting_file":
        raise SubmissionError({"id": "a received submission stays"})
    shutil.rmtree(folder)
