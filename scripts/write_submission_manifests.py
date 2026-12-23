"""Write the GWAS and QTL manifests of the data people submitted on the
Contribute page.

Reads every received submission (``<root>/<data type>/<id>/submission.json``,
from what the page's form sent) and writes ``gwas_manifest.tsv`` and
``qtl_manifest.tsv`` in the layout of LocusCompare2's
``scripts/gwas_manifest.tsv`` and ``scripts/qtl_manifest.tsv``, one row per
submission, oldest first, each followed by who submitted it: submission_id,
submitter_name, submitter_email, submitter_affiliation, submitted_at.
LocusCompare2's ``load_gwas_qtl_catalog.py`` reads them as they are and
ignores the added columns.

The server rewrites both whenever a submission is received; run this to
rebuild them by hand, for example after removing a submission folder.

    .venv/bin/python scripts/write_submission_manifests.py
    .venv/bin/python scripts/write_submission_manifests.py \
        --root /data/submissions

``--root`` defaults to ``LOCUSVIEW_SUBMISSION_DIR``, else
``<LOCUSVIEW_DATA_DIR>/submissions``.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from locusview import submissions
from locusview.routers.contribute import submissions_root


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--root", type=Path, default=None,
                        help="the submissions folder (default: the app's)")
    args = parser.parse_args()
    root = args.root or submissions_root()
    if not root.is_dir():
        raise SystemExit(f"{root} is not a folder of submissions")
    counts = submissions.write_manifests(root)
    for kind, name in submissions.MANIFEST_NAMES.items():
        print(f"{root / name}: {counts[kind]} {kind} submission(s)")


if __name__ == "__main__":
    main()
