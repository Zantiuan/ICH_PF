# -*- coding: utf-8 -*-
"""Zenodo V2 setup: create new version PF_ICH_v2, upload the V46 archive, sync metadata.

Operation order (each step is reported as JSON so the orchestrator can review):

1. Obtain an API token. Prefers the token supplied via env
   ZENODO_API_TOKEN / ZENODO_TOKEN; otherwise tries the legacy
   GET /api/auth/token endpoint.
2. Resolve the parent (concept) record 10.5281/zenodo.25534991 by DOI
   (GET /api/records?doi=...) to get its numeric record id.
3. Create the new version PF_ICH_v2 via POST /api/records/{id}/versions
   (body {"version": ...}) -> the new-version draft (id resolved from the
   response / links.latest_draft).
4. Upload the V46 archive zip (built by zenodo_build_v2.py) to the draft
   via POST /api/records/{draft_id}/files (multipart/related, X-API-Token
   / Authorization: Bearer).
5. Save full metadata (title/description/creators/version/doi/conceptdoi/
   access_right/license) on the draft via PUT /api/records/{draft_id}.
6. Publish the draft to materialize the version (DOI generated on publish),
   then persist setup_result.json.

Notes:
* Zenodo versioning endpoints require an access token over HTTPS; all writes
  go through the /api path. Use ZENODO_API_TOKEN if the token came from your
  Zenodo account (preferred) — see get_token().
* If the parent record has a corrupted draft left over (known Zenodo
  issue: POST /records/{id}/versions 500), delete the leftover draft via
  DELETE /api/records/{draft_id}/draft before step 3 (see main()).

Usage:
    # 1) build the V46 archive layout + zip first (no API needed):
    python zenodo_build_v2.py zenodo_v2
    # 2) run the Zenodo version setup (needs a Zenodo API token):
    ZENODO_API_TOKEN=<token> python zenodo_setup_v2.py
"""
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
PROJECT = BASE

BUILD_OUT = PROJECT / "zenodo_v2"
ZIP_PATH = BUILD_OUT / "PF_ICH_zenodo_v2.zip"

ZENODO = "https://zenodo.org/api"
RECORD = "10.5281/zenodo.25534991"          # parent / concept DOI (V22 frozen archive)
NEW_VERSION = "PF_ICH_v2"
NEW_DOI = "10.5281/zenodo.25534992"
USER_AGENT = "ICH_PF-V2-setup/1.0 (+https://github.com/Zantiuan/ICH_PF)"

OUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else PROJECT / "zenodo_setup_v2"

# V46 archive metadata (matching upload_package/zenodo/README.md "metadata suggestion")
V46_TITLE = (
    "ICH_PF: Processed single-nucleus objects and results for the "
    "effect-size-tiered projection of Perilla frutescens compound targets "
    "in the recovering haemorrhagic mouse brain (V46)"
)
V46_DESCRIPTION = (
    "This V46 archive (PF_ICH_v2) accompanies the methodological study on "
    "projecting compound target sets onto a single-nucleus atlas of the "
    "recovering haemorrhagic mouse brain (CNGB accession CNP0006428). It "
    "contains the processed analysis objects generated in the study — cell-level "
    "metadata and UMAP embedding, hdWGCNA module assignments and kME tables, SCENIC "
    "regulon lists and AUCell activity matrix, Slingshot lineage assignments, and all "
    "projection and statistical result tables — together with a snapshot of the analysis "
    "code (GitHub: https://github.com/Zantiuan/ICH_PF, release PF_ICH). Raw count "
    "matrices are not duplicated here because they are available from the CNGB record. "
    "The framework fixed three rules a priori (scores defined before analysis, "
    "inference at the level of independent biological units, significance read only "
    "within effect-size tiers) and reports one supported claim, one declined claim and "
    "one layer the data cannot evaluate."
)


def _request(url, method="GET", body=None, headers=None, timeout=120):
    """Make an authenticated API request and return parsed JSON."""
    req = urllib.request.Request(url, data=body, method=method)
    for k, v in (headers or {}).items():
        req.add_header(k, v)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        raw = resp.read()
    return json.loads(raw.decode("utf-8"))


def _json_request(url, method, body=None, headers=None, timeout=120):
    """Lower-level request that returns raw parsed JSON (method/body/headers honored)."""
    return _request(url, method=method, body=body, headers=headers, timeout=timeout)


def get_token():
    """Return an API token: prefer env var, else legacy /api/auth/token."""
    for env in ("ZENODO_API_TOKEN", "ZENODO_TOKEN"):
        tok = os.environ.get(env)
        if tok:
            return tok
    for path in ("/api/auth/token",):
        try:
            data = _request(ZENODO + path)
            if isinstance(data, dict) and data.get("token"):
                return data["token"]
        except Exception as e:
            print("[warn] token endpoint %s failed: %s" % (path, e))
    raise RuntimeError(
        "no Zenodo API token: set ZENODO_API_TOKEN (or ZENODO_TOKEN) "
        "in the environment, or obtain one via GET /api/auth/token"
    )


def resolve_record_id():
    """Resolve the parent record DOI to its numeric record id via ?doi= filter."""
    q = urllib.parse.quote(RECORD)
    resp = _request(f"{ZENODO}/records?doi={q}")
    hits = resp.get("hits", [])
    for h in hits:
        if h.get("doi") == RECORD:
            return h.get("id"), h.get("doi")
    raise RuntimeError("record %s not found via GET /api/records?doi=%s" % (RECORD, q))


def _new_header(token):
    return {"Authorization": "Bearer %s" % token, "User-Agent": USER_AGENT}


def create_version(token, rec_id):
    """POST /api/records/{id}/versions -> new-version draft id."""
    headers = _new_header(token)
    headers["Content-Type"] = "application/json"
    payload = json.dumps({"version": NEW_VERSION})
    resp = _request(
        f"{ZENODO}/records/{rec_id}/versions",
        method="POST", body=payload.encode("utf-8"), headers=headers,
    )
    draft_id = resp.get("id")
    if not draft_id:
        ld = (resp.get("links") or {}).get("latest_draft")
        if isinstance(ld, dict):
            draft_id = ld.get("id")
    if not draft_id:
        raise RuntimeError(
            "could not resolve new version draft id from create-version response %r" % resp
        )
    return draft_id


def _multipart(fields):
    """Build a multipart/related body (bytes) for the given (name, filename, data, ctype) parts."""
    boundary = "----ICH_PF-V2-%d" % os.getpid()
    parts = []
    for name, filename, data, ctype in fields:
        header = (
            "--%s\r\n" % boundary
            + 'Content-Disposition: form-data; name="%s"; filename="%s"\r\n' % (name, filename)
            + "Content-Type: %s\r\n\r\n" % ctype
        )
        parts.append(header.encode("utf-8") + data + b"\r\n")
    parts.append(("--%s--\r\n" % boundary).encode("utf-8"))
    return boundary, b"".join(parts)


def upload_archive(token, rec_id, path):
    """Upload the V46 archive zip to the version draft via /files (multipart)."""
    zip_bytes = Path(path).read_bytes()
    boundary, body = _multipart([("file", Path(path).name, zip_bytes, "application/zip")])
    headers = {
        "Content-Type": "multipart/related; boundary=%s" % boundary,
        "Authorization": "Bearer %s" % token,
        "X-API-Token": token,
        "User-Agent": USER_AGENT,
    }
    return _request(f"{ZENODO}/records/{rec_id}/files", method="POST", body=body, headers=headers)


def save_metadata(token, rec_id, metadata):
    """PUT full metadata onto the version draft."""
    headers = _new_header(token)
    headers["Content-Type"] = "application/json"
    payload = json.dumps({"metadata": metadata})
    return _request(
        f"{ZENODO}/records/{rec_id}",
        method="PUT", body=payload.encode("utf-8"), headers=headers,
    )


def publish(token, rec_id):
    """POST /api/records/{id}/actions/publish -> materialize the version (DOI)."""
    headers = _new_header(token)
    return _request(
        f"{ZENODO}/records/{rec_id}/actions/publish", method="POST", headers=headers
    )


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    if not ZIP_PATH.exists():
        raise SystemExit(
            "archive zip not found (%s); run zenodo_build_v2.py to build it first."
            % ZIP_PATH
        )

    token = get_token()
    print("OK: API token obtained (source=%s)" % ("env" if os.environ.get("ZENODO_API_TOKEN") else "/api/auth/token"))

    # 2. resolve parent record
    rec_id, rec_doi = resolve_record_id()
    print("OK: parent record id=%s doi=%s" % (rec_id, rec_doi))

    # 0. sanity: drop any leftover corrupted draft (known Zenodo 500 workaround)
    # (optional; only if we know a draft id already exists — skipped here by default)

    # 3. create new version -> draft
    draft_id = create_version(token, rec_id)
    print("OK: new version draft id =", draft_id)

    # 4. upload the V46 archive zip
    upload_archive(token, draft_id, ZIP_PATH)
    print("OK: uploaded archive zip to version draft", draft_id)

    # 5. save full metadata
    metadata = {
        "title": V46_TITLE,
        "description": V46_DESCRIPTION,
        "creators": [{"name": "Zantiuan"}],
        "version": NEW_VERSION,
        "doi": NEW_DOI,
        "conceptdoi": RECORD,
        "access_right": "open",
        "license": {"id": "cc-by-4.0"},
    }
    save_metadata(token, draft_id, metadata)
    print("OK: metadata saved on version draft", draft_id)

    # 6. publish -> materialize the version
    pub = publish(token, draft_id)
    pub_doi = pub.get("doi") if isinstance(pub, dict) else None
    print("OK: published; result doi =", pub_doi, "(expected %s)" % NEW_DOI)

    result = {
        "record": RECORD,
        "record_id": rec_id,
        "record_doi": rec_doi,
        "new_version": NEW_VERSION,
        "new_doi": NEW_DOI,
        "draft_id": draft_id,
        "published_doi": pub_doi,
        "status": "completed",
        "steps": ["token", "resolve_record", "create_version", "upload", "save_metadata", "publish"],
    }
    (OUT_DIR / "setup_result.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print("OK: saved to", OUT_DIR / "setup_result.json")
    return result


if __name__ == "__main__":
    main()
