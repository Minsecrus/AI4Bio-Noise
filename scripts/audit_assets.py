"""Reconcile the legacy OA download ledger without relying on transient C numbers."""

import argparse
import csv
import hashlib
import io
import re
import unicodedata
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import PureWindowsPath

from common import DATA_DIR, PROJECT_ROOT, load_json, normalize_doi, normalize_title, read_csv_rows

OUT = PROJECT_ROOT / "docs" / "audit"
PROCESSED = DATA_DIR / "processed"
SUCCESS = {"skipped_exists", "downloaded", "downloaded_pmc_fulltext", "skipped_pmc_exists"}


def identity(row):
    doi = normalize_doi(row["doi"])
    if doi:
        return doi
    match = re.search(r"arxiv\.org/abs/(\d{4}\.\d{4,5})(?:v\d+)?$", row.get("landing_url") or row.get("url", ""), re.I)
    return "arxiv:" + match[1] if match else ""


def crosswalk():
    legacy = read_csv_rows(PROCESSED / "candidates_oa_manifest.csv")[1]
    current = read_csv_rows(PROCESSED / "candidates_verified.csv")[1]
    records = load_json(PROCESSED / "candidate_pdf_download_log.json")["records"]
    logs = {r["candidate_id"]: r for r in records}
    by_id = {r["candidate_id"]: r for r in current}
    if len(logs) != len(records) or set(logs) - {r["candidate_id"] for r in legacy}:
        raise ValueError("Orphaned or duplicate download record")
    by_key, by_title = defaultdict(list), defaultdict(list)
    for r in current:
        if identity(r):
            by_key[identity(r)].append(r)
        by_title[normalize_title(r["title"])].append(r)

    for row in legacy:
        cid = row["candidate_id"]
        rec = logs.get(cid)
        if rec and (normalize_doi(row["doi"]) != normalize_doi(rec["doi"]) or
                    rec["target_url"] != row["best_script_pdf_url"]):
            raise ValueError(f"Download record and manifest disagree for {cid}")
        key = identity(row)
        title = normalize_title(row["title"])
        candidates = by_key.get(key, [])
        if len(candidates) == 1 and title and normalize_title(candidates[0]["title"]) == title:
            method = "arxiv_title" if key.startswith("arxiv:") else "doi_title"
        elif candidates:
            method = "review_identifier"
        else:
            candidates = by_title.get(title, []) if title else []
            method = "review_title" if candidates else "unmatched"
        match = candidates[0] if method in {"arxiv_title", "doi_title"} else None
        status = rec["status"] if rec else "not_requested"
        filename = PureWindowsPath(rec["file"]).name if status in SUCCESS else ""
        entry = {
            "old_id": cid, "old_key": key, "match": method,
            "current_id": match["candidate_id"] if match else "",
            "review_ids": "" if match else "|".join(r["candidate_id"] for r in candidates),
            "same_number_same_title": int(cid in by_id and normalize_title(by_id[cid]["title"]) == title),
            "download_status": status, "filename": filename,
        }
        yield entry, row


def file_check(entry, row):
    """Collect positive evidence only. Failure to locate a string is not a mismatch."""
    name = entry["filename"]
    directory = "candidate_pdfs" if name.endswith(".pdf") else "candidate_pmc_fulltext"
    path = DATA_DIR / "raw" / directory / name
    key = entry["old_key"]
    if directory == "candidate_pdfs":
        import pymupdf
        with pymupdf.open(path) as doc:
            text = doc[0].get_text()
            title = (doc.metadata or {}).get("title") or ""
        compact = re.sub(r"\s+", "", text.lower())
        id_hit = bool(key and re.search(re.escape(key) + r"(?!\d)", compact))
    else:
        tree = ET.parse(path.with_suffix(".xml"))
        dois = {normalize_doi(x.text) for x in tree.findall(".//{*}article-meta/{*}article-id[@pub-id-type='doi']")}
        id_hit = bool(key and key in dois)
        text = path.read_text(encoding="utf-8-sig").splitlines()[0]
        title = ""
    wanted = normalize_title(row["title"])
    title_hit = bool(wanted and (wanted in normalize_title(unicodedata.normalize("NFKC", text))
                                or wanted == normalize_title(unicodedata.normalize("NFKC", title))))
    evidence = ("both" if title_hit else "identifier") if id_hit else ("title" if title_hit else "inspect")
    return {"old_id": entry["old_id"], "filename": name, "evidence": evidence,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def csv_string(rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-local", action="store_true", help="Read local documents with PyMuPDF")
    args = parser.parse_args()
    entries, local = [], []
    for entry, row in crosswalk():
        entries.append(entry)
        if args.verify_local and entry["filename"]:
            local.append(file_check(entry, row))
    ids = [e["current_id"] for e in entries if e["current_id"]]
    multiple = {cid for cid, n in Counter(ids).items() if n > 1}
    for e in entries:
        if e["current_id"] in multiple:
            e.update(match="review_many", review_ids=e["current_id"], current_id="")
    if not args.check:
        OUT.mkdir(exist_ok=True, parents=True)
    for path, rows in [(OUT / "asset_map.csv", entries), (OUT / "file_evidence.csv", local)]:
        if not rows:
            continue
        expected = csv_string(rows)
        if args.check:
            if path.read_text(encoding="utf-8") != expected:
                raise SystemExit(f"Drift: {path.name}")
        else:
            path.write_text(expected, encoding="utf-8", newline="\n")
    print("All:", dict(Counter(x["match"] for x in entries)))
    print("Cached:", dict(Counter(x["match"] for x in entries if x["filename"])))
    if local:
        print("Local:", dict(Counter(x["evidence"] for x in local)))
    else:
        print("Skipped PDFs and PMC files. Use --verify-local for local evidence.")


if __name__ == "__main__":
    main()
