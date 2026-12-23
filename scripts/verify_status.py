"""Deterministic retraction, expression-of-concern & version verification.

Cross-checks any literature CSV (seed_papers / tier2 / tier1 / candidates) against:
  1. Local Crossref `retraction_watch.csv` (captures Retraction, Expression of Concern,
     Correction, and Retract-and-Replace).
  2. OpenAlex batch DOI lookup with `include_pulled=true` (captures `is_retracted`,
     `is_pulled`, citation counts, and preprint-to-journal status).

Uses Python standard library only (3.10+).
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import time
import urllib.parse
from collections import Counter
from pathlib import Path
from typing import Any

from common import (
    DATA_DIR,
    http_get_json,
    is_valid_doi,
    is_valid_url,
    normalize_doi,
    read_csv_rows,
    save_json,
    write_csv_rows,
)

OPENALEX_WORKS_URL = "https://api.openalex.org/works"


def load_retraction_watch_csv(rw_path: Path) -> dict[str, dict[str, str]]:
    """Index Crossref retraction_watch.csv by normalized OriginalPaperDOI."""
    index: dict[str, dict[str, str]] = {}
    if not rw_path.exists():
        return index

    with rw_path.open("r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh)
        cols = {c.lower(): c for c in (reader.fieldnames or [])}
        doi_col = cols.get("originalpaperdoi") or cols.get("doi")
        nature_col = cols.get("retractionnature")
        date_col = cols.get("retractiondate")
        reason_col = cols.get("reason")
        if not doi_col:
            raise ValueError(
                f"Cannot find OriginalPaperDOI column in {rw_path}. Found: {reader.fieldnames}"
            )

        for row in reader:
            doi = normalize_doi(row.get(doi_col))
            if not is_valid_doi(doi):
                continue
            entry = {
                "rw_nature": (row.get(nature_col, "") if nature_col else "").strip(),
                "rw_date": (row.get(date_col, "") if date_col else "").strip(),
                "rw_reason": (row.get(reason_col, "") if reason_col else "").strip(),
            }
            # Preserve the strongest status if a DOI has multiple notices.
            if doi not in index or "retraction" in entry["rw_nature"].lower():
                index[doi] = entry
    return index


def query_openalex_batch(
    dois: list[str], *, mailto: str = "", batch_size: int = 50
) -> dict[str, dict[str, Any]]:
    """Batch-lookup DOIs in OpenAlex with include_pulled=true."""
    found: dict[str, dict[str, Any]] = {}
    unique_dois = sorted({normalize_doi(d) for d in dois if is_valid_doi(d)})
    if not unique_dois:
        return found

    for i in range(0, len(unique_dois), batch_size):
        chunk = unique_dois[i : i + batch_size]
        filter_val = "doi:" + "|".join(f"https://doi.org/{d}" for d in chunk)
        params = {
            "filter": filter_val,
            "per-page": str(len(chunk)),
            "include_pulled": "true",
            "select": "id,doi,type,is_retracted,is_pulled,cited_by_count,publication_year",
        }
        if mailto:
            params["mailto"] = mailto
        url = f"{OPENALEX_WORKS_URL}?{urllib.parse.urlencode(params)}"
        data = http_get_json(url, mailto=mailto)
        for item in data.get("results", []):
            norm = normalize_doi(item.get("doi"))
            if norm:
                found[norm] = item
        if i + batch_size < len(unique_dois):
            time.sleep(0.25)
    return found


def classify_status(
    *,
    doi: str,
    url: str,
    rw: dict[str, str] | None,
    oa: dict[str, Any] | None,
    checked_oa: bool,
) -> str:
    rw_nature = (rw or {}).get("rw_nature", "").lower()
    oa_retracted = bool((oa or {}).get("is_retracted"))
    oa_pulled = bool((oa or {}).get("is_pulled"))

    if "retract and replace" in rw_nature or "retract-and-replace" in rw_nature:
        return "retract_and_replace"
    if "retraction" in rw_nature or oa_retracted:
        return "retracted"
    if "expression of concern" in rw_nature:
        return "expression_of_concern"
    if "correction" in rw_nature:
        return "corrected"
    if oa_pulled:
        return "pulled_preprint"
    if not is_valid_doi(doi):
        return "url_manual_check" if is_valid_url(url) else "pending"
    if oa is not None:
        return "active"
    return "api_unmatched" if checked_oa else "pending"


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Verify retraction & pulled status via Crossref CSV + OpenAlex API."
    )
    parser.add_argument("--input", type=Path, required=True, help="Input CSV with doi/url")
    parser.add_argument(
        "--rw-csv", type=Path, default=DATA_DIR / "external" / "retraction_watch.csv",
        help="Local Crossref retraction_watch.csv path",
    )
    parser.add_argument("--output", type=Path, required=True, help="Output verified CSV")
    parser.add_argument(
        "--report-json", type=Path, default=None,
        help="Optional summary report JSON path",
    )
    parser.add_argument("--mailto", default="", help="Email for OpenAlex polite pool")
    parser.add_argument(
        "--skip-openalex", action="store_true",
        help="Offline mode: check local Crossref CSV only without OpenAlex API calls",
    )
    args = parser.parse_args()

    fieldnames, rows = read_csv_rows(args.input)
    today = dt.date.today().isoformat()

    rw_index = load_retraction_watch_csv(args.rw_csv)
    if args.rw_csv.exists():
        print(f"[INFO] Loaded {len(rw_index)} DOIs from {args.rw_csv}")
    else:
        print(
            f"[WARN] Crossref CSV not found at {args.rw_csv}. "
            "Download it from https://gitlab.com/crossref/retraction-watch-data"
        )

    oa_index: dict[str, dict[str, Any]] = {}
    if not args.skip_openalex:
        dois = [r.get("doi", "") for r in rows]
        oa_index = query_openalex_batch(dois, mailto=args.mailto)
        print(f"[INFO] Matched {len(oa_index)} DOIs via OpenAlex (include_pulled=true)")

    added_cols = [
        "verification_status", "verified_date", "rw_nature", "rw_date",
        "rw_reason", "oa_is_retracted", "oa_is_pulled", "cited_by_count",
    ]
    out_fields = list(fieldnames)
    for col in added_cols:
        if col not in out_fields:
            out_fields.append(col)

    status_counts: Counter[str] = Counter()
    flagged_items: list[dict[str, str]] = []
    enriched: list[dict[str, str]] = []

    for row in rows:
        out_row = dict(row)
        doi = normalize_doi(row.get("doi"))
        url = row.get("url", "")
        rw = rw_index.get(doi) if doi else None
        oa = oa_index.get(doi) if doi else None

        status = classify_status(
            doi=doi, url=url, rw=rw, oa=oa, checked_oa=not args.skip_openalex
        )
        status_counts[status] += 1

        out_row["verification_status"] = status
        out_row["verified_date"] = today
        out_row["rw_nature"] = (rw or {}).get("rw_nature", "")
        out_row["rw_date"] = (rw or {}).get("rw_date", "")
        out_row["rw_reason"] = (rw or {}).get("rw_reason", "")
        out_row["oa_is_retracted"] = str(bool(oa.get("is_retracted"))) if oa else ""
        out_row["oa_is_pulled"] = str(bool(oa.get("is_pulled"))) if oa else ""
        if oa is not None:
            out_row["cited_by_count"] = str(oa.get("cited_by_count", ""))

        if status in {
            "retracted", "expression_of_concern", "retract_and_replace", "pulled_preprint"
        }:
            flagged_items.append(
                {
                    "id": row.get("paper_id") or row.get("seed_id") or row.get("candidate_id") or "",
                    "doi": doi,
                    "title": row.get("title", ""),
                    "status": status,
                    "rw_nature": out_row["rw_nature"],
                    "rw_reason": out_row["rw_reason"],
                }
            )
        enriched.append(out_row)

    write_csv_rows(args.output, out_fields, enriched)

    total = len(rows)
    valid_doi_count = sum(1 for r in rows if is_valid_doi(r.get("doi")))
    unmatched = status_counts.get("api_unmatched", 0)
    summary = {
        "verified_date": today,
        "input_file": str(args.input),
        "rw_csv_loaded": args.rw_csv.exists(),
        "rw_indexed_dois": len(rw_index),
        "openalex_checked": not args.skip_openalex,
        "total_rows": total,
        "valid_doi_rows": valid_doi_count,
        "status_counts": dict(status_counts),
        "api_unmatched_rate": round(unmatched / valid_doi_count, 4) if valid_doi_count else 0.0,
        "flagged_items": flagged_items,
    }

    report_path = args.report_json or args.output.with_suffix(".verify_summary.json")
    save_json(report_path, summary)

    print(f"[DONE] Verified {total} rows -> {args.output}")
    print(f"  Status breakdown: {dict(status_counts)}")
    print(f"  Summary JSON: {report_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
