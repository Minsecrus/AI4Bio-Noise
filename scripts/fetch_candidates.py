"""Fixed-query multi-source literature retrieval, deduplication & ASReview export.

Sources (Python standard library only):
  - OpenAlex REST API (honors `include_pulled=true` per query group for Dec 2026+ policy)
  - Europe PMC REST API (PubMed + PMC + bioRxiv/medRxiv preprints)
  - arXiv Atom API
  - Local seed registry (`data/seeds/seed_papers.csv`)
"""

from __future__ import annotations

import argparse
import datetime as dt
import time
import urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

from common import (
    CONFIG_DIR,
    DATA_DIR,
    http_get_json,
    http_get_text,
    is_valid_doi,
    is_valid_url,
    load_json,
    normalize_doi,
    normalize_title,
    read_csv_rows,
    reconstruct_openalex_abstract,
    save_json,
    write_csv_rows,
)

OPENALEX_URL = "https://api.openalex.org/works"
EPMC_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
ARXIV_URL = "https://export.arxiv.org/api/query"


def fetch_openalex(
    query: str,
    *,
    from_date: str,
    to_date: str,
    limit: int,
    include_pulled: bool,
    mailto: str,
) -> tuple[int, list[dict[str, str]]]:
    records: list[dict[str, str]] = []
    per_page = min(limit, 100)
    page = 1
    total_hits = 0

    while len(records) < limit:
        params: dict[str, str] = {
            "search": query,
            "filter": f"from_publication_date:{from_date},to_publication_date:{to_date}",
            "per-page": str(per_page),
            "page": str(page),
            "select": (
                "id,doi,title,publication_year,type,cited_by_count,"
                "is_retracted,is_pulled,authorships,primary_location,abstract_inverted_index"
            ),
        }
        if include_pulled:
            params["include_pulled"] = "true"
        if mailto:
            params["mailto"] = mailto

        url = f"{OPENALEX_URL}?{urllib.parse.urlencode(params)}"
        data = http_get_json(url, mailto=mailto)
        if page == 1:
            total_hits = int(data.get("meta", {}).get("count", 0))
        results = data.get("results", [])
        if not results:
            break

        for item in results:
            doi = normalize_doi(item.get("doi"))
            loc = item.get("primary_location") or {}
            landing = loc.get("landing_page_url") or item.get("id") or ""
            authors = [
                (a.get("author") or {}).get("display_name", "")
                for a in (item.get("authorships") or [])[:5]
            ]
            records.append(
                {
                    "title": (item.get("title") or "").strip(),
                    "abstract": reconstruct_openalex_abstract(
                        item.get("abstract_inverted_index")
                    ),
                    "doi": doi,
                    "url": landing,
                    "authors": "; ".join(a for a in authors if a),
                    "first_author": authors[0] if authors else "",
                    "year": str(item.get("publication_year") or ""),
                    "source": "openalex",
                    "oa_is_retracted": str(bool(item.get("is_retracted"))),
                    "oa_is_pulled": str(bool(item.get("is_pulled"))),
                    "cited_by_count": str(item.get("cited_by_count") or 0),
                }
            )
            if len(records) >= limit:
                break

        if len(results) < per_page:
            break
        page += 1
        time.sleep(0.25)

    return total_hits, records


def fetch_europe_pmc(
    query: str,
    *,
    from_date: str,
    to_date: str,
    limit: int,
    mailto: str,
) -> tuple[int, list[dict[str, str]]]:
    full_query = f"({query}) AND (FIRST_PDATE:[{from_date} TO {to_date}])"
    records: list[dict[str, str]] = []
    page_size = min(limit, 100)
    cursor = "*"
    total_hits = 0

    while len(records) < limit:
        params = {
            "query": full_query,
            "format": "json",
            "resultType": "core",
            "pageSize": str(page_size),
            "cursorMark": cursor,
        }
        url = f"{EPMC_URL}?{urllib.parse.urlencode(params)}"
        data = http_get_json(url, mailto=mailto)
        if cursor == "*":
            total_hits = int(data.get("hitCount", 0))
        results = (data.get("resultList") or {}).get("result") or []
        if not results:
            break

        for item in results:
            doi = normalize_doi(item.get("doi"))
            pmid = item.get("pmid") or ""
            url_val = (
                f"https://doi.org/{doi}"
                if doi
                else (f"https://europepmc.org/article/MED/{pmid}" if pmid else "")
            )
            author_str = (item.get("authorString") or "").strip()
            first_author = author_str.split(",")[0].strip() if author_str else ""
            records.append(
                {
                    "title": (item.get("title") or "").strip().rstrip("."),
                    "abstract": (item.get("abstractText") or "").strip(),
                    "doi": doi,
                    "url": url_val,
                    "authors": author_str,
                    "first_author": first_author,
                    "year": str(item.get("pubYear") or ""),
                    "source": "europe_pmc",
                    "oa_is_retracted": "",
                    "oa_is_pulled": "",
                    "cited_by_count": str(item.get("citedByCount") or ""),
                }
            )
            if len(records) >= limit:
                break

        next_cursor = data.get("nextCursorMark")
        if not next_cursor or next_cursor == cursor:
            break
        cursor = next_cursor
        time.sleep(0.25)

    return total_hits, records


def fetch_arxiv(
    query: str,
    *,
    from_year: int,
    to_year: int,
    limit: int,
    mailto: str,
) -> tuple[int, list[dict[str, str]]]:
    params = {
        "search_query": query,
        "start": "0",
        "max_results": str(limit),
        "sortBy": "relevance",
        "sortOrder": "descending",
    }
    url = f"{ARXIV_URL}?{urllib.parse.urlencode(params)}"
    xml_text = http_get_text(url, mailto=mailto)
    root = ET.fromstring(xml_text)
    ns = {
        "atom": "http://www.w3.org/2005/Atom",
        "opensearch": "http://a9.com/-/spec/opensearch/1.1/",
        "arxiv": "http://arxiv.org/schemas/atom",
    }
    total_el = root.find("opensearch:totalResults", ns)
    total_hits = int(total_el.text) if total_el is not None and total_el.text else 0

    records: list[dict[str, str]] = []
    for entry in root.findall("atom:entry", ns):
        published = (entry.findtext("atom:published", "", ns) or "").strip()
        year = published[:4]
        if year.isdigit() and not (from_year <= int(year) <= to_year):
            continue
        title = " ".join((entry.findtext("atom:title", "", ns) or "").split())
        abstract = " ".join((entry.findtext("atom:summary", "", ns) or "").split())
        entry_id = (entry.findtext("atom:id", "", ns) or "").strip()
        doi_raw = (entry.findtext("arxiv:doi", "", ns) or "").strip()
        authors = [
            (a.findtext("atom:name", "", ns) or "").strip()
            for a in entry.findall("atom:author", ns)
        ]
        records.append(
            {
                "title": title,
                "abstract": abstract,
                "doi": normalize_doi(doi_raw),
                "url": entry_id,
                "authors": "; ".join(a for a in authors if a),
                "first_author": authors[0] if authors else "",
                "year": year,
                "source": "arxiv",
                "oa_is_retracted": "",
                "oa_is_pulled": "",
                "cited_by_count": "",
            }
        )
    return total_hits, records


def load_seeds(seed_path: Path) -> list[dict[str, str]]:
    if not seed_path.exists():
        return []
    _, rows = read_csv_rows(seed_path)
    out: list[dict[str, str]] = []
    for row in rows:
        out.append(
            {
                "title": row.get("title", ""),
                "abstract": row.get("verify_note", ""),
                "doi": normalize_doi(row.get("doi")),
                "url": row.get("url", ""),
                "authors": row.get("first_author", ""),
                "first_author": row.get("first_author", ""),
                "year": row.get("year", ""),
                "source": f"seed:{row.get('seed_type', 'seed')}",
                "query_group": row.get("group", "SEED"),
                "oa_is_retracted": "",
                "oa_is_pulled": "",
                "cited_by_count": "",
            }
        )
    return out


def deduplicate(
    raw_records: list[dict[str, str]]
) -> tuple[list[dict[str, str]], int, int, int]:
    """Deduplicate by normalized DOI AND long normalized (title, year).

    Catches both exact duplicate DOIs and multi-journal simultaneous co-publications
    sharing identical title+year under distinct DOIs (preserving merged DOIs in `alt_dois`).
    Drops records lacking both a valid DOI and a valid URL (per SOP rule).
    """
    by_key: dict[str, dict[str, Any]] = {}
    doi_to_key: dict[str, str] = {}
    ty_to_key: dict[str, str] = {}
    dropped_no_identifier = 0
    duplicate_merges = 0
    co_pub_merges = 0

    for rec in raw_records:
        doi = normalize_doi(rec.get("doi"))
        url = (rec.get("url") or "").strip()
        if not is_valid_doi(doi) and not is_valid_url(url):
            dropped_no_identifier += 1
            continue

        norm_title = normalize_title(rec.get("title"))
        year = (rec.get("year") or "").strip()
        ty_key = f"ty:{norm_title}:{year}" if len(norm_title) >= 20 else ""

        matched_key = ""
        is_co_pub = False
        if is_valid_doi(doi) and doi in doi_to_key:
            matched_key = doi_to_key[doi]
        elif ty_key and ty_key in ty_to_key:
            matched_key = ty_to_key[ty_key]
            existing_doi = by_key[matched_key].get("doi", "")
            if is_valid_doi(doi) and is_valid_doi(existing_doi) and doi != existing_doi:
                is_co_pub = True

        if not matched_key:
            key = f"doi:{doi}" if is_valid_doi(doi) else (ty_key or f"url:{url.lower()}")
            merged = dict(rec)
            merged["doi"] = doi
            merged["_groups"] = {rec.get("query_group", "")} - {""}
            merged["_sources"] = {rec.get("source", "")} - {""}
            merged["_alt_dois"] = set()
            by_key[key] = merged
            if is_valid_doi(doi):
                doi_to_key[doi] = key
            if ty_key:
                ty_to_key[ty_key] = key
        else:
            duplicate_merges += 1
            if is_co_pub:
                co_pub_merges += 1
            existing = by_key[matched_key]
            if is_valid_doi(doi):
                doi_to_key.setdefault(doi, matched_key)
                if not existing.get("doi"):
                    existing["doi"] = doi
                elif doi != existing["doi"]:
                    existing["_alt_dois"].add(doi)
            if ty_key:
                ty_to_key.setdefault(ty_key, matched_key)
            if rec.get("query_group"):
                existing["_groups"].add(rec["query_group"])
            if rec.get("source"):
                existing["_sources"].add(rec["source"])
            if not existing.get("abstract") and rec.get("abstract"):
                existing["abstract"] = rec["abstract"]
            if not existing.get("url") and url:
                existing["url"] = url
            for field in ("oa_is_retracted", "oa_is_pulled", "cited_by_count"):
                if not existing.get(field) and rec.get(field):
                    existing[field] = rec[field]

    deduped: list[dict[str, str]] = []
    for idx, rec in enumerate(by_key.values(), start=1):
        rec_out = {k: v for k, v in rec.items() if not k.startswith("_")}
        rec_out["candidate_id"] = f"C{idx:04d}"
        rec_out["query_groups"] = ";".join(sorted(rec["_groups"]))
        rec_out["sources"] = ";".join(sorted(rec["_sources"]))
        rec_out["alt_dois"] = ";".join(sorted(rec["_alt_dois"]))
        deduped.append(rec_out)

    return deduped, dropped_no_identifier, duplicate_merges, co_pub_merges


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run fixed queries across OpenAlex, Europe PMC, and arXiv."
    )
    parser.add_argument(
        "--config", type=Path, default=CONFIG_DIR / "queries.json",
        help="Path to queries.json",
    )
    parser.add_argument(
        "--groups", nargs="+", default=["Q1", "Q2", "Q3", "Q4"],
        help="Query groups to execute",
    )
    parser.add_argument(
        "--sources", nargs="+", choices=["openalex", "europe_pmc", "arxiv"],
        default=["openalex", "europe_pmc", "arxiv"],
        help="Upstream APIs to query",
    )
    parser.add_argument(
        "--per-source", type=int, default=60,
        help="Max records fetched per source per query group",
    )
    parser.add_argument("--from-date", default="", help="Override window start YYYY-MM-DD")
    parser.add_argument("--to-date", default="", help="Override window end YYYY-MM-DD")
    parser.add_argument(
        "--seeds", type=Path, default=DATA_DIR / "seeds" / "seed_papers.csv",
        help="Local seed registry CSV to merge",
    )
    parser.add_argument(
        "--out-dir", type=Path, default=DATA_DIR / "processed",
        help="Output directory for candidate CSVs and search_log.json",
    )
    parser.add_argument(
        "--mailto", default="",
        help="Contact email for OpenAlex polite pool (recommended)",
    )
    parser.add_argument(
        "--dry-run", action="store_true",
        help="Validate config and print query plan without sending network requests",
    )
    args = parser.parse_args()

    cfg = load_json(args.config)
    from_date = args.from_date or cfg["primary_window"]["from_date"]
    to_date = args.to_date or cfg["primary_window"]["to_date"]
    from_year, to_year = int(from_date[:4]), int(to_date[:4])

    unknown = [g for g in args.groups if g not in cfg["groups"]]
    if unknown:
        raise SystemExit(f"Unknown query groups in --groups: {unknown}")

    if args.dry_run:
        print(f"[DRY-RUN] Config v{cfg['version']} | Window: {from_date} .. {to_date}")
        print(f"[DRY-RUN] Sources: {args.sources} | Limit/source/group: {args.per_source}")
        for g in args.groups:
            gcfg = cfg["groups"][g]
            print(
                f"  - {g}: {gcfg['label']} | openalex include_pulled={gcfg.get('include_pulled', False)}"
            )
        seeds = load_seeds(args.seeds)
        print(f"[DRY-RUN] Seed registry ({args.seeds}): {len(seeds)} rows loaded.")
        return 0

    all_raw: list[dict[str, str]] = []
    run_log: dict[str, Any] = {
        "executed_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "window": {"from_date": from_date, "to_date": to_date},
        "per_source_limit": args.per_source,
        "runs": [],
    }

    for g in args.groups:
        gcfg = cfg["groups"][g]
        include_pulled = bool(gcfg.get("include_pulled", False))
        for src in args.sources:
            pulled_note = f" include_pulled={include_pulled}" if src == "openalex" else ""
            print(f"[FETCH] group={g} source={src}{pulled_note} ...")
            try:
                if src == "openalex":
                    hits, recs = fetch_openalex(
                        gcfg["openalex_search"],
                        from_date=from_date,
                        to_date=to_date,
                        limit=args.per_source,
                        include_pulled=include_pulled,
                        mailto=args.mailto,
                    )
                elif src == "europe_pmc":
                    hits, recs = fetch_europe_pmc(
                        gcfg["europe_pmc_query"],
                        from_date=from_date,
                        to_date=to_date,
                        limit=args.per_source,
                        mailto=args.mailto,
                    )
                else:
                    hits, recs = fetch_arxiv(
                        gcfg["arxiv_query"],
                        from_year=from_year,
                        to_year=to_year,
                        limit=args.per_source,
                        mailto=args.mailto,
                    )
                for r in recs:
                    r["query_group"] = g
                all_raw.extend(recs)
                run_log["runs"].append(
                    {
                        "group": g,
                        "source": src,
                        "include_pulled": include_pulled if src == "openalex" else None,
                        "upstream_total_hits": hits,
                        "fetched": len(recs),
                        "status": "ok",
                    }
                )
            except Exception as exc:
                print(f"  [WARN] Failed group={g} source={src}: {exc}")
                run_log["runs"].append(
                    {
                        "group": g,
                        "source": src,
                        "include_pulled": include_pulled if src == "openalex" else None,
                        "fetched": 0,
                        "status": f"error: {exc}",
                    }
                )

    seeds = load_seeds(args.seeds)
    all_raw.extend(seeds)
    deduped, dropped_no_id, dup_merges, co_pub_merges = deduplicate(all_raw)

    run_log["summary"] = {
        "raw_api_records": len(all_raw) - len(seeds),
        "seed_records_merged": len(seeds),
        "raw_total_before_dedup": len(all_raw),
        "dropped_missing_doi_and_url": dropped_no_id,
        "duplicates_merged": dup_merges,
        "co_publication_merges": co_pub_merges,
        "unique_candidates": len(deduped),
    }

    dedup_fields = [
        "candidate_id", "query_groups", "sources", "first_author", "year",
        "title", "doi", "alt_dois", "url", "authors", "oa_is_retracted",
        "oa_is_pulled", "cited_by_count", "abstract",
    ]
    asreview_fields = [
        "title", "abstract", "doi", "url", "authors", "year",
        "candidate_id", "query_groups", "sources",
    ]

    write_csv_rows(args.out_dir / "candidates_dedup.csv", dedup_fields, deduped)
    write_csv_rows(args.out_dir / "candidates_for_asreview.csv", asreview_fields, deduped)
    save_json(args.out_dir / "search_log.json", run_log)

    print(
        f"[DONE] Unique candidates: {len(deduped)} "
        f"(merged {dup_merges} dups incl. {co_pub_merges} co-pub title merges, "
        f"dropped {dropped_no_id} without DOI/URL)"
    )
    print(f"  -> {args.out_dir / 'candidates_for_asreview.csv'}")
    print(f"  -> {args.out_dir / 'search_log.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
