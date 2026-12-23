"""Polite, resumable batch downloader for openly accessible candidate PDFs.

Reads `data/processed/candidates_oa_manifest.csv` and downloads:
  - Direct OA PDFs (`T1_direct_script_oa`, `T1b_other_oa_pdf_try_script`)
  - PMC Open Access Subset articles (`T2_pmc_oa_official_api`) via NCBI's official
    PMC OA Web Service (`oa.fcgi` -> official HTTPS FTP mirror PDF or .tar.gz PDF)

Strict safeguards:
  - Python standard library only (3.10+).
  - Per-host rate limiting (polite concurrency across distinct hosts only).
  - Verifies `%PDF-` magic header before saving (never writes HTML error pages as PDF).
  - Never attempts to bypass 403/anti-bot/paywall responses; logs them cleanly.
  - Resumable: automatically skips already-downloaded valid PDFs.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import io
import re
import tarfile
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from typing import Any

from common import DATA_DIR, read_csv_rows, save_json

USER_AGENT = "AI4Bio-Noise-ReviewPipeline/1.0 (USTC Science and Society Seminar)"
PMC_ID_RE = re.compile(r"PMC(\d+)", re.IGNORECASE)
PMC_OAI_API = "https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/"
PMC_BIOC_API = "https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_json"

DEFAULT_TIERS = [
    "T1_direct_script_oa",
    "T1b_other_oa_pdf_try_script",
    "T2_pmc_oa_official_api",
]

HOST_DELAY_OVERRIDES = {
    "arxiv.org": 2.0,
    "export.arxiv.org": 2.0,
    "www.biorxiv.org": 4.5,
    "biorxiv.org": 4.5,
    "www.medrxiv.org": 4.5,
    "medrxiv.org": 4.5,
    "www.mdpi.com": 2.0,
    "mdpi.com": 2.0,
    "www.frontiersin.org": 2.0,
    "frontiersin.org": 2.0,
    "pmc.ncbi.nlm.nih.gov": 0.6,
    "www.ncbi.nlm.nih.gov": 0.6,
}


class HostRateLimiter:
    """Enforce minimum delay between requests to the same hostname."""

    def __init__(self, default_delay: float = 1.2) -> None:
        self.default_delay = default_delay
        self._meta_lock = threading.Lock()
        self._host_locks: dict[str, threading.Lock] = {}
        self._last_ts: dict[str, float] = {}

    def wait(self, url: str) -> None:
        host = (urllib.parse.urlparse(url).hostname or "").lower()
        with self._meta_lock:
            lock = self._host_locks.setdefault(host, threading.Lock())
        delay = HOST_DELAY_OVERRIDES.get(host, self.default_delay)
        with lock:
            now = time.monotonic()
            prev = self._last_ts.get(host, 0.0)
            gap = delay - (now - prev)
            if gap > 0:
                time.sleep(gap)
            self._last_ts[host] = time.monotonic()


def fetch_bytes(
    url: str, limiter: HostRateLimiter, *, timeout: int = 35, mailto: str = ""
) -> tuple[bytes, str]:
    limiter.wait(url)
    ua = f"{USER_AGENT} (mailto:{mailto})" if mailto else USER_AGENT
    req = urllib.request.Request(url, headers={"User-Agent": ua, "Accept": "*/*"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        ctype = resp.headers.get("Content-Type", "")
        return resp.read(), ctype


def jats_xml_to_text(xml_bytes: bytes) -> tuple[str, int]:
    """Extract clean readable headings and paragraphs from PMC OAI-PMH JATS XML."""
    root = ET.fromstring(xml_bytes)
    lines: list[str] = []
    para_count = 0
    for elem in root.iter():
        tag = elem.tag.split("}")[-1].lower()
        if tag in {"article-title", "title"}:
            txt = " ".join("".join(elem.itertext()).split())
            if txt:
                lines.append(f"\n## {txt}\n")
        elif tag == "p":
            txt = " ".join("".join(elem.itertext()).split())
            if txt:
                para_count += 1
                lines.append(txt)
    return "\n\n".join(lines).strip(), para_count


def download_via_pmc_oai_api(
    pmc_num: str, pmc_dir: Path, stem: str, limiter: HostRateLimiter, *, timeout: int, mailto: str
) -> tuple[str, str, str]:
    """Fetch full JATS XML + readable text via NCBI's 2026 PMC OAI-PMH v1 API."""
    xml_dest = pmc_dir / f"{stem}_PMC{pmc_num}.xml"
    txt_dest = pmc_dir / f"{stem}_PMC{pmc_num}.txt"
    if txt_dest.exists() and txt_dest.stat().st_size > 1500:
        return "skipped_pmc_exists", f"{txt_dest.stat().st_size} bytes", str(txt_dest)

    api_url = (
        f"{PMC_OAI_API}?verb=GetRecord&identifier=oai:pubmedcentral.nih.gov:{pmc_num}"
        "&metadataPrefix=pmc"
    )
    xml_bytes, _ = fetch_bytes(api_url, limiter, timeout=timeout, mailto=mailto)
    if b"<error " in xml_bytes or b"cannotDisseminateFormat" in xml_bytes:
        # Fallback to BioC JSON open-access API
        bioc_url = f"{PMC_BIOC_API}/PMC{pmc_num}/unicode"
        try:
            bioc_bytes, _ = fetch_bytes(bioc_url, limiter, timeout=timeout, mailto=mailto)
            if bioc_bytes.lstrip().startswith(b"{") or bioc_bytes.lstrip().startswith(b"["):
                json_dest = pmc_dir / f"{stem}_PMC{pmc_num}_bioc.json"
                json_dest.write_bytes(bioc_bytes)
                return "downloaded_pmc_bioc", f"{len(bioc_bytes)} bytes <- BioC", str(json_dest)
        except Exception:
            pass
        return "pmc_restricted_oai", "Article not available for OAI full-text dissemination", ""

    plain, n_para = jats_xml_to_text(xml_bytes)
    if n_para < 3:
        return "pmc_metadata_only", f"Only {n_para} paragraphs in OAI record", ""

    pmc_dir.mkdir(parents=True, exist_ok=True)
    xml_dest.write_bytes(xml_bytes)
    txt_dest.write_text(plain, encoding="utf-8")
    return "downloaded_pmc_fulltext", f"{len(xml_bytes)}B XML / {n_para} paras", str(txt_dest)


def process_one(
    row: dict[str, str],
    out_dir: Path,
    pmc_dir: Path,
    limiter: HostRateLimiter,
    *,
    timeout: int,
    mailto: str,
) -> dict[str, Any]:
    cid = row.get("candidate_id") or "UNKNOWN"
    year = re.sub(r"[^0-9]", "", row.get("year") or "") or "NA"
    tier = row.get("download_tier") or ""
    pdf_url = row.get("best_script_pdf_url") or ""
    landing_url = row.get("landing_url") or ""
    stem = f"{cid}_{year}"
    dest = out_dir / f"{stem}.pdf"

    base_rec: dict[str, Any] = {
        "candidate_id": cid,
        "doi": row.get("doi", ""),
        "tier": tier,
        "pdf_host": row.get("pdf_host", ""),
        "target_url": pdf_url,
        "file": str(dest),
    }

    if tier != "T2_pmc_oa_official_api" and dest.exists() and dest.stat().st_size > 1000:
        try:
            if dest.read_bytes()[:5].startswith(b"%PDF-"):
                base_rec.update({"status": "skipped_exists", "detail": f"{dest.stat().st_size} bytes"})
                return base_rec
        except OSError:
            pass

    try:
        if tier == "T2_pmc_oa_official_api":
            m = PMC_ID_RE.search(f"{pdf_url} {landing_url}")
            if not m:
                base_rec.update({"status": "pmc_id_missing", "detail": pdf_url})
                return base_rec
            status, detail, out_file = download_via_pmc_oai_api(
                m.group(1), pmc_dir, stem, limiter, timeout=timeout, mailto=mailto
            )
            base_rec.update({"status": status, "detail": detail, "file": out_file})
            return base_rec

        if not pdf_url:
            base_rec.update({"status": "no_url", "detail": ""})
            return base_rec

        raw, ctype = fetch_bytes(pdf_url, limiter, timeout=timeout, mailto=mailto)
        if raw[:5].startswith(b"%PDF-"):
            dest.write_bytes(raw)
            base_rec.update({"status": "downloaded", "detail": f"{len(raw)} bytes ({ctype})"})
            return base_rec
        base_rec.update(
            {"status": "not_pdf", "detail": f"Content-Type={ctype} size={len(raw)}"}
        )
        return base_rec

    except urllib.error.HTTPError as exc:
        base_rec.update({"status": f"http_{exc.code}", "detail": str(exc)})
        return base_rec
    except Exception as exc:
        base_rec.update({"status": "error", "detail": str(exc)})
        return base_rec


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Batch-download OA candidate PDFs cleanly with per-host rate limits."
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=DATA_DIR / "processed" / "candidates_oa_manifest.csv",
        help="Path to candidates_oa_manifest.csv",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=DATA_DIR / "raw" / "candidate_pdfs",
        help="Output folder for downloaded candidate PDFs",
    )
    parser.add_argument(
        "--pmc-dir",
        type=Path,
        default=DATA_DIR / "raw" / "candidate_pmc_fulltext",
        help="Output folder for PMC OAI-PMH full-text XML & TXT files",
    )
    parser.add_argument(
        "--log-json",
        type=Path,
        default=DATA_DIR / "processed" / "candidate_pdf_download_log.json",
        help="Output JSON download log",
    )
    parser.add_argument(
        "--tiers",
        nargs="+",
        default=DEFAULT_TIERS,
        help="Download tiers from candidates_oa_manifest.csv to include",
    )
    parser.add_argument("--workers", type=int, default=4, help="Concurrent worker threads")
    parser.add_argument("--delay", type=float, default=1.2, help="Min seconds between hits to same host")
    parser.add_argument("--timeout", type=int, default=35, help="Per-request timeout seconds")
    parser.add_argument("--limit", type=int, default=0, help="Optional max items to process (0 = all)")
    parser.add_argument("--mailto", default="", help="Optional contact email in User-Agent")
    args = parser.parse_args()

    _, rows = read_csv_rows(args.manifest)
    tier_set = set(args.tiers)
    targets = [r for r in rows if r.get("download_tier") in tier_set]
    if args.limit > 0:
        targets = targets[: args.limit]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.pmc_dir.mkdir(parents=True, exist_ok=True)
    limiter = HostRateLimiter(default_delay=args.delay)

    print(
        f"[START] Targets={len(targets)} (tiers={args.tiers}) | "
        f"workers={args.workers} | out={args.out_dir}"
    )

    results: list[dict[str, Any]] = []
    counts: Counter[str] = Counter()
    started = dt.datetime.now(dt.timezone.utc).isoformat()

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = [
            pool.submit(
                process_one, row, args.out_dir, args.pmc_dir, limiter, timeout=args.timeout, mailto=args.mailto
            )
            for row in targets
        ]
        for idx, fut in enumerate(concurrent.futures.as_completed(futs), start=1):
            rec = fut.result()
            results.append(rec)
            counts[rec["status"]] += 1
            if idx % 25 == 0 or idx == len(targets):
                ok_total = (
                    counts["downloaded"]
                    + counts["downloaded_pmc_fulltext"]
                    + counts["downloaded_pmc_bioc"]
                    + counts["skipped_exists"]
                    + counts["skipped_pmc_exists"]
                )
                print(
                    f"  [PROGRESS] {idx}/{len(targets)} | PDFs ready={ok_total} | "
                    f"top_statuses={counts.most_common(5)}",
                    flush=True,
                )
                save_json(
                    args.log_json,
                    {
                        "started_at_utc": started,
                        "updated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
                        "total_targets": len(targets),
                        "processed": idx,
                        "status_counts": dict(counts),
                        "records": sorted(results, key=lambda r: r["candidate_id"]),
                    },
                )

    print(f"[DONE] Final status breakdown: {dict(counts)}")
    print(f"  -> {args.log_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
