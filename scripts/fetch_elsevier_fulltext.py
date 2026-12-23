"""Fetch full-text XML & readable text for Elsevier/Cell DOIs via official TDM API.

Uses Elsevier's sanctioned ScienceDirect Article Retrieval API:
  GET https://api.elsevier.com/content/article/doi/{doi}
  Header: X-ELS-APIKey: <ELSEVIER_API_KEY>

Reads ELSEVIER_API_KEY (and optional ELSEVIER_INSTTOKEN) from environment or local `.env`.
Python standard library only (3.10+). Single-threaded with polite delay.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

from common import DATA_DIR, PROJECT_ROOT, normalize_doi, read_csv_rows, save_json

API_BASE = "https://api.elsevier.com/content/article/doi/"


def load_dotenv(env_path: Path) -> dict[str, str]:
    vals: dict[str, str] = {}
    if not env_path.exists():
        return vals
    for line in env_path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        vals[k.strip()] = v.strip().strip('"').strip("'")
    return vals


def xml_to_plain_text(xml_bytes: bytes) -> tuple[str, int, bool, int]:
    """Extract clean readable text strictly distinguishing <ja:body> from front-matter."""
    root = ET.fromstring(xml_bytes)
    body = next((e for e in root.iter() if e.tag.endswith("}body")), None)
    has_body = body is not None

    lines: list[str] = []
    body_paras = 0
    body_chars = 0
    target = body if body is not None else root
    for elem in target.iter():
        tag = elem.tag.split("}")[-1].lower()
        if tag in {"title", "section-title"}:
            txt = " ".join("".join(elem.itertext()).split())
            if txt:
                lines.append(f"\n## {txt}\n")
        elif tag in {"para", "simple-para"}:
            txt = " ".join("".join(elem.itertext()).split())
            if txt:
                if has_body:
                    body_paras += 1
                    body_chars += len(txt)
                lines.append(txt)
    return "\n\n".join(lines).strip(), body_paras, has_body, body_chars


def fetch_article(
    doi: str,
    api_key: str,
    *,
    insttoken: str = "",
    view: str = "FULL",
    timeout: int = 35,
) -> tuple[bool, bytes | str, dict[str, str]]:
    norm = normalize_doi(doi)
    url = f"{API_BASE}{urllib.parse.quote(norm, safe='/')}?view={view}"
    ua = "AI4Bio-Noise-ReviewPipeline/1.0 (USTC Seminar TDM)"

    # Prefer Windows built-in curl.exe (Schannel TLS avoids OpenSSL EOF issues on local relays)
    curl_bin = shutil.which("curl.exe") or shutil.which("curl")
    if curl_bin:
        cmd = [
            curl_bin, "-sS", "--max-time", str(timeout),
            "-w", "\n__HTTP_CODE__:%{http_code}",
            "-H", f"X-ELS-APIKey: {api_key}",
            "-H", "Accept: text/xml",
            "-H", f"User-Agent: {ua}",
        ]
        if insttoken:
            cmd.extend(["-H", f"X-ELS-Insttoken: {insttoken}"])
        cmd.append(url)
        res = subprocess.run(cmd, capture_output=True)
        if res.returncode != 0:
            err = res.stderr.decode("utf-8", "replace").strip()
            return False, f"curl rc={res.returncode}: {err}", {}
        raw = res.stdout
        marker = b"\n__HTTP_CODE__:"
        idx = raw.rfind(marker)
        if idx == -1:
            return False, "Unexpected curl output", {}
        body = raw[:idx]
        code = raw[idx + len(marker) :].decode("ascii", "ignore").strip()
        meta = {"status_code": code, "x_els_status": "OK" if code == "200" else code}
        if code == "200":
            return True, body, meta
        return False, f"HTTP {code}: {body.decode('utf-8', 'replace')[:300]}", meta

    headers = {"X-ELS-APIKey": api_key, "Accept": "text/xml", "User-Agent": ua}
    if insttoken:
        headers["X-ELS-Insttoken"] = insttoken
    req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            meta = {
                "status_code": str(resp.status),
                "x_els_status": resp.headers.get("X-ELS-Status", ""),
                "rate_remaining": resp.headers.get("X-RateLimit-Remaining", ""),
            }
            return True, resp.read(), meta
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")[:300]
        return False, f"HTTP {exc.code}: {body}", {
            "status_code": str(exc.code),
            "x_els_status": exc.headers.get("X-ELS-Status", "") if exc.headers else "",
        }
    except Exception as exc:
        return False, str(exc), {}


def safe_slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fetch Elsevier/Cell full-text XML+TXT via official ScienceDirect API."
    )
    parser.add_argument("--dois", nargs="*", default=[], help="Explicit DOI(s) to fetch")
    parser.add_argument(
        "--from-manifest",
        type=Path,
        default=None,
        help="Optional CSV (e.g. candidates_oa_manifest.csv) to auto-extract 10.1016/ DOIs",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=DATA_DIR / "raw" / "elsevier_fulltext",
        help="Output folder for XML and extracted TXT files",
    )
    parser.add_argument("--delay", type=float, default=2.0, help="Seconds between API requests")
    args = parser.parse_args()

    dotenv = load_dotenv(PROJECT_ROOT / ".env")
    api_key = os.environ.get("ELSEVIER_API_KEY") or dotenv.get("ELSEVIER_API_KEY", "")
    insttoken = os.environ.get("ELSEVIER_INSTTOKEN") or dotenv.get("ELSEVIER_INSTTOKEN", "")
    if not api_key:
        raise SystemExit("Missing ELSEVIER_API_KEY in environment or .env")

    jobs: list[tuple[str, str]] = []
    for d in args.dois:
        norm = normalize_doi(d)
        if norm:
            jobs.append((safe_slug(norm), norm))

    if args.from_manifest and args.from_manifest.exists():
        _, rows = read_csv_rows(args.from_manifest)
        seen = {d for _, d in jobs}
        for r in rows:
            d = normalize_doi(r.get("doi"))
            if d.startswith("10.1016/") and d not in seen:
                seen.add(d)
                cid = r.get("candidate_id") or r.get("seed_id") or safe_slug(d)
                jobs.append((f"{cid}_{safe_slug(d)}", d))

    if not jobs:
        raise SystemExit("No Elsevier DOIs specified. Pass --dois or --from-manifest.")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    log_records = []

    for idx, (prefix, doi) in enumerate(jobs, start=1):
        xml_path = args.out_dir / f"{prefix}.xml"
        txt_path = args.out_dir / f"{prefix}.txt"
        ok, payload, meta = fetch_article(doi, api_key, insttoken=insttoken)
        if ok and isinstance(payload, bytes):
            xml_path.write_bytes(payload)
            plain, body_paras, has_body, body_chars = xml_to_plain_text(payload)
            txt_path.write_text(plain, encoding="utf-8")
            scope = "FULL_TEXT" if (has_body and body_chars >= 1500) else "NO_BODY_OR_ABSTRACT_ONLY"
            print(
                f"[{idx}/{len(jobs)}] OK ({scope}, body={has_body}, paras={body_paras}, "
                f"body_chars={body_chars}, xml={len(payload)}B) {doi} | {meta.get('x_els_status', '')}",
                flush=True,
            )
            log_records.append(
                {
                    "doi": doi,
                    "status": "ok",
                    "scope": scope,
                    "has_body": has_body,
                    "body_paragraphs": body_paras,
                    "body_chars": body_chars,
                    "xml_bytes": len(payload),
                    "txt_chars": len(plain),
                    "xml_file": str(xml_path),
                    "txt_file": str(txt_path),
                    **meta,
                }
            )
        else:
            print(f"[{idx}/{len(jobs)}] FAIL {doi} -> {payload}")
            log_records.append({"doi": doi, "status": "fail", "error": str(payload), **meta})
        if idx < len(jobs):
            time.sleep(args.delay)

    log_path = DATA_DIR / "processed" / "elsevier_fetch_log.json"
    save_json(log_path, {"total": len(jobs), "records": log_records})
    print(f"[DONE] Log saved -> {log_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
