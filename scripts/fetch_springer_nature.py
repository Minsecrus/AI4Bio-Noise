"""Fetch Springer Nature / Nature Portfolio OA full-text XML & metadata via official APIs.

Endpoints (Python standard library only):
  - Open Access API (full JATS XML): https://api.springernature.com/openaccess/jats
  - Meta v2 API (structured JSON):   https://api.springernature.com/meta/v2/json

Reads SPRINGER_OA_API_KEY / SPRINGER_META_API_KEY from environment or local `.env`.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

from common import DATA_DIR, PROJECT_ROOT, normalize_doi, read_csv_rows, save_json

OA_JATS_URL = "https://api.springernature.com/openaccess/jats"
META_JSON_URL = "https://api.springernature.com/meta/v2/json"
SPRINGER_PREFIXES = ("10.1038/", "10.1007/", "10.1186/", "10.1057/", "10.1365/")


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


def jats_to_text(xml_bytes: bytes) -> tuple[str, int]:
    root = ET.fromstring(xml_bytes)
    lines: list[str] = []
    paras = 0
    for elem in root.iter():
        tag = elem.tag.split("}")[-1].lower()
        if tag in {"article-title", "title"}:
            txt = " ".join("".join(elem.itertext()).split())
            if txt:
                lines.append(f"\n## {txt}\n")
        elif tag == "p":
            txt = " ".join("".join(elem.itertext()).split())
            if txt:
                paras += 1
                lines.append(txt)
    return "\n\n".join(lines).strip(), paras


def safe_slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_")


def fetch_oa_jats(doi: str, api_key: str, timeout: int = 35) -> tuple[bool, bytes | str]:
    params = urllib.parse.urlencode({"q": f"doi:{doi}", "p": "1", "api_key": api_key})
    req = urllib.request.Request(
        f"{OA_JATS_URL}?{params}",
        headers={"User-Agent": "AI4Bio-Noise-ReviewPipeline/1.0 (USTC Seminar)"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return True, resp.read()
    except urllib.error.HTTPError as exc:
        return False, f"HTTP {exc.code}: {exc.read().decode('utf-8', 'ignore')[:200]}"
    except Exception as exc:
        return False, str(exc)


def fetch_meta_json(doi: str, api_key: str, timeout: int = 25) -> tuple[bool, dict | str]:
    params = urllib.parse.urlencode({"q": f"doi:{doi}", "p": "1", "api_key": api_key})
    req = urllib.request.Request(
        f"{META_JSON_URL}?{params}",
        headers={"User-Agent": "AI4Bio-Noise-ReviewPipeline/1.0 (USTC Seminar)"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return True, json.loads(resp.read().decode("utf-8", "replace"))
    except urllib.error.HTTPError as exc:
        return False, f"HTTP {exc.code}: {exc.read().decode('utf-8', 'ignore')[:200]}"
    except Exception as exc:
        return False, str(exc)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fetch Springer Nature OA full-text XML & Meta API records."
    )
    parser.add_argument("--dois", nargs="*", default=[], help="Explicit DOI(s) to fetch")
    parser.add_argument(
        "--from-manifest",
        type=Path,
        default=None,
        help="Optional CSV to auto-select Springer/Nature DOIs (10.1038/, 10.1007/, 10.1186/)",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=DATA_DIR / "raw" / "springer_fulltext",
        help="Output folder for JATS XML, extracted TXT, and meta JSON",
    )
    parser.add_argument("--delay", type=float, default=1.2, help="Delay seconds between requests")
    args = parser.parse_args()

    dotenv = load_dotenv(PROJECT_ROOT / ".env")
    oa_key = os.environ.get("SPRINGER_OA_API_KEY") or dotenv.get("SPRINGER_OA_API_KEY", "")
    meta_key = os.environ.get("SPRINGER_META_API_KEY") or dotenv.get("SPRINGER_META_API_KEY", "")
    if not oa_key and not meta_key:
        raise SystemExit("Missing SPRINGER_OA_API_KEY / SPRINGER_META_API_KEY in env or .env")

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
            if d.startswith(SPRINGER_PREFIXES) and d not in seen:
                seen.add(d)
                cid = r.get("candidate_id") or r.get("seed_id") or safe_slug(d)
                jobs.append((f"{cid}_{safe_slug(d)}", d))

    if not jobs:
        raise SystemExit("No Springer/Nature DOIs found. Pass --dois or --from-manifest.")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    records = []

    for idx, (prefix, doi) in enumerate(jobs, start=1):
        rec = {"doi": doi, "oa_status": "not_tried", "meta_status": "not_tried"}
        if oa_key:
            ok, payload = fetch_oa_jats(doi, oa_key)
            if ok and isinstance(payload, bytes):
                plain, n_para = jats_to_text(payload)
                if n_para >= 5:
                    xml_path = args.out_dir / f"{prefix}.xml"
                    txt_path = args.out_dir / f"{prefix}.txt"
                    xml_path.write_bytes(payload)
                    txt_path.write_text(plain, encoding="utf-8")
                    rec.update(
                        {
                            "oa_status": "fulltext_ok",
                            "paragraphs": n_para,
                            "xml_file": str(xml_path),
                            "txt_file": str(txt_path),
                        }
                    )
                    print(f"[{idx}/{len(jobs)}] OA FULLTEXT ({n_para} paras) {doi}", flush=True)
                else:
                    rec["oa_status"] = f"not_in_oa_api (paras={n_para})"
                    print(f"[{idx}/{len(jobs)}] OA MISS ({n_para} paras) {doi}", flush=True)
            else:
                rec["oa_status"] = f"error: {payload}"
                print(f"[{idx}/{len(jobs)}] OA ERR {doi}: {payload}", flush=True)

        if rec["oa_status"] != "fulltext_ok" and meta_key:
            ok_m, m_payload = fetch_meta_json(doi, meta_key)
            if ok_m and isinstance(m_payload, dict):
                hits = m_payload.get("records") or []
                if hits:
                    meta_path = args.out_dir / f"{prefix}_meta.json"
                    meta_path.write_text(
                        json.dumps(hits[0], ensure_ascii=False, indent=2), encoding="utf-8"
                    )
                    rec.update({"meta_status": "meta_ok", "meta_file": str(meta_path)})
                    print(
                        f"    -> META OK: {hits[0].get('publicationName', '')} | "
                        f"openaccess={hits[0].get('openaccess', '')}",
                        flush=True,
                    )
                else:
                    rec["meta_status"] = "meta_empty"
            else:
                rec["meta_status"] = f"error: {m_payload}"

        records.append(rec)
        if idx < len(jobs):
            time.sleep(args.delay)

    log_path = DATA_DIR / "processed" / "springer_fetch_log.json"
    save_json(log_path, {"total": len(jobs), "records": records})
    print(f"[DONE] Saved log -> {log_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
