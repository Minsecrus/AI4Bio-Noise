"""Shared utilities for the AI4Bio-Noise reproducible review pipeline.

Uses Python standard library only (3.10+).
"""

from __future__ import annotations

import csv
import json
import re
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = PROJECT_ROOT / "config"
DATA_DIR = PROJECT_ROOT / "data"

USER_AGENT = "AI4Bio-Noise-ReviewPipeline/1.0 (USTC Science and Society Seminar)"

_DOI_PREFIX_RE = re.compile(
    r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", re.IGNORECASE
)
_DOI_VALID_RE = re.compile(r"^10\.\d{4,9}/\S+$")
_PREPRINT_DOI_RE = re.compile(
    r"^(10\.1101/|10\.64898/|10\.48550/arxiv|10\.21203/rs\.3|10\.26434/chemrxiv|"
    r"10\.31222/osf\.io|10\.17605/osf\.io|10\.2139/ssrn|10\.20944/preprints)",
    re.IGNORECASE,
)
_NON_PEER_REPO_DOI_RE = re.compile(
    r"^(10\.5281/zenodo\.|10\.17632/|10\.48448/|10\.25781/|10\.6084/m9\.figshare)",
    re.IGNORECASE,
)
_PREPRINT_URL_RE = re.compile(
    r"(biorxiv\.org|medrxiv\.org|arxiv\.org|chemrxiv\.org|researchsquare\.com|"
    r"osf\.io/preprints|ssrn\.com|preprints\.org)",
    re.IGNORECASE,
)


def normalize_doi(raw: str | None) -> str:
    """Normalize a DOI to lowercase without URL/prefix noise.

    Returns an empty string for placeholders like 'NA' or 'TBD_VERIFY'.
    """
    if not raw:
        return ""
    cleaned = raw.strip()
    if cleaned.upper() in {"NA", "N/A", "NONE", "TBD", "TBD_VERIFY", "-"}:
        return ""
    cleaned = _DOI_PREFIX_RE.sub("", cleaned).strip()
    cleaned = cleaned.rstrip(".,;)")
    return cleaned.lower()


def is_valid_doi(doi: str | None) -> bool:
    norm = normalize_doi(doi)
    return bool(norm and _DOI_VALID_RE.match(norm))


def is_valid_url(url: str | None) -> bool:
    if not url:
        return False
    u = url.strip().lower()
    return u.startswith("http://") or u.startswith("https://")


def looks_like_preprint(doi: str | None, url: str | None) -> bool:
    """Return True if DOI is a preprint server DOI, or (when no journal DOI exists) URL is a preprint host."""
    norm = normalize_doi(doi)
    if norm:
        return bool(_PREPRINT_DOI_RE.match(norm))
    return bool(_PREPRINT_URL_RE.search(url or ""))


def looks_like_non_peer_repository(doi: str | None, url: str | None) -> bool:
    """Return True for non-peer-reviewed archival deposits (Zenodo, Mendeley Data, congress posters, theses)."""
    norm = normalize_doi(doi)
    if norm and _NON_PEER_REPO_DOI_RE.match(norm):
        return True
    u = (url or "").lower()
    return any(tok in u for tok in ("zenodo.org", "ecommons.", "orca.cardiff.ac.uk", "figshare.com"))


def normalize_title(title: str | None) -> str:
    if not title:
        return ""
    return re.sub(r"[^a-z0-9\u4e00-\u9fff]+", "", title.lower())


def split_tags(raw: str | None) -> list[str]:
    if not raw:
        return []
    parts = re.split(r"[;|,]", raw)
    return [p.strip() for p in parts if p.strip()]


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def save_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2)


def read_csv_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = list(reader.fieldnames or [])
        rows: list[dict[str, str]] = []
        for line_no, row in enumerate(reader, start=2):
            if None in row:
                raise ValueError(
                    f"CSV column overflow in {path} line {line_no} "
                    f"(likely unquoted comma): extra={row[None]!r}"
                )
            rows.append({k: (v or "").strip() for k, v in row.items()})
    return fieldnames, rows


def write_csv_rows(
    path: Path, fieldnames: list[str], rows: list[dict[str, Any]]
) -> None:
    """Write UTF-8 with BOM so Chinese characters open cleanly in Windows Excel."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def reconstruct_openalex_abstract(inv_idx: dict[str, list[int]] | None) -> str:
    """Rebuild plain-text abstract from OpenAlex abstract_inverted_index."""
    if not inv_idx or not isinstance(inv_idx, dict):
        return ""
    positions: dict[int, str] = {}
    for word, idxs in inv_idx.items():
        for idx in idxs:
            positions[idx] = word
    if not positions:
        return ""
    return " ".join(positions[i] for i in sorted(positions))


def http_get_text(
    url: str,
    *,
    mailto: str = "",
    timeout: int = 30,
    retries: int = 3,
    backoff_sec: float = 1.5,
) -> str:
    ua = f"{USER_AGENT} (mailto:{mailto})" if mailto else USER_AGENT
    req = urllib.request.Request(url, headers={"User-Agent": ua})
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except urllib.error.HTTPError as exc:
            last_err = exc
            if exc.code in (429, 500, 502, 503, 504) and attempt + 1 < retries:
                time.sleep(backoff_sec * (2**attempt))
                continue
            raise
        except urllib.error.URLError as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(backoff_sec * (2**attempt))
                continue
            raise
    raise RuntimeError(f"GET failed for {url}: {last_err}")


def http_get_json(
    url: str,
    *,
    mailto: str = "",
    timeout: int = 30,
    retries: int = 3,
) -> Any:
    return json.loads(http_get_text(url, mailto=mailto, timeout=timeout, retries=retries))
