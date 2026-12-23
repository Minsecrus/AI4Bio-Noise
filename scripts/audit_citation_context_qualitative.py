"""Qualitative in-text citation context audit of post-retraction citations to Bio-AI papers.

Tests HOW active, unretracted post-retraction papers cite retracted Bio-AI papers:
  - Do they cite them critically / warn readers of retraction?
  - Do they cite them passively as background/related work without warning?
  - Or do they substantively endorse / adopt their results, methods, or accuracy numbers
    (e.g., in SOTA comparison tables or baseline evaluations) WITHOUT warning?

Method (100% deterministic XML `<ref>` -> `<xref>` linking, zero guessing):
  1. Takes top post-retraction-cited Bio-AI papers (strict lag >= 2 cohort, 2016 <= orig_year,
     ret_year <= 2024, IoT/financial fraud excluded) from `citing_venues_mechanism.json`.
  2. Queries OpenAlex for their OA post-retraction citing papers (`publication_year > ret_year`,
     `is_oa:true`, excluding retracted citers so we examine ACTIVE literature contamination).
  3. Fetches full JATS XML via Springer Nature OA API (capturing *Scientific Reports* & Springer
     OA journals directly) and NCBI PMC OAI-PMH / Europe PMC fullTextXML (capturing PLOS,
     Frontiers, MDPI, IEEE Access, BMC, Hindawi, etc.).
  4. Locates the exact `<ref id="...">` matching the retracted paper's DOI or distinctive title
     tokens, then extracts EVERY `<p>` paragraph referencing that `rid` via `<xref>`, plus
     any `<table-wrap>` mentioning that `rid` (catching SOTA comparison tables!).
  5. Flags whether ANY retraction/withdrawn/invalid language appears in the citing text, and
     tags table/metric/baseline substantive usage vs background mention for human verification.
"""

from __future__ import annotations

import datetime as dt
import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from typing import Any

from common import DATA_DIR, PROJECT_ROOT, is_valid_doi, load_json, normalize_doi, save_json

MECH_JSON = DATA_DIR / "processed" / "citing_venues_mechanism.json"
OUT_JSON = DATA_DIR / "processed" / "citation_context_qualitative.json"
MAILTO = "ai4bio-noise@ustc.edu.cn"
UA = {"User-Agent": f"AI4Bio-Noise-CitationContext/1.0 (mailto:{MAILTO})"}

RETRACT_CUE_RE = re.compile(
    r"\b(retract\w*|withdraw\w*|invalidat\w*|fabricat\w*|falsif\w*|paper mill|"
    r"misconduct|expression of concern|data integrity concern\w*)\b",
    re.IGNORECASE,
)

REF_RETRACT_LABEL_RE = re.compile(
    r"(retracted\s+article|\[retracted\]|\(retracted\)|\bretracted\b)",
    re.IGNORECASE,
)

SUBSTANTIVE_SENT_RE = re.compile(
    r"(\baccuracy\b|\bauc\b|\bauroc\b|\bf1[- ]?score\b|\bsensitivity\b|\bspecificity\b|"
    r"\bprecision\b|\brecall\b|\b\d{2,3}(\.\d+)?\s*%|\boutperform\w*|\bcompar\w+\s+(?:with|against|to)\b|"
    r"\bsame procedure\b|\bfollowing\b|\bbaseline\b|\bbenchmark\b|\bstate[- ]of[- ]the[- ]art\b|"
    r"\btable\s+\d|\bfig(?:ure)?s?\.\s*\d|\bachiev\w*\s+\d|\byielded\b|\bobtained\b)",
    re.IGNORECASE,
)


def load_env() -> dict[str, str]:
    env: dict[str, str] = {}
    env_path = PROJECT_ROOT / ".env"
    if env_path.exists():
        for line in env_path.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            k, v = line.split("=", 1)
            env[k.strip()] = v.strip().strip('"').strip("'")
    return env


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s or "").strip()


def fetch_json(url: str) -> dict[str, Any]:
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=12) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception:
            if attempt == 2:
                return {}
            time.sleep(0.8 * (attempt + 1))
    return {}


def get_oa_id(doi: str) -> str | None:
    params = urllib.parse.urlencode(
        {"filter": f"doi:https://doi.org/{doi}", "include_pulled": "true", "mailto": MAILTO, "select": "id,doi,title"}
    )
    data = fetch_json(f"https://api.openalex.org/works?{params}")
    results = data.get("results") or []
    return results[0]["id"].rstrip("/").split("/")[-1] if results else None


def get_oa_post_citers(wid: str, ret_year: int) -> list[dict[str, Any]]:
    params = urllib.parse.urlencode(
        {
            "filter": f"cites:{wid},publication_year:>{ret_year},is_oa:true,is_retracted:false",
            "per-page": "40",
            "mailto": MAILTO,
            "select": "id,doi,title,publication_year,primary_location,primary_topic,indexed_in,ids",
        }
    )
    data = fetch_json(f"https://api.openalex.org/works?{params}")
    time.sleep(0.18)
    return data.get("results") or []


def fetch_xml_springer(doi: str, sp_key: str) -> bytes | None:
    if not sp_key or not doi.startswith(("10.1038/", "10.1007/", "10.1186/")):
        return None
    q = urllib.parse.urlencode({"q": f"doi:{doi}", "api_key": sp_key})
    url = f"https://api.springernature.com/openaccess/jats?{q}"
    try:
        raw = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=12).read()
        if b"<body" in raw and b"<ref-list" in raw:
            return raw
    except Exception:
        return None
    return None


def lookup_pmcid(doi: str) -> str | None:
    q = urllib.parse.urlencode({"query": f'DOI:"{doi}"', "format": "json", "resultType": "lite"})
    data = fetch_json(f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?{q}")
    for r in data.get("resultList", {}).get("result", []):
        if r.get("pmcid"):
            return str(r["pmcid"])
    return None


def fetch_xml_pmc(pmcid: str) -> bytes | None:
    num = re.sub(r"^PMC", "", pmcid, flags=re.IGNORECASE)
    for url in (
        f"https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/?verb=GetRecord&identifier=oai:pubmedcentral.nih.gov:{num}&metadataPrefix=pmc",
        f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
    ):
        try:
            raw = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=12).read()
            if b"<body" in raw and b"<ref-list" in raw:
                return raw
        except Exception:
            continue
    return None


def serialize_with_marker(node: ET.Element, rid_set: set[str], marker: str = "<<TARGET_CITE>>") -> str:
    """Serialize XML subtree to plain text (skipping nested tables), inserting marker after matching <xref>."""
    parts: list[str] = []

    def _rec(el: ET.Element) -> None:
        local = el.tag.split("}")[-1]
        if local in ("table-wrap", "table"):
            if el.tail:
                parts.append(el.tail)
            return
        is_target = False
        if local == "xref":
            r = el.attrib.get("rid", "")
            if any(tok in rid_set for tok in r.split()):
                is_target = True
        if el.text:
            parts.append(el.text)
        for ch in el:
            _rec(ch)
        if is_target:
            parts.append(marker)
        if el.tail:
            parts.append(el.tail)

    _rec(node)
    return clean_ws("".join(parts))


def extract_target_sentences(marked_text: str, marker: str = "<<TARGET_CITE>>") -> tuple[str, str]:
    """Return (centered_window_without_marker, citing_sentences_without_marker)."""
    pos = marked_text.find(marker)
    if pos == -1:
        cleaned = marked_text.replace(marker, "")
        return cleaned[:650], cleaned[:350]

    # Split into rough sentences while keeping marker intact
    sents = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(\[])", marked_text)
    hit_sents = [s.replace(marker, "").strip() for s in sents if marker in s]
    citing_sent = " ".join(hit_sents)[:550] if hit_sents else marked_text[max(0, pos - 200) : pos + 250].replace(marker, "")

    start = max(0, pos - 260)
    end = min(len(marked_text), pos + 380)
    window = marked_text[start:end].replace(marker, "").strip()
    if start > 0:
        window = "..." + window
    if end < len(marked_text):
        window = window + "..."
    return window, citing_sent


def extract_citation_contexts(
    xml_bytes: bytes, target_doi: str, target_title: str
) -> dict[str, Any] | None:
    try:
        root = ET.fromstring(xml_bytes)
    except ET.ParseError:
        return None

    tdoi_low = target_doi.lower().strip()
    target_norm = clean_ws(re.sub(r"[^a-z0-9 ]", " ", target_title.lower()))
    # Use a strict long title prefix (>=36 chars) only as fallback when ref omits DOI
    title_prefix = target_norm[:44].strip()

    doi_rids: list[tuple[str, str]] = []
    title_rids: list[tuple[str, str]] = []

    for el in root.iter():
        if el.tag.split("}")[-1] != "ref":
            continue
        rid = el.attrib.get("id") or ""
        if not rid:
            continue
        ref_txt = clean_ws("".join(el.itertext()))
        ref_low = ref_txt.lower()
        ref_norm = clean_ws(re.sub(r"[^a-z0-9 ]", " ", ref_low))

        if tdoi_low and tdoi_low in ref_low:
            doi_rids.append((rid, ref_txt))
        elif len(title_prefix) >= 34 and title_prefix in ref_norm:
            title_rids.append((rid, ref_txt))

    if doi_rids:
        chosen = doi_rids
        match_mode = "exact_doi"
    elif title_rids:
        chosen = title_rids
        match_mode = "exact_title_prefix"
    else:
        return None

    matched_rids = [r for r, _ in chosen]
    matched_ref_text = chosen[0][1][:260]
    ref_prints_retracted_label = any(bool(REF_RETRACT_LABEL_RE.search(txt)) for _, txt in chosen)
    rid_set = set(matched_rids)

    contexts: list[dict[str, Any]] = []
    in_table = False

    def has_target_xref(node: ET.Element) -> bool:
        for sub in node.iter():
            if sub.tag.split("}")[-1] == "xref":
                r = sub.attrib.get("rid", "")
                if any(tok in rid_set for tok in r.split()):
                    return True
        return False

    def get_table_caption(tw: ET.Element) -> str:
        lbl = ""
        cap = ""
        for ch in tw:
            loc = ch.tag.split("}")[-1]
            if loc == "label":
                lbl = clean_ws("".join(ch.itertext()))
            elif loc == "caption":
                cap = clean_ws("".join(ch.itertext()))
        return clean_ws(f"{lbl} {cap}")[:200]

    def walk(node: ET.Element, sec_title: str, tbl_caption: str) -> None:
        nonlocal in_table
        local = node.tag.split("}")[-1]
        cur_sec = sec_title
        cur_cap = tbl_caption

        if local == "sec":
            for child in node:
                if child.tag.split("}")[-1] == "title":
                    t = clean_ws("".join(child.itertext()))
                    if t:
                        cur_sec = t
                    break
        elif local == "table-wrap":
            cur_cap = get_table_caption(node)

        if local == "tr":
            if has_target_xref(node):
                in_table = True
                cells = [clean_ws("".join(c.itertext())) for c in node if c.tag.split("}")[-1] in ("td", "th")]
                row_txt = " | ".join(cells)
                contexts.append(
                    {
                        "section": cur_sec[:80],
                        "in_table": True,
                        "table_caption": cur_cap,
                        "citing_sentence": row_txt[:500],
                        "text": f"[{cur_cap}] ROW: {row_txt}"[:650] if cur_cap else f"ROW: {row_txt}"[:650],
                    }
                )
            return

        if local == "p":
            marked = serialize_with_marker(node, rid_set)
            if "<<TARGET_CITE>>" in marked:
                window, citing_sent = extract_target_sentences(marked)
                if window:
                    contexts.append(
                        {
                            "section": cur_sec[:80],
                            "in_table": False,
                            "table_caption": "",
                            "citing_sentence": citing_sent,
                            "text": window,
                        }
                    )
            # Still recurse into any nested table-wrap/table inside <p> (common in Springer/Nature JATS)
            for child in node:
                if child.tag.split("}")[-1] in ("table-wrap", "table"):
                    walk(child, cur_sec, cur_cap)
            return

        for child in node:
            walk(child, cur_sec, cur_cap)

    for el in root.iter():
        if el.tag.split("}")[-1] == "body":
            walk(el, "Body", "")
            break

    if not contexts:
        return None

    # Check retraction cues on full context windows (catches multi-sentence warnings like Sentence 2)
    # and substantive metric/method cues strictly on citing sentences / table rows.
    windows_joined = " ".join(c["text"] for c in contexts)
    citing_sents_joined = " ".join(c["citing_sentence"] for c in contexts)
    full_body_retract_near = bool(RETRACT_CUE_RE.search(windows_joined))
    substantive_hit = in_table or bool(SUBSTANTIVE_SENT_RE.search(citing_sents_joined))

    if full_body_retract_near:
        category = "retraction_aware_or_critical"
    elif in_table:
        category = "unwarned_comparison_table_or_benchmark"
    elif substantive_hit:
        category = "unwarned_substantive_method_or_metric"
    else:
        category = "unwarned_background_mention"

    return {
        "match_mode": match_mode,
        "matched_rids": matched_rids,
        "matched_ref_text": matched_ref_text,
        "ref_prints_retracted_label": ref_prints_retracted_label,
        "in_table": in_table,
        "retraction_cue_present": full_body_retract_near,
        "category": category,
        "contexts": contexts[:5],
    }


def main() -> None:
    env = load_env()
    sp_key = env.get("SPRINGER_OA_API_KEY", "")
    mech = load_json(MECH_JSON)

    # Pull top retracted Bio-AI papers (both non-Hindawi and Hindawi)
    targets = (
        mech["groups"]["ai_core_bio_non_hindawi"]["sample_papers"][:8]
        + mech["groups"]["ai_core_bio_hindawi"]["sample_papers"][:8]
    )

    records: list[dict[str, Any]] = []
    seen_citer_dois: set[str] = set()
    xml_attempts = 0
    xml_fetched = 0

    for t in targets:
        tdoi = t["doi"]
        wid = get_oa_id(tdoi)
        if not wid:
            continue
        citers = get_oa_post_citers(wid, int(t["ret_year"]))
        # Prioritize Scientific Reports, Springer OA, PLOS, Frontiers, BMC, MDPI, IEEE Access
        def _priority(c: dict[str, Any]) -> tuple[int, int]:
            src = (((c.get("primary_location") or {}).get("source") or {}).get("display_name") or "").lower()
            doi = normalize_doi(c.get("doi")) or ""
            is_sr = 0 if "scientific reports" in src else (1 if doi.startswith(("10.1038/", "10.1007/", "10.1186/")) else 2)
            has_pmc = 0 if (c.get("ids") or {}).get("pmcid") else 1
            return (is_sr, has_pmc)

        citers.sort(key=_priority)
        found_for_target = 0

        for c in citers:
            if found_for_target >= 4 or len(records) >= 36:
                break
            cdoi = normalize_doi(c.get("doi"))
            if not is_valid_doi(cdoi) or cdoi in seen_citer_dois:
                continue
            seen_citer_dois.add(cdoi)

            xml_bytes = None
            xml_source = ""
            xml_attempts += 1

            # 1. Try Springer OA JATS API first for Springer/Nature DOIs (especially Scientific Reports!)
            if cdoi.startswith(("10.1038/", "10.1007/", "10.1186/")):
                xml_bytes = fetch_xml_springer(cdoi, sp_key)
                if xml_bytes:
                    xml_source = "springer_oa_jats"
                time.sleep(0.25)

            # 2. Otherwise / fallback try PMC OAI-PMH / Europe PMC
            if not xml_bytes:
                pmcid = (c.get("ids") or {}).get("pmcid")
                if pmcid:
                    pmcid = pmcid.rstrip("/").split("/")[-1]
                else:
                    pmcid = lookup_pmcid(cdoi)
                if pmcid:
                    xml_bytes = fetch_xml_pmc(pmcid)
                    if xml_bytes:
                        xml_source = f"pmc_jats({pmcid})"
                    time.sleep(0.25)

            if not xml_bytes:
                continue
            xml_fetched += 1

            res = extract_citation_contexts(xml_bytes, tdoi, t["title"])
            if not res:
                continue

            src_name = (((c.get("primary_location") or {}).get("source") or {}).get("display_name") or "Unknown").strip()
            pt = c.get("primary_topic") or {}
            cfield = ((pt.get("field") or {}).get("display_name") or "Unknown").strip()
            indexed = [str(x).lower() for x in (c.get("indexed_in") or [])]

            records.append(
                {
                    "retracted_doi": tdoi,
                    "retracted_title": t["title"],
                    "retracted_publisher": t["publisher"],
                    "retracted_year": t["ret_year"],
                    "citing_doi": cdoi,
                    "citing_year": c.get("publication_year"),
                    "years_after_retraction": int(c.get("publication_year") or 0) - int(t["ret_year"]),
                    "citing_venue": src_name,
                    "citing_field": cfield,
                    "citing_in_pubmed": "pubmed" in indexed,
                    "citing_title": (c.get("title") or "")[:120],
                    "xml_source": xml_source,
                    **res,
                }
            )
            found_for_target += 1
            print(
                f"  [{len(records):2d}] ({res['category']}) +{int(c.get('publication_year') or 0)-int(t['ret_year'])}y | "
                f"{src_name[:32]:32s} | {cdoi} -> {tdoi}",
                flush=True,
            )

    cat_counts = Counter(r["category"] for r in records)
    venue_counts = Counter(r["citing_venue"] for r in records)
    retract_aware = sum(1 for r in records if r["retraction_cue_present"])
    in_table_n = sum(1 for r in records if r["in_table"])
    ref_retract_n = sum(1 for r in records if r.get("ref_prints_retracted_label"))
    ref_retract_unwarned_n = sum(
        1 for r in records if r.get("ref_prints_retracted_label") and not r["retraction_cue_present"]
    )
    substantive_n = sum(
        1 for r in records
        if r["category"] in ("unwarned_comparison_table_or_benchmark", "unwarned_substantive_method_or_metric")
    )

    summary = {
        "audit_date": dt.date.today().isoformat(),
        "retracted_bio_ai_targets_checked": len(targets),
        "oa_citing_xml_attempted": xml_attempts,
        "oa_citing_xml_fetched": xml_fetched,
        "exact_in_text_citations_extracted": len(records),
        "match_mode_counts": dict(Counter(r.get("match_mode", "unknown") for r in records)),
        "category_counts": dict(cat_counts),
        "unwarned_total_count": len(records) - retract_aware,
        "unwarned_total_pct": round((len(records) - retract_aware) / len(records) * 100, 1) if records else 0.0,
        "unwarned_substantive_or_table_count": substantive_n,
        "unwarned_substantive_or_table_pct": round(substantive_n / len(records) * 100, 1) if records else 0.0,
        "in_comparison_table_count": in_table_n,
        "ref_prints_retracted_label_count": ref_retract_n,
        "ref_prints_retracted_label_pct": round(ref_retract_n / len(records) * 100, 1) if records else 0.0,
        "ref_prints_retracted_unwarned_count": ref_retract_unwarned_n,
        "retraction_aware_count": retract_aware,
        "retraction_aware_pct": round(retract_aware / len(records) * 100, 1) if records else 0.0,
        "top_audited_venues": venue_counts.most_common(10),
        "records": records,
    }
    save_json(OUT_JSON, summary)

    print("\n=== VERBATIM IN-TEXT POST-RETRACTION CITATION CONTEXT SUMMARY (STRICT DOI/TITLE) ===")
    print(f"Extracted {len(records)} exact in-text post-retraction citations (from {xml_fetched} OA XMLs):")
    print(f"  Match modes               : {summary['match_mode_counts']}")
    print(f"  Unwarned total            : {summary['unwarned_total_count']}/{len(records)} ({summary['unwarned_total_pct']}%)")
    print(f"  Unwarned substantive/table: {substantive_n}/{len(records)} ({summary['unwarned_substantive_or_table_pct']}%) [in tables: {in_table_n}]")
    print(f"  Ref prints [Retracted]    : {ref_retract_n}/{len(records)} ({summary['ref_prints_retracted_label_pct']}%) [still unwarned: {ref_retract_unwarned_n}]")
    print(f"  Retraction-aware/critical : {retract_aware}/{len(records)} ({summary['retraction_aware_pct']}%)")
    print(f"  Category breakdown        : {dict(cat_counts)}")
    print(f"  Top venues                : {venue_counts.most_common(6)}")
    print(f"Saved -> {OUT_JSON}")


if __name__ == "__main__":
    main()
