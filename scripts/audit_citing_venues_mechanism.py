"""Empirical mechanism audit: WHO is citing retracted Bio-AI vs wet-lab Cancer papers?

Tests four concrete hypotheses using OpenAlex citing-work metadata for papers in our
full-year controlled cohort (2016 <= orig_year, ret_year - orig_year >= 2, ret_year <= 2024):
  H1 (Cross-disciplinary blind spot): Are retracted Bio-AI papers cited disproportionately
      by Computer Science / Engineering venues rather than Life Sciences / Medicine?
  H2 (Polluted/retracted echo chamber): Are post-retraction citing papers themselves more
      likely to be retracted/pulled, or concentrated in specific publishers/conferences?
  H3 (Survey/Review propagation vs metascience awareness): What share of post-retraction
      citations come from review/survey articles (spreading flawed methods) vs retraction-
      aware metascience papers?
  H4 (Publisher/Venue-type split): Conference/proceedings & CS journals vs PubMed/biomedical
      journals.

Control comparison:
  - Group A (`ai_core_bio`, non-Hindawi + Hindawi split): strict core bio AI papers with
    substantial post-retraction citations (excludes healthcare IT/IoT/financial fraud).
  - Group B (`cancer_wetlab_control`): strict preclinical cancer papers WITHOUT AI/ML terms
    in the title (pure wet-lab control) with substantial post-retraction citations.
"""

from __future__ import annotations

import csv
import datetime as dt
import json
import random
import re
import statistics
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from typing import Any

from common import DATA_DIR, is_valid_doi, normalize_doi, save_json

RW_CSV = DATA_DIR / "external" / "retraction_watch.csv"
OUT_JSON = DATA_DIR / "processed" / "citing_venues_mechanism.json"
MAILTO = "ai4bio-noise@ustc.edu.cn"
UA = {"User-Agent": f"AI4Bio-Noise-CitingMechanism/1.0 (mailto:{MAILTO})"}

EXCLUDE_TITLE_RE = re.compile(
    r"\b(plant\w*|leaf|leaves|cotton|rice|wheat|maize|corn|soybean|tomato|potato|apple|"
    r"fruit|crop\w*|soil|agricultur\w*|botan\w*|arabidopsis|seedling|photosynthe\w*|"
    r"rhizosphere|coral|fishery|aquaculture|livestock|poultry|dairy|wine|tea|food quality|"
    r"wastewater|sludge|heavy metal|u\(vi\)|nano-fe0|bioremediation|remote sensing|"
    r"traffic|concrete|pavement|battery|solar|wind turbine|stock market)\b",
    re.IGNORECASE,
)

HEALTH_IT_NOISE_RE = re.compile(
    r"\b(internet of things|iot\b|blockchain|cloud computing|edge computing|cybersecurity|"
    r"supply chain|smart city|smart hospital|health care security|healthcare security|"
    r"wireless sensor|5g\b|6g\b|e-health|telemedicine|electronic health record|billing|"
    r"insurance|nurse scheduling|wearable.*security|routing protocol|network intrusion|"
    r"financial fraud|fraud detection|credit card|accounting|payment|hospital management|"
    r"appointment scheduling|business intelligence|marketing)\b",
    re.IGNORECASE,
)

AI_TITLE_RE = re.compile(
    r"\b(deep learning|machine learning|artificial intelligence|neural network|"
    r"graph neural|transformer|large language model|alphafold)\b",
    re.IGNORECASE,
)

CANCER_TITLE_RE = re.compile(
    r"\b(cancer|oncolog\w*|tumor|tumour|carcinoma|leukemia|leukaemia|glioma|"
    r"melanoma|sarcoma|lymphoma|hepatocellular|mirna|microrna|lncrna|circrna|"
    r"xenograft)\b",
    re.IGNORECASE,
)

REVIEW_TITLE_RE = re.compile(
    r"\b(review|survey|overview|systematic review|meta-analysis|state of the art|"
    r"comprehensive analysis|advances in|recent progress|perspective|roadmap)\b",
    re.IGNORECASE,
)

RETRACTION_AWARE_RE = re.compile(
    r"\b(retract\w*|paper mill|papermill|scientific fraud|research misconduct|"
    r"research integrity|image duplication|predatory|questionable research|"
    r"tortured phrase|citation of retracted)\b",
    re.IGNORECASE,
)


def parse_year(raw: str) -> int | None:
    s = (raw or "").strip().split(" ")[0]
    for fmt in ("%m/%d/%Y", "%Y-%m-%d", "%Y/%m/%d"):
        try:
            return dt.datetime.strptime(s, fmt).year
        except ValueError:
            continue
    return None


def fetch_json(url: str) -> dict[str, Any]:
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=30) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception:
            if attempt == 2:
                raise
            time.sleep(1.5 * (attempt + 1))
    return {}


def query_openalex_works_by_doi(dois: list[str]) -> dict[str, dict[str, Any]]:
    found: dict[str, dict[str, Any]] = {}
    unique = sorted({d for d in dois if is_valid_doi(d)})
    for i in range(0, len(unique), 50):
        chunk = unique[i : i + 50]
        params = urllib.parse.urlencode(
            {
                "filter": "doi:" + "|".join(f"https://doi.org/{d}" for d in chunk),
                "per-page": str(len(chunk)),
                "include_pulled": "true",
                "mailto": MAILTO,
                "select": "id,doi,title,publication_year,is_retracted,is_pulled,cited_by_count,counts_by_year,primary_topic",
            }
        )
        data = fetch_json(f"https://api.openalex.org/works?{params}")
        for item in data.get("results", []):
            d = normalize_doi(item.get("doi"))
            if d:
                found[d] = item
        time.sleep(0.18)
    return found


def fetch_post_retraction_citers(openalex_id: str, ret_year: int, max_citers: int = 100) -> list[dict[str, Any]]:
    wid = openalex_id.rstrip("/").split("/")[-1]
    params = urllib.parse.urlencode(
        {
            "filter": f"cites:{wid},publication_year:>{ret_year}",
            "per-page": str(min(max_citers, 200)),
            "include_pulled": "true",
            "mailto": MAILTO,
            "select": "id,doi,title,type,publication_year,is_retracted,is_pulled,primary_topic,primary_location,indexed_in",
        }
    )
    data = fetch_json(f"https://api.openalex.org/works?{params}")
    time.sleep(0.16)
    return data.get("results", [])


def classify_citer_field(work: dict[str, Any]) -> tuple[str, str]:
    pt = work.get("primary_topic") or {}
    domain = ((pt.get("domain") or {}).get("display_name") or "Unknown").strip()
    field = ((pt.get("field") or {}).get("display_name") or "Unknown").strip()
    return domain, field


def classify_bucket(domain: str, field: str) -> str:
    fl = field.lower()
    dl = domain.lower()
    if fl in ("computer science", "engineering", "mathematics", "decision sciences"):
        return "CS_Eng_Math"
    if fl in (
        "medicine",
        "biochemistry, genetics and molecular biology",
        "immunology and microbiology",
        "pharmacology, toxicology and pharmaceutics",
        "neuroscience",
        "health professions",
        "nursing",
        "dentistry",
    ) or dl in ("health sciences", "life sciences"):
        return "Bio_Med_Health"
    if domain == "Unknown" and field == "Unknown":
        return "Unknown"
    return "Other_Fields"


def analyze_citers(targets: list[dict[str, Any]]) -> dict[str, Any]:
    total_citers = 0
    bucket_counts: Counter[str] = Counter()
    field_counts: Counter[str] = Counter()
    domain_counts: Counter[str] = Counter()
    source_type_counts: Counter[str] = Counter()
    venue_counts: Counter[str] = Counter()
    work_type_counts: Counter[str] = Counter()
    citer_retracted = 0
    citer_pulled = 0
    citer_pubmed = 0
    citer_arxiv = 0
    citer_review_type_or_title = 0
    citer_retraction_aware_title = 0

    per_paper_cs_share: list[float] = []
    per_paper_pubmed_share: list[float] = []
    per_paper_details = []

    for rec in targets:
        citers = fetch_post_retraction_citers(rec["oa_id"], rec["ret_year"], max_citers=100)
        if not citers:
            continue
        p_cs = 0
        p_bio = 0
        p_known = 0
        p_pm = 0
        p_ret = 0
        for c in citers:
            total_citers += 1
            dom, fld = classify_citer_field(c)
            bkt = classify_bucket(dom, fld)
            bucket_counts[bkt] += 1
            field_counts[fld] += 1
            domain_counts[dom] += 1
            if bkt != "Unknown":
                p_known += 1
                if bkt == "CS_Eng_Math":
                    p_cs += 1
                elif bkt == "Bio_Med_Health":
                    p_bio += 1

            wtype = (c.get("type") or "unknown").strip()
            work_type_counts[wtype] += 1

            if c.get("is_retracted"):
                citer_retracted += 1
                p_ret += 1
            if c.get("is_pulled"):
                citer_pulled += 1

            indexed = [str(x).lower() for x in (c.get("indexed_in") or [])]
            if "pubmed" in indexed:
                citer_pubmed += 1
                p_pm += 1
            if "arxiv" in indexed:
                citer_arxiv += 1

            pl = c.get("primary_location") or {}
            src = pl.get("source") or {}
            stype = (src.get("type") or "unknown").strip()
            sname = (src.get("display_name") or "Unknown").strip()
            source_type_counts[stype] += 1
            if sname != "Unknown":
                venue_counts[sname] += 1

            ctitle = (c.get("title") or "").strip()
            if wtype == "review" or REVIEW_TITLE_RE.search(ctitle):
                citer_review_type_or_title += 1
            if RETRACTION_AWARE_RE.search(ctitle):
                citer_retraction_aware_title += 1

        if p_known >= 5:
            per_paper_cs_share.append(p_cs / p_known)
        per_paper_pubmed_share.append(p_pm / len(citers))
        per_paper_details.append(
            {
                "doi": rec["doi"],
                "orig_year": rec["orig_year"],
                "ret_year": rec["ret_year"],
                "publisher": rec["publisher"],
                "is_bls": rec["is_bls"],
                "post_cites_window": rec["post_cites"],
                "citers_fetched": len(citers),
                "cs_eng_math_pct": round(p_cs / p_known * 100, 1) if p_known else None,
                "bio_med_pct": round(p_bio / p_known * 100, 1) if p_known else None,
                "pubmed_indexed_pct": round(p_pm / len(citers) * 100, 1),
                "citer_retracted_count": p_ret,
                "title": rec["title"][:95],
            }
        )

    known_total = total_citers - bucket_counts.get("Unknown", 0)
    return {
        "retracted_papers_audited": len(per_paper_details),
        "total_post_retraction_citers_analyzed": total_citers,
        "known_field_citers": known_total,
        "field_bucket_pct_of_known": {
            k: round(bucket_counts.get(k, 0) / known_total * 100, 1) if known_total else 0.0
            for k in ("CS_Eng_Math", "Bio_Med_Health", "Other_Fields")
        },
        "median_per_paper_cs_eng_math_pct": round(statistics.median(per_paper_cs_share) * 100, 1)
        if per_paper_cs_share
        else None,
        "median_per_paper_pubmed_pct": round(statistics.median(per_paper_pubmed_share) * 100, 1)
        if per_paper_pubmed_share
        else None,
        "citer_pubmed_indexed_pct": round(citer_pubmed / total_citers * 100, 1) if total_citers else 0.0,
        "citer_arxiv_indexed_pct": round(citer_arxiv / total_citers * 100, 1) if total_citers else 0.0,
        "citer_themselves_retracted_pct": round(citer_retracted / total_citers * 100, 2) if total_citers else 0.0,
        "citer_themselves_retracted_count": citer_retracted,
        "citer_themselves_pulled_pct": round(citer_pulled / total_citers * 100, 2) if total_citers else 0.0,
        "citer_review_or_survey_pct": round(citer_review_type_or_title / total_citers * 100, 1) if total_citers else 0.0,
        "citer_retraction_aware_title_pct": round(citer_retraction_aware_title / total_citers * 100, 2) if total_citers else 0.0,
        "citer_retraction_aware_title_count": citer_retraction_aware_title,
        "top_fields": field_counts.most_common(8),
        "source_types": source_type_counts.most_common(6),
        "top_citing_venues": venue_counts.most_common(10),
        "per_paper_cs_shares_raw": [round(x, 4) for x in per_paper_cs_share],
        "sample_papers": per_paper_details[:8],
    }


def permutation_p_diff_median(a: list[float], b: list[float], n_perm: int = 10000) -> float | None:
    if not a or not b:
        return None
    rng = random.Random(20261223)
    obs = statistics.median(a) - statistics.median(b)
    pooled = list(a) + list(b)
    na = len(a)
    ge = 0
    for _ in range(n_perm):
        rng.shuffle(pooled)
        if abs((statistics.median(pooled[:na]) - statistics.median(pooled[na:]))) >= abs(obs) - 1e-12:
            ge += 1
    return round((ge + 1) / (n_perm + 1), 5)


def main() -> None:
    rng = random.Random(20261223)
    ai_pool: list[dict[str, Any]] = []
    cancer_wetlab_pool: list[dict[str, Any]] = []

    with RW_CSV.open("r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh):
            if (row.get("RetractionNature") or "").strip() != "Retraction":
                continue
            subj = row.get("Subject") or ""
            is_bls = "(BLS)" in subj
            is_hsc = "(HSC)" in subj
            if not (is_bls or is_hsc):
                continue
            title = (row.get("Title") or "").strip()
            if EXCLUDE_TITLE_RE.search(title):
                continue
            doi = normalize_doi(row.get("OriginalPaperDOI"))
            if not is_valid_doi(doi):
                continue
            ry = parse_year(row.get("RetractionDate", ""))
            oy = parse_year(row.get("OriginalPaperDate", ""))
            if not ry or not oy:
                continue
            # Same strict full-year cohort as v3: lag >= 2, ret_year <= 2024
            if not (2016 <= oy and (ry - oy) >= 2 and ry <= 2024):
                continue

            pub = (row.get("Publisher") or "").strip()
            rec = {
                "doi": doi,
                "orig_year": oy,
                "ret_year": ry,
                "lag": ry - oy,
                "publisher": pub,
                "is_hindawi": "hindawi" in pub.lower(),
                "is_bls": is_bls,
                "title": title,
            }
            is_ai = bool(AI_TITLE_RE.search(title))
            if is_ai and not HEALTH_IT_NOISE_RE.search(title):
                ai_pool.append(rec)
            elif CANCER_TITLE_RE.search(title) and not is_ai:
                cancer_wetlab_pool.append(rec)

    # Sample up to 250 cancer wet-lab + ALL ai_pool (~247) to rank by post-retraction citations cleanly
    ca_sub = cancer_wetlab_pool if len(cancer_wetlab_pool) <= 300 else rng.sample(cancer_wetlab_pool, 300)
    all_candidates = ai_pool + ca_sub
    print(f"Fetching base OpenAlex records for {len(all_candidates)} eligible papers...", flush=True)
    oa_base = query_openalex_works_by_doi([r["doi"] for r in all_candidates])

    def enrich_and_rank(pool: list[dict[str, Any]]) -> list[dict[str, Any]]:
        out = []
        for r in pool:
            oa = oa_base.get(r["doi"])
            if not oa:
                continue
            cby = {int(x["year"]): int(x["cited_by_count"]) for x in (oa.get("counts_by_year") or []) if x.get("year")}
            post_cites = sum(cby.get(y, 0) for y in range(r["ret_year"] + 1, 2027))
            if post_cites >= 5:
                out.append({**r, "oa_id": oa["id"], "post_cites": post_cites})
        out.sort(key=lambda x: x["post_cites"], reverse=True)
        return out

    ai_ranked = enrich_and_rank(ai_pool)
    ca_ranked = enrich_and_rank(ca_sub)

    # Select top 20 non-Hindawi + top 20 Hindawi for Bio-AI; top 25 non-Hindawi wet-lab Cancer control
    ai_non_hindawi = [r for r in ai_ranked if not r["is_hindawi"]][:20]
    ai_hindawi = [r for r in ai_ranked if r["is_hindawi"]][:20]
    ca_wetlab_non_hindawi = [r for r in ca_ranked if not r["is_hindawi"]][:25]

    print(
        f"Auditing post-retraction citers: AI non-Hindawi={len(ai_non_hindawi)}, "
        f"AI Hindawi={len(ai_hindawi)}, Cancer wet-lab non-Hindawi={len(ca_wetlab_non_hindawi)}...",
        flush=True,
    )

    res_ai_nh = analyze_citers(ai_non_hindawi)
    res_ai_h = analyze_citers(ai_hindawi)
    res_ca_nh = analyze_citers(ca_wetlab_non_hindawi)

    # Combined Bio-AI summary (weighted across both)
    ai_all_shares = res_ai_nh["per_paper_cs_shares_raw"] + res_ai_h["per_paper_cs_shares_raw"]
    ca_shares = res_ca_nh["per_paper_cs_shares_raw"]
    p_cs_all = permutation_p_diff_median(ai_all_shares, ca_shares)
    p_cs_nh = permutation_p_diff_median(res_ai_nh["per_paper_cs_shares_raw"], ca_shares)

    # Strip raw arrays before saving clean report JSON
    for d in (res_ai_nh, res_ai_h, res_ca_nh):
        d.pop("per_paper_cs_shares_raw", None)

    out = {
        "audit_date": dt.date.today().isoformat(),
        "cohort_rule": "Full-year lag >= 2 (2016 <= orig_year, ret_year <= 2024), post_cites >= 5; up to 100 post-retraction citers per paper (publication_year > ret_year).",
        "groups": {
            "ai_core_bio_non_hindawi": res_ai_nh,
            "ai_core_bio_hindawi": res_ai_h,
            "cancer_wetlab_non_hindawi_control": res_ca_nh,
        },
        "significance_cs_eng_share_per_paper": {
            "ai_all_vs_cancer_wetlab_p": p_cs_all,
            "ai_non_hindawi_vs_cancer_wetlab_p": p_cs_nh,
        },
    }
    save_json(OUT_JSON, out)

    print("\n=== WHO IS CITING RETRACTED PAPERS AFTER RETRACTION? ===")
    for name, d in out["groups"].items():
        print(
            f"\n[{name}] papers={d['retracted_papers_audited']} | post-retraction citers={d['total_post_retraction_citers_analyzed']}"
        )
        print(
            f"  Field split (% of known): CS/Eng/Math={d['field_bucket_pct_of_known']['CS_Eng_Math']}% | "
            f"Bio/Med/Health={d['field_bucket_pct_of_known']['Bio_Med_Health']}% | "
            f"Other={d['field_bucket_pct_of_known']['Other_Fields']}%"
        )
        print(
            f"  Per-paper median: CS/Eng/Math={d['median_per_paper_cs_eng_math_pct']}% | "
            f"PubMed-indexed citers={d['citer_pubmed_indexed_pct']}% (med {d['median_per_paper_pubmed_pct']}%) | "
            f"arXiv={d['citer_arxiv_indexed_pct']}%"
        )
        print(
            f"  Quality/Propagation: citers themselves retracted={d['citer_themselves_retracted_pct']}% "
            f"({d['citer_themselves_retracted_count']}) | reviews/surveys={d['citer_review_or_survey_pct']}% | "
            f"retraction-aware titles={d['citer_retraction_aware_title_pct']}% ({d['citer_retraction_aware_title_count']})"
        )
        print(f"  Source types: {d['source_types']}")
        print(f"  Top 5 venues: {d['top_citing_venues'][:5]}")
    print(f"\nPermutation p-values (per-paper CS/Eng/Math share): AI-all vs Cancer p={p_cs_all} | AI non-Hindawi vs Cancer p={p_cs_nh}")
    print(f"Saved -> {OUT_JSON}")


if __name__ == "__main__":
    main()
