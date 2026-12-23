"""Rigorous, confounder-controlled empirical audit of Crossref Retraction Watch + OpenAlex.

v2 improvements (addressing lag-length and subfield-leakage confounders):
  1. Strict title-level biomedical subfield filters (excludes plants, crops, environmental
     microbiology, and broad `Subject=Biophysics` leakage).
  2. Untruncated cohort (`2016 <= orig_year < ret_year <= 2024`) matching OpenAlex's
     complete 2016-2026 `counts_by_year` window, excluding the mixed retraction year itself.
  3. Lag-controlled annual citation rate before vs after retraction:
       pre_rate  = cites(orig_year .. ret_year - 1) / (ret_year - orig_year)
       post_rate = cites(ret_year + 1 .. 2026)      / (2026 - ret_year)
       Citation Decay Ratio = post_rate / pre_rate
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
from pathlib import Path
from typing import Any

from common import DATA_DIR, is_valid_doi, normalize_doi, save_json

RW_CSV = DATA_DIR / "external" / "retraction_watch.csv"
OUT_JSON = DATA_DIR / "processed" / "ghost_citations_and_sync_gap_v2.json"
MAILTO = "ai4bio-noise@ustc.edu.cn"
UA = {"User-Agent": f"AI4Bio-Noise-EmpiricalAudit/2.0 (mailto:{MAILTO})"}

# Strict exclusions for non-biomedical / plant / agricultural / environmental spillover
EXCLUDE_TITLE_RE = re.compile(
    r"\b(plant\w*|leaf|leaves|cotton|rice|wheat|maize|corn|soybean|tomato|potato|apple|"
    r"fruit|crop\w*|soil|agricultur\w*|botan\w*|arabidopsis|seedling|photosynthe\w*|"
    r"rhizosphere|coral|fishery|aquaculture|livestock|poultry|dairy|wine|tea|food quality|"
    r"wastewater|sludge|heavy metal|u\(vi\)|nano-fe0|bioremediation|remote sensing|"
    r"traffic|concrete|pavement|battery|solar|wind turbine|stock market)\b",
    re.IGNORECASE,
)

# Strict TITLE-ONLY subfield patterns (requiring biomedical BLS/HSC subject as well)
TITLE_SUBFIELD_PATTERNS = {
    "protein_struct_dock": re.compile(
        r"\b(protein structure|protein folding|crystal structure of|cryo-?em|molecular docking|"
        r"protein-protein interaction|alphafold|binding affinity|ligand binding|protein-ligand|"
        r"homology model\w*|molecular dynamics.*(?:protein|enzyme|receptor|inhibitor|kinase)|"
        r"structure-based drug)\b",
        re.IGNORECASE,
    ),
    "single_cell_omics": re.compile(
        r"\b(single-?cell|scrna|spatial transcriptom\w*|perturb-?seq|rna-?seq|"
        r"transcriptomic\w*|multi-?omic\w*|proteomic\w*)\b",
        re.IGNORECASE,
    ),
    "cancer_preclinical": re.compile(
        r"\b(cancer|oncolog\w*|tumor|tumour|carcinoma|leukemia|leukaemia|glioma|"
        r"melanoma|sarcoma|lymphoma|hepatocellular|mirna|microrna|lncrna|circrna|"
        r"xenograft)\b",
        re.IGNORECASE,
    ),
    "drug_pharma_clinical": re.compile(
        r"\b(drug discovery|pharmacology|clinical trial|phase ii|phase iii|phase 2|phase 3|"
        r"pharmacokinetic\w*|adme\b|toxicology|randomized controlled|medicinal chemistry|"
        r"drug development|drug-target|virtual screening)\b",
        re.IGNORECASE,
    ),
    "ai_ml_in_bio": re.compile(
        r"\b(deep learning|machine learning|artificial intelligence|neural network|"
        r"graph neural|transformer|large language model|alphafold)\b",
        re.IGNORECASE,
    ),
}


def parse_year(raw: str) -> int | None:
    s = (raw or "").strip().split(" ")[0]
    for fmt in ("%m/%d/%Y", "%Y-%m-%d", "%Y/%m/%d"):
        try:
            return dt.datetime.strptime(s, fmt).year
        except ValueError:
            continue
    return None


def query_openalex_batch(dois: list[str]) -> dict[str, dict[str, Any]]:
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
                "select": "doi,title,publication_year,is_retracted,is_pulled,cited_by_count,counts_by_year",
            }
        )
        url = f"https://api.openalex.org/works?{params}"
        data = json.loads(
            urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=30)
            .read()
            .decode()
        )
        for item in data.get("results", []):
            d = normalize_doi(item.get("doi"))
            if d:
                found[d] = item
        time.sleep(0.2)
    return found


def main() -> None:
    rng = random.Random(20261223)

    all_clean_by_sf: dict[str, list[dict[str, Any]]] = defaultdict(list)
    cohort_by_sf: dict[str, list[dict[str, Any]]] = defaultdict(list)
    reasons_by_sf: dict[str, Counter[str]] = defaultdict(Counter)

    with RW_CSV.open("r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh):
            if (row.get("RetractionNature") or "").strip() != "Retraction":
                continue
            subj = row.get("Subject") or ""
            if "(BLS)" not in subj and "(HSC)" not in subj:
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

            reason_low = (row.get("Reason") or "").lower()
            rec = {
                "doi": doi,
                "orig_year": oy,
                "ret_year": ry,
                "journal": (row.get("Journal") or "").strip(),
                "title": title,
                "reason": (row.get("Reason") or "").strip(),
            }

            for sf, pat in TITLE_SUBFIELD_PATTERNS.items():
                if pat.search(title):
                    all_clean_by_sf[sf].append(rec)
                    if "paper mill" in reason_low:
                        reasons_by_sf[sf]["paper_mill"] += 1
                    if any(k in reason_low for k in ("image", "duplication of/in image")):
                        reasons_by_sf[sf]["image_issue"] += 1
                    if "computer-aided" in reason_low or "computer-generated" in reason_low:
                        reasons_by_sf[sf]["computer_generated"] += 1
                    if "compromised peer review" in reason_low or "fake peer review" in reason_low:
                        reasons_by_sf[sf]["fake_peer_review"] += 1
                    if "referencing" in reason_low:
                        reasons_by_sf[sf]["referencing_issue"] += 1
                    # Strict untruncated cohort: >=1 full pre-retraction year & >=2 full post-retraction years
                    if 2016 <= oy < ry <= 2024:
                        cohort_by_sf[sf].append(rec)

    # Sample up to 150 per subfield from strict untruncated cohort (use ALL if <= 150!)
    samples: dict[str, list[dict[str, Any]]] = {}
    for sf, pool in cohort_by_sf.items():
        samples[sf] = list(pool) if len(pool) <= 150 else rng.sample(pool, 150)

    unique_dois = sorted({r["doi"] for lst in samples.values() for r in lst})
    print(f"Querying OpenAlex for {len(unique_dois)} strict-cohort DOIs...", flush=True)
    oa_map = query_openalex_batch(unique_dois)
    print(f"Matched {len(oa_map)} DOIs in OpenAlex.", flush=True)

    results_by_sf: dict[str, Any] = {}
    for sf, recs in samples.items():
        matched = 0
        pre_rates: list[float] = []
        post_rates: list[float] = []
        paper_ratios_ge5: list[float] = []
        lags: list[int] = []
        retained_50pct = 0
        accelerated_100pct = 0
        ge5_n = 0
        still_cited_any = 0
        examples = []

        for r in recs:
            oa = oa_map.get(r["doi"])
            if not oa:
                continue
            matched += 1
            oy, ry = r["orig_year"], r["ret_year"]
            pre_yrs = ry - oy
            post_yrs = 2026 - ry
            lags.append(pre_yrs)

            cby = {int(x["year"]): int(x["cited_by_count"]) for x in (oa.get("counts_by_year") or []) if x.get("year")}
            pre_cites = sum(cby.get(y, 0) for y in range(oy, ry))
            post_cites = sum(cby.get(y, 0) for y in range(ry + 1, 2027))

            pre_r = pre_cites / pre_yrs
            post_r = post_cites / post_yrs
            pre_rates.append(pre_r)
            post_rates.append(post_r)
            if post_cites > 0:
                still_cited_any += 1

            if pre_cites >= 5:
                ge5_n += 1
                ratio = post_r / pre_r
                paper_ratios_ge5.append(ratio)
                if ratio >= 0.5:
                    retained_50pct += 1
                if ratio >= 1.0:
                    accelerated_100pct += 1

            if post_cites >= 15:
                examples.append(
                    {
                        "doi": r["doi"],
                        "orig_year": oy,
                        "ret_year": ry,
                        "pre_cites": pre_cites,
                        "post_cites": post_cites,
                        "pre_rate": round(pre_r, 2),
                        "post_rate": round(post_r, 2),
                        "decay_ratio": round(post_r / pre_r, 2) if pre_r > 0 else None,
                        "journal": r["journal"],
                        "title": r["title"][:95],
                    }
                )

        examples.sort(key=lambda x: x["post_cites"], reverse=True)
        mean_pre = statistics.mean(pre_rates) if pre_rates else 0.0
        mean_post = statistics.mean(post_rates) if post_rates else 0.0
        n_all = len(all_clean_by_sf[sf])

        results_by_sf[sf] = {
            "total_clean_title_matched_all_years": n_all,
            "clean_reasons_pct": {
                k: round(v / n_all * 100, 1) for k, v in reasons_by_sf[sf].items()
            }
            if n_all
            else {},
            "strict_cohort_total_eligible": len(cohort_by_sf[sf]),
            "sampled_matched_openalex": matched,
            "median_lag_years_in_cohort": round(statistics.median(lags), 2) if lags else 0.0,
            "mean_pre_cites_per_year": round(mean_pre, 2),
            "mean_post_cites_per_year": round(mean_post, 2),
            "pooled_citation_decay_ratio": round(mean_post / mean_pre, 3) if mean_pre > 0 else None,
            "still_cited_after_retraction_pct": round(still_cited_any / matched * 100, 1) if matched else 0.0,
            "pre_cites_ge5_count": ge5_n,
            "median_paper_decay_ratio_ge5": round(statistics.median(paper_ratios_ge5), 3) if paper_ratios_ge5 else None,
            "retained_ge50pct_rate_pct": round(retained_50pct / ge5_n * 100, 1) if ge5_n else 0.0,
            "accelerated_ge100pct_rate_pct": round(accelerated_100pct / ge5_n * 100, 1) if ge5_n else 0.0,
            "top_examples": examples[:4],
        }

    save_json(
        OUT_JSON,
        {
            "audit_date": dt.date.today().isoformat(),
            "cohort_rule": "2016 <= orig_year < ret_year <= 2024; strict biomedical title match excluding plants/agri/env; excludes mixed retraction year",
            "subfields": results_by_sf,
        },
    )

    print("\n=== V2 LAG-CONTROLLED CITATION DECAY AUDIT (2016 <= orig < ret <= 2024) ===")
    for sf, info in results_by_sf.items():
        print(f"\n[{sf}] all_clean_title_n={info['total_clean_title_matched_all_years']} | reasons%: {info['clean_reasons_pct']}")
        print(
            f"  cohort_elig={info['strict_cohort_total_eligible']} | matched={info['sampled_matched_openalex']} | "
            f"med_lag={info['median_lag_years_in_cohort']}y | "
            f"pre={info['mean_pre_cites_per_year']}/yr -> post={info['mean_post_cites_per_year']}/yr | "
            f"POOLED DECAY RATIO={info['pooled_citation_decay_ratio']}"
        )
        print(
            f"  (among pre_cites>=5, n={info['pre_cites_ge5_count']}): "
            f"median_ratio={info['median_paper_decay_ratio_ge5']} | "
            f"kept >=50% rate={info['retained_ge50pct_rate_pct']}% | "
            f"ACCELERATED (>=100% rate)={info['accelerated_ge100pct_rate_pct']}%"
        )
        for ex in info["top_examples"][:2]:
            print(
                f"    ex [{ex['orig_year']}->{ex['ret_year']}] pre={ex['pre_rate']}/yr -> post={ex['post_rate']}/yr "
                f"(ratio={ex['decay_ratio']}) | {ex['title']}"
            )
    print(f"\nSaved -> {OUT_JSON}")


if __name__ == "__main__":
    main()
