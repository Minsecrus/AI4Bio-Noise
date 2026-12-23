"""Confounder-controlled v3 empirical audit of Crossref Retraction Watch + OpenAlex.

Explicitly tests and removes 4 confounders discovered in v2:
  1. Partial publication-year artifact (lag == 1 had only calendar year 0 as pre-retraction,
     understating pre_rate relative to full post-retraction peak years).
     -> Strict full-year window: requires 2016 <= orig_year and (ret_year - orig_year) >= 2
        and ret_year <= 2024; computes pre_rate on FULL years (orig_year+1 .. ret_year-1)
        and post_rate on FULL years (ret_year+1 .. 2026), excluding BOTH orig_year and ret_year.
  2. Exact lag stratification: compares subfields within the EXACT same lag strata
     (lag == 1 [sensitivity check], lag == 2, lag >= 3).
  3. Publisher-wave separation: splits Hindawi mass-retraction cohort vs Non-Hindawi
     (mainstream publishers: Springer Nature, Elsevier, Wiley, PLOS, IEEE, etc.).
  4. Domain purity inside AI-in-Bio: splits Molecular/Life-Science AI (`BLS` subject or
     bio/omics/protein/drug/cancer title terms, excluding pure healthcare IoT/security/admin)
     vs Health-Systems/Clinical-IT AI (`HSC`-only / healthcare IoT).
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
OUT_JSON = DATA_DIR / "processed" / "citation_decay_v3_controlled.json"
MAILTO = "ai4bio-noise@ustc.edu.cn"
UA = {"User-Agent": f"AI4Bio-Noise-EmpiricalAudit/3.0 (mailto:{MAILTO})"}

EXCLUDE_TITLE_RE = re.compile(
    r"\b(plant\w*|leaf|leaves|cotton|rice|wheat|maize|corn|soybean|tomato|potato|apple|"
    r"fruit|crop\w*|soil|agricultur\w*|botan\w*|arabidopsis|seedling|photosynthe\w*|"
    r"rhizosphere|coral|fishery|aquaculture|livestock|poultry|dairy|wine|tea|food quality|"
    r"wastewater|sludge|heavy metal|u\(vi\)|nano-fe0|bioremediation|remote sensing|"
    r"traffic|concrete|pavement|battery|solar|wind turbine|stock market)\b",
    re.IGNORECASE,
)

# Exclude pure healthcare IT / IoT / cybersecurity / hospital admin / financial fraud when isolating core bio AI
HEALTH_IT_NOISE_RE = re.compile(
    r"\b(internet of things|iot\b|blockchain|cloud computing|edge computing|cybersecurity|"
    r"supply chain|smart city|smart hospital|health care security|healthcare security|"
    r"wireless sensor|5g\b|6g\b|e-health|telemedicine|electronic health record|billing|"
    r"insurance|nurse scheduling|wearable.*security|routing protocol|network intrusion|"
    r"financial fraud|fraud detection|credit card|accounting|payment|hospital management|"
    r"appointment scheduling|business intelligence|marketing)\b",
    re.IGNORECASE,
)

CORE_BIO_TERMS_RE = re.compile(
    r"\b(gene|genom\w*|transcriptom\w*|proteom\w*|protein|peptide|dna\b|rna\b|mirna|"
    r"lncrna|cell\w*|cancer|tumor|tumour|carcinoma|oncolog\w*|drug|molecular|compound|"
    r"ligand|docking|binding|biomarker|pathology|histopatholog\w*|radiolog\w*|mri\b|"
    r"ct image|x-ray|ecg\b|eeg\b|alzheimer|parkinson|diabetes|covid|sars-cov|virus|"
    r"bacteria|microbiome|brain|cardiac|liver|lung|breast|prostate|glioma|leukemia|"
    r"mutation|variant|pathway|enzyme|receptor|antibody|clinical|disease|diagnosis|"
    r"prognosis|survival|therapy|treatment|medical image|segmentation)\b",
    re.IGNORECASE,
)

TITLE_SUBFIELD_PATTERNS = {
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
        for attempt in range(3):
            try:
                data = json.loads(
                    urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=30)
                    .read()
                    .decode()
                )
                for item in data.get("results", []):
                    d = normalize_doi(item.get("doi"))
                    if d:
                        found[d] = item
                break
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(1.5 * (attempt + 1))
        time.sleep(0.18)
    return found


def permutation_test_diff_median(a: list[float], b: list[float], n_perm: int = 10000, seed: int = 20261223) -> dict[str, Any]:
    if not a or not b:
        return {"n_a": len(a), "n_b": len(b), "obs_diff_median": None, "p_two_sided": None}
    rng = random.Random(seed)
    obs = statistics.median(a) - statistics.median(b)
    pooled = list(a) + list(b)
    na = len(a)
    ge = 0
    for _ in range(n_perm):
        rng.shuffle(pooled)
        diff = statistics.median(pooled[:na]) - statistics.median(pooled[na:])
        if abs(diff) >= abs(obs) - 1e-12:
            ge += 1
    p_val = (ge + 1) / (n_perm + 1)
    return {
        "n_a": len(a),
        "n_b": len(b),
        "median_a": round(statistics.median(a), 3),
        "median_b": round(statistics.median(b), 3),
        "obs_diff_median": round(obs, 3),
        "p_two_sided": round(p_val, 5),
    }


def extract_ratios_ge5(recs: list[dict[str, Any]], oa_map: dict[str, dict[str, Any]]) -> list[float]:
    ratios: list[float] = []
    for r in recs:
        oa = oa_map.get(r["doi"])
        if not oa:
            continue
        oy, ry = r["orig_year"], r["ret_year"]
        pre_yrs = ry - (oy + 1)
        post_yrs = 2026 - ry
        if pre_yrs <= 0 or post_yrs <= 0:
            continue
        cby = {int(x["year"]): int(x["cited_by_count"]) for x in (oa.get("counts_by_year") or []) if x.get("year")}
        pre_cites = sum(cby.get(y, 0) for y in range(oy + 1, ry))
        post_cites = sum(cby.get(y, 0) for y in range(ry + 1, 2027))
        if pre_cites >= 5:
            ratios.append((post_cites / post_yrs) / (pre_cites / pre_yrs))
    return ratios


def summarize_group(recs: list[dict[str, Any]], oa_map: dict[str, dict[str, Any]], exclude_orig_year: bool) -> dict[str, Any]:
    pre_rates: list[float] = []
    post_rates: list[float] = []
    paper_ratios_ge5: list[float] = []
    lags: list[int] = []
    matched = 0
    ge5_n = 0
    retained_50 = 0
    accel_100 = 0
    still_cited = 0
    top_ex = []

    for r in recs:
        oa = oa_map.get(r["doi"])
        if not oa:
            continue
        oy, ry = r["orig_year"], r["ret_year"]
        pre_start = oy + 1 if exclude_orig_year else oy
        pre_yrs = ry - pre_start
        post_yrs = 2026 - ry
        if pre_yrs <= 0 or post_yrs <= 0:
            continue

        matched += 1
        lags.append(ry - oy)
        cby = {int(x["year"]): int(x["cited_by_count"]) for x in (oa.get("counts_by_year") or []) if x.get("year")}
        pre_cites = sum(cby.get(y, 0) for y in range(pre_start, ry))
        post_cites = sum(cby.get(y, 0) for y in range(ry + 1, 2027))

        pre_r = pre_cites / pre_yrs
        post_r = post_cites / post_yrs
        pre_rates.append(pre_r)
        post_rates.append(post_r)
        if post_cites > 0:
            still_cited += 1
        if pre_cites >= 5 and pre_r > 0:
            ge5_n += 1
            ratio = post_r / pre_r
            paper_ratios_ge5.append(ratio)
            if ratio >= 0.5:
                retained_50 += 1
            if ratio >= 1.0:
                accel_100 += 1
        if post_cites >= 15:
            top_ex.append(
                {
                    "doi": r["doi"],
                    "orig_year": oy,
                    "ret_year": ry,
                    "lag": ry - oy,
                    "publisher": r["publisher"],
                    "is_bls": r["is_bls"],
                    "pre_cites": pre_cites,
                    "post_cites": post_cites,
                    "pre_rate": round(pre_r, 2),
                    "post_rate": round(post_r, 2),
                    "decay_ratio": round(post_r / pre_r, 2) if pre_r > 0 else None,
                    "title": r["title"][:95],
                }
            )

    top_ex.sort(key=lambda x: x["post_cites"], reverse=True)
    mean_pre = statistics.mean(pre_rates) if pre_rates else 0.0
    mean_post = statistics.mean(post_rates) if post_rates else 0.0
    return {
        "n_matched": matched,
        "median_lag": round(statistics.median(lags), 2) if lags else None,
        "mean_pre_rate": round(mean_pre, 2),
        "mean_post_rate": round(mean_post, 2),
        "pooled_decay_ratio": round(mean_post / mean_pre, 3) if mean_pre > 0 else None,
        "still_cited_post_pct": round(still_cited / matched * 100, 1) if matched else None,
        "ge5_n": ge5_n,
        "median_ratio_ge5": round(statistics.median(paper_ratios_ge5), 3) if paper_ratios_ge5 else None,
        "retained_ge50_pct": round(retained_50 / ge5_n * 100, 1) if ge5_n else None,
        "accelerated_ge100_pct": round(accel_100 / ge5_n * 100, 1) if ge5_n else None,
        "top_examples": top_ex[:3],
    }


def main() -> None:
    rng = random.Random(20261223)

    # Collect clean biomedical AI breakdown + cancer + drug pools
    pools: dict[str, list[dict[str, Any]]] = defaultdict(list)
    ai_anatomy = {
        "all_bls_hsc_ai_clean": [],
        "ai_core_bio_no_iot": [],
        "ai_bls_molecular_only": [],
        "ai_health_it_iot": [],
    }
    reason_counts_ai_sub: dict[str, Counter[str]] = defaultdict(Counter)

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

            pub = (row.get("Publisher") or "").strip()
            is_hindawi = "hindawi" in pub.lower()
            reason_low = (row.get("Reason") or "").lower()
            rec = {
                "doi": doi,
                "orig_year": oy,
                "ret_year": ry,
                "lag": ry - oy,
                "publisher": pub,
                "is_hindawi": is_hindawi,
                "is_bls": is_bls,
                "is_hsc": is_hsc,
                "journal": (row.get("Journal") or "").strip(),
                "title": title,
                "reason_low": reason_low,
            }

            # Track AI anatomy across ALL years (for reason signature check)
            if TITLE_SUBFIELD_PATTERNS["ai_ml_in_bio"].search(title):
                ai_anatomy["all_bls_hsc_ai_clean"].append(rec)
                if HEALTH_IT_NOISE_RE.search(title):
                    ai_anatomy["ai_health_it_iot"].append(rec)
                    bucket = "ai_health_it_iot"
                else:
                    ai_anatomy["ai_core_bio_no_iot"].append(rec)
                    bucket = "ai_core_bio_no_iot"
                if is_bls and not HEALTH_IT_NOISE_RE.search(title):
                    ai_anatomy["ai_bls_molecular_only"].append(rec)
                    for rtag, cond in [
                        ("image_issue", any(k in reason_low for k in ("image", "duplication of/in image"))),
                        ("paper_mill", "paper mill" in reason_low),
                        ("computer_generated", "computer-aided" in reason_low or "computer-generated" in reason_low),
                        ("fake_peer_review", "compromised peer review" in reason_low or "fake peer review" in reason_low),
                        ("referencing_issue", "referencing" in reason_low),
                    ]:
                        if cond:
                            reason_counts_ai_sub["ai_bls_molecular_only"][rtag] += 1
                for rtag, cond in [
                    ("image_issue", any(k in reason_low for k in ("image", "duplication of/in image"))),
                    ("paper_mill", "paper mill" in reason_low),
                    ("computer_generated", "computer-aided" in reason_low or "computer-generated" in reason_low),
                    ("fake_peer_review", "compromised peer review" in reason_low or "fake peer review" in reason_low),
                    ("referencing_issue", "referencing" in reason_low),
                ]:
                    if cond:
                        reason_counts_ai_sub[bucket][rtag] += 1

            # Eligible cohort for citation decay: 2016 <= oy < ry <= 2024
            if not (2016 <= oy < ry <= 2024):
                continue

            if TITLE_SUBFIELD_PATTERNS["cancer_preclinical"].search(title):
                pools["cancer_preclinical"].append(rec)
            if TITLE_SUBFIELD_PATTERNS["drug_pharma_clinical"].search(title):
                pools["drug_pharma_clinical"].append(rec)
            if TITLE_SUBFIELD_PATTERNS["ai_ml_in_bio"].search(title) and not HEALTH_IT_NOISE_RE.search(title):
                pools["ai_core_bio"].append(rec)
                if is_bls:
                    pools["ai_bls_only"].append(rec)

    # Stratified sampling by lag bucket so EVERY subfield has large N in lag==1, lag==2, and lag>=3!
    selected_by_key: dict[str, list[dict[str, Any]]] = {}
    for sf in ("cancer_preclinical", "drug_pharma_clinical", "ai_core_bio"):
        by_lag = {
            "lag1": [r for r in pools[sf] if r["lag"] == 1],
            "lag2": [r for r in pools[sf] if r["lag"] == 2],
            "lag3plus": [r for r in pools[sf] if r["lag"] >= 3],
        }
        chosen: list[dict[str, Any]] = []
        for lk, items in by_lag.items():
            # Take ALL for AI & drug (small enough), cap cancer at 120 per lag bucket
            cap = 120 if sf == "cancer_preclinical" else 400
            if len(items) <= cap:
                chosen.extend(items)
            else:
                chosen.extend(rng.sample(items, cap))
        selected_by_key[sf] = chosen

    # Also ensure ALL ai_bls_only eligible are included (subset of ai_core_bio)
    unique_dois = sorted({r["doi"] for lst in selected_by_key.values() for r in lst})
    print(f"Total unique DOIs to query in OpenAlex: {len(unique_dois)}", flush=True)
    oa_map = query_openalex_batch(unique_dois)
    print(f"Matched in OpenAlex: {len(oa_map)}/{len(unique_dois)}", flush=True)

    # Build AI reason signature purity table
    ai_reason_purity = {}
    for k in ("ai_core_bio_no_iot", "ai_bls_molecular_only", "ai_health_it_iot"):
        n = len(ai_anatomy[k])
        hindawi_pct = round(sum(1 for r in ai_anatomy[k] if r["is_hindawi"]) / n * 100, 1) if n else 0.0
        ai_reason_purity[k] = {
            "total_all_years": n,
            "hindawi_pct": hindawi_pct,
            "reasons_pct": {rk: round(rv / n * 100, 1) for rk, rv in reason_counts_ai_sub[k].items()} if n else {},
        }

    # Build exact-lag-matched comparison tables
    out_tables: dict[str, Any] = {
        "audit_date": dt.date.today().isoformat(),
        "methodology": {
            "full_year_rule": "lag >= 2 (2016 <= orig_year, ret_year <= 2024); pre_rate computed strictly over FULL years (orig_year+1 .. ret_year-1), post_rate over FULL years (ret_year+1 .. 2026); BOTH partial publication year and mixed retraction year excluded.",
            "lag1_sensitivity_rule": "lag == 1 only (uses orig_year as pre_year and ret_year+1..2026 as post_years) to directly measure the publication-age ramp artifact.",
        },
        "ai_domain_purity_all_years": ai_reason_purity,
        "full_year_controlled_lag2plus": {},
        "exact_lag_strata": {},
        "hindawi_vs_non_hindawi_lag2plus": {},
        "ai_bls_vs_hsc_lag2plus": {},
    }

    for sf, recs in selected_by_key.items():
        lag2plus = [r for r in recs if r["lag"] >= 2]
        out_tables["full_year_controlled_lag2plus"][sf] = summarize_group(lag2plus, oa_map, exclude_orig_year=True)

        out_tables["exact_lag_strata"][sf] = {
            "lag1_with_orig_year": summarize_group([r for r in recs if r["lag"] == 1], oa_map, exclude_orig_year=False),
            "lag2_full_year": summarize_group([r for r in recs if r["lag"] == 2], oa_map, exclude_orig_year=True),
            "lag3plus_full_year": summarize_group([r for r in recs if r["lag"] >= 3], oa_map, exclude_orig_year=True),
        }

        out_tables["hindawi_vs_non_hindawi_lag2plus"][sf] = {
            "hindawi": summarize_group([r for r in lag2plus if r["is_hindawi"]], oa_map, exclude_orig_year=True),
            "non_hindawi": summarize_group([r for r in lag2plus if not r["is_hindawi"]], oa_map, exclude_orig_year=True),
        }

    # Inside AI core bio (lag >= 2): BLS vs HSC-only
    ai_l2p = [r for r in selected_by_key["ai_core_bio"] if r["lag"] >= 2]
    out_tables["ai_bls_vs_hsc_lag2plus"] = {
        "ai_bls_life_science": summarize_group([r for r in ai_l2p if r["is_bls"]], oa_map, exclude_orig_year=True),
        "ai_hsc_only_clinical": summarize_group([r for r in ai_l2p if not r["is_bls"]], oa_map, exclude_orig_year=True),
    }

    # Also check Hindawi vs Non-Hindawi for lag==1 in AI vs Cancer!
    out_tables["hindawi_vs_non_hindawi_lag1"] = {
        sf: {
            "hindawi": summarize_group([r for r in recs if r["lag"] == 1 and r["is_hindawi"]], oa_map, exclude_orig_year=False),
            "non_hindawi": summarize_group([r for r in recs if r["lag"] == 1 and not r["is_hindawi"]], oa_map, exclude_orig_year=False),
        }
        for sf, recs in selected_by_key.items()
    }

    # Permutation tests (two-sided, 10,000 shuffles) on paper-level decay ratios (full-year lag>=2, pre_cites>=5)
    ai_l2p_ratios = extract_ratios_ge5([r for r in selected_by_key["ai_core_bio"] if r["lag"] >= 2], oa_map)
    ca_l2p_ratios = extract_ratios_ge5([r for r in selected_by_key["cancer_preclinical"] if r["lag"] >= 2], oa_map)
    ai_nh_ratios = extract_ratios_ge5([r for r in selected_by_key["ai_core_bio"] if r["lag"] >= 2 and not r["is_hindawi"]], oa_map)
    ca_nh_ratios = extract_ratios_ge5([r for r in selected_by_key["cancer_preclinical"] if r["lag"] >= 2 and not r["is_hindawi"]], oa_map)
    ai_bls_ratios = extract_ratios_ge5([r for r in selected_by_key["ai_core_bio"] if r["lag"] >= 2 and r["is_bls"]], oa_map)

    out_tables["significance_tests_lag2plus_ge5"] = {
        "ai_core_bio_vs_cancer_preclinical_all": permutation_test_diff_median(ai_l2p_ratios, ca_l2p_ratios),
        "ai_core_bio_vs_cancer_preclinical_non_hindawi": permutation_test_diff_median(ai_nh_ratios, ca_nh_ratios),
        "ai_bls_only_vs_cancer_preclinical_non_hindawi": permutation_test_diff_median(ai_bls_ratios, ca_nh_ratios),
    }

    save_json(OUT_JSON, out_tables)

    print("\n=== 6. PERMUTATION SIGNIFICANCE TESTS (10,000 shuffles, lag>=2, pre_cites>=5) ===")
    for k, v in out_tables["significance_tests_lag2plus_ge5"].items():
        print(f"  {k}: n=({v['n_a']},{v['n_b']}), med=({v['median_a']} vs {v['median_b']}), diff={v['obs_diff_median']}, p={v['p_two_sided']}")

    print("\n=== 1. AI-IN-BIO DOMAIN PURITY & REASON SIGNATURE (ALL YEARS) ===")
    for k, v in ai_reason_purity.items():
        print(f"  {k}: n={v['total_all_years']}, Hindawi={v['hindawi_pct']}%, reasons={v['reasons_pct']}")

    print("\n=== 2. FULL-YEAR CONTROLLED CITATION DECAY (lag >= 2, EXCLUDES orig_year & ret_year) ===")
    for sf, v in out_tables["full_year_controlled_lag2plus"].items():
        print(
            f"  [{sf}] n={v['n_matched']} | med_lag={v['median_lag']}y | "
            f"pre={v['mean_pre_rate']}/yr -> post={v['mean_post_rate']}/yr | "
            f"POOLED RATIO={v['pooled_decay_ratio']} | ge5(n={v['ge5_n']}): med_ratio={v['median_ratio_ge5']}, "
            f"kept>=50%={v['retained_ge50_pct']}%, accel>=100%={v['accelerated_ge100_pct']}%"
        )

    print("\n=== 3. EXACT LAG STRATA COMPARISON ===")
    for strata in ("lag1_with_orig_year", "lag2_full_year", "lag3plus_full_year"):
        print(f"  --- {strata} ---")
        for sf in ("cancer_preclinical", "drug_pharma_clinical", "ai_core_bio"):
            v = out_tables["exact_lag_strata"][sf][strata]
            print(
                f"    {sf:22s}: n={v['n_matched']:3d} | pre={v['mean_pre_rate']:5.2f} -> post={v['mean_post_rate']:5.2f} | "
                f"pooled={str(v['pooled_decay_ratio']):>5s} | ge5(n={v['ge5_n']:2d}) med={str(v['median_ratio_ge5']):>5s} "
                f"kept>=50%={str(v['retained_ge50_pct']):>5s}% accel={str(v['accelerated_ge100_pct']):>5s}%"
            )

    print("\n=== 4. HINDAWI vs NON-HINDAWI (FULL-YEAR lag >= 2) ===")
    for sf in ("cancer_preclinical", "drug_pharma_clinical", "ai_core_bio"):
        for grp in ("hindawi", "non_hindawi"):
            v = out_tables["hindawi_vs_non_hindawi_lag2plus"][sf][grp]
            print(
                f"  {sf:20s} [{grp:11s}]: n={v['n_matched']:3d} | pre={v['mean_pre_rate']:5.2f} -> post={v['mean_post_rate']:5.2f} | "
                f"pooled={str(v['pooled_decay_ratio']):>5s} | ge5(n={v['ge5_n']:2d}) med={str(v['median_ratio_ge5']):>5s}"
            )

    print("\n=== 5. INSIDE AI CORE BIO (lag >= 2): BLS vs HSC-ONLY ===")
    for grp, v in out_tables["ai_bls_vs_hsc_lag2plus"].items():
        print(
            f"  {grp:22s}: n={v['n_matched']:3d} | pre={v['mean_pre_rate']:5.2f} -> post={v['mean_post_rate']:5.2f} | "
            f"pooled={str(v['pooled_decay_ratio']):>5s} | ge5(n={v['ge5_n']:2d}) med={str(v['median_ratio_ge5']):>5s}"
        )

    print(f"\nSaved -> {OUT_JSON}")


if __name__ == "__main__":
    main()
