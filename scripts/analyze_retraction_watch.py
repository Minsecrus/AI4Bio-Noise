"""Empirical forensic analysis of Crossref Retraction Watch dataset across AI4Bio subfields.

Directly tests Q1/Q2 hypotheses on the full official Crossref `retraction_watch.csv`
(no model training, no fabricated data; 100% reproducible Python stdlib).
"""

from __future__ import annotations

import csv
import datetime as dt
import json
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RW_CSV = ROOT / "data" / "external" / "retraction_watch.csv"
OUT_JSON = ROOT / "data" / "processed" / "retraction_watch_empirical.json"

# Keyword classifiers mapped to our 4 Q1 AI4Bio subfields (applied to Title + Subject + Journal)
SUBFIELD_PATTERNS = {
    "protein_struct_dock": re.compile(
        r"\b(protein structure|protein folding|crystal structure|crystallograph\w*|cryo-?em|"
        r"molecular docking|protein-protein interaction|alphafold|structural biology|"
        r"binding affinity|x-ray diffraction|pdb\b|biophysics)\b",
        re.IGNORECASE,
    ),
    "single_cell_omics": re.compile(
        r"\b(single-?cell|scrna|spatial transcriptom\w*|perturb-?seq|rna-?seq|"
        r"transcriptomic\w*|genomic\w*|epigenom\w*|multi-?omic\w*)\b",
        re.IGNORECASE,
    ),
    "cancer_preclinical": re.compile(
        r"\b(cancer|oncolog\w*|tumor|tumour|carcinoma|leukemia|leukaemia|glioma|"
        r"melanoma|sarcoma|lymphoma|hepatocellular|mirna|microrna|lncrna|circrna|"
        r"apoptosis|proliferation|metastasis|xenograft)\b",
        re.IGNORECASE,
    ),
    "drug_pharma_clinical": re.compile(
        r"\b(drug discovery|pharmacology|clinical trial|phase ii|phase iii|phase 2|phase 3|"
        r"pharmacokinetic\w*|adme\b|toxicology|randomized controlled|therapeutics|"
        r"medicinal chemistry|drug development)\b",
        re.IGNORECASE,
    ),
}


def parse_date(raw: str) -> dt.date | None:
    s = (raw or "").strip().split(" ")[0]
    if not s:
        return None
    for fmt in ("%m/%d/%Y", "%Y-%m-%d", "%Y/%m/%d"):
        try:
            return dt.datetime.strptime(s, fmt).date()
        except ValueError:
            continue
    return None


def classify_reasons(reason_str: str) -> set[str]:
    low = (reason_str or "").lower()
    tags: set[str] = set()
    if "paper mill" in low:
        tags.add("paper_mill")
    if any(k in low for k in ("duplication of image", "manipulation of images", "duplication of/in image", "concerns/issues about image")):
        tags.add("image_issue")
    if any(k in low for k in ("falsification/fabrication", "unreliable data", "concerns/issues about data", "manipulation of data", "manipulation of results")):
        tags.add("data_fabrication_or_unreliable")
    if any(k in low for k in ("fake peer review", "compromised peer review")):
        tags.add("fake_peer_review")
    if any(k in low for k in ("plagiarism", "duplication of article", "duplication of text", "euphemisms for plagiarism")):
        tags.add("plagiarism_or_dup_text")
    if any(k in low for k in ("error in data", "error in analyses", "error in results", "error in methods", "error in cell lines", "unreliable results")):
        tags.add("error_or_unreliable_results")
    if any(k in low for k in ("computer-generated", "hoax", "ai-", "generated", "tortured")):
        tags.add("generated_or_hoax")
    if "random" in low or "rogue editor" in low or "third party" in low:
        tags.add("third_party_or_rogue_editor")
    return tags


def main() -> None:
    with RW_CSV.open("r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh)
        cols = reader.fieldnames
        print("Columns:", cols)

        total_rows = 0
        nature_counts: Counter[str] = Counter()
        ret_year_counts: Counter[int] = Counter()
        orig_year_counts: Counter[int] = Counter()
        bio_ret_year: Counter[int] = Counter()
        all_lags_days: list[int] = []
        bio_lags_days: list[int] = []
        max_ret_date: dt.date | None = None

        sub_counts: Counter[str] = Counter()
        sub_lags: dict[str, list[int]] = defaultdict(list)
        sub_reasons: dict[str, Counter[str]] = defaultdict(Counter)
        sub_years: dict[str, Counter[int]] = defaultdict(Counter)
        sub_paywalled: dict[str, Counter[str]] = defaultdict(Counter)
        bio_total = 0
        bio_reasons: Counter[str] = Counter()

        # Also track high-signal biomedical AI / ML retractions
        ai_bio_retractions = []

        for row in reader:
            total_rows += 1
            nature = (row.get("RetractionNature") or "").strip()
            nature_counts[nature] += 1

            rdate = parse_date(row.get("RetractionDate", ""))
            odate = parse_date(row.get("OriginalPaperDate", ""))
            if rdate:
                if max_ret_date is None or rdate > max_ret_date:
                    max_ret_date = rdate
                if nature == "Retraction":
                    ret_year_counts[rdate.year] += 1
            if odate and nature == "Retraction":
                orig_year_counts[odate.year] += 1

            lag = (rdate - odate).days if (rdate and odate and rdate >= odate) else None
            if nature == "Retraction" and lag is not None:
                all_lags_days.append(lag)

            subj = row.get("Subject") or ""
            title = row.get("Title") or ""
            journal = row.get("Journal") or ""
            reason = row.get("Reason") or ""
            paywalled = (row.get("Paywalled") or "").strip()
            is_bio = "(BLS)" in subj or "(HSC)" in subj

            if nature != "Retraction":
                continue

            rtags = classify_reasons(reason)
            if is_bio:
                bio_total += 1
                if rdate:
                    bio_ret_year[rdate.year] += 1
                if lag is not None:
                    bio_lags_days.append(lag)
                for t in rtags:
                    bio_reasons[t] += 1

            blob = f"{title} | {subj} | {journal}"
            matched_subs = [k for k, pat in SUBFIELD_PATTERNS.items() if pat.search(blob)]
            for s in matched_subs:
                sub_counts[s] += 1
                if lag is not None:
                    sub_lags[s].append(lag)
                for t in rtags:
                    sub_reasons[s][t] += 1
                if rdate:
                    sub_years[s][rdate.year] += 1
                sub_paywalled[s][paywalled or "Unknown"] += 1

            # Capture explicit AI/ML/deep-learning + biology/drug/protein/cancer retractions
            if is_bio and re.search(
                r"\b(deep learning|machine learning|artificial intelligence|neural network|graph neural|transformer|large language model|alphafold)\b",
                title,
                re.IGNORECASE,
            ):
                ai_bio_retractions.append(
                    {
                        "doi": (row.get("OriginalPaperDOI") or "").strip(),
                        "orig_year": odate.year if odate else None,
                        "ret_year": rdate.year if rdate else None,
                        "journal": journal,
                        "title": title,
                        "reason": reason,
                        "subfields": matched_subs,
                    }
                )

    def lag_stats(days_list: list[int]) -> dict[str, float]:
        if not days_list:
            return {}
        s = sorted(days_list)
        n = len(s)
        return {
            "n": n,
            "median_years": round(statistics.median(s) / 365.25, 2),
            "p25_years": round(s[int(n * 0.25)] / 365.25, 2),
            "p75_years": round(s[int(n * 0.75)] / 365.25, 2),
            "p90_years": round(s[int(n * 0.90)] / 365.25, 2),
        }

    summary = {
        "total_notices": total_rows,
        "latest_retraction_date": max_ret_date.isoformat() if max_ret_date else "",
        "nature_counts": dict(nature_counts.most_common()),
        "all_retractions_lag": lag_stats(all_lags_days),
        "bio_bls_hsc_retractions_total": bio_total,
        "bio_bls_hsc_lag": lag_stats(bio_lags_days),
        "bio_reasons_pct": {
            k: round(v / bio_total * 100, 1) for k, v in bio_reasons.most_common()
        },
        "retractions_by_year_2018_2026": {
            str(y): {"all": ret_year_counts[y], "bio_bls_hsc": bio_ret_year[y]}
            for y in range(2018, 2027)
        },
        "q1_subfields": {
            s: {
                "retractions": sub_counts[s],
                "lag": lag_stats(sub_lags[s]),
                "reasons_pct": {
                    k: round(v / sub_counts[s] * 100, 1)
                    for k, v in sub_reasons[s].most_common()
                },
                "by_year_2020_2026": {str(y): sub_years[s][y] for y in range(2020, 2027)},
            }
            for s in SUBFIELD_PATTERNS
        },
        "ai_ml_in_bio_retractions_count": len(ai_bio_retractions),
        "ai_ml_in_bio_by_ret_year": dict(
            sorted(Counter(x["ret_year"] for x in ai_bio_retractions if x["ret_year"]).items())
        ),
        "ai_ml_in_bio_reasons_pct": {
            k: round(v / len(ai_bio_retractions) * 100, 1)
            for k, v in Counter(
                t for x in ai_bio_retractions for t in classify_reasons(x["reason"])
            ).most_common()
        }
        if ai_bio_retractions
        else {},
    }

    OUT_JSON.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"\nTotal notices: {total_rows} | Latest date: {summary['latest_retraction_date']}")
    print("Nature:", summary["nature_counts"])
    print("All lag:", summary["all_retractions_lag"])
    print("Bio (BLS/HSC) total:", bio_total, "| lag:", summary["bio_bls_hsc_lag"])
    print("Bio reasons %:", summary["bio_reasons_pct"])
    print("\n=== Retractions 2018-2026 (All vs Bio BLS/HSC) ===")
    for y in range(2018, 2027):
        print(f"  {y}: all={ret_year_counts[y]:5d} | bio={bio_ret_year[y]:5d}")
    print("\n=== 4 Q1 Subfields Comparison ===")
    for s, info in summary["q1_subfields"].items():
        print(f"\n  [{s}] n={info['retractions']} | lag={info['lag']}")
        print(f"    reasons%: {info['reasons_pct']}")
        print(f"    2020-26 : {info['by_year_2020_2026']}")
    print(f"\n=== Explicit AI/ML-in-Bio Retractions (title match) ===")
    print(f"  Count: {len(ai_bio_retractions)} | by ret_year: {summary['ai_ml_in_bio_by_ret_year']}")
    print(f"  Reasons%: {summary['ai_ml_in_bio_reasons_pct']}")


if __name__ == "__main__":
    main()
