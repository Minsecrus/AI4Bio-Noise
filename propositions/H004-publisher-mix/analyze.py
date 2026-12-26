"""H004. Recompute the publisher sensitivity from aggregate counts, offline."""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
DATA = HERE / "strata.csv"
HEADER = ["publisher", "retraction_year", "ai_n", "ai_flag", "cancer_n",
          "cancer_flag", "overlap_n", "overlap_flag"]


def extract(source, deduplicate=False):
    sys.path.insert(0, str(HERE.parents[1] / "scripts"))
    import audit_citation_decay_v3_controlled as rules

    strata = defaultdict(lambda: [0] * 6)
    seen = set()
    with source.open(encoding="utf-8-sig", errors="replace", newline="") as f:
        for r in csv.DictReader(f):
            if r["RetractionNature"].strip() != "Retraction":
                continue
            if "(HSC)" not in r["Subject"] and "(BLS)" not in r["Subject"]:
                continue
            title = r["Title"].strip()
            doi = rules.normalize_doi(r["OriginalPaperDOI"])
            year = rules.parse_year(r["RetractionDate"])
            if not year or not rules.parse_year(r["OriginalPaperDate"]):
                continue
            if not rules.is_valid_doi(doi) or rules.EXCLUDE_TITLE_RE.search(title):
                continue
            ai = rules.TITLE_SUBFIELD_PATTERNS["ai_ml_in_bio"].search(title)
            ai = ai and not rules.HEALTH_IT_NOISE_RE.search(title)
            cancer = rules.TITLE_SUBFIELD_PATTERNS["cancer_preclinical"].search(title)
            if not (ai or cancer) or (deduplicate and doi in seen):
                continue
            seen.add(doi)
            counts = strata[r["Publisher"].strip(), year]
            for i, included in enumerate((ai, cancer, ai and cancer)):
                if included:
                    counts[2 * i] += 1
                    counts[2 * i + 1] += int("paper mill" in r["Reason"].lower())
    return [(p, y, *v) for (p, y), v in sorted(strata.items())]


def load():
    with DATA.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f)
        if next(rows) != HEADER:
            raise ValueError("Unexpected strata.csv header")
        return [(p, *map(int, counts)) for p, *counts in rows]


def compare(rows, mode, omit=None):
    ai = cancer = weight = layers = ai_n = cancer_n = 0
    for publisher, _, n, a, m, b, both, flagged in rows:
        if publisher == omit:
            continue
        if mode != "raw":
            n, a, m, b = n - both, a - flagged, m - both, b - flagged
        if mode != "standardized":
            ai_n += n
            cancer_n += m
            ai += a
            cancer += b
        elif n and m:
            w = min(n, m)
            ai += w * a / n
            cancer += w * b / m
            weight += w
            layers += 1
    if mode == "standardized":
        return ai / weight, cancer / weight, f"{layers} 层，权重和 {weight}"
    return ai / ai_n, cancer / cancer_n, f"{ai}/{ai_n} vs {cancer}/{cancer_n}"


def show(rows):
    for mode in ("raw", "exclusive", "standardized"):
        for omit in (None, "Hindawi"):
            a, b, info = compare(rows, mode, omit)
            scope = f"排除 {omit}" if omit else "保留全部"
            print(f"{mode:12} {scope:12}  {a:.2%} vs {b:.2%}  "
                  f"{100*(a-b):+.2f} pp  {info}")
    publishers = sorted({r[0] for r in rows})
    reversals = []
    for p in publishers:
        a, b, _ = compare(rows, "standardized", p)
        if a < b:
            reversals.append(p)
    print(f"逐一剔除 {len(publishers)} 个出版商字段值后，标准化差值为负的情形", reversals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-source", type=Path, help="Compare with the source RW CSV")
    args = parser.parse_args()
    saved = load()
    if args.verify_source:
        if extract(args.verify_source) != saved:
            raise SystemExit("本地底表与已保存分层计数不同，请核查快照日期和筛选规则。")
        print("底表核对通过。")
    show(saved)
    if args.verify_source:
        print("敏感性复算，原文 DOI 重复时取首条合格记录")
        show(extract(args.verify_source, deduplicate=True))
