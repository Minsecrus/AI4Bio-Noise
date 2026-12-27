"""Fetch the public OpenAlex counts used by H002. Needs network and the local retraction table.

Stages follow protocol.md. Raw responses stay in an ignored local cache, so a rerun resumes.
  cases     yearly citation counts of retracted candidates
  controls  same-journal, same-year papers without a retraction flag
  topics    second control set, same topic and year in any journal
  citers    field and PubMed status of works citing cases and controls after the retraction year
"""
import argparse
import csv
import datetime as dt
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "scripts"), str(HERE)]
import audit_citation_decay_v3_controlled as v3
import analyze as h2
from common import is_valid_doi, normalize_doi

RW = ROOT / "data" / "external" / "retraction_watch.csv"
CACHE = ROOT / "data" / "raw" / "h002_openalex.json"
API = "https://api.openalex.org/works"
SEED = 20261227
WORK = "id,doi,title,type,publication_year,cited_by_count,counts_by_year,primary_location,primary_topic"
ALGORITHM = re.compile(r"\b(segmentation|classif\w+|detection (?:of|using)|svm|support vector|"
                       r"algorithms?|fuzzy|feature (?:selection|extraction)|image processing)\b", re.I)
CANCER = re.compile(r"\b(cancers?|oncolog\w*|oncogen\w*|tumou?r\w*|\w*carcinomas?|leuka?emias?|\w*gliomas?|"
                    r"\w*blastomas?|melanomas?|\w*sarcomas?|\w*lymphomas?|myelomas?|metasta\w+|hepatocellular)\b", re.I)
TECH = {"Computer Science", "Engineering", "Mathematics", "Decision Sciences"}


class Client:
    def __init__(self, reserve):
        self.cache = json.loads(CACHE.read_text(encoding="utf-8")) if CACHE.exists() else {}
        self.reserve, self.left, self.used = reserve, None, 0

    def save(self):
        temp = CACHE.with_suffix(".tmp")
        temp.write_text(json.dumps(self.cache, ensure_ascii=False), encoding="utf-8")
        os.replace(temp, CACHE)

    def get(self, params):
        key = urllib.parse.urlencode(sorted(params.items()))
        if key in self.cache:
            return self.cache[key]
        if self.left is not None and self.left < self.reserve:
            raise SystemExit(f"接口剩余额度 {self.left}，低于保留值 {self.reserve}。明天重跑会从缓存继续。")
        query = dict(params)
        if os.environ.get("OPENALEX_API_KEY"):
            query["api_key"] = os.environ["OPENALEX_API_KEY"]
        request = urllib.request.Request(API + "?" + urllib.parse.urlencode(query),
                                         headers={"User-Agent": "python-urllib"})
        for attempt in range(3):
            try:
                with urllib.request.urlopen(request, timeout=30) as reply:
                    data = json.loads(reply.read())
                    self.left = int(reply.headers.get("X-RateLimit-Remaining") or 10**6)
                    self.used += int(reply.headers.get("X-RateLimit-Credits-Used") or 1)
                self.cache[key] = data
                return data
            except (urllib.error.URLError, TimeoutError) as error:
                if attempt == 2 or getattr(error, "code", 500) in (400, 401, 403, 404):
                    raise
                time.sleep(2 * (attempt + 1))

    def many(self, queries):
        with ThreadPoolExecutor(8) as pool:
            try:
                return list(pool.map(self.get, queries))
            finally:
                self.save()


def write(name, fields, rows):
    path = HERE / "data" / (name + ".csv")
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{path.name} {len(rows)} 行")


def years(work):
    counts = {x["year"]: x["cited_by_count"] for x in work["counts_by_year"]}
    return {f"c{y}": counts.get(y, 0) for y in h2.YEARS}


def source_id(work):
    return (((work.get("primary_location") or {}).get("source") or {}).get("id") or "").rsplit("/", 1)[-1]


def subfield_id(work):
    return (((work.get("primary_topic") or {}).get("subfield") or {}).get("id") or "").rsplit("/", 1)[-1]


def by_doi(client, dois, select):
    dois = sorted(dois)
    queries = [{"filter": "doi:" + "|".join("https://doi.org/" + d for d in dois[i:i + 50]),
                "per_page": 50, "include_pulled": "true", "select": select}
               for i in range(0, len(dois), 50)]
    found = {}
    for reply in client.many(queries):
        for work in reply["results"]:
            found.setdefault(normalize_doi(work["doi"]), work)
    return found


def candidates():
    """Retracted papers in both title groups, plus every DOI under retraction or concern."""
    groups, flagged = {"ai": {}, "cancer": {}}, set()
    with RW.open(encoding="utf-8-sig", errors="replace", newline="") as source:
        for row in csv.DictReader(source):
            doi, nature = normalize_doi(row["OriginalPaperDOI"]), row["RetractionNature"].strip()
            if nature in ("Retraction", "Expression of concern"):
                flagged.add(doi)
            title = row["Title"].strip()
            if (nature != "Retraction" or not is_valid_doi(doi) or v3.EXCLUDE_TITLE_RE.search(title)
                    or not ("(BLS)" in row["Subject"] or "(HSC)" in row["Subject"])
                    or "hindawi" in row["Publisher"].lower()):
                continue
            published, retracted = v3.parse_year(row["OriginalPaperDate"]), v3.parse_year(row["RetractionDate"])
            if not (published and retracted and 2016 <= published and published + 2 <= retracted <= 2024):
                continue
            for group in groups:
                if title_group(title, group):
                    groups[group][doi] = published, retracted, title, row["Journal"].strip()
    both = set(groups["ai"]) & set(groups["cancer"])
    for group in groups:
        groups[group] = {d: x for d, x in groups[group].items() if d not in both}
    shared = {x[:2] for x in groups["ai"].values()} & {x[:2] for x in groups["cancer"].values()}
    return {g: {d: x for d, x in rows.items() if x[:2] in shared} for g, rows in groups.items()}, flagged


def title_group(title, group):
    ai = v3.TITLE_SUBFIELD_PATTERNS["ai_ml_in_bio"].search(title)
    if group == "ai":
        return bool(ai and not v3.HEALTH_IT_NOISE_RE.search(title))
    return bool(v3.TITLE_SUBFIELD_PATTERNS["cancer_preclinical"].search(title))


def control_title(title, group):
    if v3.EXCLUDE_TITLE_RE.search(title) or re.match(r"\W*(retract|withdrawn|correction|erratum)", title, re.I):
        return False
    in_ai, in_cancer = title_group(title, "ai"), title_group(title, "cancer")
    if group == "ai":
        return in_ai and not in_cancer and bool(v3.CORE_BIO_TERMS_RE.search(title))
    return bool(in_cancer and CANCER.search(title)) and not in_ai and not ALGORITHM.search(title)


def fetch_cases(client):
    groups, _ = candidates()
    found = by_doi(client, set(groups["ai"]) | set(groups["cancer"]),
                   "doi,publication_year,counts_by_year,cited_by_count")
    rows = [{"doi": doi, "group": group, "published": x[0], "retracted": x[1], "title": x[2], "journal": x[3],
             "openalex_year": found[doi]["publication_year"], "cited_by": found[doi]["cited_by_count"],
             **years(found[doi])}
            for group in groups for doi, x in sorted(groups[group].items()) if doi in found]
    print("候选", {g: len(x) for g, x in groups.items()}, "接口匹配", Counter(r["group"] for r in rows))
    write("cases", list(rows[0]), rows)


def eligible(works, case, flagged, seen):
    """Control candidates inside the pre-retraction caliper, with no use of later citations."""
    published, retracted, rate = int(case["published"]), int(case["retracted"]), h2.pre(case)[1]
    for work in works:
        doi, title = normalize_doi(work.get("doi")), work.get("title") or ""
        if not doi or doi in seen or doi in flagged or not control_title(title, case["group"]):
            continue
        row = {"published": published, "retracted": retracted, **years(work)}
        total, own = h2.pre(row)
        if total >= h2.MIN_PRE and h2.CALIPER[0] <= own / rate <= h2.CALIPER[1]:
            seen.add(doi)
            yield {"case_doi": case["doi"], "doi": doi, "title": " ".join(title.split()),
                   "distance": f"{abs(math.log(own / rate)):.6f}", **row}


def fetch_controls(client):
    cases = h2.read("cases")
    _, flagged = candidates()
    wanted = h2.cases_needing_controls(cases)
    meta = by_doi(client, {c["doi"] for c in wanted}, "id,doi,type,publication_year,primary_location,primary_topic")

    def query(case, wide):
        work = meta[case["doi"]]
        terms = [f"primary_location.source.id:{source_id(work)}", f"publication_year:{work['publication_year']}",
                 "is_retracted:false", f"type:{work['type']}", "cited_by_count:>4"]
        if not wide:
            terms.append(f"primary_topic.subfield.id:{subfield_id(work)}")
        return {"filter": ",".join(terms), "sample": 1000 if wide else 200, "seed": SEED,
                "per_page": 200, "select": WORK}

    usable = [c for c in wanted if c["doi"] in meta and source_id(meta[c["doi"]])]
    seen, chosen = {}, {}
    near = [c for c in usable if subfield_id(meta[c["doi"]])]
    first = dict(zip([c["doi"] for c in near], client.many([query(c, False) for c in near])))
    for case in usable:
        seen[case["doi"]] = {case["doi"]}
        works = first.get(case["doi"], {"results": []})["results"]
        chosen[case["doi"]] = list(eligible(works, case, flagged, seen[case["doi"]]))
    short = [c for c in usable if len(chosen[c["doi"]]) < h2.CONTROLS]
    pages = client.many([query(c, True) for c in short])
    more = [(c, p) for c, reply in zip(short, pages) for p in range(2, math.ceil(reply["meta"]["count"] / 200) + 1)]
    rest = client.many([{**query(c, True), "page": p} for c, p in more])
    for case, reply in [*zip(short, pages), *((c, r) for (c, _), r in zip(more, rest))]:
        chosen[case["doi"]] += eligible(reply["results"], case, flagged, seen[case["doi"]])
    rows = []
    for doi in sorted(chosen):
        rows += sorted(chosen[doi], key=lambda r: (float(r["distance"]), r["doi"]))[:20]
    write("controls", list(rows[0]), rows)
    write("sources", ["doi", "source_id", "type", "openalex_year", "subfield", "eligible_controls"],
          [{"doi": c["doi"], "source_id": source_id(meta.get(c["doi"], {})),
            "type": meta.get(c["doi"], {}).get("type", ""),
            "openalex_year": meta.get(c["doi"], {}).get("publication_year", ""),
            "subfield": subfield_id(meta.get(c["doi"], {})),
            "eligible_controls": len(chosen.get(c["doi"], []))} for c in wanted])
    print(f"需要对照 {len(wanted)} 篇，全刊补抽 {len(short)} 篇，无对照 {sum(not x for x in chosen.values())} 篇")


def fetch_topics(client):
    cases = h2.read("cases")
    _, flagged = candidates()
    wanted = [c for pair in h2.match(cases, h2.exclusions(cases)) for c in (pair[0], pair[1][0])]
    meta = by_doi(client, {c["doi"] for c in h2.cases_needing_controls(cases)},
                  "id,doi,type,publication_year,primary_location,primary_topic")
    pages = []
    for case in wanted:
        work = meta[case["doi"]]
        topic = ((work.get("primary_topic") or {}).get("id") or "").rsplit("/", 1)[-1]
        if topic:
            query = {"filter": f"primary_topic.id:{topic},publication_year:{work['publication_year']},"
                               f"is_retracted:false,type:{work['type']},cited_by_count:>4",
                     "sample": 400, "seed": SEED, "per_page": 200, "select": WORK}
            pages += [(case, query), (case, {**query, "page": 2})]
    chosen, seen = {c["doi"]: [] for c in wanted}, {c["doi"]: {c["doi"]} for c in wanted}
    for (case, _), reply in zip(pages, client.many([q for _, q in pages])):
        chosen[case["doi"]] += eligible(reply["results"], case, flagged, seen[case["doi"]])
    rows = [r for doi in sorted(chosen)
            for r in sorted(chosen[doi], key=lambda r: (float(r["distance"]), r["doi"]))[:20]]
    write("topic_controls", list(rows[0]), rows)
    print(f"需要对照 {len(wanted)} 篇，无对照 {sum(not x for x in chosen.values())} 篇")


def fetch_citers(client):
    links = h2.citer_targets()
    ids = by_doi(client, {doi for doi, _ in links}, "id,doi")
    links = [(d, y) for d, y in links if d in ids]
    replies = client.many([{"filter": f"cites:{ids[d]['id'].rsplit('/', 1)[-1]},publication_year:{y + 1}-{h2.LAST}",
                            "include_pulled": "true", "sample": 200, "seed": SEED, "per_page": 200,
                            "select": "ids,primary_topic"} for d, y in links])
    rows = []
    for (doi, retracted), reply in zip(links, replies):
        works = reply["results"]
        fields = [(((w.get("primary_topic") or {}).get("field") or {}).get("display_name")) for w in works]
        rows.append({"doi": doi, "retracted": retracted, "citers": len(works),
                     "pubmed": sum(bool((w.get("ids") or {}).get("pmid")) for w in works),
                     "field_known": sum(bool(f) for f in fields), "tech": sum(f in TECH for f in fields)})
    write("citers", list(rows[0]), rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["cases", "controls", "topics", "citers"])
    parser.add_argument("--reserve", type=int, default=30, help="停止前保留的接口额度")
    args = parser.parse_args()
    client = Client(args.reserve)
    {"cases": fetch_cases, "controls": fetch_controls, "topics": fetch_topics,
     "citers": fetch_citers}[args.stage](client)
    print(f"{dt.date.today()} 本次用去额度 {client.used}，剩余 {client.left}")


if __name__ == "__main__":
    main()
