"""Read RCSB's public collection dates and re-score a fixed set of H032 predictions."""
import argparse
import csv
from collections import Counter, defaultdict
from datetime import date
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import io
import json
import re
from statistics import mean
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[2] / "data/raw/tier1_fulltext/H032/dates"
END = "2021-12-31"
URL = "https://data.rcsb.org/graphql"
QUERY = """query ($ids:[String!]!) {
  entries(entry_ids:$ids) {
    rcsb_id
    exptl {method}
    rcsb_accession_info {deposit_date initial_release_date}
    diffrn_detector {diffrn_id pdbx_collection_date}
  }
}"""
STATES = ("cidi", "cido", "codi", "codo")
MODELS = ("B", "M", "C")


def read(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def emit(name, rows, check):
    buf = io.StringIO(newline="")
    out = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    out.writeheader()
    for r in rows:
        out.writerow({k: f"{v:.8f}" if isinstance(v, float) else v for k,v in r.items()})
    path = HERE / name
    if check:
        if path.read_text(encoding="utf-8") != buf.getvalue():
            raise ValueError(name)
    else:
        path.write_text(buf.getvalue(), encoding="utf-8", newline="")


def extract_date(value):
    stamp = value or ""
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}(?:T00:00:00Z)?", stamp):
        return ""
    return date.fromisoformat(stamp[:10]).isoformat()


def extract(entry):
    acc = entry["rcsb_accession_info"]
    deposit = extract_date(acc["deposit_date"])
    released = extract_date(acc["initial_release_date"])
    detectors = entry["diffrn_detector"] or []
    stamps = [extract_date(m["pdbx_collection_date"]) for m in detectors]
    methods = sorted({m["method"] for m in entry["exptl"]})
    return dict(pdb=entry["rcsb_id"], method="|".join(methods), released=released,
                deposit=deposit, detectors=str(len(detectors)),
                ids="|".join(d["diffrn_id"] or "?" for d in detectors),
                collected="|".join(d or "?" for d in stamps))


def classify(r):
    if r["method"] != "X-RAY DIFFRACTION":
        raise ValueError(r)
    stamps = r["collected"].split("|") if r["collected"] else []
    if len(stamps) != int(r["detectors"]):
        raise ValueError(r)
    dates = sorted({d for d in stamps if d != "?"})
    n = len(dates)
    old = r["deposit"]
    release = r["released"]
    if not release or not old or not dates or "?" in stamps:
        status = "incomplete"
    elif old > release or max(dates) > old:
        status = "inconsistent"
    elif min(dates) > END:
        status = "after"
    elif max(dates) <= END:
        status = "before_or_on"
    else:
        status = "mixed"
    return dict(unique_dates=n, status=status)


def source(ids, fetch, check):
    all_rows, manifest = [], []
    if fetch:
        RAW.mkdir(parents=True, exist_ok=True)
    for i in range(0, len(ids), 90):
        batch = ids[i:i+90]
        file = RAW / f"dates_{i//90:02}.json"
        if fetch and not file.exists():
            req = Request(URL, data=json.dumps({"query": QUERY, "variables": {"ids":batch}}).encode(),
                          headers={"Content-Type":"application/json","User-Agent":"AI4Bio-Noise-archive/1.0"})
            with urlopen(req, timeout=45) as stream:
                raw = stream.read()
        else:
            raw = file.read_bytes()
        reply = json.loads(raw)
        if reply.get("errors"):
            raise ValueError(reply["errors"])
        items = sorted(reply["data"]["entries"], key=lambda e: e["rcsb_id"])
        if [e["rcsb_id"] for e in items] != batch:
            raise ValueError(file)
        if fetch and not file.exists():
            file.write_bytes(raw)
        manifest.append(dict(file=file.name, sha256=sha256(raw).hexdigest(), bytes=len(raw),
                             url=URL, ids=" ".join(batch)))
        all_rows.extend(extract(e) for e in items)
    emit("sources.csv", manifest, check)
    emit("dates.csv", all_rows, check)


def classify_rows(raw, preds, historical):
    indexed = {r["pdb"]:r for r in raw}
    if len(indexed) != len(raw) or set(indexed) != {r["pdb"] for r in preds}:
        raise ValueError("archive coverage")
    result = []
    for r in preds:
        obs = indexed[r["pdb"]]
        original = historical[r["protein"],r["pdb"]]
        if (obs["released"] != original["released"] or obs["released"] <= END or
            any(r[k] != original[k] for k in ("gene","paper","state"))):
            raise ValueError("release or identity changed: " + r["pdb"])
        result.append({k:r[k] for k in ("protein","gene","paper","pdb","state")} | obs | classify(obs))
    return result


def grouped(rows, key):
    groups = defaultdict(list)
    for r in rows:
        groups[r[key]].append(r)
    return groups


def score(records, model):
    def p(r, state):
        return float(r[model+"_"+state])
    def loss(r):
        return sum((p(r, s) - (s == r["state"]))**2 for s in STATES)
    papers = grouped(records, "paper")
    brier = mean(mean(loss(r) for r in g) for g in papers.values())
    scores = defaultdict(list)
    for r, s in combinations(records,2):
        x, y = r["state"], s["state"]
        if x == y or r["paper"] == s["paper"]:
            continue
        d = (p(r,x)-p(r,y)) - (p(s,x)-p(s,y))
        scores[tuple(sorted((r["paper"],s["paper"])))].append(.5 if abs(d) <= 2.00001e-8 else int(d > 0))
    pairing = mean(mean(v) for v in scores.values()) if scores else ""
    return dict(brier=brier, paper_pairs=len(scores), entry_pairs=sum(map(len,scores.values())), pairing=pairing)


def aggregate(rows, label, detail, totals):
    by_protein = grouped(rows,"protein")
    for m in MODELS:
        local = []
        for protein, subset in sorted(by_protein.items()):
            local.append(dict(scope=label, model=m, protein=protein, gene=subset[0]["gene"], entries=len(subset),
                              papers=len(grouped(subset,"paper")), states=len(grouped(subset,"state")),
                              **score(subset,m)))
        detail.extend(local)
        paired = [r["pairing"] for r in local if r["pairing"] != ""]
        totals.append(dict(scope=label, model=m, proteins=len(local), entries=len(rows),
                           papers=len(grouped(rows,"paper")), brier=mean(r["brier"] for r in local),
                           paired=len(paired), paper_pairs=sum(r["paper_pairs"] for r in local),
                           entry_pairs=sum(r["entry_pairs"] for r in local),
                           pairing=mean(paired) if paired else ""))


def main():
    parser = argparse.ArgumentParser()
    for flag in ("fetch", "verify-local", "check"):
        parser.add_argument("--"+flag, action="store_true")
    args = parser.parse_args()
    results = HERE.parent / "results"
    preds = [r for r in read(results/"predictions.csv") if r["split"]=="time" and r["method"]=="vote"]
    if len(preds) != 264 or len({(r["protein"],r["pdb"]) for r in preds}) != 264:
        raise ValueError("different H032 panel")
    historical = {(r["protein"],r["pdb"]):r for r in read(HERE.parents[1]/"H027-rare-states/data/records.csv")}
    if args.fetch or args.verify_local:
        source(sorted({r["pdb"] for r in preds}), args.fetch, args.check)
    flow = classify_rows(read(HERE/"dates.csv"), preds, historical)
    emit("flow.csv", flow, args.check)
    print(Counter((r["status"], r["unique_dates"]) for r in flow))
    groups = grouped(flow,"gene")
    for gene in ("CDK2","EGFR","MET","BTK"):
        print(gene, Counter((r["status"],r["state"]) for r in groups[gene]))
    details, totals = [], []
    aggregate(preds, "released_after", details, totals)
    lookup = {r["model"]:r for r in read(results/"summary.csv")
              if r["split"]=="time" and r["method"]=="vote" and r["scope"]=="all"}
    for row in totals:
        for key in ("brier","pairing"):
            if abs(row[key]-float(lookup[row["model"]][key])) > 3e-8:
                raise ValueError((row,key))
    for status in ("after", "before_or_on"):
        subset = [r for r, f in zip(preds,flow) if f["status"] == status]
        aggregate(subset, status, details, totals)
    post = [r for r,f in zip(preds,flow) if f["status"] == "after"]
    relaxed = [r for r,f in zip(preds,flow) if f["status"] == "after" or
               (f["status"] == "inconsistent" and f["deposit"] <= f["released"]
                and all(END < stamp <= f["released"] for stamp in f["collected"].split("|")))]
    aggregate(relaxed, "allow_collection_after_deposit", details, totals)
    papers = {paper for paper, g in grouped(flow, "paper").items() if all(r["status"]=="after" for r in g)}
    aggregate([r for r in post if r["paper"] in papers], "all_targets_in_paper_after", details, totals)
    aggregate([r for r in post if r["gene"] != "CDK2"], "after_without_CDK2", details, totals)
    emit("scores.csv", totals, args.check)
    emit("proteins.csv", details, args.check)


if __name__ == "__main__":
    main()
