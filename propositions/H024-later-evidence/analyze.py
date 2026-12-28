"""Retrospective comparison of frozen 2019 score decisions with later publications."""
import argparse
from collections import defaultdict
import csv
from math import comb, fsum
from pathlib import Path

from evidence import extract, parent
from freeze import BASE, CUTS, RULES, csv_bytes, frozen, require, strata

REGIONS = ("pho", "high", "independent", "inclusive")
TIMES = ("time", "t1", "t3", "t5", "t7", "t9", "pc")
ENDPOINTS = ("listed","strong","separated","opposite","mi_gene",*REGIONS,*TIMES)


def table(name):
    with (BASE/"data"/(name+".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def observations(rows, context, matches):
    require(len(rows) == len(context) == 61163, "cohort")
    evidence = {int(r["id"]):r for r in matches}
    require(len(evidence) == len(matches) == 478, "S3 links")
    for i,(r,extra) in enumerate(zip(rows,context),1):
        require(i == r["id"] == int(extra["id"]), "row order")
        r.update({k:int(v) for k,v in extra.items()})
        m = evidence.get(i)
        r.update(listed=int(bool(m)), strong=0, separated=0, opposite=0, s3_gene=0, by_mean=0)
        if m:
            v = [float(m[k]) for k in ("w1","w2","w3","k1","k2","k3")]
            strong, separate, opposite = parent(v[:3],v[3:])
            r.update(strong=strong, separated=strong*separate, opposite=opposite,
                     s3_gene=int(m["s3_gene"]), by_mean=int(m["by_mean"]))
        r["time"] = int(bool(r["times"] & 31))
        for j,t in enumerate(TIMES[1:]):
            r[t] = (r["times"] >> j) & 1
        require(r["r64"] or not r["times"], "time without mapping")
        require(r["ncsl"] or not any(r[t] for t in REGIONS), "Pho92 without mapping")
        require(r["mi_gene"] <= r["mi_any"], "miCLIP")
    return rows


def upper_tail(totals, observed):
    """Sum of independent stratum hypergeometrics, with last bin absorbing the tail."""
    dist = [1.]
    for n, k, draws in totals:
        if not k or not draws:
            continue
        lo, hi = max(0, draws-(n-k)), min(k,draws)
        den = comb(n,draws)
        mass = [(j, comb(k,j)*comb(n-k,draws-j)/den) for j in range(lo,hi+1)]
        new = [0.]*(1+min(observed,len(dist)-1+hi))
        for i,p in enumerate(dist):
            for j,q in mass:
                new[min(i+j,observed)] += p*q
        dist = new
    require(abs(fsum(dist)-1) < 1e-10, "tail sum")
    return dist[observed] if observed < len(dist) else 0.


def available(r,t):
    if t in REGIONS:
        return r["ncsl"]
    if t in TIMES:
        return r["r64"]
    if t == "mi_gene":
        return r["gene"] > 0
    return True


def compare(rows, rule, t, subset="all", detail=None):
    counts = defaultdict(lambda: [0,0,0,0])
    for r in rows:
        if r["old"] or r["lower"] < CUTS.get(rule,1) or not available(r,t):
            continue
        if subset == "far" and r["near"]:
            continue
        if subset in ("end","gene","unique") and not r["gene"]:
            continue
        if subset == "mi_any" and not r["mi_any"]:
            continue
        if subset == "unlisted" and r["listed"]:
            continue
        if subset == "called" and not r["ge"]:
            continue
        key = strata(r) + ((r["end"],) if subset == "end" else ())
        if subset == "gene":
            key = (r["gene"],)
        s = counts[key]
        j = 0 if r[rule] else 2
        s[j] += 1
        s[j+1] += r[t]
    if detail is not None:
        for key,(a,b,c,d) in sorted(counts.items()):
            detail.append(dict(context=key[0],lower=key[1],candidates=a,hits=b,others=c,other_hits=d))
    groups = [(a,b,c,d) for a,b,c,d in counts.values() if a and c]
    n, hits, controls, chits = (sum(g[i] for g in groups) for i in range(4))
    total, successes, others, other_hits = (sum(g[i] for g in counts.values()) for i in range(4))
    require(n > 0 and controls > 0, "empty comparison")
    projected = fsum(a*d/c for a,_,c,d in groups)
    tail = upper_tail([(a+c,b+d,a) for a,b,c,d in groups], hits)
    return dict(rule=rule, endpoint=t, subset=subset, candidates=total, hits=successes,
                others=others, other_hits=other_hits, strata=len(groups), compared=n, matched_hits=hits,
                controls=controls, control_hits=chits, predicted=projected, rate=hits/n,
                weighted=projected/n, difference=(hits-projected)/n,
                ratio=hits/projected if projected else "", upper=tail)


def historical(rows, calls):
    flags = {int(q["id"]): q for q in calls}
    require(len(flags) == len(calls), "duplicate call")
    result = []
    for flag,expected in [("ge", (114,6598)),("gt", (113,6535))]:
        for r in rows:
            r[flag] = int(flags.get(r["id"],{}).get(flag,0))
        require(tuple(sum(r[flag] for r in rows if r["old"] == g) for g in (1,0)) == expected,
                "H023 reconstructed totals")
        for name,group in [
                ("all", [r for r in rows if not r["old"]]),
                ("eligible", [r for r in rows if not r["old"] and r["lower"]>=10]),
                ("primary", [r for r in rows if r["primary"]])]:
            for state in (1,0):
                subset = [r for r in group if r[flag] == state]
                result.append(dict(rule=flag, group=name, called=state, n=len(subset),
                                   listed=sum(r["listed"] for r in subset),
                                   separated=sum(r["separated"] for r in subset),
                                   time_mapped=sum(r["r64"] for r in subset),
                                   time=sum(r["time"] for r in subset)))
    return result


def analyses(rows, calls):
    history = historical(rows, calls)
    require(sum(r["old"] for r in rows) == 369, "marked")
    cases = [r for r in rows if r["primary"]]
    require(len(cases)==206, "cases")
    detail = []
    comparisons = [compare(rows, "primary", "listed", detail=detail)]
    for t in ENDPOINTS[1:]:
        comparisons.append(compare(rows, "primary", t))
    for rule in RULES[1:]:
        for t in ("listed","separated","time","pho"):
            comparisons.append(compare(rows, rule, t))
    for subset in ("far","end","unique","gene"):
        for t in ("listed","separated","time","pho","pc"):
            comparisons.append(compare(rows,"primary",t,subset))
    comparisons.append(compare(rows,"primary","mi_gene","mi_any"))
    for t in ("time","pc","pho","mi_gene"):
        comparisons.append(compare(rows,"primary",t,"unlisted"))
    for t in ("listed", "separated", "time"):
        comparisons.append(compare(rows,"primary",t,"called"))
        for rule in ("ge","gt"):
            comparisons.append(compare(rows,rule,t))
    coverage = []
    for group,selection in [
            ("old", [r for r in rows if r["old"]]),
            ("unmarked", [r for r in rows if not r["old"]]),
            ("eligible", [r for r in rows if not r["old"] and r["lower"] >= 10]),
            ("primary", cases), ("listed", [r for r in cases if r["listed"]]),
            ("separated", [r for r in cases if r["separated"]]),
            ("outside", [r for r in cases if not r["listed"]]),
            ("both_calls", [r for r in cases if r["ge"] and r["gt"]]),
            ("both_calls_separated", [r for r in cases if r["ge"] and r["gt"] and r["separated"]]),
            ("both", [r for r in cases if r["wt"]]),
            ("gap_only", [r for r in cases if not r["wt"]]),
            ("wt_only", [r for r in rows if r["wt"] and not r["primary"]])]:
        for t in ENDPOINTS:
            valid = [r for r in selection if available(r,t)]
            coverage.append(dict(group=group,endpoint=t,n=len(selection),mapped=len(valid),
                                 hits=sum(r[t] for r in valid),unmapped=len(selection)-len(valid)))
    candidates = []
    for r in cases:
        out = {k:r[k] for k in ("id","context","lower","strict","wt","ge","gt","near","gene","end","s3_gene")}
        out.update({t:r[t] if available(r,t) else "" for t in ENDPOINTS})
        candidates.append(out)
    return {"comparisons":comparisons,"strata":detail,"coverage":coverage,"candidates":candidates,
            "historical":history}


def save(folder, name, rows, check):
    path = BASE / folder / (name+".csv")
    formatted = [{k:format(v,".12g") if isinstance(v,float) and folder=="results" else v
                  for k,v in r.items()} for r in rows]
    contents = csv_bytes(formatted,list(rows[0]))
    if check:
        require(contents == path.read_bytes().replace(b"\r\n",b"\n"), str(path))
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(contents)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    cohort, index = frozen(args.source)
    if index is not None:
        data = extract(args.source,index)
        for name,values in data.items():
            save("data",name,values,args.check)
    else:
        data = {name:table(name) for name in ("context","matches","calls")}
    results = analyses(observations(cohort,data["context"],data["matches"]),data["calls"])
    for name,values in results.items():
        save("results",name,values,args.check)
    print("H024 OK",results["comparisons"][0])
