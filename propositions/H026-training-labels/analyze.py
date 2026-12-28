"""Compare published disagreements with later evidence without pooling labels."""
import argparse
from collections import defaultdict
import csv
from math import fsum
from pathlib import Path
import runpy
import sys

BASE = Path(__file__).resolve().parent
src = runpy.run_path(str(BASE/"extract.py"))
csv_bytes,require = src["csv_bytes"],src["require"]
sys.path.insert(0,str(src["PRIOR"]))
try:
    upper_tail = runpy.run_path(str(src["PRIOR"]/"analyze.py"))["upper_tail"]
finally:
    sys.path.pop(0)


def save(folder,name,rows,check):
    p = BASE/folder/(name+".csv")
    data = [{k:format(v,".12g") if folder=="results" and type(v) is float else v
             for k,v in r.items()} for r in rows]
    buf = csv_bytes(data,list(rows[0]))
    if check:
        require(p.read_bytes().replace(b"\r\n",b"\n")==buf, str(p))
    else:
        p.parent.mkdir(exist_ok=True)
        p.write_bytes(buf)


def read(name):
    with (BASE/"data"/(name+".csv")).open(encoding="utf8") as f:
        return [{k:float(v) if k.startswith("score") else int(v) for k,v in row.items()}
                for row in csv.DictReader(f)]


def count(rows,col):
    return sum(t[col] for t in rows)


def rank_stats(rows,key,endpoint,n):
    """Same-budget score ordering, fractional credit for a tie spanning the cutoff."""
    wins,losses = ([r[key] for r in rows if r[endpoint]==v] for v in (1,0))
    if not wins or not losses:
        return "",len(wins) if n==len(rows) else n*len(wins)/len(rows)
    auc = fsum((x>y)+.5*(x==y) for x in wins for y in losses)/(len(wins)*len(losses))
    if not n:
        return auc,0
    border = sorted((r[key] for r in rows),reverse=True)[n-1]
    above = [r for r in rows if r[key]>border]
    tied = [r for r in rows if r[key]==border]
    return auc,count(above,endpoint)+(n-len(above))*count(tied,endpoint)/len(tied)


def adjustment(rows,call,endpoint,fields):
    by = defaultdict(list)
    for r in rows:
        by[tuple(r[f] for f in fields)].append(r)
    totals = [(len(g),count(g,endpoint),count(g,call)) for g in by.values()]
    hits = sum(r[call]*r[endpoint] for r in rows)
    return dict(strata=len(totals),with_choice=sum(0<d<n for n,k,d in totals),
                hits_in_choice=sum(k for n,k,d in totals if 0<d<n),
                expected=fsum(d*k/n for n,k,d in totals),tail=upper_tail(totals,hits),
                min_hits=sum(max(0,k+d-n) for n,k,d in totals),
                max_hits=sum(min(k,d) for n,k,d in totals))


def compare(rows,scope,endpoint,j=1):
    call = f"call{j}"
    group = [r for r in rows if r[endpoint]>=0]
    a = [r for r in group if r[call]]
    b = [r for r in group if not r[call]]
    h,g = count(a,endpoint),count(b,endpoint)
    auc,hits = rank_stats(group,f"score{j}",endpoint,len(a))
    raw = adjustment(group,call,endpoint,())
    return dict(label=rows[0]["label"],scope=scope,endpoint=endpoint,model=j,
                n=len(group),total=h+g,yes=len(a),yes_hit=h,no=len(b),no_hit=g,
                expected=raw["expected"],tail=raw["tail"],auc=auc,score_hits=hits)


def analyze(records,history):
    require(len(records)==2539 and len(history)==1308,"row counts")
    for r in records+history:
        require(0<=r["separated"]<=r["strong"]<=r["listed"]<=1 and
                0<=r["reverse"]<=r["listed"]-r["strong"] and r["alt"]<=r["listed"], "endpoints")
    for r in records:
        require(r["copies"]==1 and r["primary"]<=r["epi"] and r["fold"] in range(1,11),
                "benchmark subset")
        require(r["gene"] in (0,1,2) and bool(r["end"])==(r["gene"]==1),"annotation")
        require(all(r[f"call{i}"] in (0,1) and 0<=r[f"score{i}"]<=1 for i in range(1,6)),"score")
        r["s4_any"] = int(r["s4"]>=1) if r["s4"]>=0 else -1
        r["s4_higher"] = int(r["s4"]>=2) if r["s4"]>=0 else -1
        r["dist_bin"] = sum(r["distance"]>=d for d in (0,1,10,42))
    comparisons,controls,details,baselines = [],[],[],[]
    for label in (0,1):
        cohort = [r for r in records if r["label"]==label]
        require(len(cohort)==(1306 if label else 1233),"benchmark classes")
        for j in range(1,6):
            for endpoint in ("listed","strong"):
                comparisons.append(compare(cohort,"all",endpoint,j))
        for endpoint in ("time","bound","separated","reverse","alt","s4_any","s4_higher"):
            comparisons.append(compare(cohort,"all",endpoint))
        scopes = {"annotated":[r for r in cohort if r["gene"]],
                  "unique":[r for r in cohort if r["gene"]==1],
                  "outside_extended":[r for r in cohort if not r["extended"]],
                  "epi":[r for r in cohort if r["epi"]]}
        if label:
            scopes.update({f"distance_{j}":[r for r in cohort if r["dist_bin"]==j]
                           for j in range(1,5)})
        else:
            scopes.update(far=[r for r in cohort if not r["near"]],
                          unique_far=[r for r in cohort if not r["near"] and r["gene"]==1],
                          no_epi=[r for r in cohort if not r["epi"]],
                          primary=[r for r in cohort if r["primary"]],
                          unlisted=[r for r in cohort if not r["listed"]])
        for scope,rows in scopes.items():
            for endpoint in ("listed","strong","time"):
                comparisons.append(compare(rows,scope,endpoint))
        for fields in [(),("fold",),("gene","end"),("context","extended"),
                       ("gene","end","context","extended"),("gene","end","context","extended","fold"),
                       ("dist_bin",)]:
            for ep in ("listed","strong","time"):
                pool = [r for r in cohort if r[ep]>=0]
                controls.append(dict(label=label,fields="+".join(fields) or "none",endpoint=ep,
                            **adjustment(pool,"call1",ep,fields)))
        for name in ("fold","extended","gene","end"):
            for key in sorted({r[name] for r in cohort}):
                rows = [r for r in cohort if r[name]==key]
                details.append(dict(field=name,value=key,**compare(rows,"subset","listed")))
        for scope,rows in (("all",cohort),("annotated",scopes["annotated"]),("unique",scopes["unique"])):
            for ep in ("listed","strong"):
                d = count(rows,"call1")
                a = [r for r in rows if r["extended"]]
                b = [r for r in rows if not r["extended"]]
                require(len(a)<=d,"baseline quota")
                baselines.append(dict(label=label,scope=scope,endpoint=ep,n=len(rows),budget=d,
                    observed=sum(r[ep]*r["call1"] for r in rows),extended=len(a),hits=count(a,ep),
                    rest=len(b),rest_hits=count(b,ep),fill=count(a,ep)+(d-len(a))*count(b,ep)/len(b)))
    hist = []
    for sample,sub in [("all",history),("measured",[r for r in history if r["s4"]>=0]),
                       ("outside",[r for r in history if r["s4"]<0]),
                       ("s4_missing",[r for r in history if r["s4"]==-1]),
                       ("s4_absent",[r for r in history if r["s4"]==-2])] + [
                       (f"group_{j}",[r for r in history if r["s4"]==j]) for j in range(5)]:
        for group,rows in [("all",sub),("le41",[r for r in sub if r["distance"]<=41]),
            ("gt41",[r for r in sub if r["distance"]>41]),
            ("gt100",[r for r in sub if r["distance"]>100]),
            ("actual_gt41",[r for r in sub if r["actual"]>41]),
            ("direct",[r for r in sub if r["direct"]])]:
            if rows:
                hist.append(dict(sample=sample,group=group,n=len(rows),
                     max_distance=max(r["distance"] for r in rows),
                     **{k:count(rows,k) for k in ("listed","strong","separated","reverse","alt","peak")},
                     both=sum(r["peak"]*r["listed"] for r in rows)))
    # Post hoc: check genuine author-reported adjudications separately from non-listing.
    reviewed = []
    direct = [r for r in history if r["direct"]]
    pool = [r for r in records if r["label"] and r["distance"]>100 and r["s4"]==0]
    for j,h in enumerate(sorted(direct,key=lambda r:-r["distance"]),1):
        require(h["s4"]==0 and sum(a["distance"]==h["distance"] and a["s4"]==0
                    for a in history)==1, "nonunique link to panel S3D")
        hits = [r for r in pool if r["distance"]==h["distance"]]
        require(len(hits)<=1,"direct duplicate")
        reviewed.append(dict(column=j,distance=h["distance"],benchmark=len(hits),
                   **{f"call{i}":hits[0][f"call{i}"] if hits else "" for i in range(1,6)},
                   listed=h["listed"],pool=len(pool),pool_negative=len(pool)-count(pool,"call1")))
    return dict(comparisons=comparisons,controls=controls,details=details,
                baselines=baselines,distances=hist,reviewed=reviewed)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--source",type=Path)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    if args.source:
        for name,rows in src["rebuild"](args.source).items():
            save("data",name,rows,args.check)
    data=analyze(read("records"),read("history"))
    for name,rows in data.items():
        save("results",name,rows,args.check)
    print(data["comparisons"][0])


if __name__=="__main__":
    main()
