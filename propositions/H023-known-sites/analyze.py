"""Test H023 using compact tables, optionally verifying all inputs from author files."""
import argparse
from collections import defaultdict
import csv
import io
from math import fsum, isclose
from pathlib import Path

from metrics import CUTS, FIELDS, FOLDS, ORDER, band, call, keep, per_site, require, settings, sums

BASE = Path(__file__).resolve().parent
DATA, OUT = BASE/"data", BASE/"results"
H22 = BASE.parent/"H022-error-information"


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def save(path, rows, check):
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if check:
        require(path.read_text(encoding="utf8") == out.getvalue(), f"mismatch: {path}")
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(out.getvalue().encode())


def close(a,b):
    require(isclose(a,b,rel_tol=2e-9,abs_tol=1e-9), f"{a} != {b}")


def marked_data():
    info, = read(DATA/"alignment.csv")
    rows = read(DATA/"marked.csv")
    require(len(rows) == int(info["marked"]) == int(info["plus"])+int(info["minus"]), "marked set")
    require(len(rows)+int(info["unmarked"]) == int(info["shared"]) == 61163, "intersection")
    require(len(rows)+int(info["outside"]) == int(info["reference"]) == 1308, "reference size")
    positions = []
    for i,r in enumerate(rows,1):
        v,h = tuple(float(r[k]) for k in ORDER), tuple(int(r["n_"+k]) for k in ORDER)
        require(i==int(r["id"]) and 0<=min(v)<=max(v)<=1 and min(h)>0, "marked row")
        positions.append((v,h,int(r["context"])))
    comparison = read(DATA/"classification.csv")
    for r in comparison:
        require(int(r["in_called"])+int(r["in_other"])==len(rows) and
                int(r["out_called"])+int(r["out_other"])==int(info["unmarked"]), "Table 4 margins")
    require([r["method"] for r in comparison]==["supplement_4","pseudocode_ge","prose_gt"], "rules")
    for r,inc in zip(comparison[1:],(True,False)):
        require(sum(call(v,inc) for v,_,_ in positions)==int(r["in_called"]), "classification count")
    return positions


def fold(cut,rule,w,k,tag,a):
    n = int(a["n"])
    wt,ko,y,x,yy,xx,xy = (float(a[f])/n for f in FIELDS)
    close(y,wt-ko)
    return dict(cut=cut, selection=rule, group=tag, wt_out=w+1, ko_out=k+1, n=n,
                wt=wt, ko=ko, delta=y, old_mean=x, zero=yy, site=yy+xx-2*xy,
                uniform=yy+x*x-2*x*y, centered_cross=xy-x*y, wt_sse_saved=a["wt_sse_saved"])


def folds(marked):
    inputs = read(DATA/"unmarked.csv")
    prior = read(H22/"data/moments.csv")
    transfer = read(H22/"data/transfer.csv")
    require(len(inputs)==len(list(settings())), "missing fold")
    for row,(cut,rule,w,k) in zip(inputs,settings()):
        require([row[t] for t in ("cut","selection","wt_out","ko_out")] ==
                list(map(str,[cut,rule,w+1,k+1])), "unmarked fold key")
        selected = [v for v,h,_ in marked if keep(h,cut,w,k,rule)]
        a = sums(selected,w,k,float(row["overall_wt"]) if cut==1 else None)
        b = {f:float(row[f]) for f in FIELDS}
        b.update(n=int(row["n"]),wt_sse_saved=float(row["wt_sse_saved"]) if cut==1 else "")
        yield fold(cut,rule,w,k,"marked",a)
        yield fold(cut,rule,w,k,"unmarked",b)
        if rule=="all_six":
            c = {t:a[t]+b[t] for t in ("n",*FIELDS)}
            c["wt_sse_saved"] = a["wt_sse_saved"]+b["wt_sse_saved"] if cut==1 else ""
            def lookup(table):
                return next(r for r in table if [int(r[t]) for t in ("min_depth","wt_out","ko_out")]==[cut,w+1,k+1])
            old = lookup(prior)
            for name,field in zip(("n",*FIELDS[2:]),("n","target_sum","estimate_sum","target_sq","estimate_sq","cross")):
                close(c[name],float(old[field]))
            if cut==1:
                ref = lookup(transfer)
                close(c["wt_sse_saved"],float(ref["wt_global_sse"])-float(ref["ko_site_sse"]))
            yield fold(cut,rule,w,k,"all",c)


def summarize(rows):
    batches = defaultdict(list)
    for r in rows:
        batches[r["cut"],r["selection"],r["group"]].append(r)
    for (cut,rule,tag),batch in batches.items():
        require(len(batch)==9, "fold count")
        n = [a["n"] for a in batch]
        m = {t:fsum(a[t]*a["n"] for a in batch)/sum(n)
             for t in ("wt","ko","delta","zero","site","uniform","centered_cross")}
        def wins(a,b):
            return sum(r[a]<r[b] for r in batch)
        yield dict(cut=cut,selection=rule,group=tag,min_n=min(n),max_n=max(n),site_folds=sum(n),**m,
                   site_vs_zero=m["site"]/m["zero"]-1, uniform_vs_zero=m["uniform"]/m["zero"]-1,
                   site_vs_uniform=m["site"]/m["uniform"]-1,
                   beat_zero=wins("site","zero"),mean_beat_zero=wins("uniform","zero"),
                   beat_uniform=wins("site","uniform"),
                   wt_sse_saved=fsum(a["wt_sse_saved"] for a in batch)/9 if cut==1 else "")


def context_test(marked,summary):
    """Post hoc. Same position vs a prior mean within each of six stored contexts."""
    batches = defaultdict(list)
    for cut,rule,w,k in settings():
        groups = defaultdict(list)
        for v,h,g in marked:
            if keep(h,cut,w,k,rule):
                old = fsum(v[i+3] for i in range(3) if i!=w)/2-fsum(v[i] for i in range(3) if i!=k)/2
                groups[g].append((old,v[w+3]-v[k]))
        require(len(groups)==6,"context classes")
        losses = [[],[],[]]
        for pairs in groups.values():
            avg = fsum(x for x,_ in pairs)/len(pairs)
            for x,y in pairs:
                for target,p in zip(losses,(x,avg,(x+avg)/2)):
                    target.append((p-y)**2)
        batches[cut,rule].append([len(losses[0]),*(fsum(a) for a in losses)])
    for (cut,rule),batch in batches.items():
        n,site,ctx,half = map(fsum,zip(*batch))
        ref = next(r for r in summary if r["group"]=="marked" and r["cut"]==cut and r["selection"]==rule)
        close(n,ref["site_folds"])
        close(site/n,ref["site"])
        yield dict(cut=cut,selection=rule,site_folds=int(n),site=site/n,context=ctx/n,half=half/n,
                   site_vs_context=site/ctx-1,half_vs_context=half/ctx-1,
                   beat_context=sum(a<b for _,a,b,c in batch),half_beat_context=sum(c<b for _,a,b,c in batch))


def deletion_bound(pairs,limit):
    """Total gain of site over group mean after at most limit deletions, refitting each fold."""
    n = len(pairs)
    require(0 < limit < n, "deletion budget")
    # Each column is an old prediction X and held-out outcome Y for one split.
    cells = list(zip(*pairs))
    mx = [fsum(x for x,y in col)/n for col in cells]
    my = [fsum(y for x,y in col)/n for col in cells]
    a, b, c = [], [], []
    for record in pairs:
        terms = []
        for (x,y),p,q in zip(record,mx,my):
            u,v = x-p,y-q
            gain = (y-p)**2-(y-x)**2
            terms.append((gain-2*u*(q-p), v*v, (u-v)**2))
        linear, low, high = [fsum(t)/len(record) for t in zip(*terms)]
        a.append(linear)
        b.append(low)
        c.append(high)
    def largest(values):
        return fsum(sorted((max(0,t) for t in values),reverse=True)[:limit])
    total = fsum(a)
    lower = total-largest(a)-limit*largest(b)/(n-limit)
    upper = total+largest(-t for t in a)+limit*largest(c)/(n-limit)
    # Exhibit an actual subset, since a bound crossing zero does not prove reversal.
    drop = set(sorted(range(n),key=a.__getitem__,reverse=True)[:limit])
    changed = []
    for col in cells:
        left = [pair for i,pair in enumerate(col) if i not in drop]
        p = fsum(x for x,y in left)/len(left)
        changed.append(fsum((y-p)**2-(y-x)**2 for x,y in left))
    witness = fsum(changed)/len(changed)
    require(lower <= witness <= upper, "deletion interval")
    return dict(n=n,limit=limit,gain=total,lower=lower,upper=upper,example=witness),sorted(drop)


def deletion_checks(marked,summary):
    for cut in CUTS:
        pairs,ids = [],[]
        for i,(v,h,_) in enumerate(marked,1):
            if min(h)<cut:
                continue
            ids.append(i)
            delta = (fsum(v[3:])-fsum(v[:3]))/3
            ys = [v[w+3]-v[k] for w,k in FOLDS]
            pairs.append([((3*delta-y)/2,y) for y in ys])
        out,drop = deletion_bound(pairs,6)
        ref = next(r for r in summary if r["group"]=="marked" and r["cut"]==cut and r["selection"]=="all_six")
        close(out["gain"],len(pairs)*(ref["uniform"]-ref["site"]))
        # Site SSE can only decrease on deletion. Translate the guaranteed sign into a relative bound.
        bound = max(0,out["lower"])+min(0,out["upper"])
        yield dict(cut=cut,**out,example_ids=" ".join(str(ids[i]) for i in drop),
                   guaranteed_gain_fraction=bound/(ref["site"]*len(pairs)+bound) if bound else "")


def diagnose(marked,summary):
    strata = read(DATA/"strata.csv")
    bins = defaultdict(list)
    for v,h,c in marked:
        bins[c,band(min(h))].append(per_site(v))
    require(len(bins)==len(strata),"stratum count")
    for s in strata:
        group = bins.pop((int(s["context"]),int(s["lower"])))
        require(len(group)==int(s["n_marked"]) and int(s["n_unmarked"])>0,"stratum size")
        for idx,t in enumerate(("wt","ko","delta","zero","site")):
            close(fsum(a[idx] for a in group)/len(group),float(s["marked_"+t]))
    for cut in CUTS:
        group = [s for s in strata if int(s["lower"])>=cut]
        n = sum(int(s["n_marked"]) for s in group)
        ref = next(r for r in summary if r["selection"]=="all_six" and r["cut"]==cut and r["group"]=="marked")
        require(n==ref["min_n"]==ref["max_n"], "stratum counts")
        def avg(t):
            return fsum(float(s[t])*int(s["n_marked"]) for s in group)/n
        for name in ("delta","wt","ko","zero","site"):
            close(avg("marked_"+name),ref[name])
        ranking = {}
        for t in ("wt","ko","delta"):
            ranking[t+"_rank"] = fsum(int(s[t+"_wins2"])/(2*int(s["n_unmarked"])) for s in group)/n
            require(0 <= ranking[t+"_rank"] <= 1, "rank range")
        gains = sorted(z-site for v,h,_ in marked if min(h)>=cut
                       for *_,z,site in [per_site(v)])
        close(fsum(gains)/n,ref["zero"]-ref["site"])
        # Sensitivity only: what if 6 of these records did not count?
        yield dict(cut=cut,n=n,strata=len(group),controls=sum(int(r["n_unmarked"]) for r in group),
                   marked_delta=ref["delta"],matched_delta=avg("unmarked_delta"),
                   matched_zero=avg("unmarked_zero"),matched_site=avg("unmarked_site"),
                   matched_change=avg("unmarked_site")/avg("unmarked_zero")-1,**ranking,
                   saved=fsum(gains),without_top6=fsum(gains[:-6]),without_bottom6=fsum(gains[6:]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,help="path containing H021 and H023 author files")
    p.add_argument("--check",action="store_true",help="verify without updating any file")
    args = p.parse_args()
    if args.source:
        from extract import extract
        for name,rows in extract(args.source).items():
            save(DATA/(name+".csv"),rows,args.check)
    marked = marked_data()
    detail = list(folds(marked))
    summary = list(summarize(detail))
    checks = list(diagnose(marked,summary))
    context = list(context_test(marked,summary))
    deletion = list(deletion_checks(marked,summary))
    for name,table in (("folds",detail),("summary",summary),("sensitivity",checks),("context",context),
                       ("deletion",deletion)):
        rounded = [{k:format(x,".11g") if isinstance(x,float) else x for k,x in r.items()} for r in table]
        save(OUT/(name+".csv"),rounded,args.check)
    print(f"H023 OK: {len(marked)} marked, {len(detail)} fold/group rows, {len(checks)} matched comparisons")


if __name__=="__main__":
    main()
