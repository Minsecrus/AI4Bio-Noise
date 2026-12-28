"""Compare fixed-budget rankings on the same historical scores, without refitting."""
import argparse
from collections import defaultdict
from math import fsum
from pathlib import Path

from records import WINDOWS, h24, load, require, save, strata

BUDGETS = (63,206,1185)
BONUSES = (0,.05,.10,.20,.40,"first")


def count(rows, key):
    return sum(r[key] for r in rows)


def rank(rows, bonus=0):
    if bonus=="first":
        return sorted(rows,key=lambda r:(-r["old"],-r["gap"],r["id"]))
    return sorted(rows,key=lambda r:(-r["gap"]-bonus*r["old"],r["id"]))


def totals(rows):
    marked = [r for r in rows if r["old"]]
    return dict(n=len(rows),old=len(marked),listed=count(rows,"listed"),old_hits=count(marked,"listed"),
                outside_hits=count(rows,"listed")-count(marked,"listed"),
                separated=count(rows,"separated"),time_n=count(rows,"r64"),time=count(rows,"time"),
                pho_n=count(rows,"ncsl"),pho=count(rows,"pho"))


def combined(rows):
    ordered = {bonus:rank(rows,bonus) for bonus in BONUSES}
    old = [r for r in ordered[0] if r["old"]]
    outside = [r for r in ordered[0] if not r["old"]]
    choices,curve = [],[]
    for n in BUDGETS:
        points = {}
        for k in range(min(n,len(old))+1):
            points[k] = totals(old[:k]+outside[:n-k])
            curve.append(points[k])
        for bonus,table in ordered.items():
            s = totals(table[:n])
            require(s == points[s["old"]],"within-group ranking")
            choices.append(dict(bonus=bonus,**s))
    return choices,curve


def partition(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[strata(r)].append(r)
    return groups


def replace(pool,n,flag,match,detail=None):
    """Work within the original allocation. Reduce both arms if a stratum runs short."""
    ranked = rank(pool)
    original = ranked[:n]
    groups = partition(ranked) if match else {():ranked}
    quotas = partition(original) if match else {():original}
    pieces = {k:[] for k in ("before","kept","out","in","after")}
    expected,free,tail = [],[],[]
    for key,selected in quotas.items():
        candidates = groups[key]
        allowed = [r for r in candidates if not r[flag]]
        take = min(len(selected),len(allowed))
        before = selected[:take]
        kept = [r for r in before if not r[flag]]
        drop = [r for r in before if r[flag]]
        after = allowed[:take]
        fill = after[len(kept):]
        blocks = dict(before=before,kept=kept,out=drop,**{"in":fill},after=after)
        for k,v in blocks.items():
            pieces[k].extend(v)
        if take:
            require(kept+fill == after and len(drop)==len(fill),"refill")
            success = count(before,"listed")
            expected.append(success*len(drop)/take)
            tail.append((take,success,len(drop)))
            free.append(count(candidates[take:take+len(drop)],"listed"))
        if detail is not None:
            detail.append(dict(context=key[0],lower=key[1],quota=len(selected),taken=take,
                               out_n=len(drop),out_hits=count(drop,"listed"),in_hits=count(fill,"listed"),
                               kept_hits=count(kept,"listed"),free_hits=free[-1] if take else 0))
    outside = count(pieces["out"],"listed")
    inside = count(pieces["in"],"listed")
    start = count(pieces["before"],"listed")
    expected_out = fsum(expected)
    reference = dict(requested=n,short=n-len(pieces["after"]),eligible=len(pool),excluded=count(pool,flag),
                     lost=outside,recovered=inside,change=inside-outside,random_lost=expected_out,
                     next_hits=sum(free),random_next=start-expected_out+sum(free),
                     random_fixed=start-expected_out+inside,tail=h24["upper_tail"](tail,outside))
    return pieces,reference


def tracking(r,role):
    t = {k:r[k] for k in ("id","context","lower","primary","ge","gt","listed","separated","opposite",
                           "near","peak","peak100","comparable")}
    t.update({k:r[k] if r["comparable"] else "" for k in (*WINDOWS,"region","ratio","open_left")})
    t.update(time=r["time"] if r["r64"] else "",pho=r["pho"] if r["ncsl"] else "",
             any_gene=r["any_gene"] if r["r64"] else "")
    return dict(role=role,**t)


def exchanges(pool):
    sizes,summary,detail,history = [],[],[],[]
    far = [r for r in pool if not (r["near"] or r["peak100"])]
    subsets = {"all":pool, "far":far, "far_no_strong":[r for r in far if not r["twice"]],
               "far_mapped_no_strong":[r for r in far if r["comparable"] and not r["twice"]],
               "far_mapped_no_window":[r for r in far if r["comparable"] and not r["window"]]}
    for scope,rows in subsets.items():
        for match in (True,False) if scope=="all" else (True,):
            for n in (count(rows,"primary"),) if match else BUDGETS:
                for flag in ("both","ge","gt") if scope=="all" else ("both",):
                    tag = dict(scope=scope,matching="strata" if match else "overall",rule=flag,budget=n)
                    main = match and scope=="all" and flag=="both"
                    pieces,ref = replace(rows,n,flag,match,detail if main else None)
                    sizes.append(dict(**tag,**ref))
                    for group,chosen in pieces.items():
                        summary.append(dict(**tag,group=group,**totals(chosen)))
                        if main and group in ("kept","out","in"):
                            history.extend(tracking(r,group) for r in chosen)
    return dict(changes=sizes,arms=summary,strata=detail,tracking=sorted(history,key=lambda x:x["id"]))


def earlier(pool):
    """Exclude all primary records from controls, even when tracing subsets of cases."""
    cases = [r for r in pool if r["primary"]]
    both = [r for r in cases if r["both"]]
    controls = [r for r in pool if not r["primary"]]
    result = []
    for label,sample in [("primary",cases),("both",both),("hit26",[r for r in both if r["listed"]]),
                         ("other109",[r for r in both if not r["listed"]])]:
        for key in ("near","peak","peak100",*WINDOWS,"open_left","any_gene"):
            mapping = {"near":None,"peak":None,"peak100":None,"any_gene":"r64"}.get(key,"comparable")
            for mode in ("all","both") if label!="primary" else ("all",):
                a = [r for r in sample if not mapping or r[mapping]]
                b = [r for r in controls if (not mapping or r[mapping]) and (mode=="all" or r["both"])]
                x,y = partition(a),partition(b)
                shared = x.keys() & y.keys()
                expected = fsum(len(x[k])*count(y[k],key)/len(y[k]) for k in shared)
                result.append(dict(group=label,control=mode,endpoint=key,total=len(sample),
                    mapped=len(a),hits=count(a,key),matched=sum(len(x[k]) for k in shared),
                    matched_hits=sum(count(x[k],key) for k in shared),
                    others=sum(len(y[k]) for k in shared),other_hits=sum(count(y[k],key) for k in shared),
                    expected=expected))
    return result


def within(pool):
    """Compare locations inside each previously published window, dropping ambiguous cases."""
    comparisons,detail = [],[]
    for scope in ("primary","both","far","has_hit"):
        groups = defaultdict(list)
        for r in pool:
            if not r["region"] or (scope=="far" and (r["near"] or r["peak100"])):
                continue
            if scope=="both" and r["primary"] and not r["both"]:
                continue
            groups[r["region"]].append(r)
        for endpoint in ("listed","separated"):
            blocks = []
            for region,group in sorted(groups.items()):
                cases = [r for r in group if r["primary"]]
                rest = [r for r in group if not r["primary"]]
                if not cases or (scope=="has_hit" and not count(group,endpoint)):
                    continue
                wt = sorted(group,key=lambda r:(-r["wt_mean"],r["id"]))[:len(cases)]
                blocks.append(dict(scope=scope,endpoint=endpoint,region=region,cases=len(cases),
                    hits=count(cases,endpoint),others=len(rest),other_hits=count(rest,endpoint),
                    wt_hits=count(wt,endpoint)))
            detail.extend(blocks)
            ok = [b for b in blocks if b["others"]]
            comparisons.append(dict(scope=scope,endpoint=endpoint,windows=len(blocks),
                total=count(blocks,"cases"),total_hits=count(blocks,"hits"),shared=len(ok),
                matched=count(ok,"cases"),hits=count(ok,"hits"),others=count(ok,"others"),
                other_hits=count(ok,"other_hits"),wt_hits=count(ok,"wt_hits"),
                expected=fsum(b["cases"]*b["other_hits"]/b["others"] for b in ok)))
    return dict(within=comparisons,windows=detail)


def localization(pool):
    """Exploratory check after seeing the small within-window comparison."""
    table,summary = [],[]
    for area in ("all","far"):
        groups = defaultdict(list)
        for r in pool:
            if r["region"] and (area=="all" or not (r["near"] or r["peak100"])):
                groups[r["region"]].append(r)
        multi = {k:v for k,v in groups.items() if len(v)>1}
        for endpoint in ("listed","separated"):
            ranking = []
            for k,g in sorted(multi.items()):
                gap = rank(g)[0]
                wt = min(g,key=lambda r:(-r["wt_mean"],r["id"]))
                ranking.append(dict(area=area,endpoint=endpoint,region=k,n=len(g),hits=count(g,endpoint),
                                    primary=int(any(r["primary"] for r in g)),gap_id=gap["id"],
                                    wt_id=wt["id"],gap=gap[endpoint],wt=wt[endpoint]))
            table.extend(ranking)
            for subset in ("all","primary","other"):
                keep = [b for b in ranking if subset=="all" or b["primary"]==(subset=="primary")]
                flat = [r for b in keep for r in multi[b["region"]]]
                size = len(keep)
                by_wt = sorted(flat,key=lambda r:(-r["wt_mean"],r["id"]))
                summary.append(dict(area=area,endpoint=endpoint,subset=subset,windows=size,
                    n=len(flat),hits=count(flat,endpoint),with_hits=sum(b["hits"]>0 for b in keep),
                    random=fsum(b["hits"]/b["n"] for b in keep),gap=count(keep,"gap"),wt=count(keep,"wt"),
                    same_pick=sum(b["gap_id"]==b["wt_id"] for b in keep),
                    both_hit=sum(b["gap"]*b["wt"] for b in keep),
                    gap_free=count(rank(flat)[:size],endpoint),wt_free=count(by_wt[:size],endpoint)))
    return dict(localization=summary,picks=table)


def analyses(rows):
    pool = rank([r for r in rows if not r["old"]])
    for n,key in zip(BUDGETS,("strict","primary","positive")):
        require(pool[:n]==[r for r in pool if r[key]],"H024 threshold")
    choices,curve = combined(rows)
    return dict(**exchanges(pool),policies=choices,allocations=curve,history=earlier(pool),
                **within(pool),**localization(pool))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--source",type=Path)
    p.add_argument("--check",action="store_true")
    args = p.parse_args()
    outputs = analyses(load(args.source,args.check))
    for name,items in outputs.items():
        save(name,items,args.check)
    print("H025 OK",outputs["changes"][0])
