"""H022. Standard library, offline by default. Optional re-extraction from source files."""
import argparse
import csv
import io
from math import ceil, fsum, isclose
from pathlib import Path
from extract import FEATURES, KNOWN_COUNT, check, extract

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/"data"/(name+".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def save(folder, name, rows, verify):
    f = HERE/folder/(name+".csv")
    buf = io.StringIO()
    csv.writer(buf, lineterminator="\n").writerows(rows)
    if verify:
        check(f.read_text(encoding="utf-8") == buf.getvalue(), "stale "+name)
    else:
        f.parent.mkdir(exist_ok=True)
        f.write_text(buf.getvalue(), encoding="utf-8", newline="\n")


def pairs(rows):
    data = {}
    for r in rows:
        i = r["ref"], r["pair"]
        s = int(r["state"])
        a = data.setdefault(i, {})
        check(s in (0, 1) and s not in a, "duplicate state")
        check(len(r["positive_calls"]) == len(FEATURES) and set(r["positive_calls"]) <= set("01"), "calls")
        check(all(0 <= float(r[x]) <= 1 for x in FEATURES.values()), "score bounds")
        a[s] = r
    check(len(data) == 97 and all(set(a) == {0, 1} for a in data.values()), "incomplete pairs")
    refs = sorted({k[0] for k in data})
    check(len(refs) == 4, "reference count")
    out = [["scope", "arm", "positions", "brier", "offset", "separation", "ranked", "tied",
            "wrong", "call_threshold_disagree", "gain_vs_current", "better", "worse",
            "wrong_to_right", "right_to_wrong"]]
    for scope in ["all", *refs, *["except_"+x for x in refs]]:
        group = [a for (ref, _), a in data.items()
                 if scope in ("all", ref) or (scope.startswith("except_") and scope != "except_"+ref)]
        n = len(group)
        def errors(name):
            return [((1-float(a[1][name]))**2+float(a[0][name])**2)/2 for a in group]
        base = errors("current")
        for j, name in enumerate(FEATURES.values()):
            losses = errors(name)
            brier = fsum(losses)/n
            pm = [(float(a[1][name]), float(a[0][name])) for a in group]
            offset = fsum((p+u-1)**2 for p,u in pm)/(4*n)
            separation = fsum((1-p+u)**2 for p,u in pm)/(4*n)
            check(isclose(brier, offset+separation, abs_tol=1e-12), "pair identity")
            calls = [(int(r["positive_calls"][0]) != s, int(r["positive_calls"][j]) != s,
                      int(r["positive_calls"][j]) != (float(r[name]) > .5))
                     for a in group for s,r in a.items()]
            out.append([scope, name, n, brier, offset, separation, sum(p>u for p,u in pm),
                        sum(p==u for p,u in pm), sum(c[1] for c in calls), sum(c[2] for c in calls),
                        1-fsum(losses)/fsum(base), sum(l<b for l,b in zip(losses, base)),
                        sum(l>b for l,b in zip(losses, base)), sum(a and not b for a,b,_ in calls),
                        sum(b and not a for a,b,_ in calls)])
    return out


def ablations(rows):
    out = [["dataset", "baseline", "error_before", "error_joint", "gain", "low_round",
            "high_round", "delta_sen", "delta_spe", "delta_auc", "delta_aupr"]]
    lookup = {(r["dataset"], r["feature"]):r for r in rows}
    check(len(lookup) == len(rows) == 9, "ablation rows")
    for dataset in ("Arabidopsis", "Humans", "IVT"):
        j = lookup[dataset,"BE+RS"]
        for arm in ("RS","BE"):
            b = lookup[dataset,arm]
            a, z = 1-float(b["acc"]), 1-float(j["acc"])
            check(min(a,z) > .00005, "zero denominator")
            out.append([dataset, arm, a, z, 1-z/a, 1-(z+.00005)/(a-.00005),
                        1-(z-.00005)/(a+.00005),
                        *[float(j[k])-float(b[k]) for k in ("sen","spe","auc","aupr")]])
    return out


def yeast(moments, recurrence, control):
    out = [["depth", "n", "triple", "random", "context", "context_depth", "fold_vs_depth",
            "control_mse_global", "control_mse_site", "control_gain", "control_wins",
            "diff_mse_zero", "diff_mse_global", "diff_mse_site", "gain_vs_zero",
            "gain_vs_global", "wins_vs_zero", "wins_vs_global", "mean_product",
            "mean_centered_product", "min_gain", "max_gain", "estimate_mse_zero",
            "posthoc_scale", "posthoc_max_gain"]]
    paths = [["depth","wt_out","ko_out","diff_mse_zero","diff_mse_global","diff_mse_site",
              "gain_vs_zero","gain_vs_global","product","centered_product"]]
    check([int(r["min_depth"]) for r in recurrence]==[1,5,10], "cutoffs")
    for r in recurrence:
        cutoff, n = r["min_depth"], int(r["n"])
        c = [v for v in control if v["min_depth"] == cutoff]
        m = [v for v in moments if v["min_depth"] == cutoff]
        check(len(c)==3 and {int(v["held_out"]) for v in c}=={1,2,3}, "control folds")
        check(len(m)==9 and {(int(v["wt_out"]),int(v["ko_out"])) for v in m}
              == {(w,k) for w in range(1,4) for k in range(1,4)}, "contrast folds")
        check(all(int(v["n"]) == n for v in c+m), "matched populations")
        g, s = [fsum(float(v[key]) for v in c)/(3*n) for key in ("global_sse","same_position_sse")]
        hits = sum(float(v["global_sse"])>float(v["same_position_sse"]) for v in c)
        totals = []
        for v in m:
            t, e, q, h, x = (float(v[z])/n for z in ("target_sum","estimate_sum","target_sq","estimate_sq","cross"))
            baseline, site = q-2*t*e+e*e, q+h-2*x
            check(min(baseline, q)>0 and site>=0 and x*x<=q*h+1e-10, "invalid moments")
            totals.append((q,baseline,site,x,x-t*e))
            paths.append([cutoff,v["wt_out"],v["ko_out"],q,baseline,site,1-site/q,1-site/baseline,x,x-t*e])
        a,b,z,x,cx = (fsum(col)/9 for col in zip(*totals))
        v = fsum(float(u["estimate_sq"]) for u in m)/(9*n)
        check(v>0 and isclose(z, a+v-2*x, abs_tol=1e-12), "contrast identity")
        random = int(r["ko1"])*int(r["ko2"])*int(r["ko3"])/(n*n)
        triple, adj = int(r["all_ko"]), float(r["within_depth_expected"])
        ratios = [1-u[2]/u[0] for u in totals]
        out.append([cutoff,n,triple,random,float(r["within_context_expected"]),adj,triple/adj,
                    g,s,1-s/g,hits,a,b,z,1-z/a,1-z/b,sum(u[2]<u[0] for u in totals),
                    sum(u[2]<u[1] for u in totals),x,cx,min(ratios),max(ratios),v,x/v,x*x/(v*a)])
    return out, paths


def transfer(rows):
    out = [["min_depth","n","wt_global","wt_site","ko_site","ko_shifted",
            "gain_wt","gain_ko","gain_shifted","wins_ko","wins_ko_over_wt_site"]]
    for cut in ("1","5","10"):
        group = [r for r in rows if r["min_depth"]==cut]
        check(len(group)==9 and len({(v["wt_out"],v["ko_out"]) for v in group})==9, "transfer folds")
        n = int(group[0]["n"])
        check(all(int(v["n"])==n for v in group), "transfer denominator")
        g,w,k,s = [fsum(float(r[name]) for r in group)/(9*n)
                   for name in ("wt_global_sse","wt_site_sse","ko_site_sse","ko_plus_global_difference_sse")]
        wins = [sum(float(r["ko_site_sse"])<float(r[b]) for r in group)
                for b in ("wt_global_sse","wt_site_sse")]
        out.append([cut,n,g,w,k,s,1-w/g,1-k/g,1-s/g,*wins])
    return out


def support_bound(full, groups, size=KNOWN_COUNT):
    # Per-position reduction averaged over folds is at most one for scores in [0,1].
    _,n,g,_,k,*_ = full
    total = n*(g-k)
    check(0 <= size < n and total > 0, "subset bound")
    check([r["group"] for r in groups] == ["largest", "other_positive", "nonpositive"], "gain groups")
    top, other, loss = groups
    check(int(top["n"]) == size and sum(int(r["n"]) for r in groups) == n, "gain counts")
    check(float(top["min_gain"]) >= float(other["max_gain"])
          and float(other["min_gain"]) > 0 >= float(loss["max_gain"]), "gain ordering")
    for r in groups:
        check(-1 <= float(r["min_gain"]) <= float(r["sum_gain"])/int(r["n"])
              <= float(r["max_gain"]) <= 1, "gain range")
    check(isclose(fsum(float(r["sum_gain"]) for r in groups), total, rel_tol=1e-11), "site vs fold gain")
    largest = float(top["sum_gain"])
    return [["n","subset_size","sse_reduction","min_improving_sites","min_outside_share",
             "min_remaining_mse_reduction","improving_sites","largest_subset_gain",
             "sharp_min_outside_share","sharp_min_remaining_mse_reduction"],
            [n,size,total,ceil(total),1-size/total,(total-size)/(n-size),
             size+int(other["n"]),largest,1-largest/total,(total-largest)/(n-size)]]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, help="parent of H021/ and H022/ in the ignored cache")
    p.add_argument("--check",action="store_true")
    args = p.parse_args()
    red = read("rednano")
    if args.source:
        for name, rows in extract(args.source,red).items():
            save("data",name,rows,args.check)
    samples = read("samples")
    check(len(samples)==6 and all(int(v["all"])>=int(v["shared"])==61163 for v in samples), "samples")
    summary, folds = yeast(read("moments"),read("recurrence"),read("control"))
    transferred = transfer(read("transfer"))
    for name, rows in (("positions",pairs(read("paired"))),("rednano",ablations(red)),
                       ("repeats",summary),("folds",folds),("transfer",transferred),
                       ("bound",support_bound(transferred[1],read("contributions")))):
        rounded = [[format(x, ".10g") if isinstance(x,float) else x for x in row] for row in rows]
        save("results",name,rounded,args.check)
    print("H022 OK: 97 pairs, 10 feature sets, 3 ablations, 27 held-out contrasts")


if __name__ == "__main__":
    main()
