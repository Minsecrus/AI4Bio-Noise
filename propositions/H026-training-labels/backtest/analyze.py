"""Historical replay of H026's 144 flagged positives. No fitting or data-dependent weights."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as F
from io import StringIO
from pathlib import Path
from statistics import mean

BASE = Path(__file__).resolve().parent
N = 144
PANEL = tuple(f"r{i}" for i in range(1, 17))
CHANGES = (("D", "DP"), ("DO", "DPO"), ("D", "DO"), ("DP", "DPO"), ("O", "PO"))


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(file):
    with (BASE/file).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def save(file, rows, check):
    stream = StringIO()
    writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        formatted = {k: f"{float(v):.8f}" if isinstance(v, F) else v for k, v in row.items()}
        writer.writerow(formatted)
    if check:
        require((BASE/file).read_text("utf8") == stream.getvalue(), "outdated " + file)
    else:
        (BASE/file).write_bytes(stream.getvalue().encode("utf8"))


def coded(file):
    rows = [{k: int(v) for k, v in r.items()} for r in read(file)]
    require([r["case"] for r in rows] == list(range(1, N+1)), file)
    return rows


def inputs():
    rows = coded("features.csv")
    require(all(r["distance"] > 41 and 1 <= r["fold"] <= 10 and r["call"] in (0, 1)
                and all(1 <= r[k] <= 1307 for k in ("score", "prev", "next", "reverse"))
                for r in rows), "archived fields")
    require(sum(r["call"] for r in rows) == 61, "PSNP call count")
    for k in PANEL:
        counts = Counter(r[k] for r in rows if r[k])
        n = 0
        for value, count in sorted(counts.items()):
            require(value == 2*n + count, ("within-sample rank", k))
            n += count
        require(n > 0, "empty panel")
    return rows


def outcomes(rows):
    data = coded("outcomes.csv")
    require(all(0 <= r["strong"] <= r["listed"] <= 1 for r in data), "label values")
    targets = {k: [r[k] for r in data] for k in ("listed", "strong")}
    require([sum(t) for t in targets.values()] == [19, 17], "follow-up counts")
    # Compare the later join with both earlier audits, without using it for ranks.
    flags = targets["listed"]
    require(sum(y*r["call"] for y, r in zip(flags, rows)) == 14, "known cross-tab")
    pairs = read("../legacy/samples/pairs.csv")
    strata = {(r["input"], r["block"]): int(r["n"]) for r in read("../legacy/impact/later.csv")}
    require(len(pairs) == 16 and len(strata) == 32, "sample count")
    for pair, k in zip(pairs, PANEL):
        for v, name in enumerate(("unlisted", "listed")):
            require(sum(y == v and r[k] > 0 for y, r in zip(flags, rows)) == strata[pair["input"], name],
                    ("sample membership", k, v))
    return targets


def percentiles(values):
    counts = Counter(values)
    ranks, n = {}, 0
    for v, count in sorted(counts.items()):
        ranks[v] = F(2*n + count, 2*len(values))
        n += count
    return [ranks[v] for v in values]


def rules(rows, slots=PANEL, fill=False, model="score", within_fold=False):
    """Average observed percentiles, then rescale the three sources within the cohort."""
    # Recompute sample percentiles even for subsets, where stored ranks have gaps.
    observed = [[] for _ in rows]
    for k in slots:
        ids = [i for i, r in enumerate(rows) if r[k]]
        for i, rank in zip(ids, percentiles([rows[i][k] for i in ids])):
            observed[i].append(rank)
    coverage, obs = [], []
    for values in observed:
        coverage.append(len(values))
        if fill:
            values.extend([F(1, 2)] * (len(slots)-len(values)))
        obs.append(mean(values) if values else F(1, 2))
    model_values = [r[model] for r in rows]
    if within_fold:
        for fold in range(1, 11):
            ids = [i for i, r in enumerate(rows) if r["fold"] == fold]
            for i, rank in zip(ids, percentiles([model_values[i] for i in ids])):
                model_values[i] = rank
    out = dict(flat=[0]*len(rows), D=percentiles([-r["distance"] for r in rows]),
               call=[r["call"] for r in rows], P=percentiles(model_values),
               coverage=coverage, O=percentiles(obs))
    for name in ("DP", "DO", "PO", "DPO"):
        out[name] = [mean(x) for x in zip(*(out[k] for k in name))]
    return out


def top(scores, k):
    require(0 < k <= len(scores), "budget")
    cut = sorted(scores, reverse=True)[k-1]
    fraction = F(k-sum(s > cut for s in scores), scores.count(cut))
    return [fraction if s == cut else F(int(s > cut)) for s in scores]


def dot(weights, flags):
    require(len(weights) == len(flags), "unpaired flags")
    return sum((w*y for w, y in zip(weights, flags)), F(0))


def hits(scores, flags, k):
    weights = top(scores, k)
    fixed = sum(w == 1 and y for w, y in zip(weights, flags))
    tied = [y for w, y in zip(weights, flags) if 0 < w < 1]
    needed = k-weights.count(1)
    return dict(hits=dot(weights, flags), low=fixed+max(0, sum(tied)+needed-len(tied)),
                high=fixed+min(needed, sum(tied)), tied=len(tied))


def auc(scores, flags):
    m, n = sum(flags), len(flags)
    require(len(scores) == n and 0 < m < n, "AUC needs two groups")
    # Rank sum with half a win for each tie.
    return (n*dot(percentiles(scores), flags)-F(m*m, 2))/(m*(n-m))


def compare(a, b, flags, k):
    before, after = top(a, k), top(b, k)
    gain = [max(F(0), y-x) for x, y in zip(before, after)]
    loss = [max(F(0), x-y) for x, y in zip(before, after)]
    require(sum(gain) == sum(loss), "budget conservation")
    return dict(switched=sum(gain), added=dot(gain, flags), lost=dot(loss, flags),
                net=dot(after, flags)-dot(before, flags), auc_change=auc(b, flags)-auc(a, flags))


def attribution(rows, scores, targets, k=36):
    """Track changes in inclusion probability, including partial seats at the cutoff."""
    def rank(values, i):
        return 1+sum(x > values[i] for x in values), sum(x >= values[i] for x in values)

    a, b = scores["DO"], scores["DPO"]
    result = []
    for i, (r, old, new) in enumerate(zip(rows, top(a, k), top(b, k))):
        if old == new:
            continue
        x, y = rank(a, i)
        u, v = rank(b, i)
        result.append(dict(case=r["case"], fold=r["fold"], call=r["call"],
                           listed=targets["listed"][i], strong=targets["strong"][i],
                           DO_first=x, DO_last=y, DPO_first=u, DPO_last=v,
                           before=str(old), after=str(new), delta=str(new-old)))
    return result


def omit_folds(rows, targets):
    for fold in range(1, 11):
        ids = [i for i, r in enumerate(rows) if r["fold"] != fold]
        scores = rules([rows[i] for i in ids])
        k = len(ids)//4
        for endpoint, flags in targets.items():
            y = [flags[i] for i in ids]
            a, b = [hits(scores[rule], y, k) for rule in ("DO", "DPO")]
            yield dict(omitted=fold, endpoint=endpoint, n=len(y), total=sum(y), budget=k,
                       DO=a["hits"], DPO=b["hits"], net=b["hits"]-a["hits"],
                       low=b["low"]-a["high"], high=b["high"]-a["low"])


def evaluate(scores, targets, scope):
    n = len(scores["D"])
    sizes = (12, 24, 36, 48, sum(scores["call"]), 72) if scope == "all" else (n//4,)
    results, swaps = [], []
    for endpoint, flags in targets.items():
        info = dict(scope=scope, endpoint=endpoint, n=n, total=sum(flags))
        for rule, values in scores.items():
            rate = auc(values, flags)
            for k in sizes:
                results.append(dict(**info, rule=rule, budget=k, auc=rate, **hits(values, flags, k)))
        for a, b in CHANGES:
            for k in sizes:
                swaps.append(dict(**info, before=a, after=b, budget=k, **compare(scores[a], scores[b], flags, k)))
    return results, swaps


def bounds(rows, flags):
    """Sharp marginal extrema when the 144 score/call pairs can move within old folds."""
    smallest, largest = list(flags), list(flags)
    groups = []
    for f in range(1, 11):
        ids = sorted((i for i, row in enumerate(rows) if row["fold"] == f), key=lambda i: rows[i]["score"])
        n, h, d = len(ids), sum(flags[i] for i in ids), sum(rows[i]["call"] for i in ids)
        for j, i in enumerate(ids):
            smallest[i], largest[i] = int(j < h), int(j >= n-h)
        groups.append(dict(fold=f, n=n, listed=h, calls=d, found=sum(flags[i]*rows[i]["call"] for i in ids),
                           low=max(0, d+h-n), high=min(d, h)))
    s = [r["score"] for r in rows]
    results = []
    for name, y, col in (("minimum", smallest, "low"), ("inferred", flags, "found"), ("maximum", largest, "high")):
        results.append(dict(order=name, binary_hits=sum(r[col] for r in groups), auc=auc(s, y),
                            **{f"top{k}": hits(s, y, k)["hits"] for k in (36, 61)}))
    return groups, results


def sensitivity(rows, baseline, flags):
    tests = {"base": baseline, "neutral_missing": rules(rows, fill=True),
             "psnp_binary": rules(rows, model="call"),
             "psnp_within_fold": rules(rows, within_fold=True)}
    for model in ("prev", "next", "reverse"):
        tests["psnp_"+model] = rules(rows, model=model)
    for j, group in enumerate(("Npl3", "Pab1", "Slz1", "control")):
        tests["omit_"+group] = rules(rows, slots=PANEL[:4*j]+PANEL[4*j+4:])
    for j in range(2):
        tests["rep"+str(j+1)] = rules(rows, slots=PANEL[j::2])
    results = []
    for choice, scores in tests.items():
        for rule in ("P", "O", "DP", "DO", "DPO"):
            results.append(dict(choice=choice, rule=rule, auc=auc(scores[rule], flags),
                                **hits(scores[rule], flags, 36)))
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="verify results instead of writing")
    parser.add_argument("--verify-local", action="store_true", help="rebuild ranks and labels from pinned tables")
    args = parser.parse_args()
    if args.verify_local:
        import sources
        coded_rows, cohort = sources.features()
        save("features.csv", coded_rows, args.check)
    rows = inputs()
    baseline = rules(rows)
    observed = [i for i, n in enumerate(baseline["coverage"]) if n]
    require(len(observed) == 128, "sites with coverage")
    available = rules([rows[i] for i in observed])
    if args.verify_local:
        save("outcomes.csv", sources.outcomes(cohort), args.check)
    targets = outcomes(rows)
    sub = {k: [y[i] for i in observed] for k, y in targets.items()}
    require(sum(sub["listed"]) == 15, "observed subgroup")
    results, changes = evaluate(baseline, targets, "all")
    extra, extra_changes = evaluate(available, sub, "observed")
    groups, limits = bounds(rows, targets["listed"])
    checks = sensitivity(rows, baseline, targets["listed"])
    for file, values in (("results", results+extra), ("changes", changes+extra_changes),
                         ("attribution", attribution(rows, baseline, targets)),
                         ("omit_folds", list(omit_folds(rows, targets))),
                         ("folds", groups), ("bounds", limits), ("sensitivity", checks)):
        save(file+".csv", values, args.check)
    print("144 unique historical positives, 19 later listings, 17 strong. 128 observed, 15 listed.")
    for r in results:
        if r["budget"] == 36 and r["endpoint"] == "listed":
            print(f"{r['rule']:10} {float(r['hits']):6.2f}/36   AUC {float(r['auc']):.4f}")


if __name__ == "__main__":
    main()
