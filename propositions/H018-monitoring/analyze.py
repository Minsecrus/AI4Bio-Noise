"""H018 replay from immutable identity and holdout monitoring tables."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
H17 = HERE.parent/"H017-feedback-loop"
P = runpy.run_path(str(H17/"analyze.py"))
read, render, put, require, close, indexed = (P[k] for k in ("read", "render", "put", "require", "close", "indexed"))
PROTOCOL = "37dd6711c5f129ef0754703062a2e336957b5be7345c32d874f82a5b50f48777"
CASES = [("prism", 1701, s) for s in ("gap50", "gap0", "gap10", "gap25", "random50")]
CASES += [("prism", 1702, "gap50"), ("prism", 1703, "gap50"), ("prism_mfi", 1701, "gap50")]
RATES = (1, 5, 10, 20, 50)
METHODS = ("uniform", "high", "audit")
KEY = ("panel", "seed", "scenario", "unit", "order")
REPS = 4096
QUOTAS = (0, 1, 5, 10, 20, 50, 75, 80, 90, 100)
DRAWS = (1802, 1803, 1804)


def source_table(name, rows, check):
    path = HERE/f"data/{name}.csv"
    content = render(rows)
    if not check:
        put(path, content, False)
        return
    for a, b in zip(read(path), csv.DictReader(io.StringIO(content)), strict=True):
        require(a.keys() == b.keys(), f"{name} columns")
        for k, value in b.items():
            if "." in value:
                close(float(a[k]), float(value))
            else:
                require(a[k] == value, f"{name} source mismatch {k}")


def identity_rows(ledger):
    replay = runpy.run_path(str(HERE/"sampling.py"))["replay"]
    for j in range(0, len(ledger), 11):
        path = ledger[j:j+11]
        head = {k: path[0][k] for k in KEY}
        require(all(int(r["step"]) == t and all(r[k] == head[k] for k in KEY)
                    for t, r in enumerate(path)), "Reordered ledger")
        for row in replay(path, RATES, METHODS):
            # Preserve tiny alarm probabilities when computing conditional times.
            for t in range(1, 11):
                row[f"t{t}"] = f'{row[f"t{t}"]:.16e}'
            yield dict(**head, **row)


def load(source=False, check=True):
    digest = hashlib.sha256((HERE/"protocol.md").read_text(encoding="utf8").encode()).hexdigest()
    require(digest == PROTOCOL, "Changed protocol")
    if source:
        rebuild = runpy.run_path(str(HERE/"compute.py"))["rebuild"]
        ledger, alarms, corrections = rebuild(CASES, RATES, REPS, QUOTAS, DRAWS)
        source_table("corrections", corrections, check)
        source_table("ledger", ledger, check)
        source_table("sentinels", alarms, check)
        source_table("identity", list(identity_rows(ledger)), check)
    return {name: read(HERE/f"data/{name}.csv") for name in ("ledger", "sentinels", "identity", "corrections")}


def trajectories(ledger):
    """Check the ledger against H017. Only gap10 is new."""
    fields = ("panel", "unit", "order")
    base = indexed(read(H17/"data/baseline.csv"), (*fields, "seed"))
    steps = indexed(read(H17/"data/steps.csv"), (*fields, "seed", "scenario", "step"))
    tests = indexed(read(H17/"data/heldout.csv"), fields)
    paths = indexed(ledger, (*KEY, "step"))
    require(len(paths) == len(CASES)*54*11, "Missing paths")
    for panel, seed, scenario in CASES:
        for key in sorted(k for k in tests if k[0] == panel):
            ref, test = base[key+(str(seed),)], tests[key]
            full = (panel, str(seed), scenario, *key[1:])
            n, a = int(ref["n"]), float(ref["a"])
            path = []
            for t in range(11):
                row = paths[full+(str(t),)]
                b, f, hb, hf, u = (int(row[k]) for k in ("broken", "fixed", "high_broken", "high_fixed", "outside"))
                wrong, w, mse = int(row["wrong"]), float(row["weight"]), float(row["current"])
                require(min(hb, hf, u) >= 0 and b >= hb and f >= hf and b+f <= hb+hf+u <= (n//100 if t else 0),
                        "Bad risk strata")
                require(int(row["n"]) == n and 0 <= w <= 1 and mse >= 0, "Bad path")
                require(wrong == (path[-1]["wrong"] if t else n//10)+b-f, "Wrong count balance")
                if not t or scenario != "gap10":
                    target = steps[key+(str(seed), scenario, str(t))] if t else ref
                    bw, cw = float(target["b"]), float(target["c"])
                    close(w, P["moment"](a, bw, cw))
                    close(mse, P["loss"](a, bw, cw, w))
                    require(int(target["wrong"]) == wrong and (not t or
                            (int(target["broken"]), int(target["fixed"])) == (b, f)), "H017 mismatch")
                old = P["loss"](float(test["test_a"]), float(test["old_b"]), float(test["old_c"]), w)
                path.append(dict(n=n, test_n=int(test["test_n"]), wrong=wrong, delta=wrong-n//10,
                                 current=mse, old=old, outside=u))
            yield full, path


def monitor(row, method, rate, path):
    n = path[0]["n"]
    if method == "score":
        size = path[0]["test_n"]*rate//1000
        count = int(row["draws"])
        require(int(row["size"]) == size and count == ((1 if rate == 1000 else REPS) if size else 0),
                "Sentinel denominator")
        hits = [int(row[f"t{t}"]) for t in range(11)]
        require(min(hits) >= 0 and sum(hits) == count and not any(hits[1:3]), "Sentinel counts")
        if rate == 1000:
            first = run = 0
            for t in range(1, 11):
                prev, curr = path[t-1], path[t]
                run = run+1 if prev["current"]-curr["current"] > 1e-10 and curr["old"]-prev["old"] > 1e-10 else 0
                if run == 3:
                    first = t
                    break
            require(hits[first] == 1, "Full holdout score alarm")
        return size, 0., [x/(count or 1) for x in hits[1:]]
    cost, m = float(row["paid"]), n*rate//1000
    pop = {"high": n//5, "audit": 10*(n//100), "uniform": n}[method]
    require(int(row["population"]) == pop and int(row["budget"]) == m, "Sampling frame")
    require(m/10-1e-9 <= cost <= m+1e-9 and (method == "audit" or cost == m), "Audit cost")
    hits = [float(row[f"t{t}"]) for t in range(1, 11)]
    require(min(hits) >= 0 and sum(hits) <= 1+1e-10, "First hit distribution")
    require(sum(x for x, r in zip(hits, path[1:]) if r["delta"] <= 0) <= .05+1e-10, "False alarm bound")
    return m, cost, hits


def metrics(path, size, paid, hits):
    """Work in joint probabilities. Condition on correct alarms only after pooling."""
    n = path[0]["n"]
    miss = max(0., 1.-sum(hits))
    true = [x if r["delta"] > 0 else 0. for x, r in zip(hits, path[1:], strict=True)]
    false = sum(hits)-sum(true)
    no_growth = int(max(r["delta"] for r in path) == 0)
    def total(probs, field):
        return sum(p*r[field] for p, r in zip(probs, path[1:], strict=True))
    def stopped(field):
        return total(hits, field)+miss*path[-1][field]
    return dict(covered=int(size > 0), no_growth=no_growth, false_on_clean=no_growth*false,
                size=size, paid=paid, correct=sum(true), false=false, miss=miss, by5=sum(true[:5]),
                within_1pp=sum(x for x, r in zip(true, path[1:]) if r["delta"]*100 <= n),
                round_at_hit=sum(t*x for t, x in enumerate(true, 1)),
                extra_at_hit=total(true, "delta"), rate_at_hit=total(true, "delta")/n,
                end_wrong=path[-1]["wrong"]/n, stopped_wrong=stopped("wrong")/n,
                end_old=path[-1]["old"], stopped_old=stopped("old"),
                **{f"t{t}": v for t, v in enumerate(true, 1)})


def summarize(rows, method):
    require(len(rows) == 54, "Expected nine plates and six directions")
    agg = {k: sum(r[k] for r in rows) for k in rows[0]}
    for k in ("round_at_hit", "extra_at_hit", "rate_at_hit"):
        agg[k] = agg[k]/agg["correct"] if agg["correct"] else ""
    agg["false_on_clean"] = agg["false_on_clean"]/agg["no_growth"] if agg["no_growth"] else ""
    agg["correct_covered"] = agg["correct"]/agg["covered"] if agg["covered"] else ""
    for k in ("size", "paid", "correct", "false", "miss", "by5", "within_1pp",
              "end_wrong", "stopped_wrong", "end_old", "stopped_old"):
        agg[k] /= len(rows)
    if method == "score":
        agg["paid"] = ""
    timing = {}
    cumulative = 0.
    for t in range(1, 11):
        cumulative += agg.pop(f"t{t}")/len(rows)
        timing[f"by{t}"] = cumulative
    close(agg["correct"], cumulative)
    close(agg["correct"]+agg["false"]+agg["miss"], 1.)
    return agg, timing


def intervention(data):
    """Separately score the post hoc, fixed-cost replacement of ordinary reviews."""
    paths = indexed(data["ledger"], (*KEY, "step"))
    by_id = indexed(data["corrections"], (*KEY, "draw", "percent"))
    require(len(by_id) == 54*len(QUOTAS)*len(DRAWS), "Correction path count")
    tests = [r for r in read(H17/"data/heldout.csv") if r["panel"] == "prism"]
    for draw in DRAWS:
        for percent in QUOTAS:
            count = reviewed = reserved = 0
            wrong = old = share = 0.
            for test in tests:
                key = ("prism", "1701", "gap50", test["unit"], test["order"])
                row = by_id[key+(str(draw), str(percent))]
                n, q, end, broken, fixed = (int(row[k]) for k in ("n", "quota", "wrong", "broken", "fixed"))
                w = float(row["weight"])
                k = n//100
                require(int(paths[key+("0",)]["n"]) == n and q == k*percent//100 and 0 <= w <= 1,
                        "Intervention quota")
                require(min(broken, fixed) >= 0 and broken <= 10*(k-q) and fixed+broken <= 10*k and
                        n//10+broken-fixed == end, "Intervention balance")
                if percent in (0, 100):
                    ref = paths[key[:2]+("gap0" if percent else "gap50",)+key[3:]+("10",)]
                    require(int(ref["wrong"]) == end, "Control count")
                    close(float(ref["weight"]), w)
                count += end > n//10
                reviewed += 10*k
                reserved += 10*q
                share += q/k
                wrong += end/n
                old += P["loss"](float(test["test_a"]), float(test["old_b"]), float(test["old_c"]), w)
            yield dict(draw=draw, percent=percent, reviewed=reviewed, reserved=reserved,
                       mean_share=share/54, net_worse=count, end_wrong=wrong/54, end_old=old/54)


def analyze(data):
    identities = indexed(data["identity"], (*KEY, "method", "per_mille"))
    scores = indexed(data["sentinels"], (*KEY, "per_mille"))
    require(len(identities) == len(CASES)*54*len(METHODS)*len(RATES) and
            len(scores) == len(CASES)*54*(len(RATES)+1), "Missing monitoring paths")
    groups = {}
    for full, path in trajectories(data["ledger"]):
        for method in (*METHODS, "score"):
            for rate in ((*RATES, 1000) if method == "score" else RATES):
                row = scores[full+(str(rate),)] if method == "score" else identities[full+(method, str(rate))]
                result = metrics(path, *monitor(row, method, rate, path))
                group = full[:3]+(method, rate)
                groups.setdefault(group, []).append(result)
    out = dict(identity=[], sentinels=[], timing=[], budgets=[], corrections=list(intervention(data)))
    for (panel, seed, scenario, method, rate), rows in groups.items():
        info = dict(panel=panel, seed=seed, scenario=scenario, method=method, per_mille=rate)
        summary, timing = summarize(rows, method)
        out["sentinels" if method == "score" else "identity"].append(dict(**info, **summary))
        out["timing"].append(dict(**info, **timing))
    for panel, seed, scenario in CASES:
        for method in METHODS:
            scan = [r for r in out["identity"] if (r["panel"], r["seed"], r["scenario"], r["method"])
                    == (panel, str(seed), scenario, method)]
            require(len(scan) == 5, "Budget grid")
            best = min((r["per_mille"] for r in scan if r["correct"] >= .9 and r["false"] <= .05), default="")
            one = next(r for r in scan if r["per_mille"] == 10)
            out["budgets"].append(dict(panel=panel, seed=seed, scenario=scenario, method=method,
                                      min_per_mille=best, correct_at_1pct=one["correct"], false_at_1pct=one["false"]))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", action="store_true", help="rebuild ledgers, sentinel draws and exact probabilities")
    parser.add_argument("--check", action="store_true", help="verify without writing")
    args = parser.parse_args()
    results = analyze(load(args.source, args.check))
    for name, rows in results.items():
        put(HERE/f"results/{name}.csv", render(rows), args.check)
    print("H018", "verified" if args.check else "written", {k: len(v) for k, v in results.items()})


if __name__ == "__main__":
    main()
