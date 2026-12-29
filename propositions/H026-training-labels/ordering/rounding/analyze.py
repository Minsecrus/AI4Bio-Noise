"""Invert printed rates and certify conditional minima without running author code."""
import argparse
from bisect import bisect_left, bisect_right
import csv
import io
import json
import math
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARENT = runpy.run_path(str(HERE.parent / "analyze.py"))
require, read = PARENT["require"], PARENT["read"]
N = PARENT["N"]
SIZES = [131] * 7 + [130] * 3
PC, RF, PS, VOTE = "PCP", "RFHC-GAC", "PS(1-mer)NP", "Ensemble classifier"
METHODS = {PC: "pc", RF: "rf", PS: "ps", VOTE: "vote"}


def save(name, rows, check):
    PARENT["output"]("rounding/" + name, rows, check)


def mcc(p, q, n):
    """Binary MCC for equal numbers n per class, p true positives and q true negatives."""
    d = n * n - (p - q) ** 2
    return (p + q - n) / math.sqrt(d) if d else 0.0


def rates(pairs, sizes):
    p, q = zip(*pairs)
    def average(x):
        return math.fsum(t / n for t, n in zip(x, sizes, strict=True)) / len(sizes)
    a, b = average(p), average(q)
    return (a + b) / 2, a, b, math.fsum(mcc(*v, n) for v, n in zip(pairs, sizes)) / len(sizes)


def printed(vals):
    return [f"{100 * x:.2f}" for x in vals[:3]] + [f"{vals[3]:.4f}"]


def local(fetch):
    import numpy as np
    meta = {Path(r["file"]).name: r for r in read("../data/sources.csv")}
    def source(name):
        r = meta["EL_" + name]
        return PARENT["verified"](PARENT["ROOT"].parent / r["file"], r["sha256"], r["url"], fetch)
    sheets = {}
    for method, key in METHODS.items():
        data = source(PARENT["FILES"][key] + ".csv")
        arr = np.loadtxt(io.BytesIO(data), delimiter=",")
        sizes = [N] if method == VOTE else SIZES
        pattern = [k for n in sizes for k in (1, 0) for _ in range(n)]
        require(arr.shape == (2*N, 3) and list(arr[:, 0]) == pattern, method)
        sheets[method] = [arr[arr[:, 0] == k] for k in (1, 0)]
    perm = np.random.RandomState(0).permutation(N)
    counts = []
    for method, tables in sheets.items():
        start = 0
        for i, n in enumerate(SIZES, 1):
            block = slice(start, start + n)
            row = dict(method=method, fold=i, n=n)
            for j, key in enumerate(("tp", "tn")):
                hit = tables[j][block, 1] == 1-j
                row[key] = int(hit.sum())
                same = sheets[PS][j][perm[block], 1] == 1-j
                row[key + "_both"] = int((hit & same).sum()) if method == RF else ""
                row[key + "_neither"] = int((~hit & ~same).sum()) if method == RF else ""
            counts.append(row)
            start += n

    book = json.loads(source("vote_ALL.ipynb"))["cells"]
    cell = book[13]
    code = "".join(cell["source"])
    require(cell["execution_count"] == 6 and all(x in code for x in (
        "final_prob=(PCP_prob+PSNP_prob+GAC_RFH_prob)/3", "final_result=GAC_RFH_+PSNP+PCP",
        "roc_curve(y_true, final_prob)", "/vote/output_result.csv")), "vote cell 13")
    line = cell["outputs"][0]["text"][1]
    values = [float(v) for v in line.strip().strip("[]").split(",")[1:]]
    for j in range(2):
        contributors = [sheets[k][j] for k in (PC, PS, RF)]
        require(np.array_equal(sum(a[:, 1] for a in contributors) >= 2, sheets[VOTE][j][:, 1]),
                "vote calls")
        require(np.max(abs(sum(a[:, 2] for a in contributors)/3 - sheets[VOTE][j][:, 2])) < 1e-11,
                "vote scores")
    pos, neg = sheets[VOTE][0][:, 2], sorted(sheets[VOTE][1][:, 2])
    wins = sum(bisect_left(neg, x) for x in pos)
    ties = sum(bisect_right(neg, x) - bisect_left(neg, x) for x in pos)
    log = dict(cell=13, run=cell["execution_count"], accuracy=values[0], sensitivity=values[3],
               specificity=values[4], mcc=values[8], auc=values[9], tp=int(values[10]),
               fn=int(values[11]), fp=int(values[12]), tn=int(values[13]), wins=wins, ties=ties)
    require(values[14:] == [N, N], "vote denominators")
    return counts, log


def consistent(num, den, percent):
    """Round num/den (already in percent) to the printed hundredth using integers."""
    return abs(200*num - 2*int(percent.replace(".", ""))*den) < den


def class_options(percent):
    # Group the seven larger and three smaller folds. Enumerate (large hits, small hits).
    for small in range(391):
        approx = (int(percent.replace(".", ""))*1703 - 13100*small) // 13000
        for large in (approx, approx + 1):
            if 0 <= large <= 917 and consistent(130*large + 131*small, 1703, percent):
                yield large, small


def options(target):
    acc, sn, sp, _ = target
    negatives = list(class_options(sp))
    for p in class_options(sn):
        for q in negatives:
            if consistent(130*(p[0]+q[0]) + 131*(p[1]+q[1]), 3406, acc):
                yield p, q


def distance(original, goal, need, fixed):
    """At least need gains and enough further gains to meet each block's margin."""
    total = 0
    for old, new, required in zip(original, goal, need, strict=True):
        delta = sum(new) - sum(old)
        changes = [b-a for a, b in zip(old, new)] if fixed else [delta]
        gains = max(required, sum(max(0, d) for d in changes))
        total += 2*gains - delta
    return total


# Hypothetical ten-fold RFHC-GAC hit counts. Inclusion proves attainability even with MCC.
WITNESSES = {
    ("single", "free"): ([97,93,107,96,94,98,100,90,85,79], [95,97,98,95,98,95,105,104,94,91]),
    ("single", "fixed"): ([95,97,89,101,103,95,94,81,94,90], [88,109,96,96,99,100,94,92,101,97]),
    ("joint", "free"): ([123,112,114,115,108,121,118,42,48,39], [119,113,120,125,118,111,107,52,50,58]),
    ("joint", "fixed"): ([94,96,94,96,101,99,101,79,91,88], [92,106,96,96,99,99,93,93,100,98]),
}


def certificate(case, mode, rows, target, need, lower):
    p, q = WITNESSES[case, mode]
    vals = rates(list(zip(p, q)), SIZES)
    require(printed(vals) == target, (case, mode, vals))
    summary = dict(case=case, folds=mode, min_flips=lower)
    for key, hits, required in zip(("tp", "tn"), (p, q), need):
        require(all(0 <= x <= n for x, n in zip(hits, SIZES, strict=True)), hits)
        changes = [x-int(row[key]) for x, row in zip(hits, rows, strict=True)]
        joint = case == "joint"
        up = [int(row[key+"_neither"]) if joint else int(row["n"])-int(row[key]) for row in rows]
        down = [int(row[key+"_both"]) if joint else int(row[key]) for row in rows]
        if mode == "free":
            changes, up, down = [sum(changes)], [sum(up)], [sum(down)]
        gains = [max(0, d) for d in changes]
        gains[0] += max(0, required - sum(gains))
        losses = [g-d for g, d in zip(gains, changes)]
        require(all(g <= u and l <= v for g, u, l, v in zip(gains, up, losses, down)), key)
        require(not joint or sum(gains) == required, key)
        summary[key+"_gain"], summary[key+"_loss"] = sum(gains), sum(losses)
        summary[key+"_by_fold"] = " ".join(map(str, hits))
    require(sum(summary[k+s] for k in ("tp","tn") for s in ("_gain","_loss")) == lower, summary)
    return {**summary, **{k:f"{v:.9f}" for k,v in zip(("accuracy","sensitivity","specificity","mcc"), vals)}}


def analyze(counts, log, paper):
    targets = {r["method"]:[r[k] for k in ("accuracy","sensitivity","specificity","mcc")]
               for r in paper if str(r["table"]) == "3"}
    votes = [r for r in read("votes.csv") if r["order"] == "rf_inverse" and r["label"] != "all"]
    require([v["label"] for v in votes] == ["1","0"], "vote classes")
    need = tuple(int(log[k])-int(v["pc_max"]) for k,v in zip(("tp","tn"), votes))
    limits, examples = [], []
    for method in METHODS:
        rows = [r for r in counts if r["method"] == method]
        require([int(r["n"]) for r in rows] == SIZES and
                [int(r["fold"]) for r in rows] == list(range(1,11)), method)
        pairs = [(int(r["tp"]), int(r["tn"])) for r in rows]
        require(all(0 <= min(pair) <= max(pair) <= n for pair,n in zip(pairs,SIZES)), method)
        old = [(sum(col[:7]), sum(col[7:])) for col in zip(*pairs)]
        tp, tn = map(sum, old)
        pool = rates([(tp,tn)], [N])
        fold = rates(pairs, SIZES)
        target = targets[method]
        possible = list(options(target))
        margins = {(sum(p), sum(q)) for p,q in possible}
        stat = dict(method=method, tp=tp, tn=tn, fold_acc=printed(fold)[0], pool_acc=printed(pool)[0],
                    fold_match=printed(fold)==target, pool_match=printed(pool)==target,
                    possible_margins=len(margins))
        for k, col in zip(("tp","tn"), zip(*margins)):
            stat[k+"_min"], stat[k+"_max"] = min(col), max(col)
        if method == VOTE:
            require((tp,N-tp,N-tn,tn) == tuple(int(log[k]) for k in ("tp","fn","fp","tn")), log)
            auc = (int(log["wins"]) + int(log["ties"])/2) / N**2
            require(all(abs(x-float(log[k])) < 1e-14 for x,k in zip(
                (*pool,auc), ("accuracy","sensitivity","specificity","mcc","auc"))), log)
            require(printed(pool) == target and stat["tp_min"] == tp and stat["tn_min"] == tn, target)
        if method == RF:
            for k, v in zip(("tp","tn"), votes):
                require(sum(int(r[k+"_both"]) for r in rows) == int(v["both"]) and
                        sum(int(r[k+"_neither"]) for r in rows) == N-int(v["pc_max"]), k)
        for mode in ("free","fixed"):
            for case, deficit in (("single",(0,0)), ("joint",need)):
                if case == "joint" and method != RF:
                    continue
                lower = min(distance(old, goal, deficit, mode == "fixed") for goal in possible)
                if case == "single":
                    stat["min_"+mode] = lower
                if method == RF:
                    examples.append(certificate(case, mode, rows, target, deficit, lower))
        limits.append(stat)
    return limits, examples


def main():
    parser = argparse.ArgumentParser()
    for flag in ("check","verify-local","fetch"):
        parser.add_argument("--" + flag, action="store_true")
    args = parser.parse_args()
    paper = read("reported.csv")
    if args.verify_local or args.fetch:
        counts, log = local(args.fetch)
        require([{k:str(v) for k,v in r.items()} for r in PARENT["published"](args.fetch)] == paper,
                "paper tables")
        save("folds.csv", counts, args.check)
        save("vote_log.csv", [log], args.check)
    else:
        counts = read("rounding/folds.csv")
        log, = read("rounding/vote_log.csv")
    limits, examples = analyze(counts, log, paper)
    save("limits.csv", limits, args.check)
    save("witnesses.csv", examples, args.check)
    for row in examples:
        print(row["case"], row["folds"], row["min_flips"])


if __name__ == "__main__":
    main()
