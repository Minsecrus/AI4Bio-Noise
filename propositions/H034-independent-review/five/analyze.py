"""H034: compare selection at fixed review quotas using exact, finite tie averages."""
import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction as F
from io import StringIO
from itertools import combinations, product
from math import comb
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
S = runpy.run_path(str(HERE/"sources.py"))
require, records = S["require"], S["records"]
AB, PTX, MASS = S["AB"], S["A"]["PTX"], S["A"]["MASS"]
TASKS = {AB: S["FINDINGS"], PTX: (PTX,), MASS: ("Nodule", "Mass")}
SCOPES = S["SCOPES"]
READERS = S["PAIR"] + S["REF"]
METHODS = ("random", "A", "B", "pair", "model", "joint", "A_model", "B_model")
OUT = HERE/"results"
META = ("cohorts", "definitions", "readers", "supplement", "four_readers")


def fmt(x):
    return f"{float(x):.8f}"


def selection(priority, quota):
    """Per-item inclusion probability. A split tie is sampled without replacement."""
    require(0 <= quota <= len(priority), "quota")
    if not quota:
        return [F(0)]*len(priority)
    cut = sorted(priority, reverse=True)[quota-1]
    share = F(quota-sum(x > cut for x in priority), priority.count(cut))
    return [share if x == cut else F(int(x > cut)) for x in priority]


@dataclass(frozen=True)
class Cut:
    fixed: int
    tied: int
    positive: int
    seats: int

    def distribution(self):
        n, d, k = self.tied, self.positive, self.seats
        require(0 <= d <= n and 0 <= k <= n and self.fixed >= 0, "tie counts")
        return {self.fixed+x: F(comb(d, x)*comb(n-d, k-x), comb(n, k))
                for x in range(max(0, k+d-n), min(d, k)+1)}

    @property
    def mean(self):
        return self.fixed + (F(self.positive*self.seats, self.tied) if self.tied else F(0))


def cut(hits, weights, k):
    require(len(hits) == len(weights) and all(x in (0, 1) for x in hits)
            and all(0 <= w <= 1 for w in weights) and sum(weights) == k, "allocation")
    partial = [h for h, w in zip(hits, weights) if 0 < w < 1]
    seats = k - weights.count(1)
    require(len({w for w in weights if 0 < w < 1}) <= 1, "multiple boundary shares")
    return Cut(sum(h for h, w in zip(hits, weights) if w == 1), len(partial), sum(partial), seats)


def combined(parts):
    dist = Counter({0: F(1)})
    for part in parts:
        nxt = Counter()
        for u, p in dist.items():
            for v, q in part.distribution().items():
                nxt[u+v] += p*q
        dist = nxt
    require(sum(dist.values()) == 1, "probability mass")
    return dist


def read_target(vote, target):
    return vote[AB] if target == AB else int(any(vote[c] for c in TASKS[target]))


def input_rows(ids, target, old, scores, votes, test):
    cols = TASKS[target]
    bins = ([], [])
    for key in sorted(ids):
        original = int(bool(S["old_fields"](old[key]).intersection(cols)))
        values = [Decimal(scores[key]["prob_"+c.replace(" ", "_")]) for c in cols]
        require(all(x.is_finite() and 0 <= x <= 1 for x in values), "score")
        # These are comparator/reader votes, not presumed ground truth.
        votes_against = tuple(read_target(votes[key][r], target) ^ original for r in READERS)
        score = max(values)*(-1 if original else 1)
        alt = int(any(sum(votes[key][r][c] for r in S["REF"]) >= 2 for c in cols))
        if target != AB:
            require(test[key][target] in ("YES", "NO"), "four-finding endpoint")
        earlier = int(test[key][target] == "YES") ^ original if target != AB else -1
        bins[original].append((votes_against, score, alt ^ original, earlier))
    return bins


def panel(rows, pair):
    require(len(set(pair)) == len(pair) == 2 and set(pair) <= set(range(5)), "reader roles")
    ref = sorted(set(range(5))-set(pair))
    a, b = pair
    scores = [s for v, s, alt, earlier in rows]
    votes = [v[a]+v[b] for v, s, alt, earlier in rows]
    k = len(rows)//4
    model = selection(scores, k)
    joint = selection(list(zip(votes, scores)), k)
    # Evaluate only after the two rankings have been fixed.
    hits = [int(sum(v[i] for i in ref) >= 2) for v, s, alt, earlier in rows]
    return hits, votes, model, joint


def generate():
    meta, scopes, old, scores, votes, test = S["load"]()
    cells, rotations = [], []
    for t, scope in product(TASKS, SCOPES):
        bins = input_rows(scopes[scope], t, old, scores, votes, test)
        for pair in combinations(range(5), 2):
            tag = "".join("ABCDE"[i] for i in pair)
            parts = []
            for y, rows in enumerate(bins):
                n, k = len(rows), len(rows)//4
                hits, against, model, joint = panel(rows, pair)
                human = cut(hits, selection(against, k), k)
                assisted = cut(hits, joint, k)
                parts.append((sum(hits), human.mean, assisted.mean))
                if tag == "AB":
                    # Post hoc. Keep the reference fixed and use only A or B before the model.
                    solo = [selection([(v[i], s) for v, s, _, _ in rows], k) for i in pair]
                    counts = Counter((v[0], v[1], h, a, e, m, j, x, z)
                                     for (v, s, a, e), h, m, j, x, z in zip(rows, hits, model, joint, *solo))
                    for (a, b, d, alt, four, m, j, x, z), size in sorted(counts.items()):
                        cells.append(dict(target=t, scope=scope, old=y, A=a, B=b, disagreement=d,
                                          alternate=alt, four="" if four == -1 else four,
                                          model=m, joint=j, A_model=x, B_model=z, n=size))
            d, p, j = (sum(x) for x in zip(*parts))
            rotations.append(dict(target=t, scope=scope, pair=tag, disagreements=d,
                                  human=p, joint=j, gain=fmt(j-p)))
    return dict(**meta, cells=cells, rotations=rotations)


def split_cells(data):
    groups = defaultdict(list)
    seen = set()
    for r in data:
        key = r["target"], r["scope"], int(r["old"])
        a, b, d, alt = (int(r[c]) for c in ("A", "B", "disagreement", "alternate"))
        four = -1 if r["four"] == "" else int(r["four"])
        m, j, n = F(r["model"]), F(r["joint"]), int(r["n"])
        item = (a, b, d, alt, four, m, j, F(r["A_model"]), F(r["B_model"]))
        require(all(x in (0, 1) for x in (a, b, d, alt)) and 0 < n <= 188 and
                (four == -1 if key[0] == AB else four in (0, 1)), "bad cell")
        require((key, item) not in seen and (alt == d if key[0] == PTX else
                (alt ^ key[2]) <= (d ^ key[2])), "duplicate or inconsistent cell")
        groups[key].extend([item]*n)
        seen.add((key, item))
    require(groups.keys() == set(product(TASKS, SCOPES, (0, 1))), "missing stratum")
    return groups


def weights_for(rows):
    n = len(rows)
    a, b, hit, alt, four, m, j, am, bm = map(list, zip(*rows))
    votes = [u+v for u, v in zip(a, b)]
    weights = {name: selection(priority, n//4)
               for name, priority in zip(METHODS, ([0]*n, a, b, votes))}
    weights.update(model=m, joint=j, A_model=am, B_model=bm)
    # Within the same vote count the assisted rules must respect the model order.
    for counts, name, joint in [(votes, "pair", j), (a, "A", am), (b, "B", bm)]:
        for v in set(counts):
            idx = [i for i, x in enumerate(counts) if x == v]
            require(sum(joint[i] for i in idx) == sum(weights[name][i] for i in idx), "vote priority")
            require(all((m[i]-m[l])*(joint[i]-joint[l]) >= 0
                        for i, l in combinations(idx, 2) if joint[i] != joint[l]), "model order")
    return votes, weights, hit, alt, four


def overlap(hit, p, q):
    # Independent tie draws between policies. Model and joint cuts here have no split ties.
    return sum(d*x*y for d, x, y in zip(hit, p, q))


def outcomes(t, scope, groups):
    strata, paired, common = [], [], []
    pieces = defaultdict(list)
    n = d = budget = 0
    for y in (0, 1):
        rows = groups[t, scope, y]
        u, k = len(rows), len(rows)//4
        n, d, budget = n+u, d+sum(r[2] for r in rows), budget+k
        votes, w, hit, alt, four = weights_for(rows)
        for name in METHODS:
            pieces[name].append(cut(hit, w[name], k))
        h, j = pieces["pair"][-1], pieces["joint"][-1]
        boundary = {v for v, x in zip(votes, w["pair"]) if 0 < x < 1}
        require(len(boundary) <= 1, "multiple vote cutoffs")
        base = dict(target=t, scope=scope, old=y)
        strata.append(dict(**base, n=u, disagreements=sum(hit), k=k,
                           boundary_votes=next(iter(boundary), ""), fixed_hits=h.fixed,
                           tie_n=h.tied, tie_disagreements=h.positive, tie_slots=h.seats,
                           model_hits=pieces["model"][-1].mean, human_expected=fmt(h.mean),
                           joint_hits=j.mean, gain=fmt(j.mean-h.mean)))
        for name in ("pair", "joint"):
            both = overlap(hit, w[name], w["model"])
            p, m = pieces[name][-1].mean, pieces["model"][-1].mean
            common.append(dict(**base, against_model=name, both=both, only_model=m-both,
                               only_comparator=p-both, neither=sum(hit)-p-m+both))
        for tag, labels in (("five", hit), ("alternate", alt), ("four", four)):
            if tag == "four" and t == AB:
                continue
            top = cut(labels, w["model"], k).mean
            paired.append(dict(**base, reference=tag, selected=k, selected_hits=top,
                               remaining=u-k, remaining_hits=sum(labels)-top,
                               same_hits=sum(a*b for a, b in zip(hit, labels)),
                               five_only=sum(a > b for a, b in zip(hit, labels)),
                               other_only=sum(a < b for a, b in zip(hit, labels)),
                               human_expected=fmt(cut(labels, w["pair"], k).mean),
                               joint_hits=cut(labels, w["joint"], k).mean))
    policies = []
    for method, parts in pieces.items():
        h = sum(z.mean for z in parts)
        dist = combined(parts)
        require(sum(x*p for x, p in dist.items()) == h, "expected hits")
        policies.append(dict(target=t, scope=scope, method=method, images=n, budget=budget,
                             disagreements=d, hits=h, mean=fmt(h), min_hits=min(dist), max_hits=max(dist),
                             missed=d-h, after_review=d-h, introduced_by_flip=budget-h,
                             after_flip=d+budget-2*h))
    ph, pj = combined(pieces["pair"]), combined(pieces["joint"])
    def tail(x):
        return fmt(sum(p for a, p in ph.items() if a >= x)) if scope == SCOPES[1] else ""
    totals = {m:sum(c.mean for c in pieces[m]) for m in METHODS}
    comparison = dict(target=t, scope=scope, images=n, budget=budget, disagreements=d,
                      **{m:fmt(totals[m]) for m in METHODS}, gain=fmt(totals["joint"]-totals["pair"]),
                      gain_exact=totals["joint"]-totals["pair"], human_min=min(ph), human_max=max(ph),
                      joint_min=min(pj), joint_max=max(pj), p_min=tail(max(pj)), p_max=tail(min(pj)))
    return comparison, strata, policies, common, paired

def verify_inputs(inputs, groups):
    def check(name, keys):
        data = inputs[name]
        return [tuple(int(r[k]) for k in keys.split()) for r in data]

    require(check("cohorts", "images patients female train val test") ==
            [(813,533,375,554,71,188), (3,3,0,3,0,0), (810,532,375,551,71,188),
             (188,118,109,0,0,188), (118,118,62,0,0,118)], "cohort margins")
    require(check("readers", "tp tn fp fn") == [(471,218,14,107), (500,206,26,78)], "reader check")
    require(check("supplement", "cells different") == [(256,0), (256,17)], "paper comparison")
    require(check("definitions", "images old_changed abnormal other other_added other_only "
                  "other_only_unmarked union_extra") ==
            [(810,6,578,58,45,47,27,14), (188,0,145,13,10,10,6,7), (118,0,82,4,4,4,3,3)], "endpoints")
    for r in inputs["four_readers"]:
        n = int(r["images"])
        require(sum(int(r[f"rows_{i}"]) for i in range(1, 6)) ==
                sum(int(r[f"distinct_{i}"]) for i in range(1, 4)) == n and
                sum(i*int(r[f"rows_{i}"]) for i in range(1, 6)) == int(r["rows"]), "old readers")
    for t in TASKS:
        for y in (0, 1):
            parent, first = (groups[t, s, y] for s in SCOPES)
            require(Counter(z[:5] for z in first) <= Counter(z[:5] for z in parent), "not nested")
        for scope, size, defs in zip(SCOPES, (188, 118), inputs["definitions"][1:]):
            parts = [groups[t, scope, y] for y in (0, 1)]
            require(sum(map(len, parts)) == size, "analysis population")
            if t == AB:
                require(sum(z[2]^y for y, g in enumerate(parts) for z in g) == int(defs["abnormal"]),
                        "abnormal count")
            if t != PTX:
                field = "other_only" if t == AB else "union_extra"
                require(sum(z[2] != z[3] for g in parts for z in g) == int(defs[field]), "alternate")


def derive(inputs):
    groups = split_cells(inputs["cells"])
    verify_inputs(inputs, groups)
    tables = dict(comparison=[], boundary=[], actions=[], overlap=[], references=[])
    for t, scope in product(TASKS, SCOPES):
        result = outcomes(t, scope, groups)
        tables["comparison"].append(result[0])
        for name, data in zip(("boundary", "actions", "overlap", "references"), result[1:]):
            tables[name].extend(data)
    rotations = {(r["target"], r["scope"], r["pair"]):r for r in inputs["rotations"]}
    require(len(rotations) == len(inputs["rotations"]) == 60, "panel count")
    tables["sensitivity"] = []
    for result in tables["comparison"]:
        t, scope = result["target"], result["scope"]
        gains = []
        for pair in combinations("ABCDE", 2):
            tag = "".join(pair)
            r = rotations[t, scope, tag]
            d, h, j = int(r["disagreements"]), F(r["human"]), F(r["joint"])
            lo = max(0, d + result["budget"] - result["images"])
            hi = min(d, result["budget"])
            require(lo <= h <= hi and lo <= j <= hi and r["gain"] == fmt(j-h), "rotation")
            if tag == "AB":
                require(d == result["disagreements"] and fmt(h) == result["pair"] and
                        fmt(j) == result["joint"], "official panel")
            gains.append(j-h)
        tables["sensitivity"].append(dict(target=t, scope=scope, official=fmt(gains[0]),
            positive=sum(g > 0 for g in gains), equal=gains.count(0), negative=sum(g < 0 for g in gains),
            minimum=fmt(min(gains)), maximum=fmt(max(gains))))
    return tables


def write(name, rows, check):
    buf = StringIO()
    writer = csv.DictWriter(buf, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    path = OUT/(name+".csv")
    if check:
        require(path.read_text("utf8") == buf.getvalue(), "outdated "+name)
    else:
        path.write_bytes(buf.getvalue().encode("utf8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-local", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not args.verify_local and not args.check:
        parser.error("Use --check or supply local sources with --verify-local")
    if args.verify_local:
        inputs = generate()
    else:
        S["manifest"](False)
        inputs = {n: records(OUT/(n+".csv")) for n in (*META, "cells", "rotations")}
    tables = derive(inputs)
    if not args.check:
        OUT.mkdir(exist_ok=True)
    for name, rows in {**inputs, **tables}.items():
        write(name, rows, args.check)
    print("H034 five readers:", "local sources" if args.verify_local else "aggregate check",
          "| 810 images, 188 scored, 118 patients |", len(inputs)+len(tables), "tables")


if __name__ == "__main__":
    main()
