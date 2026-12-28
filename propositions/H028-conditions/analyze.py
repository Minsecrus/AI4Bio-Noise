"""Compare fixed forecasts, changing only which context is visible. Standard library offline."""
from __future__ import annotations

import argparse
import math
import random
import runpy
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
src = runpy.run_path(str(HERE / "archive28.py"))
extra = runpy.run_path(str(HERE / "diagnostics.py"))
google = runpy.run_path(str(HERE / "deepmind.py"))
read, save, DATA, CELL = (src[k] for k in ("read", "save", "DATA", "CELL"))
STATES = ("cidi", "cido", "codi", "codo")
MODELS = ("global", "A", "S", "G", "B", "L", "C")
STEPS = (("A", "B"), ("B", "C"), ("A", "C"))


def grouped(rows, key):
    groups = defaultdict(list)
    for row in rows:
        groups[row[key]].append(row)
    return dict(sorted(groups.items()))


def load_records():
    observations = read(src["RECORDS"])
    metadata = read(DATA / "conditions.csv")
    def key(row):
        return row["protein"], row["pdb"]
    meta = {key(row): row for row in metadata}
    if len(meta) != len(metadata) or sorted(meta) != sorted(map(key, observations)):
        raise ValueError("Expected a one-to-one metadata join")
    rows = []
    for obs in observations:
        m = meta[key(obs)]
        # Two pH=0 records are too ambiguous to use as observations of acidity.
        growth = (float(m["ph"]), float(m["kelvin"]), m["method"]) if (
            m["ph"] and 0 < float(m["ph"]) <= 14 and m["kelvin"] and m["method"]) else None
        lattice = (m["space_group"], *(float(m[k]) for k in CELL)) if (
            m["space_group"] and all(m[k] for k in CELL)) else None
        rows.append({k: obs[k] for k in ("protein", "gene", "paper", "pdb", "state", "released")} |
                    dict(seq=m["sequence_sha256"], growth=growth, lattice=lattice))
    return rows


def matches(a, b):
    """No outcomes or local coordinates used for similarity."""
    s = bool(a["seq"]) and a["seq"] == b["seq"]
    x, y = a["growth"], b["growth"]
    g = bool(x and y and x[2] == y[2] and abs(x[0] - y[0]) <= .5 + 1e-10
             and abs(x[1] - y[1]) <= 5 + 1e-10)
    x, y = a["lattice"], b["lattice"]
    l = bool(x and y and x[0] == y[0] and
             all(max(i, j) <= 1.03 * min(i, j) + 1e-10 for i, j in zip(x[1:4], y[1:4])) and
             all(abs(i - j) <= 2 + 1e-10 for i, j in zip(x[4:], y[4:])))
    return s, g, l


def split(rows, year):
    old = [r for r in rows if int(r["released"][:4]) <= year]
    seen = {r["paper"] for r in old}
    later = [r for r in rows if int(r["released"][:4]) > year and r["paper"] not in seen]
    return grouped(old, "protein"), grouped(later, "protein")


def weights(rows):
    n = Counter(r["paper"] for r in rows)
    return [1 / n[r["paper"]] for r in rows]


def normalize(values):
    total = math.fsum(values)
    return tuple(v / total for v in values)


def distribution(rows, w):
    return normalize([math.fsum(v for v, r in zip(w, rows) if r["state"] == k) for k in STATES])


def predict(old, w, prior, target, strength=2):
    flags = [matches(r, target) for r in old]
    totals, contributions = {}, {}
    for k, col in zip("SGL", zip(*flags)):
        contributions[k] = [math.fsum(v for r, v, yes in zip(old, w, col) if yes and r["state"] == state)
                            for state in STATES]
        totals[k] = math.fsum(contributions[k])
    probs = {"A": prior}
    for name, keys in (("S", "S"), ("G", "G"), ("B", "SG"), ("L", "L"), ("C", "SGL")):
        probs[name] = (normalize([strength * p + math.fsum(contributions[k][i] for k in keys)
                                  for i, p in enumerate(prior)])
                       if any(totals[k] for k in keys) else prior)
    return probs, totals


def top(p):
    return STATES[max(range(4), key=lambda i: round(p[i], 13))]


def loss(p, state):
    return math.fsum((v - int(k == state)) ** 2 for k, v in zip(STATES, p))


def compare(rows, w, preds):
    """Score per protein, with two post hoc within-protein controls."""
    w = normalize(w)
    avg = tuple(math.fsum(v * x for v, x in zip(w, col)) for col in zip(*preds))
    brier = math.fsum(v * loss(p, r["state"]) for v, p, r in zip(w, preds, rows))
    acc = math.fsum(v for v, p, r in zip(w, preds, rows) if top(p) == r["state"])
    constant = math.fsum(v * loss(avg, r["state"]) for v, r in zip(w, rows))
    dispersion = math.fsum(v * math.fsum((a - b) ** 2 for a, b in zip(p, avg)) for v, p in zip(w, preds))
    return dict(brier=brier, accuracy=acc, constant=constant, shuffled=constant + dispersion,
                within=constant - brier)


def components(groups):
    """Connected proteins via any shared paper among records used in the comparison."""
    first, links = {}, defaultdict(set)
    for protein, papers in groups.items():
        for paper in papers:
            other = first.setdefault(paper, protein)
            links[protein].add(other)
            links[other].add(protein)
    labels = {}
    for node in sorted(groups):
        stack = [node]
        while stack:
            key = stack.pop()
            if key not in labels:
                labels[key] = node
                stack.extend(links[key])
    return labels


def one_run(rows, scenario="main", year=2021, strength=2, subset="", micro=False):
    train, test = split(rows, year)
    global_prior = normalize([math.fsum(col) for col in zip(*[distribution(rs, weights(rs))
                                                            for rs in train.values()])])
    detail, proteins, groups, all_papers = [], [], {}, set()
    for protein in sorted(train.keys() & test.keys()):
        old, new = train[protein], test[protein]
        k_old, st = len({r["paper"] for r in old}), len({r["state"] for r in old})
        if subset != "any" and (k_old < 3 or st < 2):
            continue
        w = weights(old)
        prior = distribution(old, w)
        kept, preds = [], defaultdict(list)
        for row in new:
            prob, mass = predict(old, w, prior, row, strength)
            if ((subset == "seen_seq" and not mass["S"]) or
                    (subset == "complete" and not row["growth"])):
                continue
            kept.append(row)
            prob["global"] = global_prior
            for name in MODELS:
                preds[name].append(prob[name])
            if scenario == "main":
                obs = {k: row[k] for k in ("protein", "gene", "pdb", "released", "paper", "state")}
                obs.update({k + "_mass": v for k, v in mass.items()})
                for name in MODELS:
                    obs.update({name + "_" + k: v for k, v in zip(STATES, prob[name])})
                    obs[name + "_top"] = top(prob[name])
                    obs[name + "_loss"] = loss(prob[name], row["state"])
                detail.append(obs)
        if not kept:
            continue
        papers = {r["paper"] for r in kept}
        all_papers.update(papers)
        groups[protein] = papers | {r["paper"] for r in old}
        wt = [1.0] * len(kept) if micro else weights(kept)
        item = dict(protein=protein, gene=old[0]["gene"], history_papers=k_old, history_states=st,
                    papers=len(papers), entries=len(kept), observed_states=len({r["state"] for r in kept}),
                    weight=len(kept) if micro else 1)
        for name in MODELS:
            score = compare(kept, wt, preds[name])
            item.update({name + "_" + metric: v for metric, v in score.items()})
        for a, b in STEPS:
            item[a + b] = item[a + "_brier"] - item[b + "_brier"]
        proteins.append(item)
    comp = components(groups)
    for r in proteins:
        r["cluster"] = comp[r["protein"]]
    scope = dict(scenario=scenario, year=year, proteins=len(proteins), clusters=len(set(comp.values())),
                 papers=len(all_papers), entries=sum(r["entries"] for r in proteins),
                 multistate=sum(r["observed_states"] > 1 for r in proteins))
    return scope, proteins, detail


def average(items, name):
    return math.fsum(r[name] * r["weight"] for r in items) / sum(r["weight"] for r in items)


def limits(values):
    s = sorted(values)
    return s[124], s[4874]


def stability(scope, items):
    by_group = list(grouped(items, "cluster").values())
    n = len(by_group)
    for a, b in STEPS:
        key = a + b
        gain = average(items, key)
        total = sum(r["weight"] for r in items)
        masses = [sum(r["weight"] for r in g) for g in by_group]
        sums = [math.fsum(r[key] * r["weight"] for r in g) for g in by_group]
        omit = [(gain * total - x) / (total - m) for x, m in zip(sums, masses) if m < total]
        rng = random.Random(2801)
        boot = []
        for _ in range(5000):
            sample = rng.choices(range(n), k=n)
            boot.append(math.fsum(sums[i] for i in sample) / sum(masses[i] for i in sample))
        lo, hi = limits(boot)
        yield dict(**scope, step=key, gain=gain, shift=average(items, a+"_constant") - average(items, b+"_constant"),
                   within=average(items, b+"_within") - average(items, a+"_within"),
                   improve=sum(r[key] > 1e-12 for r in items), worsen=sum(r[key] < -1e-12 for r in items),
                   lowest_omission=min(omit, default=""), highest_omission=max(omit, default=""),
                   p025=lo, p975=hi)


def conflicts(rows):
    groups = defaultdict(list)
    for r in rows:
        if r["seq"] and r["growth"]:
            groups[r["protein"], r["seq"], r["growth"]].append(r)
    table = []
    for (acc, seq, growth), items in sorted(groups.items()):
        if len({r["paper"] for r in items}) < 2:
            continue
        table.append(dict(protein=acc, gene=items[0]["gene"], sequence_sha256=seq, ph=growth[0],
                          kelvin=growth[1], method=growth[2], papers=len({r["paper"] for r in items}),
                          states=len({r["state"] for r in items}), entries=len(items),
                          pdb_states=" ".join(r["pdb"]+"="+r["state"] for r in items)))
    return table

def calculate(rows):
    results = defaultdict(list)
    options = dict(main={}, entry={"micro": True}, earlier={"year": 2019}, later={"year": 2023},
                   weaker={"strength": 1}, stronger={"strength": 5}, same_sequence={"subset": "seen_seq"},
                   growth_complete={"subset": "complete"}, all_history={"subset": "any"})
    for scenario, params in options.items():
        scope, proteins, detail = one_run(rows, scenario, **params)
        if not proteins:
            raise ValueError(f"No eligible proteins in {scenario}")
        for name in MODELS:
            metrics = {metric: average(proteins, name+"_"+metric)
                       for metric in ("brier", "accuracy", "constant", "shuffled", "within")}
            results["scores"].append(dict(**scope, model=name, **metrics))
        results["gains"].extend(stability(scope, proteins))
        if scenario == "main":
            results["proteins"] = proteins
            results["predictions"] = detail
    results["same_conditions"] = conflicts(rows)
    train, test = split(rows, 2021)
    primary = {(p["protein"], p["pdb"]) for p in results["predictions"]}
    for stage, subset in (("all", rows), ("history", [r for batch in train.values() for r in batch]),
                          ("independent_paper", [r for batch in test.values() for r in batch]),
                          ("primary", [r for r in rows if (r["protein"], r["pdb"]) in primary])):
        results["coverage"].append(dict(stage=stage, entries=len(subset), pdb=len({r["pdb"] for r in subset}),
                                        proteins=len({r["protein"] for r in subset}),
                                        papers=len({r["paper"] for r in subset}),
                                        **{k: sum(bool(r[k]) for r in subset) for k in ("seq", "growth", "lattice")}))
    return results


def decimal_rows(rows):
    return [{k: (f"{x:.10f}" if abs(x) > 5e-11 else "0.0000000000") if isinstance(x, float)
             else x for k, x in r.items()} for r in rows]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    if args.verify_local:
        src["rebuild"](fetch=False, check=True)
        extra["check_ligands"](src)
    tables = calculate(load_records())
    tables.update(extra["diagnostic"](tables, grouped))
    tables.update(google["audit"](DATA, src["RAW"], read, args.verify_local))
    for name, rows in tables.items():
        save(HERE / "results" / (name + ".csv"), decimal_rows(rows), args.check)
    print(f"{len(tables)} H028 tables {'verified' if args.check else 'written'}")
    for r in tables["scores"][:len(MODELS)]:
        print(r["model"], *(f"{k}={r[k]:.6f}" for k in ("brier", "accuracy", "within")))


if __name__ == "__main__":
    main()
