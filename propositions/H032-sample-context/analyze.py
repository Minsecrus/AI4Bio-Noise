"""H032: fixed archive comparisons. Only NumPy required for the analysis."""
import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import runpy
from statistics import mean

import numpy as np

HERE = Path(__file__).resolve().parent
src = runpy.run_path(str(HERE / "archive32.py"))
h, read, save = src["h"], src["read"], src["save"]
STATES = h["STATES"]
MODELS = {"A": "", "B": "sg", "P": "sgp", "M": "sgpml", "C": "sgx", "D": "sgpmlx",
          "positive": "sguvl"}
SPLITS = ("time", "authors", "lattice", "both", "fixed")
METHODS = ("vote", "ridge")
grouped = h["grouped"]


def join():
    ctx = read(HERE / "data/context.csv")
    lookup = {(r["protein"], r["pdb"]): r for r in ctx}
    people = defaultdict(set)
    rows = []
    for r in h["load_records"]():
        m = lookup.get((r["protein"], r["pdb"]))
        if m:
            rows.append(r | m)
            people[r["paper"]].update(m["authors"].split())
    if len(rows) != len(lookup) or len(lookup) != len(ctx):
        raise ValueError("context keys not unique or unmatched")
    rows = [r | {"people": people[r["paper"]]} for r in rows]
    if not all(r["people"] for r in rows):
        raise ValueError("empty author record")
    # Use the original time split before filtering: a paper might cover another protein.
    main = read(src["H28"] / "results/predictions.csv")
    old = [r for r in rows if r["released"][:4] <= "2021"]
    new = [r for r in rows if r["released"][:4] > "2021"]
    if {(r["protein"], r["pdb"]) for r in main} != {(r["protein"], r["pdb"]) for r in new}:
        raise ValueError("different H028 targets")
    return grouped(old, "protein"), grouped(new, "protein")


def similarity(rows):
    def same(key, exclude_none=False):
        keys = [r[key] for r in rows]
        return np.array([[float(bool(x) and x == y and (not exclude_none or x != "none"))
                          for y in keys] for x in keys])
    v = dict(s=same("seq"), p=same("partners"), m=same("phosphorylation"), l=same("ligands"),
             u=same("partners", True), v=same("phosphorylation", True))
    flags = np.array([[h["matches"](a, b)[1:] for b in rows] for a in rows], dtype=float)
    v.update(g=flags[:, :, 0], x=flags[:, :, 1])
    if not all(r["lattice"] for r in rows):
        raise ValueError("missing unit cell")
    cells = np.array([r["lattice"][1:] for r in rows])
    cells[:, :3] = np.log(cells[:, :3]) / .1
    cells[:, 3:] /= 10
    d2 = np.sum((cells[:, None, :] - cells[None, :, :])**2, axis=2)
    sg = np.array([r["lattice"][0] for r in rows])
    k = v | dict(g=same("growth"), x=((sg[:, None] == sg[None, :]) + np.exp(-.5*d2)) / 2)
    return dict(vote=v, ridge=k)


def splits(old, new, lattice):
    n = len(old)
    bans = []
    for j, r in enumerate(new):
        authors = {o["paper"] for o in old if r["people"] & o["people"]}
        near = {o["paper"] for i, o in enumerate(old) if lattice[i, n+j]}
        bans.append(dict(time=set(), authors=authors, lattice=near, both=authors | near))
    fixed = set.union(*(b["both"] for b in bans))
    for j, b in enumerate(bans):
        for name, dropped in (b | {"fixed": fixed}).items():
            yield name, j, tuple(i for i, o in enumerate(old) if o["paper"] not in dropped)


def forecasts(rows, fit, targets, kernels):
    # Only the states of retained historical entries are read.
    if not fit:
        return {(method, model): np.full((len(targets), 4), .25) for method in METHODS for model in MODELS}
    train = [rows[i] for i in fit]
    w = np.array(h["weights"](train))
    y = np.eye(4)[[STATES.index(o["state"]) for o in train]]
    prior = (w @ y) / w.sum()
    answer = {}
    for method, values in kernels.items():
        for model, fields in MODELS.items():
            if not fields:
                pred = np.tile(prior, (len(targets), 1))
            else:
                query = sum(values[f][np.ix_(targets, fit)] for f in fields)
                if method == "vote":
                    pred = 2*prior + (query*w) @ y
                else:
                    gram = sum(values[f][np.ix_(fit, fit)] for f in fields)
                    coef = np.linalg.solve(gram + np.diag(1/w), y - prior)
                    pred = np.maximum(0, prior + query @ coef)
                pred /= pred.sum(axis=1, keepdims=True)
            answer[method, model] = pred
    return answer


def predict(old, new):
    n = len(old)
    kernels = similarity(old + new)
    groups = defaultdict(list)
    for name, j, fit in splits(old, new, kernels["vote"]["x"]):
        groups[fit].append((name, j))
    for fit, requests in groups.items():
        targets = sorted({n+j for name, j in requests})
        probs = forecasts(old, fit, targets, kernels)
        for name, j in requests:
            obs = new[j]
            mass = {f: int(sum(kernels["vote"][f][i, n+j] for i in fit)) for f in "pmlx"}
            info = dict(split=name, protein=obs["protein"], gene=obs["gene"], pdb=obs["pdb"],
                        paper=obs["paper"], state=obs["state"], records=len(fit),
                        articles=len({old[i]["paper"] for i in fit}), **mass)
            if name in ("lattice", "both", "fixed") and mass["x"]:
                raise ValueError("crystal exclusion failed")
            for method in METHODS:
                item = info | dict(method=method)
                for model in MODELS:
                    prob = probs[method, model][targets.index(n+j)]
                    item[model] = tuple(float(x) for x in prob)
                yield item


def pairs(entries, model):
    scores = defaultdict(list)
    for a, b in combinations(entries, 2):
        if a["paper"] == b["paper"] or a["state"] == b["state"]:
            continue
        i, j = STATES.index(a["state"]), STATES.index(b["state"])
        d = (a[model][i] - a[model][j]) - (b[model][i] - b[model][j])
        scores[tuple(sorted([a["paper"], b["paper"]]))].append(.5 if abs(d) <= 1e-10 else float(d > 0))
    return dict(pairing=mean(mean(v) for v in scores.values()) if scores else "",
                tie=mean(v.count(.5)/len(v) for v in scores.values()) if scores else "",
                paper_pairs=len(scores), entry_pairs=sum(map(len, scores.values())))


def summarize(entries, clusters):
    for protein, rows in grouped(entries, "protein").items():
        for model in MODELS:
            pred = [r[model] for r in rows]
            score = h["compare"](rows, h["weights"](rows), pred)
            yield dict(protein=protein, gene=rows[0]["gene"], cluster=clusters[protein], model=model,
                       papers=len(grouped(rows, "paper")), entries=len(rows), no_history=sum(not r["records"] for r in rows),
                       **score, **pairs(rows, model))


def average(rows, entries, model):
    rs = [r for r in rows if r["model"] == model]
    paired = [r for r in rs if r["pairing"] != ""]
    return dict(model=model, proteins=len(rs), entries=len(entries), papers=len(grouped(entries, "paper")),
                no_history=sum(r["no_history"] for r in rs), min_articles=min(r["articles"] for r in entries),
                **{f+"_matched": sum(bool(r[f]) for r in entries) for f in "pmlx"},
                brier=mean(r["brier"] for r in rs), within=mean(r["within"] for r in rs),
                accuracy=mean(r["accuracy"] for r in rs),
                micro=mean(h["loss"](r[model], r["state"]) for r in entries),
                paired=len(paired), pairing=mean(r["pairing"] for r in paired),
                tie=mean(r["tie"] for r in paired))


def calculate():
    old, new = join()
    clusters = {r["protein"]: r["cluster"] for r in read(src["H28"] / "results/proteins.csv")}
    base = {(r["protein"], r["pdb"]): r for r in read(src["H28"] / "results/predictions.csv")}
    all_preds = [r for key in new for r in predict(old[key], new[key])]
    tables = defaultdict(list)
    for split in SPLITS:
        for method in METHODS:
            header = dict(split=split, method=method)
            rows = sorted((r for r in all_preds if r["split"] == split and r["method"] == method),
                          key=lambda r: (r["protein"], r["pdb"]))
            if len(rows) != len(base):
                raise ValueError("target count")
            for r in rows:
                flat = {k: v for k, v in r.items() if k not in MODELS}
                for model in MODELS:
                    for state, p in zip(STATES, r[model]):
                        field = model+"_"+state
                        if split == "time" and method == "vote" and model in "ABC":
                            if abs(p - float(base[r["protein"], r["pdb"]][field])) > 1e-9:
                                raise ValueError(field)
                        flat[field] = p
                tables["predictions"].append(flat)
            scores = list(summarize(rows, clusters))
            tables["proteins"].extend(header | r for r in scores)
            for scope, omit in [("all", None), ("omit_largest", "O14965")]:
                ss = [r for r in scores if r["cluster"] != omit]
                rr = [r for r in rows if clusters[r["protein"]] != omit]
                for model in MODELS:
                    tables["summary"].append(header | dict(scope=scope) | average(ss, rr, model))
            for a, b in [("B","P"), ("B","M"), ("M","D"), ("B","C"), ("B","positive")]:
                by = defaultdict(dict)
                for r in scores:
                    by[r["protein"]][r["model"]] = r["brier"]
                gains = {k: t[a] - t[b] for k,t in by.items()}
                omit = [mean(g for k,g in gains.items() if clusters[k] != c) for c in sorted(set(clusters.values()))]
                tables["gains"].append(header | dict(before=a, after=b, gain=mean(gains.values()),
                    improve=sum(g > 1e-10 for g in gains.values()), worsen=sum(g < -1e-10 for g in gains.values()),
                    omit_min=min(omit), omit_max=max(omit)))
    return tables


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    p.add_argument("--verify-local", action="store_true")
    args = p.parse_args()
    if args.verify_local:
        src["main"]()
    tables = calculate()
    for name, rows in tables.items():
        # Do not encode sub-1e-9 numerical differences between linear algebra builds.
        clean = [{k: ("0.00000000" if abs(v) < 5e-9 else f"{v:.8f}") if isinstance(v, float) else v
                  for k,v in r.items()} for r in rows]
        save(HERE / "results" / (name+".csv"), clean, args.check)
    print(len(tables["predictions"]), "target/scenario/method combinations. H028 A/B/C reproduced.")


if __name__ == "__main__":
    main()
