"""BTK retrospective comparisons, all values computed from archived tables by default."""
import argparse
import itertools
import math
import runpy
from collections import Counter, defaultdict
from statistics import mean

import evidence as src


HERE = src.HERE
H28 = runpy.run_path(str(HERE.parents[1] / "H028-conditions/analyze.py"))
read, save = H28["read"], H28["save"]
weights = H28["weights"]


def fmt(x):
    return f"{x:.10f}"


def score(mode, group, rows, probs):
    blocks = defaultdict(list)
    for x, y in itertools.combinations(rows, 2):
        if x["state"] == y["state"] or x["paper"] == y["paper"]:
            continue
        if x["state"] == "codi":
            x, y = y, x
        diff = probs[x["pdb"]] - probs[y["pdb"]]
        win = .5 if abs(diff) <= 1e-12 else int(diff > 0)
        blocks[tuple(sorted((x["paper"], y["paper"])))].append((x, y, win))
    total = sum(len(v) for v in blocks.values())
    wins = 0
    pairs = []
    for k, entries in sorted(blocks.items()):
        for x, y, win in entries:
            weight = 1 / (len(blocks) * len(entries))
            wins += weight * win
            pairs.append(dict(mode=mode, group=group, cidi=x["pdb"], codi=y["pdb"],
                              paper_cidi=x["paper"], paper_codi=y["paper"], win=win, weight=fmt(weight)))
    hits = Counter()
    losses = defaultdict(list)
    for r in rows:
        p = probs[r["pdb"]]
        hits[r["state"]] += int((p >= .5) == (r["state"] == "cidi"))
        losses[r["paper"]].append(2 * (p - int(r["state"] == "cidi"))**2)
    out = dict(mode=mode, group=group, papers=len(losses), entries=len(rows),
               cidi=sum(r["state"] == "cidi" for r in rows),
               right_cidi=hits["cidi"], right_codi=hits["codi"],
               paper_pairs=len(blocks), pairs=total, paired=fmt(wins) if total else "",
               ties=sum(i["win"] == .5 for i in pairs),
               brier=fmt(mean(mean(v) for v in losses.values())))
    return out, pairs


def axis_analysis(old, test, setting, authors):
    w = weights(old)
    prior = H28["distribution"](old, w)
    details = []
    variants = {}
    axes = []
    for r in old + test:
        if r["pdb"] in setting:
            axes.append(dict(pdb=r["pdb"], period="test" if r in test else "history",
                             symbol=setting[r["pdb"]], state=r["state"],
                             abc=" ".join(map(str, r["lattice"][1:4])),
                             aligned=" ".join(map(str, src.axis_row(r, setting)["lattice"][1:4]))))
    expected = {r["pdb"]: r for r in read(HERE.parents[1]/"H028-conditions/results/predictions.csv")
                if r["protein"] == "Q06187"}
    for name, mapping in [("original", {}), ("aligned", setting)]:
        train = [src.axis_row(r, mapping) for r in old]
        for r in test:
            target = src.axis_row(r, mapping)
            p = r["pdb"]
            probs, mass = H28["predict"](train, w, prior, target)
            matches = [(t, v) for t, v in zip(train, w) if H28["matches"](t, target)[2]]
            values = {}
            for model in ("A", "B", "L", "C"):
                prob = probs[model][0]
                if name == "original" and abs(prob - float(expected[p][model+"_cidi"])) > 6e-11:
                    raise ValueError(p)
                values[model] = fmt(prob)
                variants.setdefault(name+"_"+model, {})[p] = prob
            details.append(dict(mode=name, pdb=p, state=r["state"], **values, L_n=len(matches),
                                L_mass=fmt(mass["L"]), L_cidi=fmt(math.fsum(
                                    v for m, v in matches if m["state"] == "cidi")),
                                L_ids=" ".join(t["pdb"] for t, v in matches)))
    summary, pairs = [], []
    groups = {"all": test, "omit_8GC8": [r for r in test if r["pdb"] != "8GC8"],
              "omit_9YT9": [r for r in test if r["pdb"] != "9YT9"],
              "no_shared_controls": [r for r in test if r["state"] == "cidi" or
                                     not any(int(v) for k, v in authors[r["pdb"]].items() if "_shared_" in k)]}
    for mode, values in variants.items():
        for g, rs in groups.items():
            row, items = score(mode, g, rs, values)
            summary.append(row)
            if mode.endswith("_C") and g == "all":
                pairs.extend(items)
    return dict(axes=axes, axis_matches=details, axis_scores=summary, pairs=pairs), variants


def nearest(history, test, values, group, exclude=()):
    summary, details = [], []
    estimates = defaultdict(dict)
    for target in test:
        x = target["pdb"]
        omitted = {t["paper"] for t in history if tuple(sorted((x, t["pdb"]))) in exclude}
        omitted.add(target["paper"])
        train = [r for r in history if r["paper"] not in omitted]
        prior = H28["distribution"](train, weights(train))[0]
        estimates["prior"][x] = prior
        for mode in ("cell", "reflection"):
            def key(r):
                y = r["pdb"]
                if mode == "cell":
                    distance = math.sqrt(math.fsum(math.log(i / j)**2 for i, j in
                                                   zip(target["lattice"][1:4], r["lattice"][1:4])))
                else:
                    distance = -values[x, y]
                return distance, y
            by_paper = {}
            for r in sorted(train, key=key):
                by_paper.setdefault(r["paper"], r)
            close = list(by_paper.values())[:3]
            if len(close) < 3:
                raise ValueError("Fewer than three distinct training papers")
            votes = sum(t["state"] == "cidi" for t in close)
            prob = (2*prior + votes)/5
            estimates[mode][x] = prob
            details.append(dict(group=group, mode=mode, pdb=x, state=target["state"],
                                papers=len(by_paper), prior=fmt(prior), cidi_votes=votes,
                                prob_cidi=fmt(prob), neighbor_ids=" ".join(r["pdb"] for r in close),
                                metric=" ".join(fmt(key(r)[0] if mode == "cell" else -key(r)[0])
                                                for r in close)))
    for mode, probs in estimates.items():
        summary.append(score(mode, group, test, probs)[0])
    return summary, details


def diffraction(old, test, setting, variants):
    similarity = {(r["test"], r["history"]): float(r["similarity"])
                  for r in read(HERE/"similarities.csv")}
    linked = {(r["pdb1"], r["pdb2"]) for r in read(HERE/"shared.csv")}
    early = [src.axis_row(r, setting) for r in old if r["pdb"] in setting]
    late = [src.axis_row(r, setting) for r in test if r["pdb"] in setting]
    alt = {r["pdb"]: r["other"] for r in read(H28["src"]["RECORDS"]) if r["protein"] == "Q06187"}
    if any(alt[r["pdb"]] not in {"A=cidi", "A=codi"} for r in early):
        raise ValueError("Incomplete secondary classification")
    secondary = [r | dict(state=alt[r["pdb"]].split("=")[1]) for r in early]
    cols = {r["pdb"]: r["column"] for r in read(HERE/"reflections.csv")}
    intensity = [r for r in early if cols[r["pdb"]] == "intensity_meas"]
    amplitude = [r for r in early if cols[r["pdb"]] == "F_meas_au"]
    overlap = {r["paper"] for r in early for t in late if tuple(sorted((r["pdb"], t["pdb"]))) in linked}
    unique = [r for r in early if r["paper"] not in overlap]
    summary = [score(m, "later", late, variants[m])[0] for m in ("original_C", "aligned_C")]
    predictions = []
    for tag, train, targets, exclude in [
            ("later", early, late, ()), ("later_exclude", early, late, linked),
            ("later_alt_train", secondary, late, ()), ("early", early, early, ()),
            ("early_exclude", early, early, linked), ("early_alt", secondary, secondary, linked),
            ("later_I", intensity, late, ()), ("later_F", amplitude, late, ()),
            ("later_shared_train", unique, late, ())]:
        rows, detail = nearest(train, targets, similarity, tag, exclude)
        summary.extend(rows)
        predictions.extend(detail)
    return dict(reflection_scores=summary, neighbors=predictions)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-local", action="store_true")
    parser.add_argument("--fetch", action="store_true", help="Download missing BTK archive files")
    args = parser.parse_args()
    history, future = H28["split"](H28["load_records"](), 2021)
    old, test = history["Q06187"], future["Q06187"]
    if {r["state"] for r in old + test} != {"cidi", "codi"}:
        raise ValueError("Unexpected BTK state")
    if args.verify_local or args.fetch:
        tables = src.extract(H28, old, test, args.fetch)
        for name, rows in tables.items():
            save(HERE/(name+".csv"), rows, args.check)
        print(f"BTK: checked {len(tables['sources'])} sources and H027 KLIFS")
    symbols = {r["pdb"]: r["symbol"] for r in read(HERE/"reflections.csv")
               if r["symbol"] in (src.ALT, src.STD) and int(r["eligible"])}
    if set(symbols) != {r["pdb"] for r in old + test if r["lattice"][0] == "18"}:
        raise ValueError("Space group 18 incomplete")
    authors = {r["pdb"]: r for r in read(HERE/"authors.csv")}
    tables, variants = axis_analysis(old, test, symbols, authors)
    tables.update(diffraction(old, test, symbols, variants))
    for name, rows in tables.items():
        save(HERE/(name+".csv"), rows, args.check)
    print("BTK:", len(tables["axes"]), "group 18 entries,", len(tables["neighbors"]), "neighbor rows")


if __name__ == "__main__":
    main()
