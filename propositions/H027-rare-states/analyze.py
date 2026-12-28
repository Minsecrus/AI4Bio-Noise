"""H027. Recalculate using only the tracked tables, optionally checking against the raw cache."""
from __future__ import annotations

import argparse
import csv
import io
import math
import runpy
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
START = "2022-01-01"
CODES = ("cidi", "cido", "codi", "codo")
SCENARIOS = ("main", "quarter", "two_later", "resolution_2", "no_mutation", "after_paper", "dfg")


def table(rows):
    out = io.StringIO(newline="")
    w = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return out.getvalue()


def save(folder, name, rows, check):
    path = HERE / folder / (name + ".csv")
    contents = table(rows)
    if check:
        if path.read_text(encoding="utf-8") != contents:
            raise ValueError(f"Table differs: {path}")
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_text(contents, encoding="utf-8", newline="")


def read(name):
    with (HERE / "data" / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def ratio(n, d):
    return round(n / d, 8) if d else ""


def exact_sign(positive, negative):
    n = positive + negative
    if n == 0:
        return ""
    return min(1, 2 * sum(math.comb(n, j) for j in range(min(positive, negative)+1)) / 2**n)


def assignment(pairs):
    """Exact distribution of net preference after permuting fixed labels among protein pairs."""
    labels = sorted({p["model"] for p in pairs})
    counts = tuple(sum(p["model"] == x for p in pairs) for x in labels)

    @lru_cache(None)
    def visit(remaining):
        if not any(remaining):
            return {0: 1}
        row = pairs[len(pairs) - sum(remaining)]
        hist = Counter()
        for k, value in enumerate(remaining):
            if value:
                rest = list(remaining)
                rest[k] -= 1
                gain = int(labels[k] == row["common"]) - int(labels[k] == row["minor"])
                for score, count in visit(tuple(rest)).items():
                    hist[score + gain] += count
        return hist

    return visit(counts)


def group_records(records):
    groups = defaultdict(list)
    seen = set()
    for item in records:
        p, pdb = item["protein"], item["pdb"]
        if (p, pdb) in seen or item["state"] not in CODES or item["model"] not in CODES:
            raise ValueError((p, pdb))
        seen.add((p, pdb))
        groups[p].append(item)
    if any(len({row["model"] for row in rows}) != 1 for rows in groups.values()):
        raise ValueError("A single prediction per protein is required")
    return groups


def classify(rows, scenario, top_override=None):
    """Count distinct papers per state, never reusing a pre-cutoff paper in later counts."""
    dfg = scenario == "dfg"
    codes = ("di", "do") if dfg else CODES
    previous = {r["paper"] for r in rows if r["released"] < START}
    if len(previous) < 3:
        return [], "short_history"
    old = defaultdict(set)
    later = defaultdict(list)
    for row in rows:
        state = row["state"][-2:] if dfg else row["state"]
        if row["released"] < START:
            old[state].add(row["paper"])
        elif row["paper"] in previous:
            continue
        elif scenario == "no_mutation" and int(row["mutation"]):
            continue
        elif scenario == "resolution_2" and float(row["resolution"]) > 2:
            continue
        elif scenario == "after_paper" and row["released"] <= "2023-09-15":
            continue
        else:
            later[state].append(row)
    highest = max(map(len, old.values()))
    winners = [s for s in codes if len(old[s]) == highest]
    if top_override:
        winners = [top_override]
    if len(winners) != 1:
        return [], "tied"
    top = winners[0]
    first = rows[0]
    model = first["model"][-2:] if dfg else first["model"]
    details = []
    for s in codes:
        ordered = sorted(later[s], key=lambda r: (float(r["resolution"]), r["pdb"]))
        group = "common" if s == top else "minor" if old[s] else "unseen"
        details.append(dict(protein=first["protein"], gene=first["gene"], model=model,
                            state=s, group=group, history_papers=len(previous),
                            old=len(old[s]), later=len({r["paper"] for r in ordered}),
                            conflict=int(model != s), best_pdb=ordered[0]["pdb"] if ordered else "",
                            best_resolution=ordered[0]["resolution"] if ordered else "",
                            later_pdb=" ".join(r["pdb"] for r in ordered)))
    return details, "eligible"


def choose_pair(details, scenario):
    if not details:
        return None
    minimum = 2 if scenario == "two_later" else 1
    common = next(r for r in details if r["group"] == "common")
    minority = [r for r in details if r["group"] == "minor" and r["later"] >= minimum
                and (scenario != "quarter" or 4 * r["old"] <= common["old"])]
    if common["later"] < minimum or not minority:
        return None
    chosen = min(minority, key=lambda r: (r["old"], r["state"]))
    row = dict(scenario=scenario, protein=common["protein"], gene=common["gene"], model=common["model"])
    for role, item in (("common", common), ("minor", chosen)):
        row[role] = item["state"]
        for k in ("old", "later", "conflict", "best_pdb", "best_resolution"):
            row[role + "_" + k] = item[k]
    row["direction"] = chosen["conflict"] - common["conflict"]
    return row


def sensitivity(pairs, scenario):
    n = len(pairs)
    plus = sum(r["direction"] == 1 for r in pairs)
    minus = sum(r["direction"] == -1 for r in pairs)
    diff = plus - minus
    omitted = [ratio(diff - r["direction"], n-1) for r in pairs] if n > 1 else []
    constant = "di" if scenario == "dfg" else "cidi"
    common = sum(r["common"] != constant for r in pairs)
    minor = sum(r["minor"] != constant for r in pairs)
    perm = assignment(pairs)
    total = sum(perm.values())
    return dict(scenario=scenario, pairs=n, common_conflicts=n-plus, minor_conflicts=n-minus,
                only_minor=plus, only_common=minus, both=n-plus-minus,
                gap=ratio(diff, n), p_sign=exact_sign(plus, minus),
                loo_min=min(omitted, default=""), loo_max=max(omitted, default=""),
                constant_common=common, constant_minor=minor, constant_gap=ratio(minor-common, n),
                shuffled_mean_gap=ratio(sum(k*v for k, v in perm.items()), n*total),
                shuffled_ge=ratio(sum(v for k, v in perm.items() if k >= diff), total) if n else "")


def compare_classifiers(records):
    counts = Counter((r["state"], v.split("=")[1]) for r in records for v in r["other"].split())
    return [dict(klifs=s, published=t, chains=counts[s, t]) for s in CODES for t in (*CODES, "wcd")]


def calculate(records):
    groups = group_records(records)
    states, all_pairs, summary = [], [], []
    for scenario in SCENARIOS:
        pairs = []
        flow = Counter()
        for key, rows in sorted(groups.items()):
            details, status = classify(rows, scenario)
            flow[status] += 1
            if scenario == "main":
                states.extend(details)
            pair = choose_pair(details, scenario)
            if pair:
                pairs.append(pair)
        all_pairs.extend(pairs)
        summary.append({**sensitivity(pairs, scenario), **{k: flow[k] for k in ("short_history", "tied", "eligible")}})
    recurrent = []
    for group in ("common", "minor", "unseen"):
        rows = [s for s in states if s["group"] == group]
        later = [s for s in rows if s["later"]]
        recurrent.append(dict(group=group, protein_states=len(rows), seen_later=len(later),
                              seen_twice=sum(s["later"] >= 2 for s in later),
                              conflicts_later=sum(s["conflict"] for s in later),
                              proteins_with_later=len({s["protein"] for s in later})))
    main = [p for p in all_pairs if p["scenario"] == "main"]
    hist = assignment(main)
    permutation = [dict(net=net, allocations=count, fraction=ratio(count, sum(hist.values())))
                   for net, count in sorted(hist.items())]
    return dict(states=states, pairs=all_pairs, sensitivity=summary, recurrence=recurrent,
                permutation=permutation, classifiers=compare_classifiers(records))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare results without writing")
    parser.add_argument("--verify-local", action="store_true", help="Re-extract and compare cached inputs")
    parser.add_argument("--extract", action="store_true", help="Regenerate tracked inputs from raw files")
    parser.add_argument("--fetch", action="store_true", help="Fetch missing raw sources to cache")
    args = parser.parse_args()
    if args.extract and (args.check or args.verify_local):
        parser.error("--extract cannot be combined with checks")
    if args.fetch or args.verify_local or args.extract:
        helper = runpy.run_path(str(HERE / "sources.py"))
        sources = helper["load_sources"](args.fetch)
        primary = [r for r in calculate(sources["records"])["pairs"] if r["scenario"] == "main"]
        sources["validation"] = helper["validation"](sources["records"], primary, sources["sources"], args.fetch)
        for name, rows in sources.items():
            save("data", name, rows, not args.extract)
    records = read("records")
    results = calculate(records)
    primary = [r for r in results["pairs"] if r["scenario"] == "main"]
    extra = runpy.run_path(str(HERE / "robustness.py"))["robustness"]
    results.update(extra(records, results["states"], primary, read("validation"),
                         sensitivity, classify, choose_pair, group_records))
    for name, rows in results.items():
        save("results", name, rows, args.check or args.verify_local)
    print(results["sensitivity"][0])
    print("H027 OK")


if __name__ == "__main__":
    main()
