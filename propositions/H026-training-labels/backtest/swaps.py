"""Post hoc sensitivity of the 36 review slots to local score misalignment."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import runpy

BASE = Path(__file__).resolve().parent
audit = runpy.run_path(str(BASE/"analyze.py"))


def outcomes_after(base, p, targets, pairs, k):
    # Swaps conserve the score multiset, hence also the percentile assigned to each score.
    moved = p.copy()
    for i, j in pairs:
        moved[i], moved[j] = moved[j], moved[i]
    values = [x+y for x, y in zip(base, moved)]
    cut = sorted(values, reverse=True)[k-1]
    weight = Fraction(k-sum(v > cut for v in values), values.count(cut))
    return tuple(sum(y for v, y in zip(values, flags) if v > cut)
                 + weight*sum(y for v, y in zip(values, flags) if v == cut)
                 for flags in targets.values())


def summaries(rows, scores, targets, k):
    base = [d+o for d, o in zip(scores["D"], scores["O"])]
    p = scores["P"]
    ref = audit["hits"](base, targets["listed"], k)["hits"]
    orig = outcomes_after(base, p, targets, [], k)
    counts, adverse = Counter(), []
    for i, j in combinations(range(len(rows)), 2):
        if rows[i]["fold"] != rows[j]["fold"]:
            continue
        same = rows[i]["call"] == rows[j]["call"]
        hits = outcomes_after(base, p, targets, [(i, j)], k)
        for endpoint, h in zip(targets, hits):
            counts[endpoint, "within_fold", h] += 1
            if same:
                counts[endpoint, "fixed_calls", h] += 1
        if same and hits[0] < orig[0]:
            adverse.append((i, j))
    distribution = [dict(endpoint=ep, restriction=rule, hits=str(h), pairs=n)
                    for (ep, rule, h), n in sorted(counts.items())]

    # Find one certificate. No inference about error frequency from the enumeration.
    def record(pairs):
        names = [f"{rows[i]['case']}-{rows[j]['case']}" for i, j in pairs]
        listed, strong = outcomes_after(base, p, targets, pairs, k)
        return dict(swaps=len(pairs), exchanged=" ".join(names), listed=str(listed), strong=str(strong))

    for a, b in combinations(adverse, 2):
        if set(a).isdisjoint(b) and outcomes_after(base, p, targets, [a, b], k)[0] < ref:
            return distribution, [record(seq) for seq in ([], [a], [b], [a, b])]
    raise ValueError("no disjoint two-swap counterexample among adverse single swaps")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    rows = audit["inputs"]()
    scores = audit["rules"](rows)
    dist, witness = summaries(rows, scores, audit["outcomes"](rows), 36)
    audit["save"]("swaps.csv", dist, args.check)
    audit["save"]("witness.csv", witness, args.check)
    print("Verified within-fold swap distribution and a two-swap counterexample.")
