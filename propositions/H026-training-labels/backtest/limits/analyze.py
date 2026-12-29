"""Sharp hit bounds for DP and DPO under permutations within the 144 cases."""
import argparse
from pathlib import Path
import runpy

BASE = Path(__file__).resolve().parent
replay = runpy.run_path(str(BASE.parent / "analyze.py"))


def matched(groups, q):
    """Largest count of sums >= q, matching each sorted pair of lists separately."""
    count = 0
    for base, scores in groups:
        j = len(scores) - 1
        for b in base:
            if b + scores[j] >= q:
                count += 1
                j -= 1
            # Otherwise discard the smallest remaining score.
    return count


def maximum(base, scores, folds, flags, k):
    """Bracket the maximum over permutations with adverse and favorable cutoff ties."""
    yes, no = [], []
    for fold in sorted(set(folds)):
        ids = [i for i, f in enumerate(folds) if f == fold]
        values = sorted(scores[i] for i in ids)
        neg = sorted(-base[i] for i in ids if not flags[i])
        pos = sorted(base[i] for i in ids if flags[i])
        yes.append((pos, values[len(neg):]))
        no.append((neg, [-s for s in reversed(values[:len(neg)])]))

    n_no = len(flags) - sum(flags)
    guaranteed = possible = 0
    low, high = min(base) + min(scores), max(base) + max(scores)
    below = 0
    for q in range(low, high + 1):
        above = matched(yes, q)
        at_most = matched(no, -q)
        guaranteed = max(guaranteed, min(above, k - n_no + below))
        possible = max(possible, min(above, k - n_no + at_most))
        below = at_most
    return guaranteed, possible


def bounds(base, scores, folds, flags, k):
    lo, hi = maximum(base, scores, folds, flags, k)
    a, b = maximum(base, scores, folds, [1-y for y in flags], k)
    if lo != hi or a != b:
        raise ValueError("cutoff ties leave the equal-chance extrema unresolved")
    return k - a, hi


def results(fixed_calls=False):
    rows = replay["inputs"]()
    ranks = replay["rules"](rows)
    blocks = [(r["fold"], r["call"]) if fixed_calls else r["fold"] for r in rows]
    # Scaling before summation preserves ties, even for DPO.
    scale = 2 * len(rows)
    points = {key: [v * scale for v in ranks[key]] for key in "DPO"}
    if any(v.denominator != 1 for col in points.values() for v in col):
        raise ValueError("expected integer double ranks")
    p = list(map(int, points["P"]))
    for endpoint, flags in replay["outcomes"](rows).items():
        for rule in ("DP", "DPO"):
            base = [int(sum(points[c][i] for c in rule if c != "P")) for i in range(len(rows))]
            for k in (36, 61):
                low, high = bounds(base, p, blocks, flags, k)
                inferred = replay["hits"](ranks[rule], flags, k)["hits"]
                if not low <= inferred <= high:
                    raise ValueError("inferred order outside bounds")
                yield dict(endpoint=endpoint, rule=rule, budget=k, minimum=low,
                           inferred=str(inferred), maximum=high)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    replay["save"]("limits/bounds.csv", list(results()), args.check)
    replay["save"]("limits/fixed_calls.csv", list(results(fixed_calls=True)), args.check)
    print("Verified 8 fold-only and 8 fixed-call hit bounds for DP and DPO within the 144 cases.")
