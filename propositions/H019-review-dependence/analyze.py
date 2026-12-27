"""H019. Exact finite-population comparisons on a frozen H017 change list."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
import hashlib
from itertools import product
import math
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
H17 = HERE.parent/"H017-feedback-loop"
V = runpy.run_path(str(H17/"analyze.py"))
PANELS, ORDERS, SEEDS, SCENARIOS = (V[k] for k in ("PANELS", "ORDERS", "SEEDS", "SCENARIOS"))
read, put, render, require, indexed = (V[k] for k in ("read", "put", "render", "require", "indexed"))
PROTOCOL = "d3a6b271e8d91c3ee705939173d44d1bc3a6bcfa44c85ce08780493e9e7fb8ba"
PRIMARY = ("prism", "1701", "gap50")
KEYS = ("panel", "unit", "order", "seed", "scenario")
CATEGORIES = ("sourceG", "modelG", "B", "S")
COUNTS = ("fixed", "broken", "swapped")


def load(source=False, check=True):
    spec = (HERE/"protocol.md").read_text(encoding="utf-8")
    require(hashlib.sha256(spec.encode()).hexdigest() == PROTOCOL, "Protocol changed")
    raw = indexed(read(H17/"data/steps.csv"), (*KEYS, "step"))
    folds = V["references"](indexed(read(H17/"data/heldout.csv"), KEYS[:3]))
    lookup = {}
    for panel, unit in sorted(folds):
        for order, seed, scenario in product(ORDERS, SEEDS, SCENARIOS):
            key = (panel, unit, order, str(seed), scenario)
            lookup[key] = [raw[key+(str(i),)] for i in range(1, 11)]
    require(len(raw) == 10*len(lookup), "Unexpected H017 steps")
    path = HERE/"data/ballots.csv"
    if source:
        rebuild = runpy.run_path(str(HERE/"compute.py"))["rebuild"]
        put(path, render(rebuild(PANELS, SEEDS, SCENARIOS, lookup)), check)
    votes = indexed(read(path), KEYS)
    require(lookup.keys() == votes.keys(), "Incomplete ballot table")
    groups = defaultdict(dict)
    for key, steps in lookup.items():
        panel, unit, order, seed, scenario = key
        cells = {kind: [int(votes[key][f"{kind}{i:03b}"]) for i in range(8)] for kind in CATEGORIES}
        require(all(min(r) >= 0 for r in cells.values()), "Negative count")
        require(not any(sum(cells[k][:4]) for k in CATEGORIES[1:]), "Model rejected own proposal")
        expected = tuple(sum(int(r[k]) for r in steps) for k in COUNTS)
        require(expected == totals(cells), f"Wrong transitions {key}")
        followed = sum(int(r["followed"]) for r in steps)
        require(sum(sum(cells[k]) for k in CATEGORIES[1:]) <= followed and
                sum(cells["sourceG"]) <= 10*(folds[panel, unit][0]//100)-followed, "Provenance")
        groups[panel, seed, scenario][unit, order] = cells
    return groups


def totals(cells):
    return (sum(cells["sourceG"])+sum(cells["modelG"]), sum(cells["B"]), sum(cells["S"]))


def combine(tables):
    return {kind: [sum(col) for col in zip(*(c[kind] for c in tables), strict=True)] for kind in CATEGORIES}


def bounds(n, g, s, errors):
    """Attainable net changes, with unrestricted placement of the wrong votes."""
    return -g+max(0, errors-s), -g+min(errors, n-s)


def pair(n, g, b, e):
    p = F(e, n)
    gain = (b-g)*p*(1-p)
    out = dict(pair_gain=gain, q_min="", corr="", share_before="", share_at="")
    if gain > 0:
        q = math.ceil(e-e*(1-p)/10)
        before, at = (F(e-z, e)/(1-p) for z in (q-1, q))
        require(max(0, 2*e-n) <= q <= e and at <= F(1, 10) < before, "Invalid cutoff")
        out.update(q_min=q, corr=1-at, share_before=before, share_at=at)
    return out


def theory(g, b, s):
    n = g+b+s
    require(n > 0 and min(g, b, s) >= 0, "Empty or invalid list")
    h = n//20
    e = 2*h
    low, high = bounds(n, g, s, e)
    p = F(e, n)
    single = -g+(g+b)*p
    a, z = (-g+F((g+b)*k, n) for k in (h, 3*h))
    # For q=h, solve (G+B)(3h-2t) < GN, not <=.
    first = max(0, (3*h*(g+b)-g*n)//(2*(g+b))+1) if g+b else h+1
    return dict(n=n, G=g, B=b, S=s, e=e, h=h, accuracy=1-p,
                pair_agree=1-F(2*(e-h), n), all_agree=1-F(3*(e-h), n),
                single=single, single_lo=low, single_hi=high,
                wrong_only=-g+F(e*b, b+s) if 0 < e <= b+s else (-g if not e else ""),
                right_only=-g+e if e <= g else "",
                majority_A=a, majority_B=z, reversal=int(a < 0 < z),
                first_t=first if first <= h else "",
                **pair(n, g, b, e))


def patterns(n, e, q, t):
    """Error bits, NOT votes. Equal size e and pair intersections q."""
    counts = [n-3*e+3*q-t, e-2*q+t, q-t, t]
    require(min(counts) >= 0, "Infeasible triple intersection")
    return [counts[i.bit_count()] for i in range(8)]


def independent_product(n, e):
    """E[MD]/N² for three independent, uniform size-e sets. M and D can covary."""
    if n == 1:
        return F(0)
    p = F(e, n)
    # At another row, conditioned on the first row being wrong or right.
    a, b = F(e-1, n-1), F(e, n-1)
    def split(j):
        return 1-a**j*b**(3-j)-(1-a)**j*(1-b)**(3-j)
    p2, p3 = 3*p*p*(1-p), p**3
    return (p2+(n-1)*(p2*split(2)+p3*split(3)))/n


def profiles(g, b, s):
    info = theory(g, b, s)
    n, e, h = (info[k] for k in ("n", "e", "h"))
    p = F(e, n)
    for name, q, t in (("A", h, h), ("B", h, 0), ("same", e, e), ("independent", None, None)):
        if name == "independent":
            cells = [n*p**j*(1-p)**(3-j) for j in (i.bit_count() for i in range(8))]
        else:
            cells = patterns(n, e, q, t)
        require(sum(cells) == n, "Pattern total")
        for bit in (1, 2, 4):
            require(sum(x for i, x in enumerate(cells) if i & bit) == e, "Individual error budget")
        for mask in (3, 5, 6):
            overlap = sum(x for i, x in enumerate(cells) if i & mask == mask)
            require(overlap == (p*e if q is None else q), "Pair intersection")
        m = sum(cells[i] for i in (3, 5, 6, 7))
        d = n-cells[0]-cells[7]
        joint = independent_product(n, e) if q is None else F(m*d, n*n)
        base = -g+(g+b)*F(m, n)
        if name in ("A", "B"):
            require(base == info["majority_"+name] and 1-F(d, n) == info["all_agree"], "Counterexample")
        yield dict(profile=name, **{f"err{i:03b}": x for i, x in enumerate(cells)},
                   majority_errors=m, delta=base, split=d,
                   check_split=-g+(g+b)*F(cells[7], n)-s*F(d, n),
                   check_random=base-(g+b)*joint-s*F(d, n))


def permutation(g, b, s, m):
    """Exact integer weights for Δ=X−G where X counts errors outside S."""
    n = g+b+s
    lo, hi = max(0, m-s), min(g+b, m)
    total = math.comb(n, m)
    weight = math.comb(g+b, lo)*math.comb(s, m-lo)
    cumulative = nonpositive = 0
    q025 = q975 = None
    for x in range(lo, hi+1):
        cumulative += weight
        if x <= g:
            nonpositive = cumulative
        if q025 is None and cumulative*40 >= total:
            q025 = x-g
        if q975 is None and cumulative*40 >= 39*total:
            q975 = x-g
        weight = weight*(g+b-x)*(m-x)//((x+1)*(s-m+x+1))
    require(cumulative == total, "Permutation mass")
    return dict(errors=m, min_delta=lo-g, max_delta=hi-g, q025=q025, q975=q975,
                p_nonpositive=f"{nonpositive/total:.9e}")


def observed(cells):
    """All checks replace a pointer with truth, including wrong-to-wrong edits."""
    g, b, s = totals(cells)
    n = g+b+s
    # Counterfactual final errors for equal-size random audits.
    baseline = {}
    # A split means source adjudication only for the marked strategies.
    for name, mask, threshold, check in [
            ("keep", 0, 1, False), ("accept", 0, 0, False),
            ("model", 4, 1, False), ("distance", 2, 1, False), ("third", 1, 1, False),
            ("model_distance", 6, 2, False), ("model_third", 5, 2, False),
            ("distance_third", 3, 2, False), ("majority", 7, 2, False),
            ("split_two", 6, 2, True), ("split_three", 7, 3, True),
            ("source", 0, 0, True)]:
        passed, verified = {}, {}
        for k, values in cells.items():
            accepted = audited = 0
            for v, count in enumerate(values):
                if check and (not mask or (v & mask) not in (0, mask)):
                    audited += count
                elif (v & mask).bit_count() >= threshold:
                    accepted += count
            passed[k], verified[k] = accepted, audited
        checks = sum(verified.values())
        fixed = passed["sourceG"]+passed["modelG"]+verified["sourceG"]+verified["modelG"]+verified["S"]
        delta = passed["B"]-fixed
        final = g+s+delta
        require(0 <= final <= n, "Net error count")
        baseline[name] = final
        # Random checks use the same fallback on unverified proposals.
        random = ""
        if name in ("split_two", "split_three"):
            fallback = baseline["model_distance" if mask == 6 else "majority"]
            random = fallback*F(n-checks, n)-g-s
        yield dict(method=name, n=n, checks=checks, **{"pass_"+k: v for k, v in passed.items()},
                   **{"check_"+k: v for k, v in verified.items()},
                   vote_accuracy=1-F(g-fixed+passed["B"]+passed["S"], n) if not check else "",
                   fixed=fixed, broken=passed["B"], final=final, delta=delta,
                   equal_random_delta=random, extra_vs_random=delta-random if random != "" else "")


def matched_ballots(g, b, s):
    """Post hoc. Two allocations of hidden transitions to one observable vote ledger."""
    n = g+b+s
    h = n//20
    # In each 2:1 split with two approvals, put x rows. The other split has h-x.
    # Setting triple false negatives to 2h-3x matches every reviewer's confusion table.
    x = 1500
    fn = 2*h-3*x
    yes = g-3*(h-x)
    rows = []
    signatures = []
    for name in ("A", "B"):
        counts = []
        for v in range(8):
            k = v.bit_count()
            size = (n-3*h-yes, h-x, x, yes)[k]
            correct = (fn, 0, x, g-2*h)[k] if name == "A" else (0, h-x, 0, yes)[k]
            swapped = s if k == 0 else 0
            broken = size-correct-swapped
            require(min(correct, swapped, broken) >= 0, "Infeasible hidden allocation")
            rows.append(dict(profile=name, vote=f"{v:03b}", total=size, G=correct, B=broken, S=swapped))
            counts.append((correct, broken, swapped))
        require(tuple(map(sum, zip(*counts))) == (g, b, s), "Changed list size")
        # For G, a no is wrong. For both B and S, a yes is wrong.
        signatures.append([tuple(sum(c[j] for v, c in enumerate(counts) if bool(v & bit) != (j == 0))
                                 for j in range(3)) for bit in (4, 2, 1)])
        errors = [counts[7-v][0]+sum(counts[v][1:]) for v in range(8)]
        require(errors == patterns(n, 2*h, h, h if name == "A" else 0), "Changed error cells")
        delta = sum(c[1]-c[0] for v, c in enumerate(counts) if v.bit_count() >= 2)
        require(delta == (h if name == "A" else 3*h)-g, "Majority outcome")
    require(signatures[0] == signatures[1], "Different per-class errors")
    return rows


def conditional(ledger):
    """Hold even all three pairs' vote tables within G, B, S fixed at allocation B."""
    base = [r for r in ledger if r["profile"] == "B"]

    def margins(cells):
        return tuple(sum(row[k] for row in cells if int(row["vote"], 2) & mask == val)
                     for k in ("G", "B", "S") for mask in (3, 5, 6)
                     for val in range(8) if val & mask == val)

    target = margins(base)
    limit = min(r["G"] if r["vote"].count("1") % 2 else r["B"] for r in base)
    require(base[0]["G"] == 0, "Lower endpoint")
    for x in range(limit+1):
        cells = []
        for r in base:
            change = (-1)**r["vote"].count("1")*x
            cells.append(dict(vote=r["vote"], G=r["G"]+change, B=r["B"]-change, S=r["S"]))
        require(margins(cells) == target, "Conditional pair tables changed")
        approved = [r for r in cells if r["vote"].count("1") >= 2]
        g, b = (sum(r[k] for r in approved) for k in ("G", "B"))
        yield dict(x=x, G000=cells[0]["G"], G001=cells[1]["G"], G011=cells[3]["G"],
                   G111=cells[7]["G"], approved_G=g, approved_B=b, delta=b-g)


def analyze(groups):
    summary = indexed(read(H17/"results/summary.csv"), ("panel", "seed", "scenario"))
    require(groups.keys() == summary.keys(), "Scenario coverage")
    out = dict(theory=[], profiles=[], strata=[], permutation=[], observed=[], patterns=[])
    for key, data in groups.items():
        panel, seed, scenario = key
        head = dict(panel=panel, seed=seed, scenario=scenario)
        cells = combine(data.values())
        counts = totals(cells)
        require(counts == tuple(int(summary[key][k]) for k in COUNTS), "H017 balance")
        info = theory(*counts)
        out["theory"].append(dict(**head, **info))
        out["profiles"].extend(dict(**head, **r) for r in profiles(*counts))
        out["observed"].extend(dict(**head, **r) for r in observed(cells))
        for v in range(8):
            out["patterns"].append(dict(**head, vote=f"{v:03b}", **{k: cells[k][v] for k in cells}))
        if key != PRIMARY:
            continue
        out["matched"] = matched_ballots(*counts)
        out["conditional"] = list(conditional(out["matched"]))
        for name, m in (("A", info["h"]), ("single", info["e"]), ("B", 3*info["h"])):
            out["permutation"].append(dict(profile=name, **permutation(*counts, m)))
        for fields in ((0,), (1,), (0, 1)):
            partition = defaultdict(list)
            for pair_key, values in data.items():
                partition[tuple(pair_key[j] if j in fields else "" for j in (0, 1))].append(values)
            for (unit, order), items in partition.items():
                out["strata"].append(dict(unit=unit, order=order, **theory(*totals(combine(items)))))
    return out


def table(rows):
    return render([{k: float(v) if isinstance(v, F) else v for k, v in row.items()} for row in rows])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", action="store_true", help="replay the H014 originals")
    parser.add_argument("--check", action="store_true", help="compare without writing")
    args = parser.parse_args()
    results = analyze(load(args.source, args.check))
    for name, rows in results.items():
        put(HERE/f"results/{name}.csv", table(rows), args.check)
    print("H019", "verified" if args.check else "written", {k: len(v) for k, v in results.items()})


if __name__ == "__main__":
    main()
