"""Offline resampling on the 60 fixed H019 proposal lists. Python 3.10+, stdlib only."""

import argparse
from bisect import bisect_right
import csv
from functools import lru_cache
import hashlib
import io
from itertools import product
import math
from pathlib import Path
import random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from link_audit import sampling

SOURCE = HERE.parent / "H019-review-dependence/results/patterns.csv"
SOURCE_HASH = "1e9e8b9317a3dbe543d0c3a7159827815327b30ff186567bc359de2bd6c102c0"
PROTOCOL_HASH = "b6c388df1cc96e5880777e6daf303ed6370ff70e3f6ae9317be4bfab6f84ae40"
PRIMARY = ("prism", "1701", "gap50")
METHODS = ("srs", "proportional", "balanced", "adaptive")
BUDGETS = (50, 150, 500)
SCENARIOS = ("random0", "random50", "random100", "gap0", "gap25", "gap50",
             "gap75", "gap100", "frozen50", "frozen100")
KEY = ("panel", "seed", "scenario")


def checked(path, digest):
    text = path.read_text(encoding="utf-8")
    if hashlib.sha256(text.encode("utf-8")).hexdigest() != digest:
        raise ValueError(f"Unexpected content in {path.name}")
    return text


def load():
    checked(HERE / "protocol.md", PROTOCOL_HASH)
    raw = csv.DictReader(io.StringIO(checked(SOURCE, SOURCE_HASH)))
    if raw.fieldnames != [*KEY, "vote", "sourceG", "modelG", "B", "S"]:
        raise ValueError("H019 columns changed")
    lists, seen = {}, set()
    for row in raw:
        key = tuple(row[k] for k in KEY)
        vote = row["vote"]
        if (key, vote) in seen or len(vote) != 3 or set(vote) - {"0", "1"}:
            raise ValueError("Duplicate or malformed ballot")
        seen.add((key, vote))
        source, model, bad, other = (int(row[k]) for k in ("sourceG", "modelG", "B", "S"))
        if min(source, model, bad, other) < 0:
            raise ValueError("Negative population")
        layers = lists.setdefault(key, [(0, 0, 0)] * 4)
        index = vote.count("1")
        b, g, s = layers[index]
        layers[index] = b + bad, g + source + model, s + other
    keys = set(product(("prism", "prism_mfi"), ("1701", "1702", "1703"), SCENARIOS))
    if set(lists) != keys or len(seen) != len(keys) * 8:
        raise ValueError("Incomplete H019 lists")
    return lists


@lru_cache(maxsize=512)
def hypergeom(yes, no, draws):
    """Integer inverse CDF. Adjacent masses differ by a ratio of binomial coefficients."""
    if min(yes, no, draws) < 0 or draws > yes + no:
        raise ValueError("Invalid draw size")
    lo, hi = max(0, draws - no), min(yes, draws)
    mass = math.comb(yes, lo) * math.comb(no, draws - lo)
    cumulative = [mass]
    for t in range(lo, hi):
        mass = mass * (yes - t) * (draws - t) // ((t + 1) * (no - draws + t + 1))
        cumulative.append(cumulative[-1] + mass)
    return lo, cumulative


def draw(rng, counts, quota):
    """Successive conditional hypergeometric draws for a fixed three-category population."""
    b, g, s = counts
    lo, cdf = hypergeom(s, b + g, quota)
    ns = lo + bisect_right(cdf, rng.randrange(cdf[-1]))
    lo, cdf = hypergeom(b, g, quota - ns)
    nb = lo + bisect_right(cdf, rng.randrange(cdf[-1]))
    return nb, quota - ns - nb, ns


def follow_draw(rng, counts, pilot, quota):
    """The pilot varies across trials. Sample positions in the three remaining blocks."""
    b, g, s = (v - p for v, p in zip(counts, pilot))
    nb = ng = 0
    for pos in rng.sample(range(b + g + s), quota):
        if pos < b:
            nb += 1
        elif pos < b + g:
            ng += 1
    return pilot[0] + nb, pilot[1] + ng, pilot[2] + quota - nb - ng


def groups(names, sizes, sampled):
    return [dict(name=label, size=n, bad=b, good=g, neutral=s, unknown=0)
            for label, n, (b, g, s) in zip(names, sizes, sampled, strict=True)]


def trial_series(key, layers, budget, method, repetitions):
    if method not in METHODS:
        raise ValueError("Unknown design")
    merged = tuple(map(sum, zip(*layers)))
    if method == "srs":
        names, population = ["all"], [merged]
    else:
        names = [f"votes_{i}" for i, counts in enumerate(layers) if sum(counts)]
        population = [counts for counts in layers if sum(counts)]
    sizes = list(map(sum, population))
    if method == "adaptive":
        quotas = sampling.pilot_quotas(sizes, budget)
    else:
        quotas = sampling.allocate(sizes, budget, method)
    rng = random.Random("|".join(("H020/1", *key, str(budget), method)))
    # Reuse deterministic decisions only within a fixed list/design. Each draw is fresh.
    cache = {}
    for _ in range(repetitions):
        sample = tuple(draw(rng, pop, q) for pop, q in zip(population, quotas, strict=True))
        if method != "adaptive" and sample in cache:
            yield cache[sample]
            continue
        pilot = None
        if method == "adaptive":
            pilot = groups(names, sizes, sample)
            extra = sampling.followup(sizes, budget, pilot)
            sample = tuple(follow_draw(rng, pop, first, q)
                           for pop, first, q in zip(population, sample, extra, strict=True))
        if sum(map(sum, sample)) != budget:
            raise ValueError("Audit budget changed")
        summary = sampling.evaluate(groups(names, sizes, sample), pilot=pilot)
        result = tuple(summary[k] for k in ("estimate", "low", "high", "decision"))
        if method != "adaptive":
            cache[sample] = result
        yield result


def mean_se(values):
    n = len(values)
    avg = math.fsum(values) / n
    return avg, math.sqrt(math.fsum((v - avg)**2 for v in values) / (n * (n - 1)))


def score(key, layers, budget, method, repetitions):
    bad, good, neutral = map(sum, zip(*layers))
    true = bad - good
    errors = []
    counts = dict(hold=0, pass_count=0, uncertain=0, covered=0)
    for estimate, lo, hi, decision in trial_series(key, layers, budget, method, repetitions):
        errors.append(estimate - true)
        counts["pass_count" if decision == "pass" else decision] += 1
        counts["covered"] += int(lo <= true <= hi)
    bias, bias_se = mean_se(errors)
    mae, mae_se = mean_se([abs(v) for v in errors])
    mse, mse_se = mean_se([v*v for v in errors])
    rmse = math.sqrt(mse)
    row = dict(zip(KEY, key))
    row.update(budget=budget, method=method, repeats=repetitions, n=bad+good+neutral,
               delta=true, mean_estimate=true+bias, bias=bias, bias_se=bias_se,
               mae=mae, mae_se=mae_se, rmse=rmse, rmse_se=mse_se/(2*rmse) if rmse else 0.,
               hold_count=counts["hold"], pass_count=counts["pass_count"],
               uncertain_count=counts["uncertain"], covered_count=counts["covered"])
    rates = dict(coverage=counts["covered"], uncertain=counts["uncertain"],
                 correct=counts["hold"] if true > 0 else counts["pass_count"],
                 false_pass=counts["pass_count"] if true > 0 else None,
                 false_hold=counts["hold"] if true <= 0 else None)
    for name, value in rates.items():
        p = value / repetitions if value is not None else None
        row[name] = p
        row[name+"_se"] = None if p is None else math.sqrt(p*(1-p)/(repetitions-1))
    row["zero_event_upper95"] = 1 - 0.05**(1/repetitions)
    return row


def overview(rows):
    """Equal weights for lists. Only applicable lists enter each conditional error rate."""
    for budget, method in product(BUDGETS, METHODS):
        cells = [r for r in rows if (r["budget"], r["method"]) == (budget, method)]
        row = dict(budget=budget, method=method, lists=len(cells),
                   positive=sum(r["delta"] > 0 for r in cells),
                   nonpositive=sum(r["delta"] <= 0 for r in cells))
        for k in ("bias", "mae", "rmse", "coverage", "uncertain", "correct", "false_pass", "false_hold"):
            valid = [r for r in cells if r[k] is not None]
            count_metric = k in ("bias", "mae", "rmse")
            field = k + "_pp" if count_metric else k
            scales = [100/r["n"] if count_metric else 1.0 for r in valid]
            row[field] = math.fsum(r[k]*s for r, s in zip(valid, scales)) / len(valid)
            row[field+"_se"] = math.hypot(*(r[k+"_se"]*s for r, s in zip(valid, scales))) / len(valid)
        yield row


def contrasts(rows):
    cells = {r["method"]: r for r in rows if r["budget"] == 500
             and tuple(r[k] for k in KEY) == PRIMARY}
    base = cells["srs"]
    for method in METHODS[1:]:
        other = cells[method]
        out = dict(zip(KEY, PRIMARY))
        out.update(budget=500, method=method, baseline="srs", primary=int(method == "proportional"))
        for k, sign in (("rmse", -1), ("correct", 1)):
            gain = sign * (other[k] - base[k])
            se = math.hypot(other[k+"_se"], base[k+"_se"])
            out[k+"_gain"] = gain
            out[k+"_gain_se"] = se
            out[k+"_result"] = "better" if gain > 2*se else "worse" if gain < -2*se else "unresolved"
        out["both_better"] = int(out["rmse_result"] == out["correct_result"] == "better")
        yield out


def analyze():
    rows, strata = [], []
    for key, layers in sorted(load().items()):
        for votes, (bad, good, neutral) in enumerate(layers):
            strata.append(dict(zip(KEY, key), votes=votes, size=bad+good+neutral,
                               bad=bad, good=good, neutral=neutral, delta=bad-good))
        for budget, method in product(BUDGETS, METHODS):
            repeats = 8192 if key == PRIMARY and budget == 500 else 200
            rows.append(score(key, layers, budget, method, repeats))
    return dict(strata=strata, replay=rows, overview=list(overview(rows)), primary=list(contrasts(rows)))


def table(rows):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(rows[0])
    for row in rows:
        writer.writerow(f"{x:.10f}" if isinstance(x, float) else x for x in row.values())
    return buf.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Recompute and verify without writing")
    args = parser.parse_args()
    for name, rows in analyze().items():
        path = HERE / "results" / (name+".csv")
        text = table(rows)
        if args.check:
            if path.read_text(encoding="utf-8") != text:
                raise ValueError(f"Changed output {path.name}")
        else:
            path.parent.mkdir(exist_ok=True)
            path.write_text(text, encoding="utf-8", newline="\n")
        print("Verified" if args.check else "Wrote", path.name, len(rows))


if __name__ == "__main__":
    main()
