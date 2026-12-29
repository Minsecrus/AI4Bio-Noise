"""Conditional deletion effects and figure checks for the published H026 aggregates."""
import argparse
import csv
from io import StringIO
from itertools import product
from math import fsum, isfinite
from pathlib import Path
from statistics import mean
import sys

BASE = Path(__file__).resolve().parent
GROUPS = ("control", "SLZ1", "NPL3", "PAB1")
KEYS = list(product(GROUPS, ("DMSO", "IAA")))
INDICES = range(4)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(file):
    with (BASE/file).open(encoding="utf8", newline="") as src:
        return list(csv.DictReader(src))


def output(file, rows, check):
    buf = StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: f"{v:.8f}" if isinstance(v, float) else v for k, v in row.items()})
    if check:
        require((BASE/file).read_text("utf8") == buf.getvalue(), f"stale {file}")
    else:
        (BASE/file).write_bytes(buf.getvalue().encode("utf8"))


def panel():
    pairs = read("../samples/pairs.csv")
    for role, start in [("input", 7033932), ("ip", 7033956)]:
        require([r[role] for r in pairs] == [f"GSM{i}" for i in range(start, start+16)], role)
    require([r["file"] for r in read("ip.csv")] ==
            [f'H026/legacy/impact/{r["ip"]}.rds.gz' for r in pairs], "IP manifest")
    keys = []
    for r in pairs:
        group = "control" if r["group"] == "untagged" else r["group"].upper()
        cond = {"Auxin": "IAA", "DMSO": "DMSO"}[r["condition"]]
        keys.append((group, cond, int(r["replicate"])))
    require(len(set(keys)) == len(keys) and set(keys) == {(g, c, j) for g, c in KEYS for j in (1, 2)},
            "replicate structure")
    figure = read("../figure/targets.csv")
    require([(r["group"], r["condition"]) for r in figure] == KEYS, "figure groups")
    targets = {k: tuple(float(r[q]) for q in ("bar", "low", "high")) for k, r in zip(KEYS, figure)}
    return pairs, keys, targets


def inputs(pairs):
    rows = read("windows.csv")
    require([r["input"] for r in rows] == [r["input"] for r in pairs], "input order")
    coverage = {r["input"]: r for r in read("../coverage.csv")}
    totals = dict(missing_input=18, missing_ip=160, passed=10828, skipped=8, ties=55, zeros=117)
    require(all(sum(int(r[k]) for r in rows) == v for k, v in totals.items()), "missing/zero/tie counts")
    windows = {}
    for r in rows:
        name = r["input"]
        a = {k: int(v) for k, v in r.items() if k != "input"}
        require(min(a.values()) >= 0 and a["skipped_input"] >= 255*a["skipped"], name)
        sites = [(a[f"s3d{i}_input"], a[f"s3d{i}_ip"]) for i in range(1, 5)]
        require(all(x == int(coverage[name][f"s3d{i}"]) for i, (x, _) in enumerate(sites, 1)),
                "S3D cross-check")
        windows[name] = a, sites
    common = [all(sites[j][0] >= 255 for _, sites in windows.values()) for j in INDICES]
    require(common == [False, False, True, True], "S3D intersection")
    blocks = {}
    for r in read("blocks.csv"):
        key = r["input"], r["block"]
        n, x, y = (int(r[k]) for k in ("count", "sum_input", "sum_ip"))
        ratios = float(r["sum_ratios"])
        require(key not in blocks and x >= 255*n > 0 and y >= 0 and isfinite(ratios)
                and 0 <= ratios <= y/255, key)
        blocks[key] = n, x, y, ratios
    require(set(blocks) == set(product(windows, ("near", "other_far", "common"))), "partitions")
    return windows, common, blocks


def scenarios(fixed, sites, keep, method):
    """Bit j deletes site j. A site failing the filter stays absent in every scenario."""
    n, x, y, ratios = fixed
    values = []
    for mask in range(16):
        kept = [(a, b) for j, (a, b) in enumerate(sites) if keep[j] and not mask & (1 << j)]
        if method == "pooled":
            value = (y + sum(b for _, b in kept)) / (x + sum(a for a, _ in kept))
        elif method == "equal":
            value = (ratios + fsum(b/a for a, b in kept)) / (n + len(kept))
        else:
            raise ValueError(method)
        values.append(value)
    return values


def sample_effects(pairs, keys):
    windows, common, blocks = inputs(pairs)
    effects, context = [], []
    for pair, key in zip(pairs, keys):
        name = pair["input"]
        a, sites = windows[name]
        near, far = (blocks[name, k] for k in ("near", "other_far"))
        eligible = [x >= 255 for x, _ in sites]
        x4, y4 = [sum(site[k] for site, ok in zip(sites, eligible) if ok) for k in (0, 1)]
        x, y = near[1]+far[1]+x4, near[2]+far[2]+y4
        for scope, method in product(("sample", "common"), ("pooled", "equal")):
            fixed = tuple(map(sum, zip(near, far))) if scope == "sample" else blocks[name, "common"]
            use = eligible if scope == "sample" else common
            n = fixed[0] + sum(use)
            require(n == (a["passed"] - a["skipped"] if scope == "sample" else 213), name)
            v = scenarios(fixed, sites, use, method)
            if scope == "sample" and method == "pooled":
                require(v[0] == y/x and v[-1] == (y-y4)/(x-x4), "deletion sums")
            effects.append(dict(scope=scope, method=method, input=name, group=key[0], condition=key[1],
                                n=n, reviewed=sum(use), base=v[0], drop_all=v[15], delta=v[15]-v[0],
                                pct=100*(v[15]/v[0]-1), low=min(v), high=max(v),
                                **{f"drop_{j+1}": v[1 << j] for j in INDICES}))
        below = sum(b*x < a0*y for (a0, b), ok in zip(sites, eligible) if ok)
        context.append(dict(input=name, sum_input=x, sum_ip=y, reviewed_input=x4, reviewed_ip=y4,
                            below=below, base=y/x, only_reviewed=y4/x4, only_other_far=far[2]/far[1],
                            drop_148=near[2]/near[1], pct_148=100*((near[2]/near[1])/(y/x)-1),
                            drop_other_far=(y-far[2])/(x-far[1]),
                            strict=(y-a["ties_ip"])/(x-255*a["ties"]), missing_zero=y/(x+a["skipped_input"])))
    return effects, context


def followup_comparison(pairs):
    counts = read("support.csv")
    require([r["block"] for r in counts] == ["reviewed", "listed", "unlisted", "near"]
            and [int(r["reference"]) for r in counts] == [4, 19, 125, 1160], "reference partition")
    for key, total in (("seen", 1153), ("all16", 213), ("combinations", 10820)):
        require(sum(int(r[key]) for r in counts) == total, key)
    raw = read("later.csv")
    strata = {(r["input"], r["block"]): r for r in raw}
    require(len(raw) == len(strata) == 32, "follow-up strata")
    for r in counts[1:3]:
        require(sum(int(v["n"]) for v in raw if v["block"] == r["block"]) == int(r["combinations"]),
                r["block"])
    far = {r["input"]: r for r in read("blocks.csv") if r["block"] == "other_far"}
    results = []
    for pair in pairs:
        name = pair["input"]
        a, b = [strata[name, k] for k in ("listed", "unlisted")]
        for key, target in (("n", "count"), ("sum_input", "sum_input"), ("sum_ip", "sum_ip")):
            require(int(a[key])+int(b[key]) == int(far[name][target]), (name, key))
        require(abs(float(a["sum_ratios"])+float(b["sum_ratios"])-float(far[name]["sum_ratios"])) < 2e-10,
                "mean partition")
        left, right = [int(r["sum_ip"])/int(r["sum_input"]) for r in (a, b)]
        for r, value in ((a, left), (b, right)):
            require(int(r["n"]) >= 2 and 0 <= float(r["min_loo"]) <= value <= float(r["max_loo"]), name)
        results.append(dict(input=name, listed_n=a["n"], unlisted_n=b["n"], listed=left, unlisted=right,
                            mean_input_ratio=int(a["sum_input"])*int(b["n"])/(int(b["sum_input"])*int(a["n"])),
                            mean_ip_ratio=int(a["sum_ip"])*int(b["n"])/(int(b["sum_ip"])*int(a["n"])),
                            ratio=left/right, equal_ratio=(float(a["sum_ratios"])/int(a["n"])) /
                            (float(b["sum_ratios"])/int(b["n"])),
                            worst_loo=float(a["min_loo"])/float(b["max_loo"])))
    matches = read("matched.csv")
    require([(int(r["pct"]), r["input"]) for r in matches] ==
            list(product((5, 10, 20), [p["input"] for p in pairs])), "matching strata")
    for r in matches:
        a, b = [strata[r["input"], k] for k in ("listed", "unlisted")]
        n = int(r["matched"])
        require(0 <= int(r["higher"]) <= n <= int(a["n"]) and n > 0 and
                0 < int(r["distinct_controls"]) <= int(b["n"]), "support")
        require(abs(float(r["input_balance"])-1) <= int(r["pct"])/100 + 1e-10, "balance")
        if n == int(a["n"]):
            require(abs(float(r["listed_mean"])*n-float(a["sum_ratios"])) < 1e-8, "listed mean")
        require(abs(float(r["ratio"])*float(r["control_mean"])-float(r["listed_mean"])) < 1e-8,
                "matched ratio")
    return results


def scale_floor(intervals):
    """Lower bound on worst absolute error, even allowing one positive multiplier."""
    return max((a*l - b*h)/(l + h)
               for a, _, h in intervals for b, l, _ in intervals)


def comparison(effects, figure):
    bars, fits, contrasts = [], [], []
    for scope, method in product(("sample", "common"), ("pooled", "equal")):
        subset = [r for r in effects if (r["scope"], r["method"]) == (scope, method)]
        info = dict(scope=scope, method=method)
        for swap in (False, True):
            ordered = {}
            intervals, errors, dots, errors_drop, dots_drop = [], [], [], [], []
            for g, c in KEYS:
                source = {"NPL3": "PAB1", "PAB1": "NPL3"}.get(g, g) if swap else g
                rows = [r for r in subset if r["group"] == source and r["condition"] == c]
                require(len(rows) == 2, "two repeats")
                bar, low, high = figure[g, c]
                for field, target, points in (("base", errors, dots), ("drop_all", errors_drop, dots_drop)):
                    a, b = sorted(r[field] for r in rows)
                    target.append(abs((a+b)/2 - bar))
                    points.extend([abs(a-low), abs(b-high)])
                row = dict(**info, group=g, condition=c, figure=bar,
                           **{k: mean(r[k] for r in rows) for k in ("base", "drop_all", "low", "high")})
                ordered[g, c] = row
                intervals.append((bar, row["low"], row["high"]))
                if not swap:
                    bars.append(row)
            fits.append(dict(**info, labels="swapped" if swap else "GEO",
                             bars_mae=mean(errors), dots_mae=mean(dots),
                             drop_bars_mae=mean(errors_drop), drop_dots_mae=mean(dots_drop),
                             worst_gap=max(max(a-h, l-a, 0) for a, l, h in intervals),
                             scale_floor=scale_floor(intervals)))
            if not swap:
                for group in GROUPS:
                    a, b = ordered[group, "IAA"], ordered[group, "DMSO"]
                    contrasts.append(dict(**info, group=group,
                                          **{k: a[k]-b[k] for k in ("figure", "base", "drop_all")},
                                          low=a["low"]-b["high"], high=a["high"]-b["low"]))
    return bars, fits, contrasts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="verify saved tables without rewriting")
    parser.add_argument("--verify-local", action="store_true", help="also check local archived sources")
    args = parser.parse_args()
    pairs, keys, targets = panel()
    if args.verify_local:
        sys.path.insert(0, str(BASE))
        from archive import extract
        sys.path.pop(0)
        for file, rows in extract(pairs).items():
            output(file, rows, args.check)
    effects, context = sample_effects(pairs, keys)
    bars, fits, contrasts = comparison(effects, targets)
    for name, result in [("effects", effects), ("context", context), ("bars", bars),
                         ("fits", fits), ("contrasts", contrasts), ("split", followup_comparison(pairs))]:
        output(name+".csv", result, args.check)
    primary = [r for r in effects if r["scope"] == "sample" and r["method"] == "pooled"]
    require(sum(r["n"] for r in primary) == 10820 and sum(r["reviewed"] for r in primary) == 60,
            "analysis denominator")
    require(all(r["low"]*r["figure"] > 0 and r["high"]*r["figure"] > 0 for r in contrasts),
            "direction reversed")
    print("16 pairs, 10820 eligible windows, 60/64 reviewed. 16 deletion patterns per sample and rule.")
    print("Primary deletion effects: " + " to ".join(f"{op(r['delta'] for r in primary):.6f}"
                                                       for op in (min, max)))
    print("All four directions preserved under all four rules. Figure match not established.")


if __name__ == "__main__":
    main()
