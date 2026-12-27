"""Replay H017's ten-step paths. No NumPy or original data needed without --source."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
P = runpy.run_path(str(HERE.parent/"H015-error-structure/analyze.py"))
read, render, put, require, close = (P[k] for k in ("read", "render", "put", "require", "close"))
PANELS, ORDERS, EPS = P["PANELS"], P["ORDERS"], P["EPS"]
PROTOCOL = "ca6712716ad9bf61c527ada67fed5f12cb556e2805d3e1fbabf568c4ee8dd916"
SEEDS = (1701, 1702, 1703)
SCENARIOS = {f"{q}{p}": (q, p/100, False)
             for q, rates in [("random", (0, 50, 100)), ("gap", (0, 25, 50, 75, 100))] for p in rates}
SCENARIOS.update({f"frozen{p}": ("gap", p/100, True) for p in (50, 100)})


def load(source=False, check=True):
    spec = (HERE/"protocol.md").read_text(encoding="utf-8")
    require(hashlib.sha256(spec.encode()).hexdigest() == PROTOCOL, "Protocol changed")
    if source:
        rebuild = runpy.run_path(str(HERE/"compute.py"))["rebuild"]
        for name, rows in rebuild(PANELS, SEEDS, SCENARIOS).items():
            path = HERE/f"data/{name}.csv"
            content = render(rows)
            if check:
                for a, b in zip(read(path), csv.DictReader(io.StringIO(content)), strict=True):
                    require(a.keys() == b.keys(), f"Columns in {name}")
                    for key, value in b.items():
                        if "." in value:
                            close(float(value), float(a[key]))
                        else:
                            require(value == a[key], f"Source mismatch in {name} {key}")
            else:
                put(path, content, False)
    return {name: read(HERE/f"data/{name}.csv") for name in ("heldout", "baseline", "steps", "overlap")}


def indexed(rows, fields):
    mapping = {tuple(r[k] for k in fields): r for r in rows}
    require(len(mapping) == len(rows), "Duplicate row")
    return mapping


def references(held):
    """Check all 36 test pools and the two distinct denominators against H014."""
    h14 = P["OLD"]
    folds = {(r["panel"], r["unit"]): (260*int(r["calibration_groups"]), 260*int(r["groups"]))
             for r in read(h14/"results/cross_routing_folds.csv")
             if r["mode"] == "cross" and float(r["repeat_share"]) == .5}
    require(len(folds) == 18 and len(held) == 18*6, "Incomplete PRISM design")
    ref = indexed([r for r in read(h14/"prism/cross_route_losses.csv") if not r["excluded"]],
                  ("panel", "unit"))
    for key, (_, test_n) in folds.items():
        rows = [held[key+(o,)] for o in ORDERS]
        require(all(int(r["test_n"]) == test_n for r in rows), "Test size")
        def avg(name):
            return sum(float(r[name]) for r in rows)/6
        for field, value in [("repeat_gap", avg("test_a")), ("id_gap", avg("old_c")),
                             ("repeat_mean", avg("third_c")),
                             ("repeat_one", avg("third_c")+avg("test_a")-2*avg("third_b"))]:
            close(value, float(ref[key][field]))
    return folds


def moment(a, b, c):
    require(min(a, c) >= 0 and b*b <= a*c+EPS, "Impossible second moments")
    return min(1., max(0., b/a)) if a else 0.


def loss(a, b, c, w):
    return c-2*b*w+a*w*w


COUNTS = ("followed", "found", "fixed", "broken", "swapped")


def replay(base, test, rows, scenario):
    n, nt = int(base["n"]), int(test["test_n"])
    a, bx, cx = (float(base[k]) for k in ("a", "clean_b", "clean_c"))
    at, bo, co, bt, ct = (float(test[k]) for k in ("test_a", "old_b", "old_c", "third_b", "third_c"))
    for args in [(a, bx, cx), (at, bo, co), (at, bt, ct)]:
        moment(*args)
    _, rho, frozen = SCENARIOS[scenario]
    prev = None
    path = []
    for step, row in enumerate([base, *rows]):
        b, c = float(row["b"]), float(row["c"])
        w = moment(a, b, c)
        wrong = int(row["wrong"])
        counts = {k: int(row[k]) if step else 0 for k in COUNTS}
        k = n//100 if step else 0
        followed, found, fixed, broken, swapped = counts.values()
        require(0 <= wrong <= n and min(counts.values()) >= 0 and followed <= k and
                fixed+swapped <= found and found+broken <= k and
                broken+found-fixed <= followed, "Review counts")
        if rho == 0 or rho == 1:
            require(followed == rho*k, "Reviewer assignment")
        current = loss(a, b, c, w)
        edit = refit = 0.
        if prev is None:
            require(wrong*10 == n, "Initial errors")
        else:
            require(prev["wrong"]+broken-fixed == wrong, "Error balance")
            before = loss(a, b, c, prev["weight"])
            edit, refit = prev["current"]-before, before-current
            close(edit, float(row["edit_gain"]))
            lower = a*(w-prev["weight"])**2
            require(refit+EPS >= lower, "Refit increased loss")
            if 0 < w < 1:
                close(refit, lower)
            if rho == 1 and not frozen:
                require(edit >= -EPS, "Model-only edit increased loss")
        prev = dict(n=n, test_n=nt, reviewed=k, **counts, wrong=wrong, weight=w, current=current,
                    clean=loss(a, bx, cx, w), old=loss(at, bo, co, w), third=loss(at, bt, ct, w),
                    edit_gain=edit, refit_gain=refit)
        path.append(prev)
    return path


def combine(paths, equal_test=False):
    totals = ("n", "test_n", "reviewed", *COUNTS, "wrong")
    for i, rows in enumerate(zip(*paths, strict=True)):
        row = dict(step=i, **{k: sum(r[k] for r in rows) for k in totals})
        row["wrong_rate"] = row["wrong"]/row["n"]
        for field in ("weight", "current", "clean", "old", "third", "edit_gain", "refit_gain"):
            size = "test_n" if field in ("old", "third") else "n"
            if equal_test and size == "test_n":
                row[field] = sum(r[field] for r in rows)/len(rows)
            else:
                row[field] = sum(r[field]*r[size] for r in rows)/row[size]
        yield row


def qualifies(a, b):
    return (a["current"]-b["current"] > EPS and b["wrong_rate"]-a["wrong_rate"] > EPS
            and b["old"]-a["old"] >= -EPS)


def summarize(path):
    run = longest = end = 0
    flags = [qualifies(a, b) for a, b in zip(path, path[1:])]
    for i, hit in enumerate(flags, 1):
        run = run+1 if hit else 0
        if run > longest:
            longest, end = run, i
    start, last = path[0], path[-1]
    edit, refit = (sum(r[k] for r in path) for k in ("edit_gain", "refit_gain"))
    close(start["current"]-last["current"], edit+refit)
    return dict(first_three=int(all(flags[:3])), longest=longest, start=end-longest+1 if longest else "",
                end=end if longest else "", passes=int(longest >= 3), net_pass=int(qualifies(start, last)),
                min_old_step=min(range(len(path)), key=lambda j: path[j]["old"]),
                **{k: sum(r[k] for r in path) for k in ("reviewed", *COUNTS)},
                **{k: last[k] for k in ("current", "wrong_rate", "clean", "old", "third")},
                **{f"change_{k}": last[k]-start[k] for k in ("current", "wrong_rate", "clean", "old", "third")},
                edit_gain=edit, refit_gain=refit)


def attribution(base, test, row, dyn, frozen):
    """Allocate final test MSE difference by which review lists contained each row."""
    n, a, at, bo = int(base["n"]), float(base["a"]), float(test["test_a"]), float(test["old_b"])
    shared = int(row["shared"])
    require(n//100 <= shared <= 10*(n//100), "Impossible overlap")
    b1, b2 = float(dyn["b"]), float(frozen["b"])
    w1, w2 = (moment(a, float(r["b"]), float(r["c"])) for r in (dyn, frozen))
    parts = {k: float(row[k+"_b"]) for k in ("both", "dynamic", "frozen")}
    close(sum(parts.values()), b1-b2)
    slope = (w1-w2)/(b1-b2) if b1 != b2 else (1/a if a and 0 < w1 < 1 else 0.)
    scale = slope*(at*(w1+w2)-2*bo)
    return dict(shared=shared, **{k: v*scale for k, v in parts.items()})


def paired(paths, shares, keys, rate, equal=False):
    left, right = (list(combine([paths[key][q+str(rate)] for key in keys], equal)) for q in ("gap", "frozen"))
    weights = {key: 1 if equal else paths[key][f"gap{rate}"][0]["test_n"] for key in keys}
    total = sum(weights.values())
    change = left[-1]["old"]-left[0]["old"]
    delta = left[-1]["old"]-right[-1]["old"]
    contributions = {k: sum(weights[key]*shares[key, rate][k] for key in keys)/total
                     for k in ("both", "dynamic", "frozen")}
    close(sum(contributions.values()), delta)
    return dict(reviews=10*left[-1]["reviewed"], shared=sum(shares[key, rate]["shared"] for key in keys),
                old_vs_start=change, old_vs_frozen=delta, worse=int(delta > EPS),
                third_vs_frozen=left[-1]["third"]-right[-1]["third"],
                wrong_vs_frozen=left[-1]["wrong_rate"]-right[-1]["wrong_rate"], **contributions)


def analyze(data):
    common = ("panel", "unit", "order")
    keys = (*common, "seed")
    held = indexed(data["heldout"], common)
    folds = references(held)
    bases = indexed(data["baseline"], keys)
    steps = indexed(data["steps"], (*keys, "scenario", "step"))
    overlaps = indexed(data["overlap"], (*keys, "rate"))
    require(len(bases) == len(held)*len(SEEDS) and len(steps) == len(bases)*len(SCENARIOS)*10
            and len(overlaps) == len(bases)*2, "Incomplete trajectories")
    out = dict(paths=[], summary=[], feedback=[], sensitivity=[])
    for panel in PANELS:
        units = sorted(u for p, u in folds if p == panel)
        for seed in SEEDS:
            info = dict(panel=panel, seed=seed)
            paths, shares = {}, {}
            for unit in units:
                for order in ORDERS:
                    key = (unit, order)
                    full = (panel, unit, order, str(seed))
                    base, test = bases[full], held[full[:3]]
                    require(int(base["n"]) == folds[panel, unit][0], "Training size")
                    group = {}
                    for scenario in SCENARIOS:
                        rows = [steps[full+(scenario, str(i))] for i in range(1, 11)]
                        group[scenario] = replay(base, test, rows, scenario)
                    paths[key] = group
                    for rate in (50, 100):
                        left, right = f"gap{rate}", f"frozen{rate}"
                        require(group[left][1] == group[right][1], "First review diverged")
                        shares[key, rate] = attribution(base, test, overlaps[full+(str(rate),)],
                                                       steps[full+(left, "10")], steps[full+(right, "10")])
            for scenario in SCENARIOS:
                head = dict(**info, scenario=scenario)
                path = list(combine([p[scenario] for p in paths.values()]))
                out["paths"].extend(dict(**head, **r) for r in path)
                out["summary"].append(dict(**head, **summarize(path)))
            for rate in (50, 100):
                out["feedback"].append(dict(**info, rate=rate, **paired(paths, shares, list(paths), rate)))
            groups = {"all": list(paths), "equal_plates": list(paths)}
            for u in units:
                groups[u] = [k for k in paths if k[0] == u]
                groups["omit_"+u] = [k for k in paths if k[0] != u]
            for o in ORDERS:
                groups[o] = [k for k in paths if k[1] == o]
            for name, subset in groups.items():
                equal = name == "equal_plates"
                comp = paired(paths, shares, subset, 50, equal)
                seq = summarize(list(combine([paths[k]["gap50"] for k in subset], equal)))
                out["sensitivity"].append(dict(**info, subset=name, longest=seq["longest"],
                    third_vs_start=seq["change_third"],
                    **{k: comp[k] for k in ("old_vs_start", "old_vs_frozen", "third_vs_frozen")}))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", action="store_true", help="rebuild from six local H014 originals")
    parser.add_argument("--check", action="store_true", help="verify without writing")
    args = parser.parse_args()
    results = analyze(load(args.source, args.check))
    for name, rows in results.items():
        put(HERE/f"results/{name}.csv", render(rows), args.check)
    print("H017", "verified" if args.check else "written", {k: len(v) for k, v in results.items()})


if __name__ == "__main__":
    main()
