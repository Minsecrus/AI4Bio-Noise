"""Recompute H015 from grouped losses. Use --source to rebuild those from H014."""
import argparse
import csv
import hashlib
import io
import math
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "H014-replicate-generalization"
PROTOCOL = "48f618425602b55ce16641dabc0e9fbf6b9b57ea1ce4b075189abf145f1a47f9"
PANELS = ("prism", "prism_mfi")
ORDERS = ("123", "132", "213", "231", "312", "321")
WHERE = ("uniform", "extreme", "hard", "cluster")
TARGETS = ("random", "near", "opposite")
N, K, EPS = 24180, 2418, 1e-10


def require(ok, why):
    if not ok:
        raise ValueError(why)


def close(a, b):
    require(abs(a-b) <= EPS, f"Mismatch {a} vs {b}")


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def render(rows):
    f = io.StringIO()
    writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: f"{v:.12f}" if isinstance(v, float) else v for k, v in row.items()})
    return f.getvalue()


def put(path, text, check):
    if check:
        require(path.read_text(encoding="utf-8") == text, f"Stale file {path}")
    else:
        path.write_text(text, encoding="utf-8", newline="\n")


def weights():
    folds = read(OLD/"results/cross_routing_folds.csv")
    pairs = {}
    for r in folds:
        if r["mode"] in ("cross_id", "cross") and float(r["repeat_share"]) == .5:
            pair = pairs.setdefault((r["panel"], r["unit"]), {})
            require(r["mode"] not in pair, "Duplicate weight")
            pair[r["mode"]] = (int(r["groups"]), float(r["w_repeat"]))
    result = {}
    for key, pair in pairs.items():
        (n, w), (m, v) = pair["cross_id"], pair["cross"]
        require(m == n and 0 < w < 1 and 0 < v < 1, "Invalid weights")
        result[key] = n, w, v
    require(len(result) == 18, "Missing H014 weights")
    return result


def load_tables(source, check):
    spec = (HERE/"protocol.md").read_text(encoding="utf-8")
    require(hashlib.sha256(spec.encode()).hexdigest() == PROTOCOL, "Protocol changed")
    if source:
        tables = runpy.run_path(str(HERE/"compute.py"))["rebuild"](weights())
        for name, values in tables.items():
            path = HERE/f"data/{name}.csv"
            text = render(values)
            if check:
                # Allow last-bit variation between NumPy builds, but never in keys or counts.
                saved = read(path)
                for a, b in zip(saved, csv.DictReader(io.StringIO(text)), strict=True):
                    require(a.keys() == b.keys(), f"Columns in {name}")
                    for key, value in b.items():
                        if "." in value:
                            close(float(a[key]), float(value))
                        else:
                            require(a[key] == value, f"Source disagrees on {key}")
            else:
                put(path, text, False)
    return [read(HERE/f"data/{name}.csv") for name in ("units", "omissions", "budgets")]


def avg(rows, key):
    return math.fsum(int(r["n"])*float(r[key]) for r in rows)/sum(int(r["n"]) for r in rows)


def baseline(rows, key, weight):
    """Check direct enumeration against the H014 sufficient statistics for one fold."""
    groups, w, v = weight
    require(all(int(r["n"]) == groups*260 for r in rows), "Group size")
    m, x, d, y, e = (float(key[k]) for k in ("repeat_mean", "id_one", "id_gap", "repeat_one", "repeat_gap"))
    clean = (1-w)*m+w*x-w*(1-w)*d
    close(avg(rows, "clean"), clean)
    close(avg(rows, "uniform_random"), .1*w*8*(m+d-x)/7)
    close(avg(rows, "feature"), (1-v)*m+v*y-v*(1-v)*e)


def check_units(rows, panel, ws):
    units = sorted(k for p, k in ws if p == panel)
    require(len(units) == 9 and len(rows) == 54 and
            {(r["unit"], r["order"]) for r in rows} == {(u, o) for u in units for o in ORDERS}, "Fold keys")
    by_unit = {u: [r for r in rows if r["unit"] == u] for u in units}
    by_order = {o: [r for r in rows if r["order"] == o] for o in ORDERS}
    old = {r["unit"]: r for r in read(OLD/"prism/cross_route_losses.csv")
           if not r["excluded"] and r["panel"] == panel}
    for unit, group in by_unit.items():
        baseline(group, old[unit], ws[panel, unit])
    for group in by_order.values():
        require(sum(int(r["n"]) for r in group) == N, "Wrong sample")
        for rule in WHERE:
            require(sum(int(r[rule+"_count"]) for r in group) == K, "Wrong budget")
    for r in rows:
        n = int(r["n"])
        for rule in WHERE:
            count = int(r[rule+"_count"])
            require(0 <= count <= n, "Invalid count")
            if rule in ("cluster", "uniform"):
                require(count*10 == n, "Incorrect within-plate count")
            close(float(r[rule+"_shift2"])+float(r[rule+"_interaction"]), float(r[rule+"_random"]))
        if panel == "prism":
            close(float(r["published_mask"]), float(r["extreme_random"]))
    for r in read(OLD/"results/routing_links.csv"):
        if r["panel"] == panel and float(r["error"]) in (0., .1):
            delta = avg(rows, "uniform_random") if float(r["error"]) else 0.
            close(avg(rows, "clean")+delta, float(r["repeat_fixed"]))
            close(avg(rows, "feature"), float(r["repeat_feature"]))
    return by_unit, by_order


def crossover(curve, key, feature):
    """First integer above feature, using stored running maxima to cover any gaps."""
    peak = -math.inf
    last = -1
    for r in curve:
        k, score, high = int(r["k"]), float(r[key]), float(r["peak_"+key])
        require(high >= max(peak, score)-EPS, "Inconsistent prefix maximum")
        if high > feature+EPS:
            require(score > feature+EPS and k == last+1, "Missing first crossing or predecessor")
            return k
        last, peak = k, high
    return None


def check_curve(curve, rows):
    clean, feature = avg(rows, "clean"), avg(rows, "feature")
    keys = [int(r["k"]) for r in curve]
    require(keys == sorted(set(keys)) and keys[0] == 0 and keys[-1] == N and
            set(round(i*N/100) for i in range(101)) <= set(keys), "Incomplete budget table")
    tenth = avg(rows, "uniform_random")
    for r in curve:
        k = int(r["k"])
        lo, hi, old = (float(r[key]) for key in ("lower", "upper", "extreme"))
        for value in (old, clean+tenth*k/K):
            require(lo-EPS <= value <= hi+EPS, "Invalid ordered bounds")
        if k in (0, N):
            close(lo, hi)
            close(hi, clean+tenth*k/K)
    at_ten = curve[keys.index(K)]
    close(float(at_ten["extreme"]), clean+avg(rows, "extreme_random"))
    return dict(lower=float(at_ten["lower"]), upper=float(at_ten["upper"]),
                first_upper=crossover(curve, "upper", feature),
                first_extreme=crossover(curve, "extreme", feature))


def contrasts(group):
    clean, feature = avg(group, "clean"), avg(group, "feature")
    uniform = clean+avg(group, "uniform_random")
    extreme = clean+avg(group, "extreme_random")
    return dict(n_per_order=sum(int(r["n"]) for r in group)//len({r["order"] for r in group}),
                clean=clean, feature=feature, uniform=uniform, extreme=extreme,
                delta_uniform=uniform-feature, delta_extreme=extreme-feature,
                reversed=int(uniform < feature-EPS and extreme > feature+EPS))


def concentration(panel, stats):
    """Allocate q errors inside the largest tenth and K-q outside, sampling within strata."""
    high, uniform, feature = (stats[k] for k in ("extreme", "uniform", "feature"))
    outside = (10*uniform-high)/9

    def expected(q):
        return outside+(high-outside)*q/K

    close(expected(K/10), uniform)
    close(expected(K), high)
    first = next((q for q in range(K+1) if expected(q) > feature+EPS), None)
    points = {round(i*K/10) for i in range(11)}
    if first is not None:
        points.update([max(0, first-1), first])
    for q in sorted(points):
        yield dict(panel=panel, inside=q, outside=K-q, inside_rate=q/K, outside_rate=(K-q)/(N-K),
                   mse=expected(q), delta=expected(q)-feature, first=int(first == q))


def analyze(tables):
    units, omissions, budgets = tables
    ws = weights()
    for table in tables:
        require({r["panel"] for r in table} == set(PANELS), "Endpoint mismatch")
    out = {"comparison": [], "mechanisms": [], "strata": [], "leave_one_out": [], "concentration": []}
    for panel in PANELS:
        rows, loo, curve = ([r for r in table if r["panel"] == panel] for table in tables)
        plates, orders = check_units(rows, panel, ws)
        limits = check_curve(curve, rows)
        overall = contrasts(rows)
        out["concentration"].extend(concentration(panel, overall))
        a, b = avg(rows, "uniform_random"), avg(rows, "extreme_random")
        out["comparison"].append(dict(panel=panel, **overall, **limits,
                                      damage_ratio=b/a, within_plate=overall["clean"]+avg(rows, "within_plate"),
                                      published_mask=overall["clean"]+avg(rows, "published_mask")))
        for rule in (*WHERE, "local"):
            for target in TARGETS:
                effect = avg(rows, rule+"_"+target)
                mse = overall["clean"]+effect
                decompose = target == "random" and rule != "local"
                out["mechanisms"].append(dict(
                    panel=panel, position=rule, destination=target, mse=mse,
                    delta=mse-overall["feature"], change=effect,
                    shift2=avg(rows, rule+"_shift2") if decompose else "",
                    interaction=avg(rows, rule+"_interaction") if decompose else ""))
        for kind, groups in [("plate", plates), ("order", orders)]:
            for name, group in groups.items():
                fraction = sum(int(r["extreme_count"]) for r in group)/sum(int(r["n"]) for r in group)
                out["strata"].append(dict(panel=panel, kind=kind, name=name,
                                          extreme_share=fraction, **contrasts(group)))
        require(sorted(r["omitted"] for r in loo) == sorted(plates), "Invalid omissions")
        for r in loo:
            group = [row for row in rows if row["unit"] != r["omitted"]]
            stats = contrasts(group)
            n = stats["n_per_order"]
            require(n == int(r["n"]) and n*6 == 10*int(r["changed_count"]), "Invalid refill")
            delta = stats["clean"]+float(r["increment"])-stats["feature"]
            out["leave_one_out"].append(dict(
                panel=panel, omitted=r["omitted"], n_per_order=n, delta_uniform=stats["delta_uniform"],
                retained_share=sum(int(x["extreme_count"]) for x in group)/(6*n),
                delta_retained=stats["delta_extreme"], delta_refilled=delta,
                reversed_refilled=int(stats["delta_uniform"] < -EPS and delta > EPS)))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", action="store_true", help="enumerate from the six PRISM originals with NumPy")
    parser.add_argument("--check", action="store_true", help="compare without writing")
    args = parser.parse_args()
    results = analyze(load_tables(args.source, args.check))
    for name, rows in results.items():
        put(HERE/f"results/{name}.csv", render(rows), args.check)
    print(render(results["comparison"]), end="")


if __name__ == "__main__":
    main()
