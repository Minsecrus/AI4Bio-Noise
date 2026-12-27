"""Evaluate H016 from queue totals, with an optional NumPy rebuild from PRISM."""
import argparse
import csv
import hashlib
import io
import runpy
from itertools import product
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
H15 = HERE.parent/"H015-error-structure"
P = runpy.run_path(str(H15/"analyze.py"))
read, put, render, require = (P[k] for k in ("read", "put", "render", "require"))
PANELS, ORDERS = P["PANELS"], P["ORDERS"]
SEEDS = (1601, 1602, 1603)
MECHANISMS = ("uniform", "extreme")
METHODS = ("random", "value", "distance", "disagreement")
N, K, EPS = 24180, 241, 1e-10
PROTOCOL = "b3fbc95fb1a607c8c96493ec946171c9b476e25e904d9f84dfe871c74d7cfc27"


def load(source=False, check=True):
    spec = (HERE/"protocol.md").read_text(encoding="utf-8")
    require(hashlib.sha256(spec.encode()).hexdigest() == PROTOCOL, "Design changed")
    path = HERE/"data/queues.csv"
    if source:
        rebuilt = list(runpy.run_path(str(HERE/"compute.py"))["rebuild"](SEEDS))
        text = render(rebuilt)
        if check:
            for a, b in zip(read(path), csv.DictReader(io.StringIO(text)), strict=True):
                require(a.keys() == b.keys(), "Queue fields changed")
                for k, v in b.items():
                    if "." in v:
                        P["close"](float(a[k]), float(v))
                    else:
                        require(a[k] == v, f"Source disagrees on {k}")
        else:
            put(path, text, False)
    return read(path)


def validate(rows):
    history = {(r["panel"], r["name"]): r for r in read(H15/"results/strata.csv") if r["kind"] == "order"}
    expected = set(product(PANELS, SEEDS, MECHANISMS, METHODS, ORDERS))
    by_key = {}
    full = {}
    for r in rows:
        panel, order, mech, method = (r[k] for k in ("panel", "order", "scenario", "method"))
        key = (panel, int(r["seed"]), mech, method, order)
        require(key in expected and key not in by_key, "Unexpected queue key")
        n = int(r["batches"])
        require(n == (2520 if mech == "uniform" else 252), "Wrong batch count")
        count = int(r["full_groups"])
        require(K <= 10*count <= N//10 and full.setdefault((panel, order[0]), count) == count,
                "Invalid guaranteed extreme count")
        h = history[panel, order]
        for col in ("clean", "feature", "before"):
            P["close"](float(r[col]), float(h[mech if col == "before" else col]))
        values = {k: float(r[k]) for k in ("clean", "feature", "before", "hits", "worse",
                                            "benefit", "harm", "false_cost")}
        hits, worse = values["hits"], values["worse"]
        require(0 <= worse <= hits <= K and min(values["benefit"], values["harm"]) >= 0,
                "Invalid queue totals")
        values["gain"] = (values["benefit"]-values["harm"])/N
        values["exposure"] = values["false_cost"]/N
        if method == "random":
            P["close"](hits, K/10)
            damage = values["before"]-values["clean"]
            P["close"](values["gain"], K*damage/N)
            P["close"](values["exposure"], K/N*(10*(float(h["uniform"])-values["clean"])-damage))
        else:
            for value in (hits, worse):
                require(abs(value*n-round(value*n)) < 1e-7, "Nonintegral count")
        if mech == "extreme" and method == "value":
            P["close"](hits, K)
            P["close"](values["exposure"], 0)
        by_key[key] = values
    require(set(by_key) == expected, "Missing queues")
    return by_key


def intersection(a, b, c=0., d=0.):
    """Solve a - e*b = c - e*d. Only report a unique crossing within [0,1]."""
    if abs(b-d) <= EPS:
        return ""
    rate = (a-c)/(b-d)
    return rate if 0 <= rate <= 1 else ""


def best(scores):
    top = max(scores.values())
    ties = [k for k, v in scores.items() if top-v <= EPS]
    return ties[0] if len(ties) == 1 else "tie"


def analyze(rows):
    indexed = validate(rows)
    summary, tests, tradeoffs = [], [], []
    for panel, seed, mech in product(PANELS, SEEDS, MECHANISMS):
        fields = dict(panel=panel, seed=seed, scenario=mech)
        outcomes = {}
        for method in METHODS:
            group = [indexed[panel, seed, mech, method, order] for order in ORDERS]
            a = {k: fmean(v[k] for v in group) for k in group[0]}
            outcomes[method] = a
            hits, gain, exposure = a["hits"], a["gain"], a["exposure"]
            summary.append(dict(**fields, method=method, hits=hits, precision=hits/K, recall=hits/(N//10),
                                worse=a["worse"], benefit=a["benefit"]/N, harm=a["harm"]/N,
                                gain=gain, recovery=gain/(a["before"]-a["clean"]),
                                before=a["before"], after=a["before"]-gain, feature=a["feature"],
                                exposure=exposure, break_even=intersection(gain, exposure),
                                link_break_even=intersection(hits, K-hits),
                                false_at_05=.05*(K-hits), net_fixed_at_05=hits-.05*(K-hits),
                                net_fixed_at_17=hits-.17*(K-hits), gain_at_17=gain-.17*exposure,
                                gain_at_05=gain-.05*exposure, gain_at_20=gain-.2*exposure))
        detection, reduction = [best({m: a[k] for m, a in outcomes.items()}) for k in ("hits", "gain")]
        def wins(k, method):
            return sum(best({m: indexed[panel, seed, mech, m, o][k] for m in METHODS}) == method
                       for o in ORDERS) if method != "tie" else 0
        tests.append(dict(**fields, most_found=detection, most_saved=reduction,
                          different=int("tie" not in (detection, reduction) and detection != reduction),
                          orders_found=wins("hits", detection), orders_saved=wins("gain", reduction)))
        for i, left in enumerate(METHODS):
            for right in METHODS[i+1:]:
                a, b = outcomes[left], outcomes[right]
                tradeoffs.append(dict(**fields, left=left, right=right, difference_0=a["gain"]-b["gain"],
                                      difference_1=(a["gain"]-a["exposure"])-(b["gain"]-b["exposure"]),
                                      tie_rate=intersection(a["gain"], a["exposure"], b["gain"], b["exposure"])))
    return {"summary": summary, "winners": tests, "tradeoffs": tradeoffs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", action="store_true", help="replay all balanced queues with NumPy")
    parser.add_argument("--check", action="store_true", help="verify without writing")
    args = parser.parse_args()
    results = analyze(load(args.source, args.check))
    for name, rows in results.items():
        put(HERE/f"results/{name}.csv", render(rows), args.check)
    print(render(results["winners"]), end="")


if __name__ == "__main__":
    main()
