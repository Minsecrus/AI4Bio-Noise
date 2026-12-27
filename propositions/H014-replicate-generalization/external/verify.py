"""Independent direct subset check of the combinatorial moments and a published block."""
from decimal import Decimal
from fractions import Fraction
from io import StringIO
from itertools import combinations
from math import isclose
from statistics import fmean

from compute import SOURCE, blocks, csv, expected, np, require
from analyze import load
from extract import range_audit


def direct(labels, own, k, m, seen):
    return fmean(((own*int(seen) + sum(labels[i] for i in subset[:m-int(seen)]))/m)**2
                 for subset in combinations(range(len(labels)), k-int(seen)))


def verify_ranges():
    # Include exact, tenfold, incomparable and boundary cases. Use rational
    # arithmetic and directly intersect intervals for a possible multiplier.
    pairs = [(1, 5, 1, 5), (1, 5, 10, 50), (9, 20, 10, 18), (1, 10, 1, 40), (1, 100, 1, 99)]
    a = {(i,): (0, i, Decimal(u), Decimal(v)) for i, (u, v, _, _) in enumerate(pairs)}
    b = {(i,): (1, i, Decimal(x), Decimal(y)) for i, (_, _, x, y) in enumerate(pairs)}
    audit = range_audit(a, b, list(a), list(a))
    for r in csv.DictReader(StringIO(audit["ranges.csv"])):
        t = 1 - Fraction(r["rtol"])
        def close(x, y):
            return abs(x - y) <= (1 - t) * max(x, y)
        reference = []
        for u, v, x, y in pairs:
            low, high = close(u, x), close(v, y)
            p, q = Fraction(x, u), Fraction(y, v)
            reference.append((low, high, low and high, close(Fraction(v, u), Fraction(y, x)),
                              max(t*p, t*q) <= min(p/t, q/t)))
        fields = ("min_match", "max_match", "both_match", "span_match", "rescalable")
        require([int(r[k]) for k in fields] == list(map(sum, zip(*reference))), "Range count mismatch")


def verify():
    verify_ranges()
    for n in (9, 13):
        a = np.random.default_rng(17).normal(size=(6, n))
        own = np.linspace(.3, 1, 6)
        for k in (4, 8):
            for m in (1, 3, k):
                for seen in (False, True):
                    got = expected(a, own, k, m, seen)
                    ref = [direct(v, y, k, m, seen) for v, y in zip(a, own)]
                    require(np.allclose(ref, got, rtol=1e-12, atol=1e-12), "Moment identity failed")

    with (SOURCE / "panel.csv").open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    cells = sorted({r["model"] for r in rows})
    selected = [cells[i] for i in next(blocks(cells, "H014"))]
    scores, _ = load()
    panel = {(r["model"], r["drug1"]): (float(r["ln1"]), float(r["ln2"]))
             for r in rows if r["model"] in selected}
    drugs = sorted({d for _, d in panel})
    require(len(drugs) == 26, "Wrong number of drug IDs")
    losses = []
    for c in selected:
        for d in drugs:
            order = sorted((i for i in selected if i != c), key=lambda i:
                           sum((panel[c, j][0] - panel[i, j][0])**2 for j in drugs if j != d))
            labels = [panel[i, d][0] - panel[c, d][1] for i in order]
            own = panel[c, d][0] - panel[c, d][1]
            losses.append([direct(labels, own, 8, 3, q) for q in (0, 1)])
    for i, val in enumerate(scores["ln", "H014", 1, 1, "3NN", 8]):
        require(isclose(fmean(x[i] for x in losses), val, abs_tol=1e-11, rel_tol=0), "First block mismatch")
    print("H014 GDSC 直接枚举核查通过")


if __name__ == "__main__":
    verify()
