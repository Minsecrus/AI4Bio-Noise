"""Post hoc exact decision probabilities for H019 majority-approved proposals."""
import argparse
from bisect import bisect_left
import csv
from decimal import Context, Decimal, localcontext
from functools import lru_cache
import hashlib
import io
from math import comb
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from link_audit.stats import summarize

SOURCE = HERE.parent / "H019-review-dependence/results/conditional.csv"
SOURCE_HASH = "692fb9b784b09bf481789ccd7590a095e2c0f4e5ba5937840ddd04b2ddc4ad08"
OUT = HERE / "results/boundary.csv"
# Endpoints, nearest to +/-10%, 5%, 1%, and the two allocations bracketing zero.
POINTS = (0, 175, 269, 345, 363, 364, 383, 458, 552, 1033)
BUDGETS = (50, 150, 500, 1500, 5000, 7000, 7400, 7500, 7540, 7543, 7544, 7545)


def load():
    text = SOURCE.read_text(encoding="utf-8")
    if hashlib.sha256(text.encode("utf-8")).hexdigest() != SOURCE_HASH:
        raise ValueError("H019 conditional.csv changed")
    rows = list(csv.DictReader(io.StringIO(text)))
    if len(rows) != 1034:
        raise ValueError("Incomplete conditional table")
    selected = {}
    for x, row in enumerate(rows):
        bad, good = int(row["approved_B"]), int(row["approved_G"])
        if (int(row["x"]) != x or bad + good != 7545 or
                bad - good != int(row["delta"]) or bad - good != 1455 - 4*x):
            raise ValueError("Invalid majority-approved population")
        if x in POINTS:
            selected[x] = (bad, good)
    if tuple(selected) != POINTS:
        raise ValueError("Missing boundary allocation")
    return selected


@lru_cache(maxsize=128)
def cutoffs(n, budget):
    """Both interval endpoints increase weakly with the sampled bad count."""
    def order(k):
        row = dict(name="approved", size=n, bad=k, good=budget-k, neutral=0, unknown=0)
        result = summarize([row])
        if (result["alpha"], result["tolerance"]) != (0.05, 0):
            raise ValueError("Audit defaults changed")
        return ("pass", "uncertain", "hold").index(result["decision"])

    support = range(budget + 1)
    return (bisect_left(support, 1, key=order) - 1,
            bisect_left(support, 2, key=order))


def counts(bad, good, budget):
    """Count all equiprobable subsets by decision using integer hypergeometric masses."""
    n = bad + good
    if min(bad, good) < 0 or not 1 <= budget <= n:
        raise ValueError("Invalid population or budget")
    last_pass, first_hold = cutoffs(n, budget)
    low, high = max(0, budget-good), min(bad, budget)
    mass = comb(bad, low) * comb(good, budget-low)
    passed = held = uncertain = 0
    for k in range(low, high+1):
        if k <= last_pass:
            passed += mass
        elif k >= first_hold:
            held += mass
        else:
            uncertain += mass
        if k < high:
            mass, rem = divmod(mass * (bad-k) * (budget-k), (k+1) * (good-budget+k+1))
            if rem:
                raise ArithmeticError("Non-integral hypergeometric mass")
    if passed + held + uncertain != comb(n, budget):
        raise ArithmeticError("Subset counts do not add up")
    return passed, held, uncertain


def score(x, bad, good, budget):
    passed, held, uncertain = counts(bad, good, budget)
    total = passed + held + uncertain
    delta = bad - good
    correct, wrong = (held, passed) if delta > 0 else (passed, held)
    if 40 * wrong > total:
        raise ArithmeticError("Error probability exceeds the one-sided audit guarantee")
    last_pass, first_hold = cutoffs(bad+good, budget)
    with localcontext(Context(prec=18)):
        return dict(x=x, n=bad+good, bad=bad, good=good, delta=delta,
                    method="srs", budget=budget, pass_max_bad=last_pass,
                    hold_min_bad=first_hold, correct=Decimal(correct)/total,
                    error=Decimal(wrong)/total, uncertain=Decimal(uncertain)/total,
                    error_type="false_pass" if delta > 0 else "false_hold")


def table():
    rows = [score(x, b, g, q) for x, (b, g) in load().items() for q in BUDGETS]
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify the saved CSV without writing")
    args = parser.parse_args()
    text = table()
    if args.check:
        if OUT.read_text(encoding="utf-8") != text:
            raise ValueError("Changed output boundary.csv")
    else:
        OUT.parent.mkdir(exist_ok=True)
        OUT.write_text(text, encoding="utf-8", newline="\n")
    print("Verified" if args.check else "Wrote", OUT.name, len(POINTS) * len(BUDGETS))


if __name__ == "__main__":
    main()
