"""Out-of-fold value of a repeat indicator, from the audited H014 quadratic losses."""
import argparse
import csv
import hashlib
import io
import math
import runpy
from pathlib import Path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
W = runpy.run_path(str(HERE / "weights.py"))
require = W["require"]
PROTOCOL = "1c53b743f50d39c864c04ea5169f70927bba45e54f02ba29fb357a0c7ccb3ab3"
SHARES = (.5, .8)
ERRORS = (0., .1, .2, .3, .4, .5)


class Split(NamedTuple):
    unit: str
    groups: int
    calibration_groups: int
    train: tuple
    test: tuple


def load():
    spec = (HERE / "routing_protocol.md").read_text(encoding="utf8")
    require(hashlib.sha256(spec.encode()).hexdigest() == PROTOCOL, "Routing protocol changed")
    units = W["read"](W["load_base"](), (HERE / "results/prediction_gaps.csv").read_text(encoding="utf8"))
    W["check_moments"](units)
    runs = {p: list(W["folds"](units, p)) for p in W["PANELS"]}
    W["save"]("weight_folds.csv", W["csv_folds"](runs), True)
    return units


def splits_for(units, panel):
    return [Split(name, n, m, (train[0], train[2]), (test[0], test[2]))
            for name, (m, train), (n, test) in W["calibration_splits"](units, panel)]


def choose(train, masses, allow_three=False):
    """Minimize risk on the calibration units only. None denotes 3NN."""
    require(len(train) == len(masses) == 2 and all(0 <= x <= 1 for x in masses)
            and sum(masses) > 0, "Invalid class masses")
    risk = W["average"](list(zip(masses, train)))
    w = risk.best()
    return None if allow_three and risk.three <= risk.at(w) else w


def loss(risk, w):
    return risk.three if w is None else risk.at(w)


def decisions(train, p, noise=0., allow_three=False):
    """One common decision and two decisions indexed by the observed flag."""
    require(0 < p < 1 and 0 <= noise <= .5, "Need both tasks and symmetric noise in [0, .5]")
    q = 1-p
    masses = ((q, p), (q*(1-noise), p*noise), (q*noise, p*(1-noise)))
    return tuple(choose(train, m, allow_three) for m in masses)


def risk(test, p, choices, fp=0., fn=0.):
    """Condition on true membership before averaging over flag errors."""
    require(0 <= fp <= 1 and 0 <= fn <= 1 and 0 <= p <= 1, "Invalid probability")
    a, b = test
    x, y = choices
    return ((1-p)*((1-fp)*loss(a, x) + fp*loss(a, y)) +
            p*((1-fn)*loss(b, y) + fn*loss(b, x)))


def fold_result(f, p):
    c, a, b = decisions(f.train, p)
    d, x, y = decisions(f.train, p, allow_three=True)
    return dict(unit=f.unit, groups=f.groups, calibration_groups=f.calibration_groups,
                w_shared=c, w_new=a, w_repeat=b,
                shared=risk(f.test, p, (c, c)), separate=risk(f.test, p, (a, b)),
                fp_cost=(1-p)*(loss(f.test[0], b)-loss(f.test[0], a)),
                fn_cost=p*(loss(f.test[1], a)-loss(f.test[1], b)),
                choose3_shared=int(d is None), choose3_new=int(x is None), choose3_repeat=int(y is None),
                shared_with3=risk(f.test, p, (d, d)), separate_with3=risk(f.test, p, (x, y)))


def tie(gain, cost, upper):
    """Unique tie in the specified interval, if it exists."""
    if cost and 0 <= gain/cost <= upper:
        return gain/cost
    return None


def calculate(folds, p):
    rows = [fold_result(f, p) for f in folds]
    total = sum(f.groups for f in folds)

    def avg(key):
        return math.fsum(r["groups"]*r[key] for r in rows)/total

    common, separate = avg("shared"), avg("separate")
    fp, fn = avg("fp_cost"), avg("fn_cost")
    gain = common-separate
    expanded, expanded_sep = avg("shared_with3"), avg("separate_with3")
    summary = dict(groups=total, folds=len(folds),
                   wins=sum(r["separate"] < r["shared"] for r in rows),
                   shared=common, separate=separate, reduction=gain/common,
                   fp_cost=fp, fn_cost=fn, tie_symmetric=tie(gain, fp+fn, .5),
                   tie_fp_only=tie(gain, fp, 1.), tie_fn_only=tie(gain, fn, 1.),
                   shared_with3=expanded, separate_with3=expanded_sep,
                   reduction_with3=1-expanded_sep/expanded)
    sensitivity = []
    for e in ERRORS:
        fixed = separate+e*(fp+fn)
        corrected = math.fsum(f.groups*risk(f.test, p, decisions(f.train, p, e)[1:], e, e)
                              for f in folds)/total
        sensitivity.append(dict(error=e, shared=common, fixed=fixed, adjusted=corrected,
                                reduction_fixed=1-fixed/common, reduction_adjusted=1-corrected/common))
    return rows, summary, sensitivity


def collect(panels):
    folds, summaries, sensitivity = [], [], []
    for p in SHARES:
        for panel, split in panels.items():
            meta = dict(panel=panel, repeat_share=p)
            rows, result, curve = calculate(split, p)
            folds.extend({**meta, **r} for r in rows)
            summaries.append({**meta, **result})
            sensitivity.extend({**meta, **r} for r in curve)
    return folds, summaries, sensitivity


def csv_text(rows):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(rows[0])
    for row in rows:
        require(list(row) == list(rows[0]), "Inconsistent CSV row")
        writer.writerow(f"{x:.12f}" if isinstance(x, float) else x for x in row.values())
    return out.getvalue()


CROSS_HASH = "06a774a66ea6ba998d74e92d9ebdfff5285ba980b910bbb9f91192cee828347f"
CROSS_FIELDS = ["panel", "excluded", "unit", "groups", "first", "recovered",
                *(f"{a}_{b}" for a in ["new", "repeat"] for b in ["mean", "one", "three", "gap"]),
                "id_one", "id_gap"]
PRISM = ("prism", "prism_mfi")


def cross_table(source=False, check=False):
    protocol = (HERE/"prism/cross_route_protocol.md").read_text(encoding="utf8")
    require(hashlib.sha256(protocol.encode()).hexdigest() == CROSS_HASH, "Cross-profile protocol changed")
    path = HERE/"prism/cross_route_losses.csv"
    if source:
        compute = runpy.run_path(str(HERE/"prism/cross_route_compute.py"))
        rebuilt = csv_text([dict(zip(CROSS_FIELDS, r, strict=True)) for r in compute["rebuild"]()])
        if check:
            require(path.read_text(encoding="utf8") == rebuilt, "PRISM cross-profile losses changed")
        else:
            path.write_text(rebuilt, encoding="utf8", newline="\n")
    return path.read_text(encoding="utf8")


def cross_units(base, text):
    """Validate all calibration rows before combining them. ID uses the original repeat risk."""
    matched, counts, expected = {}, {}, {k for k in base if k[0] in PRISM}
    reader = csv.DictReader(io.StringIO(text))
    require(reader.fieldnames == CROSS_FIELDS, "Cross-profile schema")
    for r in reader:
        key = panel, excluded, unit = r["panel"], r["excluded"], r["unit"]
        require(key in expected and key not in matched, "Unexpected or repeated PRISM unit")
        n, original = base[key]
        first, recovered = int(r["first"]), int(r["recovered"])
        trials = n*260*6
        require(n == int(r["groups"]) and 0 <= first <= trials and
                first*36 <= recovered <= first*36+(trials-first)*8, "Retrieval denominator")
        arms = [W["Risk"](*(float(r[f"{s}_{k}"]) for k in ("mean", "one", "three", "gap")))
                for s in ("new", "repeat")]
        for a in arms:
            require(all(0 <= t < math.inf for t in a) and
                    abs(a.mean+a.one-a.gap) <= 2*math.sqrt(a.mean*a.one)+1e-10, "Incompatible losses")
        for x, y in [(arms[0].mean, original[0].mean), (arms[1].mean, original[2].mean),
                     (float(r["id_one"]), original[2].one), (float(r["id_gap"]), original[2].gap)]:
            require(abs(x-y) < 3e-12, "Mean or ID control changed")
        matched[key] = n, W["mix"](arms)
        if not excluded:
            counts[panel, unit] = trials, first, recovered
    require(matched.keys() == expected, "Missing PRISM units")
    return matched, counts


def cross_analysis(base, text):
    matched, counts = cross_units(base, text)
    identity = {k: (n, W["mix"]((a[0], base[k][1][2]))) for k, (n, a) in matched.items()}
    details, summaries = [], []
    for panel in PRISM:
        trials, first, recovered = map(sum, zip(*(v for (p, _), v in counts.items() if p == panel)))
        for mode, units in [("same", base), ("cross", matched), ("cross_id", identity)]:
            for p in SHARES:
                meta = dict(panel=panel, mode=mode, repeat_share=p)
                splits = splits_for(units, panel)
                rows = [fold_result(f, p) for f in splits]
                for r in rows:
                    details.append({**meta, **{k: v for k, v in r.items() if k in
                                    ("unit","groups","calibration_groups","w_shared","w_new","w_repeat",
                                     "shared","separate")}})
                def avg(key):
                    return math.fsum(r["groups"]*r[key] for r in rows)/sum(r["groups"] for r in rows)
                common, separate = avg("shared"), avg("separate")
                summaries.append(dict(**meta, groups=sum(f.groups for f in splits),
                                      wins=sum(r["shared"] > r["separate"] for r in rows),
                                      folds=len(rows), trials=trials, first=trials if mode=="same" else first,
                                      repeat_trials=36*trials, recovered=recovered if mode=="cross" else 36*trials,
                                      w_new=avg("w_new"), w_repeat=avg("w_repeat"), w_shared=avg("w_shared"),
                                      shared=common, separate=separate, reduction=1-separate/common))
    return details, summaries


def contrasts(details):
    """Compare all four policies to the same cross-profile, shared-weight baseline."""
    rows = []
    for panel in PRISM:
        for p in SHARES:
            matched = {(r["unit"], r["mode"]): r for r in details
                       if r["panel"] == panel and r["repeat_share"] == p}
            names = sorted(name for name, m in matched if m == "cross")
            for mode in ("cross", "cross_id"):
                for policy in ("shared", "separate"):
                    def total(m, k, omit=None):
                        return math.fsum(matched[n, m]["groups"]*matched[n, m][k]
                                         for n in names if n != omit)
                    def reduction(omit=None):
                        return 1-total(mode, policy, omit)/total("cross", "shared", omit)
                    dropped = [reduction(name) for name in names]
                    wins = sum(matched[n, mode][policy] < matched[n, "cross"]["shared"] for n in names)
                    rows.append(dict(panel=panel, repeat_share=p, mode=mode, policy=policy,
                                     reduction=reduction(), wins=wins, folds=len(names),
                                     drop_min=min(dropped), drop_max=max(dropped)))
    return rows


def linked_loss(r, error):
    """Expect a wrong pointer drawn uniformly from the other seven labels."""
    require(0 <= error <= 1, "Invalid pointer error")
    wrong = (8*(r.mean+r.gap)-r.one)/7
    # Over every eight-label subset, each label serves equally often as the query.
    return r._replace(one=(1-error)*r.one+error*wrong)


def link_sensitivity(base, text):
    spec = (HERE/"prism/link_protocol.md").read_text(encoding="utf8")
    require(hashlib.sha256(spec.encode()).hexdigest() ==
            "bf93820d28109adfc4f007336ac4403bafc3ad7fa191085eafde12e7512da419", "Link protocol changed")
    cross, _ = cross_units(base, text)
    rows = []
    for panel in PRISM:
        fs = splits_for(base, panel)
        other = {f.unit: f for f in splits_for(cross, panel)}
        require(all(0 < f.train[1].best() < 1 for f in fs), "Need interior repeat weights")

        def avg(fn):
            return math.fsum(f.groups*fn(f) for f in fs)/sum(f.groups for f in fs)

        def score(error, adjust):
            return avg(lambda f: linked_loss(f.test[1], error).at(
                linked_loss(f.train[1], error if adjust else 0).best()))

        feature = avg(lambda f: other[f.unit].test[1].at(other[f.unit].train[1].best()))
        clean, mean = score(0., False), avg(lambda f: f.test[1].mean)
        # Fixed excess is linear in e. With refitting, gain over the mean scales as (1-8e/7)^2.
        fixed = tie(feature-clean, score(1., False)-clean, 7/8)
        adjusted = None
        if clean != mean and 0 <= (mean-feature)/(mean-clean) <= 1:
            adjusted = 7/8*(1-math.sqrt((mean-feature)/(mean-clean)))
        for e, refit in ((fixed, False), (adjusted, True)):
            if e is not None:
                require(abs(score(e, refit)-feature) < 1e-11, "Wrong link threshold")
        for e in (0., .1, .2, .3, .4, .5, .6, .7, .8, 7/8):
            require(abs(score(e, True)-(mean+(clean-mean)*(1-8*e/7)**2)) < 1e-11, "Link adjustment")
            rows.append(dict(panel=panel, error=e, repeat_feature=feature, repeat_fixed=score(e, False),
                             repeat_adjusted=score(e, True), tie_fixed=fixed, tie_adjusted=adjusted))
    return rows


def run(check=False, source=False):
    units = load()
    folds, summaries, sensitivity = collect({p: splits_for(units, p) for p in W["PANELS"]})
    text = cross_table(source, check)
    details, cross = cross_analysis(units, text)
    for name, rows in [("routing_folds", folds), ("routing", summaries), ("routing_noise", sensitivity),
                       ("cross_routing_folds", details), ("cross_routing", cross),
                       ("routing_contrasts", contrasts(details)),
                       ("routing_links", link_sensitivity(units, text))]:
        W["save"](name+".csv", csv_text(rows), check)
    print("H014 routing", len(folds), "fold scenarios,", len(details), "profile scenarios",
          "verified" if check else "written")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--source", action="store_true", help="Also enumerate PRISM from local source files")
    args = parser.parse_args()
    run(args.check, args.source)
