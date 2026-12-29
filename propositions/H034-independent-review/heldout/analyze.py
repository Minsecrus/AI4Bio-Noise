"""H034 held-out test. Only aggregate counts and comparisons leave memory."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from fractions import Fraction as F
from io import StringIO
from math import comb
from statistics import median
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
A = runpy.run_path(str(HERE.parent/"analyze.py"))
require, records, tasks = A["require"], A["records"], A["TASKS"]
SCOPES = ("all", "one_per_patient")
COUNTS = ("n", "patients", "disagreements", "certain_hits", "tie_n", "tie_hits", "tie_slots")
OUT = HERE/"results"


def first_visits(cases):
    """Choose one image across all strata, without consulting scores or outcomes."""
    first = {}
    for key, row in cases.items():
        p, v = row[A["PERSON"]], int(row[A["VISIT"]])
        if p not in first or v < first[p][0]:
            first[p] = (v, key)
    return {key for v, key in first.values()}


def pool(cases, old, scores, task):
    cols = tasks[task]
    for key, row in cases.items():
        require(row["Set Id"] == old[key]["fold"] == "test", "requires two test splits")
        require(row[task] in ("YES", "NO"), "missing review")
        flags = [Decimal(str(old[key][c])) for c in cols]
        require(all(x in (0, 1) for x in flags), "old label")
        label = int(any(flags))
        values = [Decimal(scores[key]["prob_"+c]) for c in cols]
        require(all(x.is_finite() and 0 <= x <= 1 for x in values), "score")
        score = max(values)
        yield key, label, (row[A["PERSON"]], score, int((row[task] == "YES") != label))


def rank(rows, old):
    """Include a tie block only if it straddles the cut. Never break ties by ID."""
    n, k = len(rows), len(rows)//4
    ordered = sorted(rows, key=lambda r: r[1], reverse=not old)
    selected, tied = ordered[:k], []
    if k and ordered[k-1][1] == ordered[k][1]:
        cut = ordered[k][1]
        selected = [r for r in selected if r[1] != cut]
        tied = [r for r in rows if r[1] == cut]
    return dict(n=n, patients=len({p for p, s, d in rows}),
                disagreements=sum(d for p, s, d in rows),
                certain_hits=sum(d for p, s, d in selected),
                tie_n=len(tied), tie_hits=sum(d for p, s, d in tied), tie_slots=k-len(selected),
                hit_patients="" if tied else len({p for p, s, d in selected if d}))


def metrics(counts):
    n, patients, d, fixed, t, pos, seats = (int(counts[c]) for c in COUNTS)
    k = n//4
    require(0 <= patients <= n and bool(patients) == bool(n) and 0 <= d <= n, "group size")
    require((t == pos == seats == 0 or 0 < seats < t and 0 <= pos <= t)
            and seats <= k and 0 <= fixed <= k-seats
            and 0 <= d-fixed-pos <= n-(k-seats)-t, "cut counts")
    h = fixed + (F(seats*pos, t) if t else F(0))
    low = fixed + max(0, seats-(t-pos))
    high = fixed + min(seats, pos)
    return dict(k=k, hits=h, min_hits=low, max_hits=high, missed=d-h, introduced=k-h,
                expected=F(k*d, n) if n else F(0),
                selected_rate=h/k if k else None, rest_rate=(d-h)/(n-k) if n else None,
                gap=h/k-(d-h)/(n-k) if k else None)


def upper_tail(n, d, k, h):
    """Conditional one-sided probability of h or more hits in k random draws."""
    require(0 <= d <= n and 0 <= k <= n and max(0, k-n+d) <= h <= min(k, d), "invalid table")
    return F(sum(comb(d, x)*comb(n-d, k-x) for x in range(h, min(d, k)+1)), comb(n, k))


def holm(values):
    out, running = {}, F(0)
    for i, key in enumerate(sorted(values, key=values.get)):
        running = max(running, min(F(1), (len(values)-i)*values[key]))
        out[key] = running
    return out


def decimal(value):
    return "" if value is None else f"{float(value):.8f}"


def policy(parts):
    """Pool old=0 and old=1 within one endpoint, preserving both quotas."""
    k, h, missed, expected, lo, hi = (
        sum(r[c] for r in parts) for c in ("k", "hits", "missed", "expected", "min_hits", "max_hits"))
    return dict(budget=k, before=h+missed, random_expected=decimal(expected),
                found=h, min_found=lo, max_found=hi, missed=missed,
                after_review=missed, introduced_by_flip=k-h,
                net_removed_by_flip=2*h-k, after_flip=missed+k-h)


def tables(counts, margins):
    rows, actions, probs = [], [], {}
    for task in tasks:
        for scope in SCOPES:
            a, b = (counts[task, scope, label] for label in (0, 1))
            if scope == "all":
                m = margins[task]
                require([a["n"], b["n"]] == [int(m["old_no"]), int(m["old_yes"])]
                        and a["disagreements"]+b["n"]-b["disagreements"] == int(m["reviewed_yes"]),
                        "held-out margins")
            else:
                require(a["n"]+b["n"] == 180, "patient count")
            parts = []
            for label, r in enumerate((a, b)):
                n, d = r["n"], r["disagreements"]
                detail = metrics(r)
                parts.append(detail)
                if r["tie_n"]:
                    require(r["hit_patients"] == "", "ambiguous patient count")
                else:
                    nh = int(r["hit_patients"])
                    require(max(0, detail["hits"]-n+r["patients"]) <= nh <= min(r["patients"], detail["hits"])
                            and bool(nh) == bool(detail["hits"]), "distinct hits")
                if scope == SCOPES[1]:
                    parent = counts[task, "all", label]
                    require(r["patients"] == n <= parent["patients"] and d <= parent["disagreements"]
                            and n-d <= parent["n"]-parent["disagreements"], "one per patient")
                    probs[task, label] = upper_tail(n, d, detail["k"], detail["min_hits"])
                rows.append(dict(task=task, scope=scope, old=label, priority="low" if label else "high",
                                 **r, **{k:decimal(v) if k in ("expected", "selected_rate", "rest_rate", "gap")
                                         else v for k, v in detail.items()}))
            actions.append(dict(task=task, scope=scope, n=a["n"]+b["n"], **policy(parts)))
    adjusted = holm(probs)
    for row in rows:
        key = (row["task"], row["old"])
        one = row["scope"] == SCOPES[1]
        row.update(p_upper=decimal(probs[key]) if one else "",
                   p_holm=decimal(adjusted[key]) if one else "")
    return {"strata":rows, "actions":actions,
            "recoding":[recoding(r, probs) for r in rows]}


def recoding(r, probs):
    """Post hoc: count adverse YES-to-NO changes, one stratum at a time."""
    key = (r["task"], r["old"])
    one = r["scope"] == SCOPES[1]
    out = dict(task=key[0], scope=r["scope"], old=key[1],
               change_in="rest" if key[1] else "selected",
               to_nonpositive_gap="", to_holm_above_005="", holm_after_one="")
    if not r["k"] or r["tie_n"]:
        return out
    k, rest, h, miss = r["k"], r["n"]-r["k"], int(r["hits"]), int(r["missed"])
    # An adverse change removes a selected disagreement for old=0 or creates
    # an unselected one for old=1. A change on the other side helps the ranking.
    for x in range(1 + (rest-miss if key[1] else h)):
        a, b = (h, miss+x) if key[1] else (h-x, miss)
        if a*rest <= b*k and out["to_nonpositive_gap"] == "":
            out["to_nonpositive_gap"] = x
        if one:
            p = holm({**probs, key:upper_tail(k+rest, a+b, k, a)})[key]
            if p > F(1, 20) and out["to_holm_above_005"] == "":
                out["to_holm_above_005"] = x
            if x == 1:
                out["holm_after_one"] = decimal(p)
    return out


def drop_patient(rows, label, people):
    gaps = []
    for p in people:
        reduced = [r for r in rows if r[0] != p]
        gap = metrics(rank(reduced, label))["gap"]
        if gap is not None:
            gaps.append(gap)
    return dict(deletions=len(people), valid=len(gaps), positive=sum(g > 0 for g in gaps),
                min_gap=decimal(min(gaps, default=None)), max_gap=decimal(max(gaps, default=None)))


def check_paper(review, validation):
    """Majkowska et al., Radiology 294, Figure 1 and Table 2.
    Check all 1,962 reviews with *their* NIH version, before intersecting.
    """
    require(len(review) == 1962 and len({r[A["PERSON"]] for r in review.values()}) == 860 and
            [sum(r[c] == "YES" for r in review.values())
             for c in (A["PTX"], A["MASS"], A["AIR"], "Fracture")] == [195, 295, 1135, 72],
            "published test counts")
    published = {A["PTX"]:[97, 103, 98, 1664], A["MASS"]:[134, 103, 161, 1564]}
    for task, cols in tasks.items():
        cells = [0]*4
        for row in review.values():
            positive = set(cols).intersection(row["Finding Labels"].split("|"))
            cells[2*int(not positive) + int(row[task] == "NO")] += 1
        require(cells == published[task], "paper Table 2")

    # Figure 1B: the development archive has two more images but the same
    # patient count and four positive counts. This is only a version check.
    cols = (A["PTX"], A["MASS"], A["AIR"], "Fracture")
    people = Counter(r[A["PERSON"]] for r in validation)
    require(len(validation) == 2412+2 and len(people) == 835 and
            [sum(r[c] == "YES" for r in validation) for c in cols] == [43, 310, 1031, 114],
            "Figure 1B, development split")
    possible = Counter(r[A["PERSON"]] for r in validation
                       if people[r[A["PERSON"]]] > 1 and all(r[c] == "NO" for c in cols))
    # Exclude pairs that exhaust one person's two visits.
    excluded = sum(count == people[p] == 2 for p, count in possible.items())
    require(sum(possible.values()) == 902 and excluded == 62 and
            comb(sum(possible.values()), 2)-excluded == 406289, "development deletion ambiguity")


def possible_triples(rows):
    """Count deletions by patient. Remove 3 male images, one age <=49,
    losing exactly one patient. Keep track of losses from the scored set.
    """
    groups = defaultdict(Counter)
    for person, male, younger, scored in rows:
        groups[person][male, younger, scored] += 1

    # State: images deleted, younger images deleted, lost patients, scored deletions.
    ways = Counter({(0, 0, 0, 0):1})
    for group in groups.values():
        # Within one patient's visits all images have the same score coverage.
        scored, = {s for male, younger, s in group}
        young = group[True, True, scored]
        older = group[True, False, scored]
        updated = Counter()
        for (n, y, lost, hits), count in ways.items():
            for i in range(min(1-y, young)+1):
                for j in range(min(2-(n-y), older)+1):
                    drop = i+j
                    gone = lost+int(drop == sum(group.values()))
                    if gone <= 1:
                        updated[n+drop, y+i, gone, hits+scored*drop] += count*comb(young,i)*comb(older,j)
        ways = updated
    return [ways[3, 1, 1, k] for k in range(4)]


def check_reader_scope(folder, review, cases):
    """Post hoc check against Nabulsi et al., Table 1 and Methods. No votes used."""
    source = (folder/"google.html").read_text("utf8")
    require(all(x in source for x in ("810 images", "4,050 rows", "test_individual_readers.csv",
                                      "the other two were used as points of comparison")),
            "all-findings description")
    pa = {k for k, r in review.items() if r["View Position"] == "PA"}
    overlap = pa.intersection(cases)
    require(len(pa) == 836 and len(overlap) == 190 and
            len({cases[i][A["PERSON"]] for i in overlap}) == 120, "PA coverage")
    def demographics(ids):
        return (len(ids), len({review[i][A["PERSON"]] for i in ids}),
                sum(review[i]["Patient Gender"] == "F" for i in ids),
                median(int(review[i]["Patient Age"]) for i in ids))

    adult = [i for i in pa if int(review[i]["Patient Age"]) >= 18]
    strict = [i for i in adult if int(review[i]["Patient Age"]) > 18]
    require(demographics(adult) == (813, 533, 375, 50) and
            demographics(strict) == (810, 531, 374, 50), "age filters")
    require(all(review[i]["Patient Gender"] in ("M", "F") for i in adult), "recorded sexes")
    scores = len(set(adult).intersection(cases))
    ages = sorted(int(review[i]["Patient Age"]) for i in adult)
    require(scores == 188 and sum(x <= 49 for x in ages) == 406 and
            ages[404:409] == [49,49,50,50,50] and ages[200:207] == [36]*7 and
            ages[606:613] == [60]*7, "age order statistics")
    # For a final 810 images, median 49.5 needs 405 on either side of 49.5.
    # Women stay at 375 and patient count drops from 533 to 532.
    choices = possible_triples((review[i][A["PERSON"]], review[i]["Patient Gender"] == "M",
                                int(review[i]["Patient Age"]) <= 49, i in cases) for i in adult)
    require(choices == [1174273, 736064, 151368, 10170], "reader overlap scenarios")
    return [dict(scored_before=scores, scored_dropped=k, remaining=scores-k, compatible_triples=n)
            for k, n in enumerate(choices)]


def extract():
    A["provenance"](A["manifest"](True))
    folder = A["RAW"]/"H034"
    old, scores, splits, auc = A["historical"](folder)
    overlap, margins, readers, _ = A["coverage"](folder, old, set(scores))
    for name, data in (("splits", splits), ("auc", auc), ("overlap", overlap),
                       ("margins", margins), ("readers", readers)):
        A["write"](name, data, True)
    review = A["index"](records(folder/"t-labels.zip"), A["IMAGE"])
    check_paper(review, records(folder/"v-labels.zip"))
    cases = {i:r for i, r in review.items() if i in scores}
    people = {r[A["PERSON"]] for r in cases.values()}
    reader_scope = check_reader_scope(folder, review, cases)
    first = first_visits(cases)
    require(len(cases) == 408 and len(first) == len(people) == 180, "test intersection")
    counts, drops = {}, []
    for task in tasks:
        joined = list(pool(cases, old, scores, task))
        for label in (0, 1):
            for scope, keys in zip(SCOPES, (cases, first)):
                rows = [r for key, y, r in joined if key in keys and y == label]
                counts[task, scope, label] = rank(rows, label)
                if scope == "all":
                    drops.append(dict(task=task, old=label, **drop_patient(rows, label, people)))
    return counts, drops, reader_scope


def read_counts():
    rows = records(OUT/"strata.csv")
    counts = {}
    for r in rows:
        key = r["task"], r["scope"], int(r["old"])
        counts[key] = {c:int(r[c]) for c in COUNTS}
        counts[key]["hit_patients"] = r["hit_patients"]
    require(len(counts) == len(rows) == 8, "strata coverage")
    return counts


def check_drops(rows):
    require([(r["task"], int(r["old"])) for r in rows] ==
            [(task, label) for task in tasks for label in (0, 1)], "sensitivity coverage")
    for r in rows:
        valid, positive = int(r["valid"]), int(r["positive"])
        require(int(r["deletions"]) == 180 and 0 <= positive <= valid <= 180, "deletions")
        if valid:
            low, high = F(r["min_gap"]), F(r["max_gap"])
            require(-1 <= low <= high <= 1 and (positive == valid) == (low > 0)
                    and (positive > 0) == (high > 0), "sensitivity bounds")
        else:
            require(not r["min_gap"] and not r["max_gap"], "no comparisons")


def output(name, rows, check):
    stream = StringIO()
    w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    path = OUT/(name+".csv")
    if check:
        require(path.read_text("utf8") == stream.getvalue(), "outdated " + name)
    else:
        OUT.mkdir(exist_ok=True)
        path.write_bytes(stream.getvalue().encode())


def main(check, local):
    baseline = A["offline"]()
    margins = {r["task"]:r for r in baseline["margins"] if r["split"] == "test"}
    if local:
        counts, drops, reader_scope = extract()
    else:
        counts, drops = read_counts(), records(OUT/"drop_patient.csv")
        reader_scope = records(OUT/"reader_scope.csv")
        require([tuple(int(r[k]) for k in ("scored_before", "scored_dropped", "remaining"))
                 for r in reader_scope] == [(188, k, 188-k) for k in range(4)] and
                sum(int(r["compatible_triples"]) for r in reader_scope) == 2071875,
                "reader scope totals")
    check_drops(drops)
    results = tables(counts, margins)
    for name, rows in results.items():
        output(name, rows, check or not local)
    if local:
        output("drop_patient", drops, check)
        output("reader_scope", reader_scope, check)
    print("Rebuilt from 34 pinned files." if local else "Checked aggregate arithmetic and ranges.")
    for r in results["actions"]:
        print(r["task"], r["scope"], "found", r["found"], "of", r["before"],
              "missed", r["missed"], "after flipping", r["after_flip"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare with saved counts without writing")
    parser.add_argument("--verify-local", action="store_true", help="Rebuild using original local archives")
    args = parser.parse_args()
    main(args.check, args.verify_local)
