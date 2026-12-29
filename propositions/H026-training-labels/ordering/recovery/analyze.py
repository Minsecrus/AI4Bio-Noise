"""Recover score combinations without row indices, then check them against the archive."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
import io
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import runpy
from statistics import correlation

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parent / "analyze.py"))
require, read, output, N = (BASE[x] for x in ("require", "read", "output", "N"))
METHODS = ("pc", "ps", "rf", "vote")
TOLERANCES = ("1e-11", "1e-10")


def sources(fetch):
    meta = {Path(r["file"]).name: r for r in read("recovery/sources.csv")}
    for r in read("../lineage/tables.csv"):
        if r["path"].startswith("code_used_for_experiments/"):
            name = "EL_" + Path(r["path"]).name
            meta[name] = dict(file="H026/neg/"+name, url=BASE["URL"]+r["path"], sha256=r["sha256"])
    def get(filename):
        r = meta[filename]
        return BASE["verified"](BASE["ROOT"].parent / r["file"], r["sha256"], r["url"], fetch)
    tables, calls = {}, {}
    for key in (*METHODS, "rf_ref"):
        data = get("EL_" + BASE["FILES"][key] + ".csv")
        rows = [tuple(map(Decimal, row)) for row in csv.reader(io.StringIO(data.decode("ascii")))]
        blocks = [N] if key in ("vote","rf_ref") else [131]*7 + [130]*3
        require([y for y, _, _ in rows] == [y for n in blocks for y in (1, 0) for _ in range(n)]
                and all(b in (0, 1) and 0 <= s <= 1 and s.as_tuple().exponent >= -23
                        for _, b, s in rows), key)
        tables[key] = {label: [s for y, _, s in rows if y == label] for label in (1, 0)}
        calls[key] = {label: [int(b) for y, b, _ in rows if y == label] for label in (1, 0)}
    return tables, calls, get("PMC6082921.1.pdf")


def candidates(columns, means, tolerance):
    """Find all distinct score triples. Use integers to shortlist and Decimal to decide."""
    import numpy as np
    # Each term is floored. For a+b+c-3m the resulting integer error is at most 3.
    scale = 10**17
    a, b, c = [sorted(set(col)) for col in columns]
    def scaled(values):
        return np.array([int(x*scale) for x in values], dtype=np.int64)
    pairs = np.add.outer(scaled(b), scaled(c)).ravel()
    order = np.argsort(pairs)
    pairs = pairs[order]
    target = 3*scaled(means)[:, None] - scaled(a)
    radius = int(3*tolerance*scale) + 4
    start = pairs.searchsorted(target-radius)
    end = pairs.searchsorted(target+radius, side="right")
    possible = [[] for _ in means]
    for i, j in zip(*np.nonzero(start != end)):
        for k in order[start[i,j]:end[i,j]]:
            triple = (a[j], b[k // len(c)], c[k % len(c)])
            if abs(sum(triple)-3*means[i]) <= 3*tolerance:
                possible[i].append(triple)
    return possible


def forced(columns, choices):
    """Only apply logically forced choices. Never use original row order to break ties."""
    remaining = [Counter(column) for column in columns]
    pending = dict(enumerate(choices))
    result, trace = {}, []
    while pending:
        require(all(pending.values()), "no feasible triple")
        singles = [i for i, options in pending.items() if len(options) == 1]
        if not singles:
            break
        trace.append(len(singles))
        for i in singles:
            result[i], = pending.pop(i)
            for counts, value in zip(remaining, result[i], strict=True):
                counts[value] -= 1
                require(counts[value] >= 0, "score reused beyond its multiplicity")
        pending = {i: [x for x in opts if all(c[v] for c, v in zip(remaining, x, strict=True))]
                   for i, opts in pending.items()}
    return result, trace


def resolve_calls(label, recovered, bags, majority):
    """Each observed triple has at most one repeated score. Use the other two votes."""
    groups = defaultdict(list)
    for triple, vote in zip(recovered, majority, strict=True):
        repeated = [k for k,s in enumerate(triple) if len(bags[k][s]) > 1]
        require(len(repeated) <= 1, "ties in multiple columns require joint matching")
        fixed = [bags[k][s][0] for k,s in enumerate(triple) if k not in repeated]
        if not repeated:
            require(int(sum(fixed)>=2) == vote, "incompatible majority")
            continue
        k, = repeated
        if fixed[0] == fixed[1]:
            require(vote == fixed[0], "impossible majority")
            groups[k,triple[k]].append(None)
        else:
            groups[k,triple[k]].append(vote)
    rows = []
    for (k,s), votes in sorted(groups.items()):
        free = votes.count(None)
        ones = sum(bags[k][s]) - votes.count(1)
        require(len(bags[k][s]) == len(votes) and 0 <= ones <= free, "call multiplicity")
        rows.append(dict(label=label, table=("ps","rf","pc")[k], half=int(s == Decimal(".5")),
                         tied=len(votes), split=len(votes)-free, agree=free, remaining_ones=ones,
                         possibilities=comb(free,ones)))
    return rows


def compatible_votes(label, scores, calls, inverse):
    """Hold archived score positions fixed. Redistribute only tied calls compatible with majority."""
    ps, rf, pc, majority = (calls[k][label] for k in ("ps","rf","pc","vote"))
    require(all((a+b+c>=2)==v for a,b,c,v in zip(ps,rf,pc,majority,strict=True)), "vote table")

    def alternatives(column, observed, other, third):
        # Where the other two disagree, the published majority already fixes this vote.
        groups = defaultdict(list)
        for i, score in enumerate(column):
            if other[i] == third[i]:
                groups[score].append(i)
        movable = [g for g in groups.values() if len({observed[i] for i in g})>1]
        for ones in product(*(combinations(g,sum(observed[i] for i in g)) for g in movable)):
            variant = observed.copy()
            for g, selected in zip(movable, ones):
                for i in g:
                    variant[i] = int(i in selected)
            yield variant

    # PCP choices do not alter the two-vote ceiling. Each row has at most one tied score.
    hist = Counter(sum(a[i]!=label and b[j]!=label for i,j in enumerate(inverse))
                   for a,b in product(alternatives(scores[0],ps,rf,pc),
                                      alternatives(scores[1],rf,ps,pc)))
    return [dict(label=label, both_wrong=k, assignments=hist[k], ceiling=len(majority)-k)
            for k in sorted(hist)]


def recover(tables, calls):
    import numpy as np
    inverse = np.random.RandomState(0).permutation(N).argsort()
    rows, ties, blocks, sensitivity = [], [], [], []
    for label in (1, 0):
        # Freeze the available values in sorted order. The class and the method are known.
        original = [tables[k][label] for k in ("ps", "rf", "pc")]
        cols = [sorted(col) for col in original]
        means = tables["vote"][label]
        counts = [Counter(col) for col in cols]
        for tol in TOLERANCES:
            opts = candidates(cols, means, Decimal(tol))
            result, trace = forced(cols, opts)
            require(len(result) == len(means) == N, "underdetermined")
            recovered = [result[i] for i in range(N)]
            require([Counter(c) for c in zip(*recovered)] == counts, "incomplete matching")
            if tol == TOLERANCES[0]:
                bags = [defaultdict(list) for col in cols]
                for bag, col, key in zip(bags, original, ("ps","rf","pc")):
                    for score, vote in zip(col,calls[key][label],strict=True):
                        bag[score].append(vote)
                ties.extend(resolve_calls(label, recovered, bags, calls["vote"][label]))
            # Only here compare to archived order and to the independent candidate permutation.
            same = sum(a == b for a,b in zip(recovered, zip(*original)))
            require(same == N, "unexpected archived order")
            pairs = Counter((a,b) for a,b,_ in recovered)
            other = Counter((a,original[1][j]) for a,j in zip(original[0],inverse))
            def unique(k):
                return sum(all(counts[j][t[j]] == 1 for j in range(k)) for t in recovered)
            rows.append(dict(label=label, tolerance=tol, n=N, rounds=" ".join(map(str, trace)),
                             same_as_file=same, unique_ps_rf=unique(2), unique_three=unique(3),
                             shared_pairs=sum((pairs & other).values())))
        sensitivity.extend(compatible_votes(label,original,calls,inverse))
        # Check the candidate in each original RF score block, before assigning any fold IDs.
        ref = tables["rf_ref"][label]
        pi = inverse.argsort()
        for fold, indices in enumerate(np.array_split(np.arange(N),10),1):
            x = [float(original[1][i]) for i in indices]
            def corr(order):
                return f"{correlation(x,[float(ref[i]) for i in order]):.6f}"
            blocks.append(dict(label=label, block=fold, n=len(indices), file=corr(indices),
                               candidate=corr(pi[indices])))
    return rows, ties, blocks, sensitivity


def roc(positive, negative):
    """Cumulative (false positives, true positives), taking all ties as one step."""
    pos, neg = Counter(positive), Counter(negative)
    x = y = 0
    points = [(0, 0)]
    for score in sorted(pos.keys() | neg.keys(), reverse=True):
        x += neg[score]
        y += pos[score]
        points.append((x, y))
    return points


def corners(points):
    """Remove only redundant collinear points on a monotone path."""
    reduced = []
    for x,y in points:
        if reduced:
            require(x >= reduced[-1][0] and y >= reduced[-1][1], "nonmonotone ROC")
            if (x,y) == reduced[-1]:
                continue
        if len(reduced) >= 2:
            (a,b),(c,d) = reduced[-2:]
            if (x-c)*(d-b) == (y-d)*(c-a):
                reduced.pop()
        reduced.append((x,y))
    return reduced


def area2(points):
    return sum((x2-x1)*(y1+y2) for (x1,y1),(x2,y2) in zip(points,points[1:]))


def curves(tables, pdf):
    import pymupdf
    with pymupdf.open(stream=pdf, filetype="pdf") as doc:
        page = doc[3]
        require("Figure 2." in " ".join(page.get_text().split()), "journal page 638")
        paths = [p for p in page.get_drawings() if p["rect"].x1 < 305 and p["rect"].y1 < 250]
    # Figure 2A only. Read the two long horizontal frame lines, not the plotted extrema.
    frame = [p["rect"] for p in paths if p["color"] == (0,0,0) and p["rect"].width > 170
             and p["rect"].height < 0.01]
    top, bottom = sorted(frame, key=lambda r: r.y0)
    traces = [p for p in paths if len(p["items"]) > 500 and p["color"]]
    # Legend order is green, yellow, blue, salmon. The order of paths alone is insufficient.
    # MuPDF can report either converted RGB or the original ICC components.
    colors = [((0,.61,.33),(0,.545,.271)), ((1,.81,0),(.933,.788,0)),
              ((.02,.48,.62),(.212,.392,.545)), ((1,.56,.43),(.933,.510,.384))]
    result = []
    for key, alternatives in zip(METHODS, colors):
        path, = [p for p in traces if any(max(abs(x-y) for x,y in zip(p["color"],color)) < .03
                                         for color in alternatives)]
        lines = path["items"]
        require(all(s[0]=="l" for s in lines) and all(a[2]==b[1] for a,b in zip(lines,lines[1:])), key)
        raw = [lines[0][1]] + [s[2] for s in lines]
        coords = [(N*(p.x-bottom.x0)/bottom.width, N*(bottom.y0-p.y)/(bottom.y0-top.y0))
                  for p in raw]
        require(max(abs(x-round(x)) for pair in coords for x in pair) < .02, "off count grid")
        points = [(round(x),round(y)) for x,y in coords]
        truth = roc(tables[key][1],tables[key][0])
        require(points[0] == (0,1) and points[-1] == (N,N), key)
        path = corners([(0,0)] + points)
        require(path == corners(truth), "different ROC path " + key)
        available = set(truth)
        result.append(dict(table=key, vertices=len(points), matched=sum(p in available for p in points),
                           corners=len(path), thresholds=len(truth)-1, twice_area=area2(path),
                           auroc=f"{area2(path)/(2*N*N):.10f}"))
    return result


def summarize(matches, profiles, ties, blocks, sensitivity):
    require([r["table"] for r in profiles] == list(METHODS), "ROC panels")
    for r in profiles:
        require(int(r["vertices"]) == int(r["matched"]) and
                f"{int(r['twice_area'])/(2*N*N):.10f}" == r["auroc"], r)
    require(len(matches)==4, "comparisons")
    require(len(blocks)==20 and all([int(r["n"]) for r in blocks if int(r["label"])==y]
            == [131]*7+[130]*3 for y in (1,0)), "RF blocks")
    for r in ties:
        require(int(r["split"])+int(r["agree"]) == int(r["tied"]) and
                comb(int(r["agree"]),int(r["remaining_ones"])) == int(r["possibilities"]), r)
    ambiguous = sum(int(r["agree"]) for r in ties if int(r["possibilities"])>1)
    ways = prod(int(r["possibilities"]) for r in ties)
    max_hits = min_hits = 0
    for label in (1,0):
        variants = [r for r in sensitivity if int(r["label"])==label]
        expected = prod(int(r["possibilities"]) for r in ties
                        if int(r["label"])==label and r["table"]!="pc")
        require(sum(int(r["assignments"]) for r in variants)==expected and
                all(int(r["ceiling"])+int(r["both_wrong"])==N for r in variants), label)
        min_hits += min(int(r["ceiling"]) for r in variants)
        max_hits += max(int(r["ceiling"]) for r in variants)
    published, = [int(r["majority"]) for r in read("votes.csv")
                  if r["order"]=="file" and r["label"]=="all"]
    summary = []
    for tol in TOLERANCES:
        group = [r for r in matches if r["tolerance"]==tol]
        require([int(r["label"]) for r in group] == [1,0], "classes")
        rounds = [list(map(int,r["rounds"].split())) for r in group]
        for r, trace in zip(group,rounds):
            require(sum(trace)==int(r["same_as_file"])==int(r["n"])==N and min(trace)>0 and
                    0<=int(r["unique_three"])<=int(r["unique_ps_rf"])<=N, r)
        def total(k):
            return sum(int(r[k]) for r in group)
        require(sum(int(r["tied"]) for r in ties) == 2*N-total("unique_three"), "tie count")
        summary.append(dict(tolerance=tol, initial=sum(t[0] for t in rounds),
                            forced=sum(map(sum,rounds)), unique_three=total("unique_three"),
                            tied_rows=2*N-total("unique_three"), unique_ps_rf=total("unique_ps_rf"),
                            unique_calls=2*N-ambiguous, call_assignments=ways,
                            gap_min=published-max_hits, gap_max=published-min_hits,
                            shared_pairs=total("shared_pairs"), changed_pairs=2*N-total("shared_pairs"),
                            vertices=sum(int(r["matched"]) for r in profiles),
                            min_candidate=min((r["candidate"] for r in blocks), key=float),
                            max_candidate=max((r["candidate"] for r in blocks), key=float)))
    return summary


def main():
    parser = argparse.ArgumentParser()
    for name in ("check","verify-local","fetch"):
        parser.add_argument("--"+name, action="store_true")
    args = parser.parse_args()
    if args.verify_local or args.fetch:
        tables, calls, pdf = sources(args.fetch)
        profiles = curves(tables, pdf)
        matches, ties, blocks, sensitivity = recover(tables, calls)
        output("recovery/curves.csv", profiles, args.check)
        output("recovery/pairings.csv", matches, args.check)
        output("recovery/ties.csv", ties, args.check)
        output("recovery/blocks.csv", blocks, args.check)
        output("recovery/sensitivity.csv", sensitivity, args.check)
    else:
        profiles, matches = read("recovery/curves.csv"), read("recovery/pairings.csv")
        ties, blocks = read("recovery/ties.csv"), read("recovery/blocks.csv")
        sensitivity = read("recovery/sensitivity.csv")
    rows = summarize(matches, profiles, ties, blocks, sensitivity)
    output("recovery/summary.csv", rows, args.check)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
