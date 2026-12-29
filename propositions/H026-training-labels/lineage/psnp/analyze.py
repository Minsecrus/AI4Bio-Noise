"""Audit archived score tables and printed counts without executing notebook code."""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
import hashlib
import io
from itertools import permutations, product
import json
from math import fsum, isclose, sqrt
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3] / "data/raw/tier1_fulltext/H026"
SIZES = (131,) * 7 + (130,) * 3
FIELDS = ("tp", "fn", "fp", "tn")
METRICS = ("accuracy", "sensitivity", "specificity", "mcc")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name):
    with (HERE / name).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def output(name, rows, check):
    stream = io.StringIO(newline="")
    w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    dest = HERE / name
    if check:
        require(dest.read_text(encoding="utf8") == stream.getvalue(), name)
    else:
        dest.write_text(stream.getvalue(), encoding="utf8", newline="")


def log(cell):
    text = "".join("".join(o["text"]) for o in cell["outputs"] if o.get("name") == "stdout")
    values = re.findall(r"^0\.\d+$", text, re.M)
    require(len(values) == len(SIZES), "number of printed folds")
    return values, text


def hits(value, n):
    count = round(float(value)*n)
    require(0 <= count <= n and f"{count/n:.12g}" == value, "printed accuracy")
    return count


def auc_pairs(positive, negative):
    ordered = sorted(negative)
    wins = ties = 0
    for x in positive:
        lo = bisect_left(ordered, x)
        wins += lo
        ties += bisect_right(ordered, x) - lo
    return wins, ties


def raw():
    data = {}
    for r in read("sources.csv"):
        b = (ROOT / r["file"]).read_bytes()
        require(hashlib.sha256(b).hexdigest() == r["sha256"], r["file"])
        data[r["file"]] = b
    other = json.loads(next(b for k, b in data.items() if k.startswith("lineage/")))["cells"]
    local = json.loads(data["neg/EL_PSNP.ipynb"])["cells"][0]
    code = "".join(other[0]["source"])
    anchors = ['ROC/m6a_data.txt"', 'interval=1', 'division_num=10', 'positive_seq=seq[:len(seq)/2]',
               'negative_seq=seq[len(seq)/2:]', 'KFold(n_splits=division_num,shuffle=False)',
               'kf.split(positive_seq)', 'positive_df.iloc[test_index,:]', 'negative_df.iloc[test_index,:]',
               'pd.concat([positive_y_train,negative_y_train],axis=0)', 'y_pred_prob_all.extend(y_pred_prob)',
               'y_pred_all.extend(y_pred)', 'Y_all.extend(Y_test)', 'all_y=[np.array(Y_all)',
               'independent_test_%d.csv', 'header=None,index=False', 'roc_auc = auc(fpr, tpr)']
    positions = [code.index(s) for s in anchors]
    require(positions == sorted(positions) and "shuffle(" not in code, "write order")
    require("independent_test_%d.csv" in "".join(other[2]["source"]), "other output template")
    writes = [line.strip() for line in local["source"] if "to_csv(" in line]
    require(writes and all(line.startswith("#") for line in writes)
            and any(o.get("ename") == "NameError" for o in local["outputs"]), "experiment log")
    first, text = log(other[0])
    second, _ = log(local)
    # Parse only the printed numeric summary following the first quoted field.
    summary, = (s for s in text.splitlines() if s.startswith("[[['svm"))
    acc = summary.split("', ")[1].removesuffix("]]]").split(", ")
    require(len(acc) == 16 and acc[-2:] == ["1307.0", "1307.0"], "summary layout")
    printed = dict(zip((*METRICS, "auc", *FIELDS), [acc[j] for j in (0, 3, 4, 8, 9, 10, 11, 12, 13)]))
    rows = [tuple(map(float, r)) for r in csv.reader(data["neg/EL_PSNP.csv"].decode().splitlines())]
    require(len(rows) == 2*sum(SIZES) and all(b in (0, 1) and 0 <= s <= 1 for a,b,s in rows), "CSV")
    inputs = data["neg/EL_m6a_data.txt"].decode("ascii").splitlines()
    require(inputs[::2] == [f">{k}{i}" for k in "PN" for i in range(1, sum(SIZES)+1)], "input IDs")
    negatives = inputs[1::2][sum(SIZES):]
    require(len(negatives) == sum(SIZES), "negative count")
    groups = defaultdict(list)
    blocks, folds = [], []
    start = 0
    for j, n in enumerate(SIZES):
        block = rows[2*start:2*(start+n)]
        require([r[0] for r in block] == [1]*n + [0]*n, j)
        cells = Counter((a,b) for a,b,s in block)
        counts = [cells[a,b] for a,b in ((1,1),(1,0),(0,1),(0,0))]
        folds.append(dict(fold=j+1, n=2*n, **dict(zip(FIELDS, counts)), correct=counts[0]+counts[3],
                          other_acc=first[j], other_hits=hits(first[j], 2*n),
                          experiment_acc=second[j], experiment_hits=hits(second[j], 2*n)))
        blocks.append([s for a,b,s in block[n:]])
        for i, key in enumerate(negatives[start:start+n]):
            groups[key].append((j, i))
        start += n
    anchors = []
    for group in groups.values():
        if len(group) == 1:
            continue
        (k, a), (j, b) = group
        require(j == k, "cross-fold duplicates")
        equal = [str(i+1) for i, x in enumerate(blocks) if SIZES[i] == SIZES[k] and x[a] == x[b]]
        anchors.append(dict(fold=k+1, negative_a=a+1, negative_b=b+1, same_score_in=" ".join(equal)))
    wins, ties = auc_pairs([s for a,b,s in rows if a], [s for a,b,s in rows if not a])
    return folds, anchors, [dict(**printed, wins=wins, ties=ties)]


def metrics(tp, fn, fp, tn):
    return ((tp+tn)/(tp+fn+fp+tn), tp/(tp+fn), tn/(tn+fp),
            (tp*tn-fp*fn)/sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn)))


def verify_summary(folds, printed):
    cells = []
    for j, (r, n) in enumerate(zip(folds, SIZES, strict=True), 1):
        tp, fn, fp, tn = [int(r[k]) for k in FIELDS]
        require(min(tp,fn,fp,tn) >= 0 and int(r["fold"]) == j and int(r["n"]) == 2*n and
                tp+fn == fp+tn == n and tp+tn == int(r["correct"]), r)
        for key in ("other", "experiment"):
            require(hits(r[key+"_acc"], 2*n) == int(r[key+"_hits"]), r)
        cells.append((tp,fn,fp,tn))
    require(tuple(map(sum, zip(*cells))) == tuple(float(printed[k]) for k in FIELDS), "pooled counts")
    mean = [fsum(col)/len(cells) for col in zip(*(metrics(*c) for c in cells))]
    paper, = (r for r in read("../../ordering/reported.csv") if r["method"] == "PS(1-mer)NP")
    for k, v in zip(METRICS, mean):
        require(isclose(v, float(printed[k]), rel_tol=0, abs_tol=1e-14), k)
        require((f"{v:.4f}" if k == "mcc" else f"{100*v:.2f}") == paper[k], k)
    pairs = sum(SIZES)**2
    wins, ties = int(printed["wins"]), int(printed["ties"])
    require(0 <= wins <= wins+ties <= pairs and
            abs((wins+ties/2)/pairs - float(printed["auc"])) < 1e-14, "pooled AUC")


def orderings(folds, anchors):
    observed = [int(r["correct"]) for r in folds]
    target = [int(r["other_hits"]) for r in folds]
    constraints = [(int(r["fold"])-1, set(map(int, r["same_score_in"].split()))) for r in anchors]
    valid = []
    tried = 0
    for left, right in product(permutations(range(7)), permutations(range(7,10))):
        order = left + right
        tried += 1
        if [observed[j] for j in order] == target:
            matched = sum(order[k]+1 in allowed for k, allowed in constraints)
            valid.append(dict(order=" ".join(str(i+1) for i in order), equal_pairs=matched,
                              retained=int(matched == len(anchors))))
    return tried, valid


def within_folds(records):
    bounds = []
    for j in range(1,11):
        group = [r for r in records if r["label"] == "0" and int(r["fold"]) == j]
        n = len(group)
        d = sum(int(r["call1"]) for r in group)
        h = sum(int(r["listed"]) for r in group)
        actual = sum(int(r["call1"])*int(r["listed"]) for r in group)
        bounds.append(dict(fold=j, n=n, called=d, listed=h, actual=actual,
                           minimum=max(0, h+d-n), maximum=min(d,h)))
    return bounds


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    p.add_argument("--verify-local", action="store_true")
    args = p.parse_args()
    paths = ("folds.csv", "duplicates.csv", "summary.csv")
    if args.verify_local:
        inputs = raw()
        for name, data in zip(paths, inputs):
            output(name, data, args.check)
    folds, anchors, (printed,) = map(read, paths)
    verify_summary(folds, printed)
    tried, valid = orderings(folds, anchors)
    output("orders.csv", valid, args.check)
    output("limits.csv", within_folds(read("../../data/records.csv")), args.check)
    for key in ("other_hits", "experiment_hits"):
        print(key, sum(r["correct"] == r[key] for r in folds), "of 10 folds")
    print("Orders tested, matching counts, also matching duplicates:", tried,
          len(valid), sum(r["retained"] for r in valid))


if __name__ == "__main__":
    main()
