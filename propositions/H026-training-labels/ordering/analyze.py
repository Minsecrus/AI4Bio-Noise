"""Check class-wise score correspondence and recompute majority votes without refitting."""
import argparse
import csv
import hashlib
import io
import json
import math
from collections import Counter
from itertools import product
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2] / "data/raw/tier1_fulltext/H026"
URL = "https://raw.githubusercontent.com/chr2117216003/M6APred-EL/e28ab43983a57df921a039961fe7ebe43f58064b/"
BOOK = "EL_machine_learning_before_december_code_GAC_RFH_cross_validation.ipynb.txt"
N = 1307
FILES = dict(ps="PSNP", pc="PCP_predict", rf="GAC_RFH_independent_test__",
             pc_ref="PCP_idepe_self", rf_ref="GAC_RFH__idepe_self", vote="PCP_RFHC-GAC_vote_psnp")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name):
    with (HERE / name).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def output(file, rows, check):
    dest = HERE / file
    stream = io.StringIO(newline="")
    w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    if check:
        require(dest.read_text(encoding="utf8") == stream.getvalue(), dest)
    else:
        dest.write_text(stream.getvalue(), encoding="utf8", newline="")


def verified(file, digest, url, fetch):
    if not file.exists() and fetch:
        with urlopen(url, timeout=45) as response:
            data = response.read()
        require(hashlib.sha256(data).hexdigest() == digest, url)
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_bytes(data)
    data = file.read_bytes()
    require(hashlib.sha256(data).hexdigest() == digest, file)
    return data


def published(fetch):
    source, = [r for r in read("../data/sources.csv") if r["file"]=="H026/neg/EL_PMC6082921.1.xml"]
    paper = ET.fromstring(verified(ROOT/"neg"/"EL_PMC6082921.1.xml", source["sha256"], source["url"], fetch))
    rows = []
    for number in (3,4):
        block, = [t for t in paper.iter("table-wrap") if t.findtext("label")==f"Table {number}"]
        for tr in block.findall(".//tbody/tr"):
            cells = ["".join(td.itertext()) for td in tr]
            rows.append(dict(zip(("table","method","accuracy","sensitivity","specificity","mcc"),
                                 [number,*cells],strict=True)))
    require(len(rows)==9, "article tables")
    return rows


def raw(fetch):
    import numpy as np
    hashes = {r["path"]: r["sha256"] for r in read("../lineage/tables.csv")}
    meta, = [r for r in read("../lineage/sources.csv") if r["file"] == BOOK]
    code = json.loads(verified(ROOT/"lineage"/BOOK, meta["sha256"], meta["url"], fetch))["cells"][0]
    text = "".join(code["source"])
    require(all(x in text for x in ["positive_seq=shuffle(positive_seq,random_state=0)",
                    "negative_seq=shuffle(negative_seq,random_state=0)",
                    "KFold(n_splits=division_num,shuffle=False)", "GAC_RFH_independent_predict.csv"])
            and any(o.get("ename") == "KeyboardInterrupt" for o in code["outputs"]), BOOK)
    sheets = {}
    for key, stem in FILES.items():
        name = "code_used_for_experiments/" + stem + ".csv"
        data = verified(ROOT/"neg"/("EL_"+stem+".csv"), hashes[name], URL + name, fetch)
        a = np.loadtxt(io.BytesIO(data), delimiter=",")
        blocks = [N] if key.endswith("_ref") or key=="vote" else [131]*7+[130]*3
        pattern = [k for size in blocks for k in (1,0) for _ in range(size)]
        require(a.shape == (2*N,3) and list(a[:,0]) == pattern and
                np.isin(a[:,1],[0,1]).all() and ((a[:,2]>=0)&(a[:,2]<=1)).all(), name)
        sheets[key] = a

    moments, counts = [], []
    for label in (1,0):
        tables = {k: a[a[:,0] == label] for k,a in sheets.items()}
        order = np.random.RandomState(0).permutation(N)
        inverse = order.argsort()
        base = np.arange(N)
        for test, ref in [("rf","rf_ref"), ("rf","ps"), ("pc","pc_ref"), ("pc","ps"),
                          ("ps","rf_ref"), ("ps","pc_ref")]:
            for mode, perm in [("file",base), ("inverse",inverse), ("forward",order)]:
                x = tables[test][perm,2]
                y = tables[ref][:,2]
                u, v = x - x.mean(), y - y.mean()
                moments.append(dict(label=label, test=test, ref=ref, order=mode, n=N,
                                    sxx=f"{u@u:.10f}", syy=f"{v@v:.10f}", sxy=f"{u@v:.10f}"))
        for mode, perm in [("file",base), ("rf_inverse",inverse)]:
            calls = np.column_stack([tables["ps"][:,1],tables["rf"][perm,1],tables["pc"][:,1]])
            if mode == "file":
                require(np.array_equal(calls.sum(1)>=2, tables["vote"][:,1]), "majority vote")
                mean = sum(tables[t][:,2] for t in ("ps","rf","pc"))/3
                require(np.max(abs(mean - tables["vote"][:,2])) < 1e-11, "mean score")
            cells = Counter(map(tuple, (calls == label).astype(int)))
            for a,b,c in product([0,1],repeat=3):
                counts.append(dict(label=label,order=mode,ps_ok=a,rf_ok=b,pc_ok=c,n=cells[a,b,c]))
    return moments, counts


def bounds(n, both, split, third):
    """First two both correct, or disagree. Only mismatches depend on the last vote."""
    return (both+max(0,split+third-n), both+split*third/n, both+min(split,third))


def summarize(counts):
    result = []
    for mode in ("file","rf_inverse"):
        for k in (1,0):
            cells = {(int(r["ps_ok"]),int(r["rf_ok"]),int(r["pc_ok"])):int(r["n"])
                     for r in counts if int(r["label"])==k and r["order"]==mode}
            require(len(cells)==8 and sum(cells.values())==N and min(cells.values())>=0, (k,mode))
            def number(rule):
                return sum(x for abc,x in cells.items() if rule(*abc))
            p = number(lambda a,b,c:a)
            r = number(lambda a,b,c:b)
            c = number(lambda a,b,c:c)
            both = number(lambda a,b,c:a and b)
            diff = number(lambda a,b,c:a!=b)
            actual = number(lambda a,b,c:a+b+c>=2)
            lo,mid,hi = bounds(N,both,diff,c)
            unrelated = (p*r + p*c + r*c)/N - 2*p*r*c/(N*N)
            require(lo<=actual<=hi, (k, mode))
            result.append(dict(order=mode,label=k,n=N,ps=p,rf=r,pc=c,both=both,split=diff,
                               majority=actual,pc_min=lo,pc_expected=f"{mid:.6f}",pc_max=hi,
                               independent_expected=f"{unrelated:.6f}"))
        a,b = result[-2:]
        total = {key:float(a[key])+float(b[key]) for key in list(a)[2:]}
        result.append(dict(order=mode,label="all",**{key:(f"{v:.6f}" if "expected" in key else int(v))
                                                    for key,v in total.items()}))
    return result


def main():
    p = argparse.ArgumentParser()
    for name in ("check", "verify-local", "fetch"):
        p.add_argument("--"+name, action="store_true")
    args = p.parse_args()
    if args.verify_local or args.fetch:
        m, c = raw(args.fetch)
        paper = published(args.fetch)
        output("reported.csv", paper, args.check)
        output("moments.csv", m, args.check)
        output("cells.csv", c, args.check)
    else:
        m, c = read("moments.csv"), read("cells.csv")
        paper = read("reported.csv")
    corr = []
    for r in m:
        rho = float(r["sxy"])/math.sqrt(float(r["sxx"])*float(r["syy"]))
        require(int(r["n"])==N and abs(rho)<=1, "moments")
        corr.append({**{k:r[k] for k in ("label","test","ref","order")}, "pearson":f"{rho:.6f}"})
    require(len(corr)==36 and len(c)==32, "inputs")
    results = summarize(c)
    scores = {r["method"]:float(r["accuracy"]) for r in paper if int(r["table"]) == 4}
    own = scores.pop("M6APred-EL (this study)")
    best = max(scores, key=scores.get)
    require(round(100*results[2]["majority"]/(2*N),2)==own, "table 4")
    require(best=="RAM_NPPS" and 100*results[5]["pc_max"]/(2*N) < scores[best] < own, best)
    output("correlation.csv",corr,args.check)
    output("votes.csv",results,args.check)
    for r in results:
        if r["label"]=="all":
            print(r["order"],r["majority"],"/",r["n"])


if __name__ == "__main__":
    main()
