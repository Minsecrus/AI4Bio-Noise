"""Verify publication snapshots and compare score ordering across two public directories."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import statistics
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2] / "data/raw/tier1_fulltext/H026/lineage"
HEAD = "e28ab43983a57df921a039961fe7ebe43f58064b"
EXP = "code_used_for_experiments/"
WEB = "source_code_used_for_webserver/"


def read(name):
    with (HERE / name).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def require(condition, name):
    if not condition:
        raise ValueError(name)


def blob(path):
    return subprocess.check_output(["git","--git-dir="+str(ROOT/"archive.git"),
                                    "cat-file","blob",HEAD+":"+path])


def verify():
    trees = {}
    for r in read("sources.csv"):
        name = r["file"]
        data = (ROOT/name).read_bytes()
        require(hashlib.sha256(data).hexdigest()==r["sha256"], name)
        if name.startswith("EL_tree_"):
            tree = json.loads(data)
            require(not tree["truncated"], name)
            trees[name[8:-5]] = {x["path"]:x["sha"] for x in tree["tree"] if x["type"]=="blob"}
    ref = trees["M6APred-EL"]
    for r in read("matches.csv"):
        require(ref[r["original"]]==trees[r["repository"]][r["other_path"]]==r["git_blob"], r)
    require(ref[EXP+"m6a_data.txt"]==ref[WEB+"m6a_data.txt"] and WEB+"in.txt" not in ref,"input")
    require(b'"in.txt"' in blob(WEB+"fetch_PSNP_feature.py"), "input filename")
    require(b"PSNP_predict.csv" in blob(WEB+"load_PSNP_classifier.py"), "output filename")
    files = read("tables.csv")
    require({r["path"] for r in files}=={k for k in ref if k.endswith(".csv")}, "CSV coverage")
    scores = {}
    for r in files:
        name = r["path"]
        data = blob(name)
        require(hashlib.sha256(data).hexdigest()==r["sha256"], name)
        rows = list(csv.reader(io.StringIO(data.decode("utf8"))))
        require(len(rows)==int(r["rows"]) and {len(x) for x in rows}=={int(r["columns"])}, name)
        if len(rows[0])==3:
            labels = [float(x[0]) for x in rows]
            require(sum(a!=b for a,b in zip(labels,labels[1:]))==int(r["label_changes"]), name)
            for k in [1,0]:
                values = [float(s) for a,b,s in rows if float(a)==k]
                require(len(values)==1307,name)
                scores[name,k] = values
    return scores


def compare(scores):
    rows = []
    for member, test, ref in [("PSNP","PSNP",None),("PCP","PCP_predict","PCP_idepe_self"),
                              ("RFHC_GAC","GAC_RFH_independent_test__","GAC_RFH__idepe_self")]:
        for k in [1,0]:
            web = scores[WEB+member+"_predict.csv",k]
            for name in (test,ref):
                if not name:
                    continue
                other = scores[EXP+name+".csv",k]
                rows.append(dict(web=member,experiment=name,label=k,n=len(web),
                                 pearson=f"{statistics.correlation(web,other):.8f}",
                                 same_float=sum(a==b for a,b in zip(web,other))))
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    args = p.parse_args()
    rows = compare(verify())
    dest = HERE / "web_order.csv"
    buf = io.StringIO(newline="")
    out = csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
    if args.check:
        require(dest.read_text(encoding="utf8")==buf.getvalue(), dest)
    else:
        dest.write_text(buf.getvalue(),encoding="utf8",newline="")
    print("Verified source hashes, public CSVs and cross-directory comparisons")


if __name__=="__main__":
    main()
