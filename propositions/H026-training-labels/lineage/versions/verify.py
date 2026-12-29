"""Compare saved accuracies with public counts, optionally checking Git history."""
import argparse
import csv
import hashlib
import json
from decimal import Decimal
from pathlib import Path
import subprocess
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3] / "data/raw/tier1_fulltext/H026"
CACHE = ROOT / "versionscratch"
DOC_ONLY = "851648a9b612f4487a2c7c912f9b9a011c461162"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    with (HERE / path).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def git(repo, *args):
    return subprocess.check_output(["git", "-C", CACHE / (repo + ".git"), *args])


def check_counts(counts):
    totals = next(x for x in read("../../ordering/votes.csv")
                  if x["order"] == "file" and x["label"] == "all")
    names = {"PCP_predict.csv": "pc", "GAC_RFH_independent_test__.csv": "rf"}
    require(len(counts) == len({r["output_name"] for r in counts}) == 4, "output names")
    require({(r["source"], r["experiment"]) for r in counts} ==
            {(s, n) for s in ("notebook", "checkpoint") for n in names}, "coverage")
    for r in counts:
        key = names[r["experiment"]]
        require(r["n"] == totals["n"] and totals[key] == r["experiment_correct"], r)
        value = Decimal(r["correct"]) / Decimal(r["n"])
        require(f"{value:.12f}" == r["accuracy"], r)
        require(("original" in r["output_name"]) == (r["correct"] == totals[key]), r)


def check_history(rows, names):
    # Keep distinct path/blob pairs, including old versions, renames and checkpoints.
    for src in read("snapshots.csv"):
        require(hashlib.sha256((CACHE / src["file"]).read_bytes()).hexdigest() == src["sha256"], src)
    forks = json.loads((CACHE / "forkrefs.json").read_bytes())
    seen = set()
    for row in rows:
        repo = row["repository"]
        tips = [row["master"]] + ([row["chr_temp"]] if row["chr_temp"] else [])
        require(int(git(repo, "rev-list", "--count", *tips)) == int(row["commits"]), repo)
        raw = git(repo, "log", "--format=", "-z", "--raw", "--no-abbrev", "--no-renames",
                  "--root", "--diff-filter=AMT", "-m", *tips).split(b"\0")
        pairs = {(path, meta.split()[3]) for meta, path in zip(raw[::2], raw[1::2])}
        fingerprint = b"".join(k + b"\t" + p + b"\n" for p, k in sorted(pairs))
        require(hashlib.sha256(fingerprint).hexdigest() == row["paths_sha256"], repo)
        for ext, field in [(b".csv", "csv_blobs"), (b".ipynb", "notebooks"), (b".py", "python_blobs")]:
            require(len({k for p, k in pairs if p.lower().endswith(ext)}) == int(row[field]), field)
        require(not ({p.rsplit(b"/", 1)[-1].lower() for p, k in pairs} &
                     {n.lower().encode() for n in names}), "candidate CSV found")
        snapshot = json.loads((CACHE / (repo + "_forks.json")).read_bytes())
        ids = {r["full_name"] for r in snapshot}
        require(len(ids) == int(row["forks"]), repo)
        seen.update(ids)
        for name in ids:
            refs = dict(line.split()[::-1] for line in forks[name].splitlines())
            require(refs["refs/heads/master"] == row["master"], name)
            other = set(refs.values()) - set(tips)
            if name == "webbrain-one/Bioinfomatics":
                require(other == {DOC_ONLY}, name)
                require(git(repo, "rev-parse", DOC_ONLY + "^").decode().strip() == row["master"], name)
                require(git(repo, "diff", "--name-only", row["master"], DOC_ONLY).splitlines()
                        == [b"README.md"], name)
            else:
                require(not other, name)
    require(seen == forks.keys(), "fork coverage")


def check_mirror(local):
    rows = read("mirror.csv")
    sources = {r["key"]: r for r in rows}
    require(len(rows) == 5 and sources.keys() == {"review", "first", "citation", "data", "last"},
            "review and four captures")
    require(sources["first"]["sha256"] == sources["last"]["sha256"], "home page snapshots")
    for row in rows:
        if row["key"] != "review":
            stamp = row["archive_utc"]
            require(len(stamp) == 14 and f"/web/{stamp}id_/" in row["url"], row)
    if not local:
        return
    contents = {}
    for key, row in sources.items():
        b = (ROOT / row["file"]).read_bytes()
        require(hashlib.sha256(b).hexdigest() == row["sha256"], row)
        contents[key] = b
    review = ET.fromstring(contents["review"])
    table, = [t for t in review.iter("table-wrap") if t.findtext("label") == "Table 2"]
    tr, = [r for r in table.iter("tr") if r.find("td/xref[@rid='b0265']") is not None]
    cells = ["".join(td.itertext()) for td in tr]
    require(cells[0] == "M6Apred- EL [53]" and cells[5] == "2614" and cells[9] == "80.83%"
            and cells[-1] == "http://lin-group.cn/server/m6Apred"
            and all(sources[k]["url"].endswith(cells[-1]) for k in ("first", "last")), cells)
    for rid, doi in [("b0265", "10.1016/j.omtn.2018.07.004"), ("b0245", "10.1038/srep13859")]:
        require(review.findtext(f".//ref[@id='{rid}']//pub-id[@pub-id-type='doi']") == doi, rid)
    for key, name in (("citation", "m6A/Citation.htm"), ("data", "m6A/data.htm")):
        require(f'href="{name}"'.encode() in contents["first"]
                and sources[key]["url"].endswith("/server/" + name), name)
    require(b"Wei Chen" in contents["citation"] and b"Scientific Reports, 5:13859" in contents["citation"],
            "citation page")
    require(all(s in contents["data"] for s in (b"832 methylated", b"832 unmethylated",
                                               b"positive-to-negative ratio of 1:10")), "data page")


def verify(counts):
    data = {}
    for src in read("sources.csv"):
        b = git(src["repository"], "cat-file", "blob", src["commit"] + ":" + src["path"])
        require(hashlib.sha256(b).hexdigest() == src["sha256"], src)
        data[src["key"]] = b
    for key in ("notebook", "checkpoint"):
        cell, = json.loads(data[key])["cells"]
        code = "".join(cell["source"])
        require(all(s in code for s in ("december_data',1307)", "data=data[:,1]",
                                         "ACC=accuracy_score(Y,X[:,i])", "positive_.extend(negative_)")), key)
        output, = cell["outputs"]
        lines = "".join(output["text"]).splitlines()
        n = len(lines) // 2
        require(lines[n] == str(n) and output["name"] == "stdout", key)
        acc = dict(zip(lines[:n], lines[n+1:], strict=True))
        for row in counts:
            if row["source"] == key:
                require(acc[row["output_name"]] == row["accuracy"], row)
    require(data["gac_checkpoint"] == git("machine_learning", "cat-file", "blob",
            "45e16ca9397ee2f44351f89ce9b1b3e42920c602:before_december_code/GAC_RFH_cross_validation.ipynb"),
            "GAC notebook and checkpoint")
    require(b"shuffle=False" in data["deleted"] and b'_predict.csv",header=None,index=False'
            in data["deleted"], "deleted PSNP")
    hashes = {r["path"]: r["sha256"] for r in read("../tables.csv")}
    for name in {r["experiment"] for r in counts}:
        b = (ROOT / "neg" / ("EL_" + name)).read_bytes()
        require(hashlib.sha256(b).hexdigest() == hashes["code_used_for_experiments/" + name], name)
        rows = list(csv.reader(b.decode().splitlines()))
        correct = sum(float(x) == float(y) for x, y, _ in rows)
        require(len(rows) == 2614 and {str(correct)} ==
                {r["experiment_correct"] for r in counts if r["experiment"] == name}, name)
    names = {"PSNP.csv", "GAC_RFH_independent_predict.csv", "PCP_independent_predict.csv"}
    names.update(r[k] for r in counts for k in ("output_name", "experiment"))
    check_history(read("history.csv"), names)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", required=True)
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    counts = read("counts.csv")
    check_counts(counts)
    check_mirror(args.verify_local)
    if args.verify_local:
        verify(counts)
    print("4 saved accuracies and mirror index checked" +
          (", verified local Git, forks, review and 4 web captures" if args.verify_local else ""))


if __name__ == "__main__":
    main()
