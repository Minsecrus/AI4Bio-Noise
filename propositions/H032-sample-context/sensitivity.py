"""Post hoc: exact expected loss with reassigned context and setting 18 axis check."""
import argparse
import hashlib
import json
from pathlib import Path
import runpy
from statistics import mean
import urllib.request
import numpy as np

HERE = Path(__file__).resolve().parent
a = runpy.run_path(str(HERE / "analyze.py"))
h, src = a["h"], a["src"]
QUERY = """query($ids: [String!]!) {entries(entry_ids: $ids) {
    rcsb_id symmetry {space_group_name_H_M Int_Tables_number}
}}"""


def axis_source(eligible, fetch, verify, check):
    file = HERE / "data/axis18.csv"
    if not verify and not fetch:
        return h["read"](file)
    cache = src["RAW"] / "H032/axis18.json"
    if fetch and not cache.exists():
        req = urllib.request.Request(src["URL"], json.dumps({"query": QUERY, "variables": {"ids": eligible}}).encode(),
                                     headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=60) as res:
            raw = res.read()
        if not json.loads(raw).get("data", {}).get("entries"):
            raise ValueError(raw[:240])
        cache.write_bytes(raw)
    raw = cache.read_bytes()
    entries = json.loads(raw)["data"]["entries"]
    if sorted(r["rcsb_id"] for r in entries) != eligible:
        raise ValueError("axis coverage")
    digest = hashlib.sha256(raw).hexdigest()
    out = []
    for r in sorted(entries, key=lambda x: x["rcsb_id"]):
        if int(r["symmetry"]["Int_Tables_number"]) != 18:
            raise ValueError(r)
        out.append(dict(pdb=r["rcsb_id"], axes=r["symmetry"]["space_group_name_H_M"], sha256=digest))
    h["save"](file, out, check)
    return out


def canonical(r, axes):
    if r["lattice"][0] != "18":
        return r
    key = axes[r["pdb"]]
    order = {"P 21 21 2": (0,1,2), "P 2 21 21": (1,2,0), "P 21 2 21": (2,0,1)}[key]
    cell = r["lattice"]
    return r | {"lattice": ("18", *(cell[base+i] for base in [1,4] for i in order))}


def reassigned(old, new):
    # Keep every target's S and G. Average over donors from this protein using paper weights.
    n = len(old)
    v = a["similarity"](old+new)["vote"]
    x = np.array(h["weights"](old))
    w = np.array(h["normalize"](h["weights"](new)))
    y = np.eye(4)[[h["STATES"].index(r["state"]) for r in old]]
    outcomes = np.eye(4)[[h["STATES"].index(r["state"]) for r in new]]
    def contribution(f):
        return (v[f][n:, :n] * x) @ y
    core = 2*(x @ y)/x.sum() + contribution("s") + contribution("g")
    for model, add in [("P","p"), ("M","pml")]:
        pred = core[:, None, :] + sum(contribution(f) for f in add)[None, :, :]
        pred /= pred.sum(axis=2, keepdims=True)
        losses = np.sum((pred - outcomes[:, None, :])**2, axis=2)
        aligned = float(w @ np.diag(losses))
        shuffled = float(w @ losses @ w)
        yield dict(model=model, aligned=aligned, independent=shuffled, gain=shuffled-aligned)


def main():
    parser = argparse.ArgumentParser()
    for flag in ("fetch", "verify-local", "check"):
        parser.add_argument("--"+flag, action="store_true")
    args = parser.parse_args()
    old, new = a["join"]()
    ids = sorted(r["pdb"] for group in [old, new] for rows in group.values() for r in rows if r["lattice"][0] == "18")
    axes = {r["pdb"]: r["axes"] for r in axis_source(ids, args.fetch, args.verify_local, args.check)}
    if sorted(axes) != ids:
        raise ValueError("axis coverage")
    clusters = {r["protein"]:r["cluster"] for r in h["read"](src["H28"] / "results/proteins.csv")}
    context, clean = [], []
    primary = {(r["protein"],r["model"]):float(r["brier"]) for r in h["read"](HERE / "results/proteins.csv")
               if r["split"] == "time" and r["method"] == "vote"}
    for k, rows in new.items():
        for item in reassigned(old[k], rows):
            if abs(primary[k,item["model"]] - item["aligned"]) > 1e-7:
                raise ValueError(k)
            context.append(dict(protein=k, gene=rows[0]["gene"], cluster=clusters[k], **item))
        clean.extend(a["predict"]([canonical(r, axes) for r in old[k]], [canonical(r, axes) for r in rows]))
    groups, scores = [], []
    for model in ("P","M"):
        for scope in ["all","omit_largest","omit_CDK2"]:
            rs = [r for r in context if r["model"] == model and not
                  (scope=="omit_largest" and r["cluster"]=="O14965" or scope=="omit_CDK2" and r["gene"]=="CDK2")]
            groups.append(dict(model=model, scope=scope, proteins=len(rs),
                               **{key:mean(r[key] for r in rs) for key in ("aligned","independent","gain")},
                               better=sum(r["gain"] > 1e-10 for r in rs), worse=sum(r["gain"] < -1e-10 for r in rs)))
    for split in a["SPLITS"]:
        for method in a["METHODS"]:
            rs = [r for r in clean if r["split"] == split and r["method"] == method]
            ss = list(a["summarize"](rs, clusters))
            for model in a["MODELS"]:
                scores.append(dict(split=split, method=method, **a["average"](ss, rs, model)))
    for name, data in [("reassignment",context), ("control",groups), ("axis18",scores)]:
        h["save"](HERE / ("results/"+name+".csv"), h["decimal_rows"](data), args.check)
    for r in groups:
        print(r)


if __name__ == "__main__":
    main()
