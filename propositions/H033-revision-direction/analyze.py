"""Compare positions across frozen PDB revisions. No structural models are modified."""
from pathlib import Path
import argparse
import csv
import gzip
import hashlib
import io
import math
import statistics
import urllib.request

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CACHE = ROOT / "data/raw/tier1_fulltext/pdb_revision_pilot"
FILES = ROOT / "docs/audit/pdb_regions.csv"
BASE = "https://files-versioned.wwpdb.org/pdb_versioned/data/entries/"
OFFSETS = {-1:"prev", 0:"same", 1:"next"}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(path, rows, check):
    buf = io.StringIO(newline="")
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    for row in rows:
        w.writerow({k: f"{v:.8f}" if isinstance(v, float) else v for k,v in row.items()})
    if check:
        if path.read_text(encoding="utf-8") != buf.getvalue():
            raise ValueError(path)
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(buf.getvalue(), encoding="utf-8", newline="")


def source(r, side, fetch):
    pdb = r["pdb"].lower()
    name = r["archive_"+side]
    path = CACHE / name
    if not path.exists() and fetch:
        path.parent.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(BASE+f"{pdb[1:3]}/pdb_0000{pdb}/{name}", timeout=120) as res:
            blob = res.read()
        if hashlib.sha256(blob).hexdigest() != r["sha256_"+side]:
            raise ValueError(name)
        path.write_bytes(blob)
    if hashlib.sha256(path.read_bytes()).hexdigest() != r["sha256_"+side]:
        raise ValueError(name)
    return path


def alpha(path, chain):
    # Restricted to the single-line atom records in these ten pinned files.
    cols, points = [], {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("_atom_site."):
                cols.append(line.strip().split(".", 1)[1])
            if not line.startswith(("ATOM ", "HETATM ")):
                continue
            parts = line.split()
            if parts[cols.index("auth_asym_id")] != chain or parts[cols.index("auth_atom_id")] != "CA":
                continue
            r = dict(zip(cols, parts, strict=True))
            if r["group_PDB"] != "ATOM" or r["type_symbol"] != "C":
                continue
            i = int(r["auth_seq_id"])
            if i in points or r["pdbx_PDB_model_num"] != "1" or r["pdbx_PDB_ins_code"] not in ".?":
                raise ValueError((path, i))
            points[i] = (r["auth_comp_id"], tuple(float(r["Cartn_"+a]) for a in "xyz"))
    return points


def align(x, y):
    import numpy as np
    a, b = np.mean(x, axis=0), np.mean(y, axis=0)
    u, _, vt = np.linalg.svd((x - a).T @ (y - b))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rotation = u @ vt
    return lambda z: (np.asarray(z)-a) @ rotation + b


def regions(r):
    start, end = int(r["start"]), int(r["end"])
    yield "main", start, end
    if r["pdb"] == "6GZ3":
        yield "label", start+1, end+1
        yield "fig9b", 153, 180
        yield "label_pad", 154, 180
    else:
        yield "pad", start-5, end+5


def distances(record, before, after):
    import numpy as np
    common = sorted(before.keys() & after.keys())
    if set(before) != set(after) or not common or any(before[i][0] != after[i][0] for i in common):
        raise ValueError("version identity or numbering mismatch")
    for region, lo, hi in regions(record):
        outside = [i for i in common if i < lo or i > hi]
        f = align(np.array([after[i][1] for i in outside]), np.array([before[i][1] for i in outside]))
        for i in common:
            p, q = before[i][1], after[i][1]
            aligned = f(q)
            yield dict(pdb=record["pdb"], chain=record["auth_chain"], region=region, lo=lo, hi=hi, position=i,
                       raw=math.dist(q, p), **{label: math.dist(aligned, before[i+step][1]) if i+step in before
                                             else "" for step, label in OFFSETS.items()})


def rms(block, name):
    return math.sqrt(statistics.mean(float(r[name])**2 for r in block))


def summarize(data):
    for key in sorted({(r["pdb"],r["region"]) for r in data}):
        rows = {int(r["position"]):r for r in data if (r["pdb"],r["region"]) == key}
        sample = next(iter(rows.values()))
        lo, hi = int(sample["lo"]), int(sample["hi"])
        out = [r for i,r in rows.items() if not lo <= i <= hi]
        for trim in ([0,1] if key[1]=="main" else [0]):
            start, end = lo+trim, hi-trim
            sel = [rows[i] for i in range(start, end+1)]
            obs = [r for r in sel if r["prev"] and r["next"]]
            width = end-start+1
            windows = [rms([rows[i+j] for j in range(width)],"same") for i in rows
                       if (i+width <= lo or i > hi) and all(i+j in rows for j in range(width))]
            target = rms(sel,"same")
            yield dict(pdb=key[0], chain=sample["chain"], region="inside" if trim else key[1], start=start, end=end,
                       positions=len(sel), compared=len(obs), unchanged=sum(float(r["raw"])==0 for r in sel),
                       raw_rms=rms(sel,"raw"), aligned_rms=target, outside=len(out), outside_rms=rms(out,"same"),
                       windows=len(windows), window_median=statistics.median(windows),
                       windows_at_least=sum(v >= target for v in windows),
                       **{k+"_rms": rms(obs,k) for k in OFFSETS.values()},
                       nearest_same=sum(float(r["same"]) < min(float(r["prev"]),float(r["next"])) for r in obs),
                       max_same=max(float(r["same"]) for r in obs),
                       min_adjacent=min(min(float(r["prev"]),float(r["next"])) for r in obs))


def main():
    parser = argparse.ArgumentParser()
    for flag in ("fetch", "verify-local", "check"):
        parser.add_argument("--"+flag, action="store_true")
    args = parser.parse_args()
    dist = HERE / "data/distances.csv"
    if args.verify_local or args.fetch:
        values = []
        for r in read(FILES):
            if r["source"] != "S1":
                continue
            old, new = [alpha(source(r, s, args.fetch), r["auth_chain"]) for s in ("before","after")]
            values.extend(distances(r, old, new))
        save(dist, values, args.check)
    scores = list(summarize(read(dist)))
    save(HERE / "results/comparison.csv", scores, args.check)
    print("Checked", len(scores), "regions including sensitivities")


if __name__ == "__main__":
    main()
