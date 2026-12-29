"""Summarize the 32 pinned, published tables for the historical Fig. 2D audit."""
import csv
from collections import Counter
import gzip
import hashlib
from math import fsum
from pathlib import Path
import sys

import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent))
try:
    from check import ROOT, read, reference
    from coverage_table import layout, require
finally:
    sys.path.pop(0)


def verify(pairs):
    records = read(BASE.parent/"sources.csv") + read(BASE/"ip.csv")
    sources = {r["file"]: r for r in records}
    require(len(records) == len(sources) == 61, "source manifest")
    cache = ROOT/"H026/legacy"
    for file in ("H024/annotation.xlsx", "H025/maz4.xlsx", "H026/legacy/224836.soft.gz",
                 "H026/legacy/filelist.txt"):
        require(hashlib.sha256((ROOT/file).read_bytes()).hexdigest() == sources[file]["sha256"], file)
    sizes = {r["Name"]: int(r["Size"]) for r in read_index(cache/"filelist.txt")}
    with gzip.open(cache/"224836.soft.gz", "rt", encoding="utf8") as stream:
        links = {s.strip().split(" = ")[1].replace("ftp://", "https://") for s in stream
                 if s.startswith("!Sample_supplementary_file") and s.strip().endswith(".rds.gz")}
    paths = {}
    for r in pairs:
        for role in ("input", "ip"):
            name = r[role]
            file = cache/("impact" if role == "ip" else "")/(name + ".rds.gz")
            src = sources[file.relative_to(ROOT).as_posix()]
            url = src["url"]
            label = url.rsplit("/", 1)[1]
            tag = "Input" if role == "input" else "IP"
            require(url in links and label.startswith(f"{name}_600_AMlib6_{tag}_"), name)
            require(sizes[label] == file.stat().st_size == int(src.get("bytes", sizes[label])), name)
            require(hashlib.sha256(file.read_bytes()).hexdigest() == src["sha256"], name)
            paths[name] = file
    require(len(paths) == 32, "paired files")
    return paths


def read_index(file):
    with file.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def archived_column(path, sites):
    """Reject partial/ambiguous matches. Only absent gene labels can be missing."""
    b, n, offsets, levels = layout(path)
    col = {k: np.frombuffer(b, dtype=">i4", count=n, offset=offsets[k])
           for k in (b"chr", b"gencoor", b"strand", b"gene", b"cov")}
    gene = col[b"gene"]
    require(np.all(gene[:-1] <= gene[1:]), "gene ordering")
    bounds = np.searchsorted(gene, np.arange(len(levels[b"gene"]) + 2))
    require(bounds[1] == 0 and bounds[-1] == n and np.all(np.diff(bounds[1:]) > 0), "gene blocks")
    result = np.full(len(sites), -1, dtype=np.int64)
    for j, ((chrom, pos, strand), row) in enumerate(sites.items()):
        labels = levels[b"gene"]
        ids = [labels[k] for k in (row["K"], row["K"] + "__SK1") if k in labels]
        if not ids:
            continue
        require(len(ids) == 1, "ambiguous gene")
        lo, hi = bounds[ids[0]:ids[0]+2]
        centers = np.flatnonzero(col[b"gencoor"][lo:hi] == pos)
        require(len(centers) == 1, "unique center")
        i = lo + centers[0]
        require(lo <= i-25 and i+25 < hi, "partial block")
        win = slice(i-25, i+26)
        chromosome = levels[b"chr"]["chr" + chrom[3:].zfill(2)]
        require(np.all(col[b"chr"][win] == chromosome)
                and np.all(col[b"strand"][win] == levels[b"strand"][strand])
                and np.all(np.diff(col[b"gencoor"][win]) == (1 if strand == "+" else -1))
                and np.all(col[b"cov"][win] >= 0), (path.name, j))
        result[j] = col[b"cov"][win].sum()
    return result


def later_list(sites):
    manifest = read(BASE.parents[2]/"H024-later-evidence/data/sources.csv")
    ref, = [r for r in manifest if r["file"] == "H024/hybrid3.xlsx"]
    require(hashlib.sha256((ROOT/ref["file"]).read_bytes()).hexdigest() == ref["sha256"], "S3")
    sys.path.insert(0, str(BASE.parents[1]))
    try:
        from extract import followup
        later = followup(ROOT, Counter())
    finally:
        sys.path.pop(0)
    return np.array([k in later for k in sites])


def match_inputs(pairs, x, y, eligible, far, four, listed):
    result = []
    for pct in (5, 10, 20):
        for pair, a, b, ok in zip(pairs, x, y, eligible):
            available = ok & far & ~four & ~listed
            used = np.zeros_like(ok)
            treated, control, balance = [], [], []
            for i in np.flatnonzero(ok & far & listed):
                matches = available & (100 * abs(a-a[i]) <= pct * a[i])
                n = int(matches.sum())
                if not n:
                    continue
                used |= matches
                treated.append(b[i]/a[i])
                control.append(fsum(b[matches]/a[matches])/n)
                balance.append(a[matches].sum()/(n*a[i]))
            k = len(treated)
            require(k and sum(control) > 0, "no matched sample")
            result.append(dict(pct=pct, input=pair["input"], matched=k, distinct_controls=used.sum(),
                               higher=sum(u > v for u, v in zip(treated, control)),
                               input_balance=f"{fsum(balance)/k:.10f}", listed_mean=f"{fsum(treated)/k:.10f}",
                               control_mean=f"{fsum(control)/k:.10f}", ratio=f"{fsum(treated)/fsum(control):.10f}"))
    return result


def split_audit(pairs, x, y, eligible, far, four, listed):
    """Compare the other distance flags with and without later same-site listing."""
    require(listed.sum() == 424 and (listed & far).sum() == 19 and not (listed & four).any(),
            "2024 follow-up")
    counts, groups = [], []
    for name, subset in (("reviewed", four), ("listed", far & listed),
                         ("unlisted", far & ~four & ~listed), ("near", ~far)):
        valid = eligible & subset
        counts.append(dict(block=name, reference=subset.sum(), seen=valid.any(axis=0).sum(),
                           all16=valid.all(axis=0).sum(), combinations=valid.sum()))
        if name not in ("listed", "unlisted"):
            continue
        for pair, a, b, keep in zip(pairs, x, y, valid):
            u, v = a[keep], b[keep]
            require(len(u) > 1, "leave-one-out denominator")
            delete = (v.sum() - v)/(u.sum() - u)
            groups.append(dict(input=pair["input"], block=name, n=len(u),
                               sum_input=u.sum(), sum_ip=v.sum(),
                               sum_ratios=f"{fsum(v/u):.10f}",
                               min_loo=f"{delete.min():.10f}", max_loo=f"{delete.max():.10f}"))
    return {"support.csv": counts, "later.csv": groups,
            "matched.csv": match_inputs(pairs, x, y, eligible, far, four, listed)}


def extract(pairs):
    paths = verify(pairs)
    sites, targets = reference()
    require(len({(c, pos+d) for c, pos, _ in sites for d in range(-25, 26)}) == 1308*51,
            "overlapping windows")
    selected = [list(sites).index(k) for k in targets]
    four = np.isin(np.arange(len(sites)), selected)
    far = np.array([float(row["F"]) > 41 for row in sites.values()])
    require(far.sum() == 148 and np.all(far[four]), "distance classes")
    x, y = [np.stack([archived_column(paths[r[key]], sites) for r in pairs])
            for key in ("input", "ip")]
    eligible = (x >= 255) & (y >= 0)
    common = eligible.all(axis=0)
    require(np.all(x[:, four] >= 0) and np.all(y[:, four] >= 0), "S3D coverage")
    quality, blocks = [], []
    for pair, a, b, mask in zip(pairs, x, y, eligible):
        name = pair["input"]
        absent = (a >= 255) & (b < 0)
        edge = mask & (a == 255)
        row = dict(input=name, missing_input=(a < 0).sum(), missing_ip=(b < 0).sum(),
                   passed=(a >= 255).sum(), skipped=absent.sum(), skipped_input=a[absent].sum(),
                   ties=edge.sum(), ties_ip=b[edge].sum(), zeros=(mask & (b == 0)).sum())
        for j, idx in enumerate(selected, 1):
            row[f"s3d{j}_input"], row[f"s3d{j}_ip"] = a[idx], b[idx]
        quality.append(row)
        for key, keep in (("near", mask & ~far), ("other_far", mask & far & ~four),
                          ("common", common & ~four)):
            blocks.append(dict(input=name, block=key, count=keep.sum(), sum_input=a[keep].sum(),
                               sum_ip=b[keep].sum(), sum_ratios=f"{fsum(b[keep]/a[keep]):.10f}"))
    return {"windows.csv": quality, "blocks.csv": blocks,
            **split_audit(pairs, x, y, eligible, far, four, later_list(sites))}
