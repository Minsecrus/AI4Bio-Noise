"""Rebuild coded ranks from pinned public archives. Attach outcomes in a separate pass."""
from collections import Counter
from fractions import Fraction
import csv
import hashlib
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent
H026 = BASE.parent
CACHE = H026.parents[1]/"data/raw/tier1_fulltext"
sys.path[:0] = [str(H026), str(H026/"legacy/impact")]
try:
    import extract as history
    import archive as impact
finally:
    del sys.path[:2]


def verify(names):
    folders = [H026, *(H026.parent/k for k in ("H023-known-sites", "H024-later-evidence", "H025-old-labels"))]
    hashes = {r["file"]: r["sha256"] for folder in folders
              for r in impact.read(folder/"data/sources.csv")}
    for name in names:
        history.require(hashlib.sha256((CACHE/name).read_bytes()).hexdigest() == hashes[name], name)


def historical():
    verify(("H023/known.txt", "H025/s1.xlsx", "H025/geo13.bed.gz", "H024/epiref.fa",
            "H026/neg/EL_m6a_data.txt", "H026/neg/EL_PSNP.csv", "H026/neg/EL_psnp_early.csv"))
    folder = CACHE/"H026/neg"
    history.require((folder/"EL_PSNP.csv").read_bytes() == (folder/"EL_psnp_early.csv").read_bytes(),
                    "PSNP snapshot")
    old = history.old_sites(CACHE, Counter())
    # Reuse the H026 identity check. No new sites, labels or fitted model.
    ids = history.labelled((folder/"EL_m6a_data.txt").read_text("ascii").splitlines())[:history.N]
    entries = [item.replace("U", "T") for _, item in ids]
    locations = history.find_keys(history.ev.reference(CACHE/"H024/epiref.fa"), entries)
    index = {locations[w][0]: i for i, w in enumerate(entries) if len(locations[w]) == 1}
    history.require(len(set(entries)) == 1307 and len(index) == 1306, "old positives")
    ps = history.scores(folder, "PSNP")[:history.N]
    return old, index, ps


def features():
    pairs = impact.read(H026/"legacy/samples/pairs.csv")
    history.require([p["input"] for p in pairs] == [f"GSM{i}" for i in range(7033932, 7033948)]
                    and [p["ip"] for p in pairs] == [f"GSM{i}" for i in range(7033956, 7033972)],
                    "public panel")
    paths = impact.verify(pairs)
    sites, reviewed = impact.reference()
    old, index, ps = historical()
    history.require(sites.keys() == old.keys() and all(int(float(r["F"])) == old[k][0]
                    for k, r in sites.items()), "2013 vs supplement 6")
    selected = {k for k in old if old[k][0] > 41}
    history.require(len(selected) == 148 and len(selected.intersection(reviewed)) == 4, "S3D exclusions")
    # Codes are ordered only by the legacy key, never by outcomes or scores.
    cohort = sorted(selected.difference(reviewed))
    history.require(len(cohort) == len({index[k] for k in cohort}) == 144, "unique link")
    pos = {k: j for j, k in enumerate(sites)}
    levels = {v: j for j, v in enumerate(sorted({r[2] for r in ps}), 1)}
    rows = []
    for j, k in enumerate(cohort, 1):
        i = index[k]
        fold = history.FOLDS[i]
        start, n = sum(history.SIZES[:fold-1]), history.SIZES[fold-1]
        offsets = dict(prev=start+(i-start-1)%n, next=start+(i-start+1)%n,
                       reverse=start+n-1-(i-start))
        rows.append(dict(case=j, distance=old[k][0], fold=fold, call=int(ps[i][1]),
                         score=levels[ps[i][2]], **{key: levels[ps[z][2]] for key, z in offsets.items()}))
    for slot, pair in enumerate(pairs, 1):
        a, b = [impact.archived_column(paths[pair[key]], sites) for key in ("input", "ip")]
        ratios = {k: Fraction(int(b[pos[k]]), int(a[pos[k]])) for k in cohort
                  if a[pos[k]] >= 255 and b[pos[k]] >= 0}
        counts = Counter(ratios.values())
        ranks, before = {}, 0
        for value, count in sorted(counts.items()):
            ranks[value] = 2*before + count
            before += count
        for row, k in zip(rows, cohort):
            row[f"r{slot}"] = ranks[ratios[k]] if k in ratios else 0
    return rows, cohort


def outcomes(cohort):
    verify(("H024/hybrid3.xlsx",))
    later = history.followup(CACHE, Counter())
    return [dict(case=j, listed=int(k in later), strong=later[k][1]["strong"] if k in later else 0)
            for j, k in enumerate(cohort, 1)]
