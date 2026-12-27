"""Compute ten-cell moments directly from the four H014 panels, without reading loss tables."""
import argparse
import csv
import hashlib
import io
import math
import runpy
from itertools import permutations
from pathlib import Path
from statistics import fmean

import numpy as np

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[1] / "data/raw/tier1_fulltext"
TARGET = HERE / "results/direct_moments.csv"
GDSC_SHA = "6c7cea8b4105e2fde61a80b4ea55977d45b4826bd49a5b1818f7c6b697154236"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def elife():
    # The plate reader normalizes each plate before averaging technical replicates.
    data, cells, drugs = runpy.run_path(str(HERE / "analyze.py"))["panel"]()
    return np.array([[[data[b, c, d] for d in drugs] for b in (1, 2, 3)] for c in cells])


def gdsc():
    # This local pairing table can be regenerated and checked with external/extract.py.
    text = (RAW / "H014-external/panel.csv").read_text(encoding="utf8")
    require(hashlib.sha256(text.encode()).hexdigest() == GDSC_SHA, "GDSC paired cache changed")
    rows = list(csv.DictReader(io.StringIO(text)))
    cells = sorted({r["model"] for r in rows})
    drugs = sorted({(r["drug1"], r["drug2"]) for r in rows})
    values = {(r["model"], (r["drug1"], r["drug2"])): r for r in rows}
    require(len(cells) == 716 and len(drugs) == 26 and len(values) == len(rows) == 716*26,
            "GDSC table shape")
    cells.sort(key=lambda c: hashlib.sha256(("H014:" + c).encode()).digest())
    return np.array([[[float(values[c, d][column]) for d in drugs] for column in ("ln1", "ln2")]
                     for c in cells])


def nci():
    reader = runpy.run_path(str(HERE / "nci60/compute.py"))
    values, names, counts = reader["read"](reader["SOURCE"])
    tag, drugs, cells = next(reader["panels"](values, names, counts))
    require(tag == "main" and len(cells) == 51, "NCI primary design")
    with (HERE / "nci60/groups.csv").open(encoding="utf8", newline="") as handle:
        members = [(r["cell_id"], r["block"]) for r in csv.DictReader(handle) if r["design"] == tag]
    require(members == [(reader["cell_id"](c), str(i//10+1) if i < 50 else "tail")
                        for i, c in enumerate(cells)], "NCI group membership")
    with (HERE / "nci60/identifiers.csv").open(encoding="utf8", newline="") as handle:
        ids = [(int(r["nsc"]), r["exp1"], r["exp2"]) for r in csv.DictReader(handle) if r["design"] == tag]
    require(ids == [(d, *pair) for _, pair, d, _, _ in drugs], "NCI drug and experiment IDs")
    return np.array([[[values[d, grid][pair[side]][c] / reader["SCALE"] for _, pair, d, grid, _ in drugs]
                      for side in (0, 1)] for c in cells])


def prism():
    reader = runpy.run_path(str(HERE / "prism/extract.py"))
    panels = reader["inputs"](reader["SOURCE"], check=True, download=False)
    main, mfi = [], []
    for (design, name), (cells, x, drugs) in sorted(panels.items()):
        if design != "main" or len(cells) < 10:
            continue
        take = len(cells)//10*10
        shared, y, others = panels["mfi", name]
        require(cells == shared and drugs == others, "PRISM endpoint mismatch")
        # Discard each plate's incomplete tail separately, before concatenating.
        main.append(x[:take])
        mfi.append(y[:take])
    require(len(main) == 9, "PRISM eligible plates")
    return np.concatenate(main), np.concatenate(mfi)


def moments(matrix, groups, batches):
    """Average over all complete blocks, ordered training/test pairs, and target columns."""
    used = matrix[:len(matrix)//10*10]
    require(used.shape == (groups*10, batches, 26) and np.isfinite(used).all(), "Incomplete block")
    records = []
    for block in used.reshape(groups, 10, batches, 26):
        for source, target in permutations(range(batches), 2):
            for x, y in zip(block[:, source, :].T.tolist(), block[:, target, :].T.tolist()):
                a, b = fmean(x), fmean(y)
                v = math.fsum((u-a)**2 for u in x) / 9
                t = math.fsum((u-a)*(w-b) for u, w in zip(x, y)) / 9
                h = (a-b)**2
                vy = math.fsum((w-b)**2 for w in y) / 9
                paired = fmean((u-w)**2 for u, w in zip(x, y))
                require(math.isclose(paired, h + 0.9*(v+vy-2*t), abs_tol=1e-14, rel_tol=1e-12),
                        "Paired mean square differs from centered moments")
                records.append((v, t, h))
    require(len(records) == groups*batches*(batches-1)*26, "Missing directions")
    return tuple(fmean(column) for column in zip(*records))


def rebuild():
    stream = io.StringIO()
    output = csv.writer(stream, lineterminator="\n")
    output.writerow(["panel", "groups", "V", "T", "H"])
    published, mfi = prism()
    for panel, matrix, groups, batches in (("elife", elife(), 1, 3), ("gdsc", gdsc(), 71, 2),
                                         ("nci", nci(), 5, 2), ("prism", published, 93, 3),
                                         ("prism_mfi", mfi, 93, 3)):
        values = moments(matrix, groups, batches)
        output.writerow([panel, groups, *(f"{v:.14f}" for v in values)])
    return stream.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = rebuild()
    if args.check:
        require(TARGET.read_text(encoding="utf8") == text, "direct_moments.csv differs")
    else:
        TARGET.write_text(text, encoding="utf8", newline="\n")
    print(text, end="")
