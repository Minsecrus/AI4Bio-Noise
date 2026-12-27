"""Rebuild squared gaps between matched 1NN and mean predictions (optional NumPy step)."""
import csv
import hashlib
import io
import runpy
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE / "verify_moments.py"))
P = runpy.run_path(str(HERE / "prism/compute.py"))
SUBSETS = np.array(list(combinations(range(10), 8)))
HIT = (SUBSETS[None, :, :] == np.arange(10)[:, None, None]).any(axis=-1)


def groups(x, ids, integer_scale=None):
    """Sort IDs within each block for tie breaking. Incomplete tails are dropped per panel."""
    if len(x) != len(ids) or len(set(ids)) != len(ids):
        raise ValueError("Group IDs")
    for pos in range(0, len(ids)-9, 10):
        block = x[sorted(range(pos, pos+10), key=ids.__getitem__)]
        if integer_scale:
            block = np.rint(block*integer_scale).astype(np.int64)
        yield block.transpose(1, 2, 0)


def samples():
    """Keys are data source, plate excluded for calibration, scored unit."""
    yield ("elife", "", "1"), M["elife"]().transpose(1, 2, 0)[None], 1
    with (M["RAW"] / "H014-external/panel.csv").open(encoding="utf8", newline="") as f:
        ids = sorted({r["model"] for r in csv.DictReader(f)},
                     key=lambda c: hashlib.sha256(("H014:" + c).encode()).digest())
    for j, g in enumerate(groups(M["gdsc"](), ids), 1):
        yield ("gdsc", "", str(j)), g[None], 1
    with (HERE / "nci60/groups.csv").open(encoding="utf8", newline="") as f:
        ids = [tuple(map(int, r["cell_id"].split(":"))) for r in csv.DictReader(f) if r["design"] == "main"]
    scale = runpy.run_path(str(HERE / "nci60/compute.py"))["SCALE"]
    for j, g in enumerate(groups(M["nci"](), ids, scale), 1):
        yield ("nci", "", str(j)), g[None], scale
    yield from prism_samples()


def prism_samples():
    """PRISM blocks, including regrouped calibration sets with held-out cells removed."""
    ex = P["EX"]
    panels = ex["inputs"](ex["SOURCE"], check=True)
    for design, name, cells, x in P["data_sets"](panels):
        if design not in ("main", "mfi") and not design.startswith(("exclude_", "mfi_exclude_")):
            continue
        omit = design.split("exclude_")[1] if "exclude_" in design else ""
        if design.startswith("mfi"):
            if omit:
                removed = set(panels["main", omit][0][:len(panels["main", omit][0])//10*10])
                expected = [c for c in panels["main", name][0] if c not in removed]
            else:
                expected = panels["main", name][0]
            if cells != expected:
                raise ValueError("Endpoint-specific fold membership")
        if omit:
            test_ids, _, test_drugs = panels["main", omit]
            train_drugs = panels["main", name][2]
            if (name == omit or set(test_ids[:len(test_ids)//10*10]).intersection(cells)
                    or {t[0]["broad_id"] for t in test_drugs} & {t[0]["broad_id"] for t in train_drugs}):
                raise ValueError("PRISM held-out plate or cell leaked into calibration")
        yield ("prism_mfi" if design.startswith("mfi") else "prism", omit, name), np.stack(list(groups(x, cells))), 1


def scores(x, scale):
    """Block x replicate x target x cell. Directly predict on all 45 subsets, before squaring."""
    if x.shape[-1] != 10 or not np.isfinite(x).all():
        raise ValueError("Incomplete group")
    if x.dtype.kind == "i" and (int(x.max())-int(x.min()))**2*x.shape[-2] >= 2**63:
        raise OverflowError("Integer distances")
    squared = (x[..., :, None] - x[..., None, :])**2
    dist = np.stack([np.delete(squared, j, axis=2).sum(axis=2) for j in range(x.shape[2])], axis=2)
    if not np.all((dist == 0).sum(axis=-1) == 1):
        raise ValueError("Tied self profiles")
    labels = x[..., SUBSETS] / scale
    nearest = dist[..., SUBSETS].argmin(axis=-1)
    one = np.take_along_axis(labels[..., None, :, :], nearest[..., None], axis=-1)[..., 0]
    mean = np.broadcast_to(labels.mean(axis=-1)[..., None, :], one.shape)
    def loss(pred):
        return sum((pred-np.roll(x, r, axis=1)[..., None]/scale)**2
                   for r in range(1, x.shape[1]))/(x.shape[1]-1)
    metrics = ((one-mean)**2, loss(mean), loss(one), loss((mean+one)/2))
    return np.array([[a[..., mask].mean() for a in metrics] for mask in (~HIT, HIT)])


def rebuild(base):
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["panel", "excluded", "unit", "groups", "heldout_gap2", "exposed_gap2"])
    keys = set()
    for key, x, scale in samples():
        if key not in base or key in keys or base[key][0] != len(x):
            raise ValueError(f"Weight sample changed {key}")
        keys.add(key)
        # Bound temporary memory and weight each block equally.
        results = np.mean([scores(g[None], scale) for g in x], axis=0)
        for (_, a, b, midpoint), (mean, one, _) in zip(results, base[key][1], strict=True):
            np.testing.assert_allclose([a, b], [mean, one], atol=2e-12, rtol=1e-12, err_msg=str(key))
        for gap, a, b, midpoint in results:
            np.testing.assert_allclose(midpoint, (a+b)/2-gap/4, atol=2e-12, rtol=1e-12)
        writer.writerow([*key, len(x), *(f"{gap:.12f}" for gap in results[:, 0])])
    if keys != base.keys():
        raise ValueError("Incomplete prediction gaps")
    return stream.getvalue()
