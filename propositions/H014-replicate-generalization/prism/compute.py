"""Compute exact subset averages with ten candidates, holding the target column out of all distances."""
import argparse
import csv
import io
import math
import runpy
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EX = runpy.run_path(str(HERE / "extract.py"))
MODELS = ("3NN", "1NN", "mean")


@lru_cache(None)
def moment(k, m, seen):
    """Second moment of the coefficient vector for every subset of ranks."""
    # Only draw from the nine other cells. The exposed arm adds rank 0 exactly once.
    labels = list(combinations(range(1, 10), k-int(seen)))
    weights = np.zeros((len(labels), 10))
    for i, t in enumerate(labels):
        pick = ((0,) + t if seen else t)[:m]
        weights[i, list(pick)] = 1/m
    EX["require"](len(labels) == math.comb(9, k - int(seen)) and
                  np.allclose(weights.sum(axis=1), 1) and
                  np.all(weights[:, 0] == int(seen)/m), "Invalid conditional subset weights")
    return weights.T @ weights / len(labels)


def scores(ids, values):
    """Shape (blocks*10, 3, 26). Use ordered training minus test and the quadratic form."""
    blocks = len(ids) // 10
    z = values[:10*blocks].reshape(blocks, 10, 3, 26)
    indices = np.argsort(np.array(ids[:10*blocks]).reshape(blocks, 10), axis=1)
    z = z[np.arange(blocks)[:, None], indices]
    for source in range(3):
        x = z[:, :, source, :]
        y, u = (z[:, :, (source+j) % 3, :] for j in (1, 2))
        # Center on the two test values. Their disagreement is common to all methods.
        target, spread = (y+u)/2, np.mean((y-u)**2)/4
        distances = (x[:, :, None, :] - x[:, None, :, :])**2
        # Prefix/suffix sums exclude the target even in floating point.
        left, right = np.zeros_like(distances), np.zeros_like(distances)
        left[..., 1:] = np.cumsum(distances[..., :-1], axis=-1)
        right[..., :-1] = np.cumsum(distances[..., :0:-1], axis=-1)[..., ::-1]
        d = np.moveaxis(left+right, -1, 2)
        EX["require"](np.all((d == 0).sum(axis=-1) == 1), "Tied self profiles")
        r = np.argsort(d, axis=-1, kind="stable")
        ordered = x[np.arange(blocks)[:, None, None, None], r, np.arange(26)[None, None, :, None]]
        delta = (ordered-target[..., None]).reshape(-1, 10)
        gram = delta.T @ delta / len(delta)
        for k in (4, 8):
            for model, m in zip(MODELS, (3, 1, k)):
                check, forced = [np.sum(gram * moment(k, m, exposed)) + spread for exposed in (False, True)]
                if model == "1NN":
                    EX["require"](abs(forced - np.mean(((x-y)**2+(x-u)**2)/2)) < 1e-10, "Self loss")
                yield source+1, k, model, check, forced


def data_sets(panels):
    for (design, name), (ids, x, _) in sorted(panels.items()):
        if len(ids) < 10:
            continue
        yield design, name, ids, x
        if (design, name) == ("main", "PREP001"):
            yield "first", name, ids[:10], x[:10]
    # Leave an entire panel out of model selection, also excluding all the
    # test panel's evaluated cells before regrouping the other panels.
    for arm, prefix in (("main", "exclude_"), ("mfi", "mfi_exclude_")):
        primary = {n: (ids, x) for (d, n), (ids, x, _) in panels.items() if d == arm and len(ids) >= 10}
        for test, (test_ids, _) in sorted(primary.items()):
            omit = set(test_ids[:len(test_ids)//10*10])
            for name, (ids, x) in sorted(primary.items()):
                if name == test:
                    continue
                keep = [i for i, cell in enumerate(ids) if cell not in omit]
                if len(keep) >= 10:
                    yield prefix + test, name, [ids[i] for i in keep], x[keep]


def rebuild(panels):
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow("design,panel,source,blocks,k,model,heldout_mse,exposed_mse".split(","))
    for design, name, ids, x in data_sets(panels):
        for source, k, model, clean, seen in scores(ids, x):
            writer.writerow([design, name, source, len(ids)//10, k, model, f"{clean:.12f}", f"{seen:.12f}"])
    return stream.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=EX["SOURCE"])
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    panels = EX["inputs"](args.source, args.check, args.download)
    text = rebuild(panels)
    EX["save"]("errors.csv", text, args.check)
    print("PRISM", len(text.splitlines())-1, "scores", "verified" if args.check else "saved")
