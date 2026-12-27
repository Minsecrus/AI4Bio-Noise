"""Optional raw PRISM recalculation for routing.py. One block, six orders, all 45 subsets."""
from itertools import permutations
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
C = runpy.run_path(str(HERE.parent / "weight_compute.py"))
SUBSETS, HIT = C["SUBSETS"], C["HIT"]
A, B, T = np.array(list(permutations(range(3)))).T


def block(z):
    """Return sufficient statistics. z is repeat x target x cell, ordered by cell ID."""
    if z.ndim != 3 or z.shape[0] != 3 or z.shape[1] < 2 or z.shape[2] != 10 or not np.isfinite(z).all():
        raise ValueError("Expected three complete repeats on ten cells")
    x, query, y = z[A], z[B], z[T, :, :, None]
    squared = (query[..., :, None]-x[..., None, :])**2
    # Both vectors omit the target term. Avoid subtraction of a potentially large target.
    distance = np.zeros_like(squared)
    distance[:, 1:] = squared[:, :-1].cumsum(axis=1)
    distance[:, :-1] += squared[:, :0:-1].cumsum(axis=1)[:, ::-1]
    ids = np.arange(10)[None, None, :]
    first = np.count_nonzero(distance.argmin(axis=-1) == ids)
    # The columns of every subset are ID-sorted, so stable sorting breaks ties by ID.
    ranks = np.argsort(distance[..., SUBSETS], kind="stable", axis=-1)[..., :3]
    who = np.take_along_axis(SUBSETS[None, None, None], ranks, axis=-1)
    recovered = np.count_nonzero(who[..., 0] == ids[..., None])
    # With two omissions, at most two higher-ranked candidates can be excluded.
    full_order = np.argsort(distance, axis=-1, kind="stable")
    by_rank = [np.count_nonzero(full_order[..., r] == ids) for r in range(3)]
    if first != by_rank[0] or recovered != 36*first + 8*by_rank[1] + by_rank[2]:
        raise ValueError("Retrieval counts disagree with full-pool ranks")
    neighbors = np.take_along_axis(x[:, :, None, None, :], who, axis=-1)
    one, three = neighbors[..., 0], neighbors.mean(axis=-1)
    mean = x[..., SUBSETS].mean(axis=-1)[:, :, None, :]
    values = [(mean-y)**2, (one-y)**2, (three-y)**2, (one-mean)**2]
    # Also compute the control with direct ID retrieval, only on repeat queries.
    direct = x[..., None]
    control = [np.broadcast_to((direct-y)**2, one.shape)[..., HIT].mean(),
               np.broadcast_to((direct-mean)**2, one.shape)[..., HIT].mean()]
    return np.array([first, recovered,
                     *(v[..., mask].mean() for mask in (~HIT, HIT) for v in values), *control])


def rebuild():
    for key, x, scale in C["prism_samples"]():
        if scale != 1 or x.shape[1:] != (3, 26, 10):
            raise ValueError("Unexpected PRISM shape")
        values = np.stack([block(z) for z in x])
        yield (*key, len(x), *map(int, values[:, :2].sum(axis=0)), *values[:, 2:].mean(axis=0))
