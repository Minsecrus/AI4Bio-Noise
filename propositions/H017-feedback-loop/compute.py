"""Rebuild H017's sufficient statistics from the hash-checked H014 panels."""
from itertools import permutations
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
H14 = HERE.parent/"H014-replicate-generalization"
U = runpy.run_path(str(HERE.parent/"H016-audit-budget/compute.py"))
POOLS, distances, select = (U[k] for k in ("POOLS", "distances", "select"))


def features(old, query, pools):
    """Pools have shape (row, subset, 8). Distance never includes the target."""
    r = np.arange(len(pools))[:, None, None]
    gap = distances(old, query).reshape(-1, 10)
    labels = old.reshape(-1, 10)[r//10, pools]
    m = labels.mean(axis=-1)
    near = gap[r, pools].argmin(axis=-1)
    d = np.take_along_axis(labels, near[..., None], axis=-1)[..., 0]-m
    return labels, m, d


def heldout(z, order):
    a, b, t = order
    x, y = (z[:, j].reshape(-1, 1) for j in (a, t))
    _, m, d = features(z[:, a], z[:, b], POOLS[np.arange(len(x)) % 10])
    return dict(test_n=len(x), test_a=np.mean(d*d),
                old_b=np.mean(d*(x-m)), old_c=np.mean((x-m)**2),
                third_b=np.mean(d*(y-m)), third_c=np.mean((y-m)**2))


def assign(n, seed, fold):
    rng = np.random.default_rng([seed, fold])
    subset = rng.integers(0, 36, size=n)
    other = rng.integers(0, 7, size=n)
    errors = rng.permutation(n)[:n//10]
    priority = rng.permutation(n)
    model = rng.random(n)
    row = np.arange(n)
    pools = POOLS[row % 10, subset]
    truth = (pools == (row % 10)[:, None]).argmax(axis=1)
    current = truth.copy()
    current[errors] = (other+(other >= truth))[errors]
    return pools, truth, current, priority, model


def suggest(labels, pred, current):
    """Pick the closest value, preferring the current pointer and then smaller IDs."""
    dist = np.abs(labels-pred[:, None])
    proposal = dist.argmin(axis=1)
    r = np.arange(len(current))
    return np.where(dist[r, current] == dist[r, proposal], current, proposal)


def simulate(labels, m, d, truth, initial, priority, model, method, rho, frozen):
    n = len(m)
    r = np.arange(n)
    k = n//100
    if k < 1 or n % 10 or method not in ("random", "gap") or not 0 <= rho <= 1:
        raise ValueError("Invalid review design")
    pointer = initial.copy()
    c = labels[r, pointer]
    used = np.zeros(n, dtype=bool)
    a = np.mean(d*d)

    def stats():
        b = np.mean(d*(c-m))
        w = np.clip(b/a, 0., 1.) if a else 0.
        return w, dict(b=b, c=np.mean((c-m)**2), wrong=int((pointer != truth).sum()))

    w0, start = stats()
    w = w0
    steps = []
    for _ in range(10):
        teacher = m+(w0 if frozen else w)*d
        score = np.abs(teacher-c) if method == "gap" else -priority.astype(float)
        score[used] = -np.inf
        take = select(score, k, priority)
        if used[take].any() or len(take) != k:
            raise ValueError("Repeated review or wrong budget")
        used[take] = True
        prev = pointer[take]
        proposed = suggest(labels[take], teacher[take], prev)
        follow = model[take] < rho
        new = np.where(follow, proposed, truth[take])
        before, after = prev != truth[take], new != truth[take]
        f = m[take]+w*d[take]
        old = c[take]
        pointer[take] = new
        c[take] = labels[take, new]
        # Direct difference on the edited rows only, with the previous scoring weight.
        gain = np.sum((f-old)**2-(f-c[take])**2)/n
        w, row = stats()
        steps.append(dict(**row, followed=int(follow.sum()), found=int(before.sum()), fixed=int((before & ~after).sum()),
                          broken=int((~before & after).sum()), swapped=int((before & after & (prev != new)).sum()),
                          edit_gain=gain))
    return start, steps, (used, c)


def compare(d, dynamic, frozen):
    """Post hoc attribution of the difference in final fitted cross moments."""
    u, c = dynamic
    v, other = frozen
    diff = d*(c-other)
    return dict(shared=int((u & v).sum()), both_b=diff[u & v].sum()/len(d),
                dynamic_b=diff[u & ~v].sum()/len(d), frozen_b=diff[v & ~u].sum()/len(d))


def rebuild(panels, seeds, scenarios):
    stream = runpy.run_path(str(H14/"weight_compute.py"))["prism_samples"]()
    samples = {key: z for key, z, scale in stream if scale == 1}
    tables = dict(heldout=[], baseline=[], steps=[], overlap=[])
    for panel in panels:
        units = sorted(u for p, ex, u in samples if p == panel and not ex)
        for j, unit in enumerate(units):
            print("H017", panel, unit, flush=True)
            test = samples[panel, "", unit]
            train = np.concatenate([samples[key] for key in sorted(samples) if key[:2] == (panel, unit)])
            n = len(train)*260
            for order in permutations(range(3)):
                key = dict(panel=panel, unit=unit, order="".join(str(i+1) for i in order))
                tables["heldout"].append(dict(**key, **heldout(test, order)))
                for seed in seeds:
                    pools, truth, initial, priority, model = assign(n, seed, j)
                    labels, m, d = features(train[:, order[0]], train[:, order[1]], pools[:, None, :])
                    labels, m, d = labels[:, 0], m[:, 0], d[:, 0]
                    x = labels[np.arange(n), truth]
                    base = dict(**key, seed=seed)
                    final = {}
                    for scenario, settings in scenarios.items():
                        start, steps, end = simulate(labels, m, d, truth, initial, priority, model, *settings)
                        if not final:
                            tables["baseline"].append(dict(**base, n=n, a=np.mean(d*d),
                                clean_b=np.mean(d*(x-m)), clean_c=np.mean((x-m)**2), **start))
                        final[scenario] = end
                        for i, row in enumerate(steps, 1):
                            tables["steps"].append(dict(**base, scenario=scenario, step=i, **row))
                    for rate in (50, 100):
                        delta = compare(d, final[f"gap{rate}"], final[f"frozen{rate}"])
                        tables["overlap"].append(dict(**base, rate=rate, **delta))
    return tables
