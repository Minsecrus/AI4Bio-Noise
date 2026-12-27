"""Replay H017's original queues and record blind votes before any veto."""
import runpy
from itertools import permutations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V = runpy.run_path(str(HERE.parent/"H017-feedback-loop/compute.py"))


def ballots(labels, gap, teacher, y, take, prev, new):
    """Bit order is the proposing model, other-column distance and third readout."""
    old, alt = labels[take, prev], labels[take, new]
    first = np.abs(alt-teacher[take]) < np.abs(old-teacher[take])
    second = gap[take, new] < gap[take, prev]
    third = np.abs(alt-y[take]) < np.abs(old-y[take])
    return 4*first + 2*second + third


def replay(labels, m, d, gap, y, assignment, settings, reference):
    method, rho, frozen = settings
    truth, initial, priority, coin = assignment
    n = len(m)
    # No row is called twice. Updated responses affect only the next fitted weight.
    c = labels[np.arange(n), initial]
    used = np.zeros(n, dtype=bool)
    a = np.mean(d*d)
    b = np.mean(d*(c-m))
    counts = np.zeros(32, dtype=int)
    for i, row in enumerate(reference):
        if i == 0 or not frozen:
            w = np.clip(b/a, 0., 1.) if a else 0.
        teacher = m+w*d
        score = np.abs(teacher-c) if method == "gap" else -priority.astype(float)
        score[used] = -np.inf
        take = V["select"](score, n//100, priority)
        if used[take].any() or len(set(take)) != n//100:
            raise ValueError("Repeated review")
        used[take] = True
        prev = initial[take]
        prop = V["suggest"](labels[take], teacher[take], prev)
        follow = coin[take] < rho
        new = np.where(follow, prop, truth[take])
        bits = ballots(labels, gap, teacher, y, take, prev, new)
        changed = prev != new
        before, after = prev != truth[take], new != truth[take]
        # source G, model G, model B, model S
        kind = np.where(after, 2+before, follow.astype(int))
        if (changed & follow & (bits < 4)).any() or (after & ~follow).any():
            raise ValueError("Inconsistent proposal provenance")
        cells = np.bincount((8*kind+bits)[changed], minlength=32)
        counts += cells
        c[take] = labels[take, new]
        b = np.mean(d*(c-m))
        observed = (follow.sum(), before.sum(), cells[:16].sum(), cells[16:24].sum(), cells[24:].sum())
        if (observed != tuple(int(row[k]) for k in ("followed", "found", "fixed", "broken", "swapped"))
                or abs(float(row["b"])-b) > 1e-10 or abs(float(row["c"])-np.mean((c-m)**2)) > 1e-10):
            raise ValueError(f"H017 trajectory mismatch at {row}")
    return counts


def rebuild(panels, seeds, scenarios, lookup):
    stream = runpy.run_path(str(V["H14"]/"weight_compute.py"))["prism_samples"]()
    samples = {key: z for key, z, scale in stream if scale == 1}
    rows = []
    for panel in panels:
        for j, unit in enumerate(sorted(u for p, ex, u in samples if p == panel and not ex)):
            print("H019", panel, unit, flush=True)
            train = np.concatenate([samples[k] for k in sorted(samples) if k[:2] == (panel, unit)])
            n = len(train)*260
            for a, b, t in permutations(range(3)):
                order = f"{a+1}{b+1}{t+1}"
                x, query = train[:, a], train[:, b]
                dist = V["distances"](x, query).reshape(-1, 10)
                y = train[:, t].reshape(-1)
                for seed in seeds:
                    pools, *assignment = V["assign"](n, seed, j)
                    labels, m, d = (u[:, 0] for u in V["features"](x, query, pools[:, None, :]))
                    gap = dist[np.arange(n)[:, None], pools]
                    for scenario, settings in scenarios.items():
                        key = (panel, unit, order, str(seed), scenario)
                        counts = replay(labels, m, d, gap, y, assignment, settings, lookup[key])
                        rows.append(dict(panel=panel, unit=unit, order=order, seed=seed, scenario=scenario,
                                         **{f"{kind}{v:03b}": int(counts[i*8+v])
                                            for i, kind in enumerate(("sourceG", "modelG", "B", "S"))
                                            for v in range(8)}))
    return rows
