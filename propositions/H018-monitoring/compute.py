"""Generate H018 review ledgers and immutable holdout alarm counts from H014."""
from itertools import permutations
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
PREV = runpy.run_path(str(HERE.parent/"H017-feedback-loop/compute.py"))
features, assign, suggest, select = (PREV[k] for k in ("features", "assign", "suggest", "select"))


def trajectory(train, order, seed, fold, scenario, quota=0, draw=None):
    """Replay H017 by initial stratum, optionally reserving a fixed correction quota."""
    n = len(train)*260
    ids = np.arange(n)
    pools, truth, link, priority, coin = assign(n, seed, fold)
    labels, m, d = features(train[:, order[0]], train[:, order[1]], pools[:, None, :])
    labels, m, d = labels[:, 0], m[:, 0], d[:, 0]
    c = labels[ids, link]
    a = np.sum(d*d)
    used = np.zeros(n, dtype=bool)
    rho = int(scenario.removeprefix("gap").removeprefix("random"))/100
    random = scenario.startswith("random")
    k = n//100
    rng = np.random.default_rng([draw, fold]) if draw is not None else None
    if not 0 <= quota <= k or (quota and rng is None):
        raise ValueError("Invalid correction quota")
    high = np.zeros(n, dtype=bool)
    change = dict(broken=0, fixed=0, high_broken=0, high_fixed=0, outside=0)
    for step in range(11):
        w = np.clip(np.sum(d*(c-m))/a, 0., 1.) if a else 0.
        f = m+w*d
        yield dict(n=n, step=step, wrong=int((link != truth).sum()), weight=w,
                   current=np.mean((c-f)**2), **change)
        if step == 10:
            break
        gap = np.abs(f-c)
        if step == 0:
            high[select(gap, n//5, priority)] = True
        score = -priority.astype(float) if random else gap
        score[used] = -np.inf
        take = select(score, k, priority)
        if quota:
            # Random ranks on the locked batch, shared across quota levels.
            take.sort()
        if used[take].any() or len(take) != k:
            raise ValueError("Non-disjoint queue")
        used[take] = True
        before = link[take]
        follow = coin[take] < rho
        if quota:
            follow[rng.permutation(k)[:quota]] = False
        after = np.where(follow, suggest(labels[take], f[take], before), truth[take])
        broken = (before == truth[take]) & (after != truth[take])
        fixed = (before != truth[take]) & (after == truth[take])
        hot = high[take]
        change = dict(broken=int(broken.sum()), fixed=int(fixed.sum()),
                      high_broken=int((broken & hot).sum()), high_fixed=int((fixed & hot).sum()),
                      outside=int(((before != after) & ~hot).sum()))
        link[take] = after
        c[take] = labels[take, after]


def subsets(n, fold, direction, reps):
    rng = np.random.default_rng([1801, fold, direction])
    return np.stack([rng.choice(n, n//20, replace=False) for _ in range(reps)])


def sentinels(test, order, draws, rates):
    """Paired nested uniform samples. Average 36 losses within each held-out row."""
    x = test[:, order[0]].reshape(-1, 1)
    pools = PREV["POOLS"][np.arange(len(x)) % 10]
    _, m, d = features(test[:, order[0]], test[:, order[1]], pools)
    a, b = (np.mean(v, axis=1) for v in (d*d, d*(x-m)))
    ca, cb = (np.cumsum(v[draws], axis=1) for v in (a, b))
    for rate in rates:
        size = len(x)*rate//1000
        if size:
            yield rate, size, ca[:, size-1]/size, cb[:, size-1]/size
        else:
            yield rate, 0, np.array([]), np.array([])
    yield 1000, len(x), np.array([a.mean()]), np.array([b.mean()])


def score_alarm(path, a, b):
    """Change in MSE on fixed labels. C cancels in the paired difference."""
    first = np.zeros(len(a), dtype=int)
    run = np.zeros(len(a), dtype=int)
    for t in range(1, len(path)):
        old, new = path[t-1], path[t]
        delta = (new["weight"]-old["weight"])*(a*(new["weight"]+old["weight"])-2*b)
        run = np.where((old["current"]-new["current"] > 1e-10) & (delta > 1e-10), run+1, 0)
        first[(run == 3) & (first == 0)] = t
    return np.bincount(first, minlength=11)


def correction_rows(train, order, fold, key, quotas, draws):
    """Post hoc fixed-budget intervention. No monitoring or early stopping."""
    n = len(train)*260
    for draw in draws:
        for percent in quotas:
            q = (n//100)*percent//100
            path = list(trajectory(train, order, 1701, fold, "gap50", q, draw))
            yield dict(**key, draw=draw, percent=percent, quota=q, n=n,
                       broken=sum(r["broken"] for r in path), fixed=sum(r["fixed"] for r in path),
                       wrong=path[-1]["wrong"], weight=path[-1]["weight"])


def rebuild(cases, rates, reps, quotas, correction_draws):
    stream = runpy.run_path(str(PREV["H14"]/"weight_compute.py"))["prism_samples"]()
    samples = {key: z for key, z, scale in stream if scale == 1}
    ledger, alarms, corrections = [], [], []
    for panel in dict.fromkeys(k[0] for k in cases):
        units = sorted(u for p, ex, u in samples if p == panel and not ex)
        for j, unit in enumerate(units):
            print("H018", panel, unit, flush=True)
            test = samples[panel, "", unit]
            train = np.concatenate([samples[key] for key in sorted(samples) if key[:2] == (panel, unit)])
            for i, order in enumerate(permutations(range(3))):
                draws = subsets(len(test)*260, j, i, reps)
                reference = list(sentinels(test, order, draws, rates))
                for p, seed, scenario in cases:
                    if panel != p:
                        continue
                    key = dict(panel=p, seed=seed, scenario=scenario, unit=unit,
                               order="".join(str(v+1) for v in order))
                    path = list(trajectory(train, order, seed, j, scenario))
                    ledger.extend(dict(**key, **row) for row in path)
                    if (panel, seed, scenario) == cases[0]:
                        corrections.extend(correction_rows(train, order, j, key, quotas, correction_draws))
                    for rate, size, a, b in reference:
                        hits = score_alarm(path, a, b)
                        alarms.append(dict(**key, per_mille=rate, size=size, draws=len(a),
                                           **{f"t{t}": int(v) for t, v in enumerate(hits)}))
    return ledger, alarms, corrections
