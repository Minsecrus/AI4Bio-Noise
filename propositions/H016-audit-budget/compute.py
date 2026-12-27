"""Build balanced audit queues from H014. No endpoint is used in the ranking function."""
from itertools import combinations, permutations
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
H14 = HERE.parent/"H014-replicate-generalization"
H15 = HERE.parent/"H015-error-structure"
P = runpy.run_path(str(H15/"analyze.py"))
distances = runpy.run_path(str(H15/"compute.py"))["distances"]
N, K, EPS = 24180, 241, 1e-10
SUBSETS = list(combinations(range(10), 8))
POOLS = np.array([[s for s in SUBSETS if i in s] for i in range(10)])
OTHERS = np.array([[[j for j in s if j != i] for s in SUBSETS if i in s] for i in range(10)])
METHODS = ("value", "distance", "disagreement")
FIELDS = ("hits", "worse", "benefit", "harm", "false_cost")


def design(seed, n=N):
    rng = np.random.default_rng(seed)
    blocks = rng.permutation(n).reshape(10, -1)
    offset = rng.integers(0, 252, size=n)
    priority = rng.permutation(n)
    return blocks, offset, priority


def select(score, k, priority):
    """Top k by observable score, then lower independent tie rank."""
    cutoff = np.partition(score, -k)[-k]
    above = np.flatnonzero(score > cutoff)
    tied = np.flatnonzero(score == cutoff)
    if len(above)+len(tied) != k:
        tied = tied[np.argsort(priority[tied])[:k-len(above)]]
    return np.concatenate((above, tied))


def scores(value, distance, prediction, feature):
    return np.abs(value), distance, np.abs(prediction-feature)


def potentials(z, w, v, order):
    """One training/query/test order, 36 subsets per row. Columns are ID sorted."""
    a, b, t = order
    train, query, y = z[:, a], z[:, b], z[:, t].reshape(-1, 1)
    d = distances(train, query).reshape(-1, 10)
    n = len(y)
    row = np.arange(n)
    self_id = row % 10
    x = train.reshape(-1, 10)
    old = x[row//10, self_id]
    pools = POOLS[self_id]
    labels = x[row[:, None, None]//10, pools]
    mean = labels.mean(axis=-1)
    nearest = d[row[:, None, None], pools].argmin(axis=-1)
    nn = np.take_along_axis(labels, nearest[..., None], axis=-1)[..., 0]
    feature = mean+v*(nn-mean)
    right = mean+w*(old[:, None]-mean)
    loss = (right-y)**2
    # Conditional expected cost if a checked, initially correct link is changed.
    all_loss = (mean[..., None]+w[..., None]*(labels-mean[..., None])-y[..., None])**2
    false_cost = (all_loss.sum(axis=-1)-8*loss)/7
    via_variance = (8/7)*((mean-y)**2+w*w*labels.var(axis=-1)-loss)
    np.testing.assert_allclose(false_cost, via_variance, rtol=1e-12, atol=2e-12)
    return dict(x=x, d=d, old=old, y=y[:, 0], w=w[:, 0], mean=mean, feature=feature,
                right=right, clean=loss, false_cost=false_cost,
                feature_mse=float(((feature-y)**2).mean()))


def queue(base, index):
    """A realized row for each query, with separate fields for evaluation."""
    n = len(index)
    i = np.arange(n)
    cell = i % 10
    subset, slot = np.divmod(index, 7)
    other = OTHERS[cell, subset, slot]
    x = base["x"][i//10, other]
    m = base["mean"][i, subset]
    feature = base["feature"][i, subset]
    pred = m+base["w"]*(x-m)
    original = scores(base["old"], base["d"][i, cell], base["right"][i, subset], feature)
    replaced = scores(x, base["d"][i, other], pred, feature)
    delta = (pred-base["y"])**2-base["clean"][i, subset]
    return original, replaced, delta, base["false_cost"][i, subset]


def audit(original, replaced, delta, cost, changed, priority, k=K):
    """Return sums; random sampling is integrated conditional on this realized queue."""
    n = len(delta)
    mask = np.zeros(n, dtype=bool)
    mask[changed] = True
    d = delta[changed]
    stats = np.empty((4, 5))
    stats[0] = np.array([len(d), (d < -EPS).sum(), np.maximum(d, 0).sum(),
                         np.maximum(-d, 0).sum(), cost.sum()-cost[changed].sum()])*(k/n)
    for r, (a, b) in enumerate(zip(original, replaced, strict=True), 1):
        observed = a.copy()
        observed[changed] = b[changed]
        checked = select(observed, k, priority)
        hit = mask[checked]
        gain = delta[checked[hit]]
        stats[r] = (len(gain), (gain < -EPS).sum(), np.maximum(gain, 0).sum(),
                    np.maximum(-gain, 0).sum(), cost[checked[~hit]].sum())
    return d.sum(), stats


def simulate(base, seed):
    """Keep the two types of queue separate. The 10 uniform masks partition each round."""
    blocks, offset, priority = design(seed)
    magnitude = np.abs(base["old"])
    ranked = np.argsort(-magnitude, kind="stable")
    high = ranked[:N//10]
    if magnitude[high[-1]] <= magnitude[ranked[N//10]]:
        raise ValueError("Tied extreme cutoff")
    # Full target groups guarantee that even a wrong pointer returns an extreme value.
    full = int(np.all(magnitude.reshape(-1, 10) >= magnitude[high[-1]], axis=1).sum())
    sums = np.zeros((2, 4, 5))
    damage = np.zeros(2)
    for r in range(252):
        potential = queue(base, (offset+r) % 252)
        for subset in blocks:
            loss, stats = audit(*potential, subset, priority)
            sums[0] += stats
            damage[0] += loss
        loss, stats = audit(*potential, high, priority)
        sums[1] += stats
        damage[1] += loss
    clean = float(base["clean"].mean())
    np.testing.assert_allclose(damage[0]/(2520*N), base["false_cost"].mean()/10, atol=1e-12)
    np.testing.assert_allclose(damage[1]/(252*N), base["false_cost"][high].mean()/10, atol=1e-12)
    for j, (scenario, batches) in enumerate([("uniform", 2520), ("extreme", 252)]):
        for method, values in zip(("random", *METHODS), sums[j], strict=True):
            yield dict(seed=seed, scenario=scenario, method=method, batches=batches, full_groups=full, clean=clean,
                       feature=base["feature_mse"], before=clean+damage[j]/(N*batches),
                       **dict(zip(FIELDS, values/batches, strict=True)))


def rebuild(seeds):
    weights = P["weights"]()
    stream = runpy.run_path(str(H14/"weight_compute.py"))["prism_samples"]()
    samples = {(panel, unit): x for (panel, omit, unit), x, scale in stream if not omit and scale == 1}
    if weights.keys() != samples.keys():
        raise ValueError("H014 panels changed")
    for panel in P["PANELS"]:
        keys = [key for key in sorted(samples) if key[0] == panel]
        if any(len(samples[key]) != weights[key][0] for key in keys):
            raise ValueError("H014 groups changed")
        z = np.concatenate([samples[key] for key in keys])
        if z.shape != (93, 3, 26, 10):
            raise ValueError("Unexpected panel shape")
        w, v = [np.concatenate([np.full((len(samples[key])*260, 1), weights[key][j])
                                for key in keys]) for j in (1, 2)]
        for order in permutations(range(3)):
            name = "".join(str(i+1) for i in order)
            base = potentials(z, w, v, order)
            for seed in seeds:
                print("H016", panel, name, seed, flush=True)
                for row in simulate(base, seed):
                    yield dict(panel=panel, order=name, **row)
