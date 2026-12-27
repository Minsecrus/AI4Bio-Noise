"""Enumerate every eligible subset and wrong pointer from the cached H014 panels."""
from itertools import combinations, permutations
from pathlib import Path
import runpy

import numpy as np

H14 = Path(__file__).resolve().parents[1] / "H014-replicate-generalization"
ORDERS = list(permutations(range(3)))
A, B, T = np.array(ORDERS).T
SUBSETS = np.array(list(combinations(range(10), 8)))
WRONG = np.array([[tuple(j for j in s if j != i) for s in SUBSETS if i in s] for i in range(10)])
DEST = ("random", "near", "opposite")


def distances(x, query):
    """Return order x target x query cell x training cell. Never add the target term."""
    sq = (query[..., None] - x[..., None, :])**2
    d = np.zeros_like(sq)
    d[:, 1:] = sq[:, :-1].cumsum(axis=1)
    d[:, :-1] += sq[:, :0:-1].cumsum(axis=1)[:, ::-1]
    return d


def block(z, w, v):
    """Evaluate one group. Collapse its 36 subsets per query only after scoring."""
    if z.shape[0] != 3 or z.shape[1] < 2 or z.shape[2] != 10 or not np.isfinite(z).all():
        raise ValueError("Expected complete repeats for ten cells")
    x, query, y = z[A], z[B], z[T]
    d = distances(x, query)
    # Each subset is ID-sorted. Map its eight queries to their 36 eligible subsets.
    pool = x[..., SUBSETS]
    mean = pool.mean(axis=-1, keepdims=True)
    spread = np.abs(pool-mean)
    ties = spread == spread.max(axis=-1, keepdims=True)
    local = .8*ties/ties.sum(axis=-1, keepdims=True)
    subset, col = np.array([np.where(SUBSETS == i) for i in range(10)]).transpose(1, 0, 2)
    local = local[..., subset, col]
    m = mean[..., 0][..., subset]
    old = x[..., None]
    truth = y[..., None]
    correct = m+w*(old-m)
    clean = (correct-truth)**2

    # Stable distance ties between the correct ID and any other ID.
    other = x[..., WRONG]
    dist = np.take_along_axis(d[..., None, :], WRONG[None, None], axis=-1)
    j = dist.argmin(axis=-1, keepdims=True)
    nearest = np.take_along_axis(other, j, axis=-1)[..., 0]
    nearest_id = np.take_along_axis(WRONG[None, None], j, axis=-1)[..., 0]
    nearest_d = np.take_along_axis(dist, j, axis=-1)[..., 0]
    same_d = np.diagonal(d, axis1=-2, axis2=-1)
    same = same_d[..., None]
    use_self = (same < nearest_d) | ((same == nearest_d) & (np.arange(10)[:, None] < nearest_id))
    feature = (m+v*(np.where(use_self, old, nearest)-m)-truth)**2

    wrong = m[..., None]+w*(other-m[..., None])
    extra = (wrong-truth[..., None])**2-clean[..., None]
    far = np.abs(other-old[..., None]).argmax(axis=-1, keepdims=True)
    delta = [extra.mean(axis=-1), np.take_along_axis(extra, j, axis=-1)[..., 0],
             np.take_along_axis(extra, far, axis=-1)[..., 0]]
    # A second computation via simple random sampling of seven out of nine differences.
    diff = x[..., None, :]-old
    mu, nu = diff.sum(axis=-1)/9, (diff**2).sum(axis=-1)/9
    analytic = 2*w*(x-y)*mu + w*w*nu + w*(1-w)*(nu+27*mu**2)/16
    np.testing.assert_allclose(analytic, delta[0].mean(axis=-1), rtol=1e-12, atol=2e-12)
    np.testing.assert_allclose(local.sum(axis=(-1, -2)), 36, rtol=1e-13)
    out = dict(abs_old=np.abs(x), distance=same_d, clean=clean.mean(axis=-1),
               feature=feature.mean(axis=-1), shift2=w*w*nu,
               interaction=2*((correct-truth)*(wrong-correct[..., None]).mean(axis=-1)).mean(axis=-1))
    np.testing.assert_allclose(analytic, out["shift2"]+out["interaction"], atol=2e-12, rtol=1e-12)
    for name, loss in zip(DEST, delta, strict=True):
        out[name] = loss.mean(axis=-1)
        out["local_"+name] = (local*loss).mean(axis=-1)
    return {k: a.reshape(len(ORDERS), -1) for k, a in out.items()}


def top(scores):
    n = scores.shape[1]
    if n % 10:
        raise ValueError("A tenth must be integral")
    chosen = np.zeros_like(scores, dtype=bool)
    rank = np.argsort(-scores, axis=1, kind="stable")
    np.put_along_axis(chosen, rank[:, :n//10], True, axis=1)
    return chosen


def budgets(panel, data):
    """Store compact prefix certificates, with the adjacent integers around each first loss."""
    cost = data["random"]
    n = cost.shape[1]
    clean, feature = data["clean"].mean(), data["feature"].mean()
    curves = {}
    knots = {round(i*n/100) for i in range(101)}
    knots.update(round(i*n/1000) for i in range(101))
    for name, score in [("upper", cost), ("lower", -cost), ("extreme", data["abs_old"])]:
        order = np.argsort(-score, axis=1, kind="stable")
        selected = np.take_along_axis(cost, order, axis=1)
        curve = clean+np.r_[0., selected.mean(axis=0).cumsum()]/n
        if name != "lower":
            hits = np.flatnonzero(curve > feature+1e-10)
            if len(hits):
                knots.update([int(hits[0])-1, int(hits[0])])
        curves[name] = curve
        if name == "upper":
            k = n//10
            t = selected[:, k-1, None]
            dual = k*t[:, 0]+np.maximum(cost-t, 0).sum(axis=1)
            np.testing.assert_allclose(dual, selected[:, :k].sum(axis=1), rtol=1e-12)
    if np.any(curves["lower"] > curves["extreme"]+1e-10) or np.any(curves["extreme"] > curves["upper"]+1e-10):
        raise ValueError("Invalid bounds")
    best = {name: np.maximum.accumulate(curve) for name, curve in curves.items()}
    for k in sorted(knots):
        yield dict(panel=panel, k=k, **{name: curve[k] for name, curve in curves.items()},
                   peak_extreme=best["extreme"][k], peak_upper=best["upper"][k])


def summarize(panel, units, data, reference):
    plate = np.array(units)
    by_plate = {p: plate == p for p in sorted(set(units))}
    old, hard = top(data["abs_old"]), top(data["distance"])
    cluster = np.broadcast_to(np.arange(len(plate)) % 10 == 0, old.shape)
    for r, (a, b, t) in enumerate(ORDERS):
        np.testing.assert_array_equal(old[r], old[ORDERS.index((a, t, b))])
        np.testing.assert_array_equal(hard[r], hard[ORDERS.index((b, a, t))])
    if reference is None:
        reference = old
    units_table, omissions = [], []
    for p, inside in by_plate.items():
        stratified = top(data["abs_old"][:, inside])
        keep = ~inside
        refill = top(data["abs_old"][:, keep])
        omissions.append(dict(panel=panel, omitted=p, n=int(keep.sum()),
                              changed_count=int(refill.sum()),
                              increment=(data["random"][:, keep]*refill).mean()))
        for r, order in enumerate(ORDERS):
            d = {k: a[r, inside] for k, a in data.items()}
            masks = dict(uniform=.1, extreme=old[r, inside], hard=hard[r, inside],
                         cluster=cluster[r, inside])
            row = dict(panel=panel, unit=p, order="".join(str(i+1) for i in order), n=len(d["clean"]),
                       clean=d["clean"].mean(), feature=d["feature"].mean())
            for name, mask in masks.items():
                row[name+"_count"] = len(d["clean"])//10 if name == "uniform" else int(mask.sum())
                for target in DEST:
                    row[name+"_"+target] = (mask*d[target]).mean()
                for term in ("shift2", "interaction"):
                    row[name+"_"+term] = (mask*d[term]).mean()
            for target in DEST:
                row["local_"+target] = d["local_"+target].mean()
            row["within_plate"] = (stratified[r]*d["random"]).mean()
            row["published_mask"] = (reference[r, inside]*d["random"]).mean()
            units_table.append(row)
    return units_table, omissions, old


def rebuild(weights):
    samples = runpy.run_path(str(H14/"weight_compute.py"))["prism_samples"]
    panels = {}
    for (panel, excluded, unit), x, scale in samples():
        if excluded:
            continue
        if scale != 1 or x.shape[1:] != (3, 26, 10) or len(x) != weights[panel, unit][0]:
            raise ValueError("H014 sample changed")
        panels[panel, unit] = x
    if panels.keys() != weights.keys():
        raise ValueError("Mismatched test units")
    tables = {"units": [], "omissions": [], "budgets": []}
    reference = None
    for panel in ("prism", "prism_mfi"):
        units, blocks = [], []
        for key in sorted(panels):
            if key[0] == panel:
                for z in panels[key]:
                    blocks.append(block(z, *weights[key][1:]))
                    units.extend([key[1]]*260)
        data = {k: np.concatenate([b[k] for b in blocks], axis=1) for k in blocks[0]}
        rows, loo, reference = summarize(panel, units, data, reference)
        tables["units"].extend(rows)
        tables["omissions"].extend(loo)
        tables["budgets"].extend(budgets(panel, data))
    return tables
