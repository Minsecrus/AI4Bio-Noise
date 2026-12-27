"""Fixed quotas and two-stage estimation for finite, locked change lists."""
from functools import lru_cache
from math import isfinite, sqrt

from .stats import summarize

COUNTS = ("bad", "good", "neutral", "unknown")
METHODS = ("srs", "proportional", "balanced", "adaptive")


def _validate(sizes, budget):
    if not sizes or any(type(n) is not int or n < 1 for n in sizes):
        raise ValueError("每层记录数应为正整数")
    if type(budget) is not int or not len(sizes) <= budget <= sum(sizes):
        raise ValueError(f"核验预算须在 {len(sizes)} 到 {sum(sizes)} 之间，每个非空层至少抽一条")


def _apportion(cap, budget, weights, minimum):
    """Constrained largest remainders, iterating when a stratum saturates."""
    q = list(minimum)
    left = budget - sum(q)
    while left:
        active = [i for i, c in enumerate(cap) if c > q[i]]
        scale = sum(weights[i] for i in active)
        ideal = {i: left * weights[i] / scale for i in active}
        for i in active:
            add = min(cap[i]-q[i], int(ideal[i]))
            q[i] += add
            left -= add
        for i in sorted(active, key=lambda j: int(ideal[j])-ideal[j]):
            if left and q[i] < cap[i]:
                q[i] += 1
                left -= 1
    return q


@lru_cache(maxsize=512)
def _fixed(sizes, budget, method):
    # Water-fill to hit each bound, then round the free quotas together.
    weight = sizes if method == "proportional" else (1,)*len(sizes)
    remaining, active = budget, list(range(len(sizes)))
    q = [0]*len(sizes)
    while active:
        total = sum(weight[i] for i in active)
        small = [i for i in active if remaining*weight[i] < total]
        full = [i for i in active if remaining*weight[i] >= sizes[i]*total]
        if not small and not full:
            sub = _apportion([sizes[i] for i in active], remaining,
                             [weight[i] for i in active], [0]*len(active))
            for i, n in zip(active, sub):
                q[i] = n
            break
        for i in small or full:
            q[i] = 1 if small else sizes[i]
            remaining -= q[i]
        active = [i for i in active if not q[i]]
    return tuple(q)


def allocate(sizes, budget, method="proportional", weights=None):
    _validate(sizes, budget)
    if method == "srs":
        if len(sizes) != 1:
            raise ValueError("简单随机须先合并为一层")
        return [budget]
    if method == "adaptive":
        if not weights or len(weights) != len(sizes) or not all(isfinite(x) and x > 0 for x in weights):
            raise ValueError("须提供各层的正权重")
        return _apportion(sizes, budget, weights, [1]*len(sizes))
    if method not in ("balanced", "proportional"):
        raise ValueError("未知的抽样方式")
    return list(_fixed(tuple(sizes), budget, method))


@lru_cache(maxsize=512)
def _pilot(sizes, budget):
    minimum = [min(2, n) for n in sizes]
    required = sum(min(3, n) for n in sizes)
    if budget < required:
        raise ValueError(f"两阶段抽样至少需要 {required} 个名额")
    cap = [n-1 if n > 2 else n for n in sizes]
    target = min(sum(cap), max(sum(minimum), budget//5))
    return tuple(_apportion(cap, target, sizes, minimum))


def pilot_quotas(sizes, budget):
    _validate(sizes, budget)
    return list(_pilot(tuple(sizes), budget))


def followup(sizes, budget, pilot):
    first = pilot_quotas(sizes, budget)
    left = [n-q for n, q in zip(sizes, first)]
    weights = []
    for n, k, p, r in zip(sizes, first, pilot, left, strict=True):
        if (p["size"] != n or any(type(p[a]) is not int or p[a] < 0 for a in COUNTS)
                or sum(p[a] for a in COUNTS) != k):
            raise ValueError("试抽结果与锁定配额不符")
        if r:
            # One pseudocount per outcome. Retain full variability for unresolved rows.
            mu = (p["bad"]-p["good"])/(k+3)
            second = (p["bad"]+p["good"]+p["unknown"]+2)/(k+3)
            weights.append(r*sqrt(second-mu**2))
    if not weights:
        return [0]*len(sizes)
    q = iter(allocate([n for n in left if n], budget-sum(first), "adaptive", weights))
    return [next(q) if n else 0 for n in left]


def evaluate(groups, *, alpha=0.05, tolerance=0, pilot=None):
    """Condition on the pilot and estimate the rest from fresh random draws."""
    if pilot is None:
        return summarize(groups, alpha=alpha, tolerance=tolerance)
    parts = []
    for i, (g, p) in enumerate(zip(groups, pilot, strict=True)):
        if p["name"] != g["name"] or p["size"] != g["size"]:
            raise ValueError("试抽与追加核验的分层不匹配")
        if any(type(g[a]) is not int or type(p[a]) is not int or g[a] < p[a] or p[a] < 0 for a in COUNTS):
            raise ValueError("两轮核验计数不符")
        k = sum(p[a] for a in COUNTS)
        parts.append(dict(name=f"{i}:pilot", size=k, **{a: p[a] for a in COUNTS}))
        if k != g["size"]:
            parts.append(dict(name=f"{i}:rest", size=g["size"]-k, **{a: g[a]-p[a] for a in COUNTS}))
        elif any(g[a] != p[a] for a in COUNTS):
            raise ValueError("试抽已覆盖全层")
    result = summarize(parts, alpha=alpha, tolerance=tolerance)
    detail = iter(result["groups"])
    combined = []
    for g in groups:
        first = next(detail)
        k = first["size"]
        rest = next(detail) if k < g["size"] else None
        row = dict(g, sampled=sum(g[a] for a in COUNTS), pilot=k)
        for field in ("estimate", "bad_estimate", "good_estimate"):
            row[field] = None if g["unknown"] else first[field]+(rest[field] if rest else 0)
        combined.append(row)
    result["groups"] = combined
    return result
