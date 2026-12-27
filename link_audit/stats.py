"""Single-batch estimates for stratified simple random samples without replacement."""

from decimal import Context, Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
from functools import lru_cache
from math import ceil, floor, inf, isfinite, nextafter


_COUNTS = ("bad", "good", "neutral", "unknown")


def _design(sizes, quotas, alpha):
    if not isinstance(sizes, (list, tuple)) or not isinstance(quotas, (list, tuple)):
        raise ValueError("sizes、quotas 须为等长的非空整数序列")
    if not sizes or len(sizes) != len(quotas):
        raise ValueError("每层都需要总体量和样本量")
    if type(alpha) not in (int, float) or not 0 < alpha < 1:
        raise ValueError("alpha 须在 0 与 1 之间")
    for size, quota in zip(sizes, quotas):
        if type(size) is not int or type(quota) is not int or not 1 <= quota <= size:
            raise ValueError("每层须满足 1 ≤ 整数样本量 ≤ 整数总体量")
    return tuple(sizes), tuple(quotas), alpha


@lru_cache(maxsize=512)
def _margin(sizes, quotas, alpha):
    """Upper-round the concentration margin before any integer endpoint rounding."""
    with localcontext(Context(prec=40, rounding=ROUND_CEILING)) as ctx:
        variance_bound = Decimal(0)
        for size, quota in zip(sizes, quotas):
            draws = min(quota, size - quota)
            variance_bound += Decimal(size * draws * (size - draws + 1)) / (quota * quota)
        if not variance_bound:
            return 0.0
        # Decimal ln and sqrt use nearest rounding even in a directed context.
        log_term = ctx.ln(Decimal(2) / Decimal(alpha)).next_plus()
        margin = ctx.sqrt(2 * variance_bound * log_term).next_plus()
        value = float(margin)
        return nextafter(value, inf) if value < margin else value


def radius(sizes, quotas, alpha=0.05):
    """Bound half the final interval length, assuming all sampled IDs are resolved."""
    sizes, quotas, alpha = _design(sizes, quotas, alpha)
    # The deterministic interval has its own center. Never use this minimum
    # as a margin about the weighted estimate.
    missing = sum(sizes) - sum(quotas)
    cap = float(missing)
    if cap < missing:
        cap = nextafter(cap, inf)
    return min(cap, _margin(sizes, quotas, alpha))


def _estimates(bad, good, unknown):
    if unknown:
        return dict(estimate=None, bad_estimate=None, good_estimate=None)
    return dict(estimate=float(bad - good), bad_estimate=float(bad), good_estimate=float(good))


def summarize(groups, *, alpha=0.05, tolerance=0):
    """Estimate total wrong-link change. Only the interval determines the decision."""
    if not isinstance(groups, (list, tuple)) or not groups:
        raise ValueError("至少需要一个已抽样的层")
    if type(tolerance) is not int and (type(tolerance) is not float or not isfinite(tolerance)):
        raise ValueError("tolerance 须为有限数值")
    names, sizes, quotas = set(), [], []
    for group in groups:
        if not isinstance(group, dict):
            raise ValueError("每层须为字典")
        name = group.get("name")
        if not isinstance(name, str) or not name.strip() or name in names:
            raise ValueError("层名须为非空且唯一的字符串")
        names.add(name)
        if any(type(group.get(k)) is not int or group[k] < 0 for k in _COUNTS):
            raise ValueError("每层 bad、good、neutral、unknown 须为非负整数")
        sizes.append(group.get("size"))
        quotas.append(sum(group[k] for k in _COUNTS))
    sizes, quotas, alpha = _design(sizes, quotas, alpha)
    counts = {k: sum(group[k] for group in groups) for k in _COUNTS}
    n, sampled = sum(sizes), sum(quotas)
    details = []
    bad = good = unknown = Fraction(0)
    for group, size, quota in zip(groups, sizes, quotas):
        b = Fraction(size * group["bad"], quota)
        g = Fraction(size * group["good"], quota)
        bad += b
        good += g
        unknown += Fraction(size * group["unknown"], quota)
        details.append({**group, "sampled": quota, **_estimates(b, g, group["unknown"])})

    # All possible resolutions of the missing labels are covered simultaneously
    # by enclosing the one sample estimate that would use their actual labels.
    margin = Fraction(_margin(sizes, quotas, alpha))
    resolved_change = counts["bad"] - counts["good"]
    unresolved = n - sampled + counts["unknown"]
    low = max(resolved_change - unresolved, ceil(bad - good - unknown - margin))
    high = min(resolved_change + unresolved, floor(bad - good + unknown + margin))
    decision = "hold" if low > tolerance else "pass" if high <= tolerance else "uncertain"
    return dict(n=n, sampled=sampled, **counts, **_estimates(bad, good, counts["unknown"]),
                low=low, high=high, decision=decision, groups=details,
                alpha=alpha, tolerance=tolerance)
