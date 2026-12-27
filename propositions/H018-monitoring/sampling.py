"""Finite-population first alarm distribution. Only NumPy plus the standard library."""
from functools import lru_cache
from math import comb
import numpy as np


@lru_cache(None)
def critical(f):
    """Least b such that the fair-binomial upper tail is <= 1/200."""
    b = f+1
    term = comb(b+f, f)
    tail = sum(comb(b+f, j) for j in range(f+1))
    while 200*tail > 1 << (b+f):
        # Pascal's identity for sum_{j=0..f} C(b+f, j).
        tail = 2*tail-term
        b += 1
        term = term*(b+f)//b
    return b


def binomial(n, p):
    """Build from the mode to avoid underflow at either endpoint."""
    mode = int((n+1)*p)
    values = np.ones(n+1)
    j = np.arange(mode, 0, -1, dtype=float)
    values[:mode] = np.cumprod((j/(n+1-j))*((1-p)/p))[::-1]
    j = np.arange(mode+1, n+1, dtype=float)
    values[mode+1:] = np.cumprod(((n+1-j)/j)*(p/(1-p)))
    return values/values.sum()


def extend(mass, n, p, m):
    """Convolve on axis zero. Ignore tails far below the conservation tolerance."""
    if not n:
        return mass
    kernel = binomial(n, p)
    stop = int(np.flatnonzero(kernel >= 1e-23)[-1])+1
    out = np.zeros((min(len(mass)+stop-1, m+1), mass.shape[1]))
    for j, value in enumerate(kernel[:min(stop, len(out))]):
        if value >= 1e-23:
            size = min(len(mass), len(out)-j)
            out[j:j+size] += value*mass[:size]
    return out


def first_hits(population, m, events, seats=0):
    """Each event is (new broken, new fixed, newly changed outside sampled stratum).
    T fixed-size batches are disjoint. For online verification seats is batch size.
    """
    if not 0 < m < population or (seats and len(events)*seats != population):
        raise ValueError("Bad sampling frame")
    if sum(b+f for b, f, _ in events) > population or any(min(e) < 0 for e in events):
        raise ValueError("Invalid disjoint changes")
    first = np.zeros(len(events))
    B = F = u = 0
    possible = False
    for b, f, out in events:
        B += b
        u += out
        possible |= min(m, B)-u >= critical(0)
    if not possible:
        return first, float(m)
    p = m/population
    normalizer = binomial(population, p)[m]
    mass = np.ones((1, 1))
    B = F = u = 0
    paid = 0.
    forward = m/len(events) if seats else 0.
    for t, (b, f, out) in enumerate(events, 1):
        B += b
        F += f
        u += out
        # Independent Bernoulli draws for changes thus far on surviving paths.
        mass = extend(extend(mass, b, p, m).T, f, p, m).T
        i, j = np.ogrid[:mass.shape[0], :mass.shape[1]]
        d = i+j
        rem = population-B-F
        pending = binomial(rem, p)
        # Condition on m sampled in total, including as yet unclassified rows.
        valid = (d <= m) & (m-d <= rem)
        prob = mass*np.where(valid, pending[np.clip(m-d, 0, rem)], 0.)/normalizer
        if abs(prob.sum()+first.sum()-1.) > 1e-10:
            raise ArithmeticError("Probability mass mismatch")
        thresholds = np.array([critical(k) for k in range(mass.shape[1])])
        stop = i >= thresholds[None, :]+u
        first[t-1] = prob[stop].sum()
        mass[stop | ~valid] = 0.
        if seats:
            sampled = d[stop]
            fraction = (t*seats-B-F)/rem if rem else 0.
            paid += np.sum(prob[stop]*(sampled+(m-sampled)*fraction))
            if t < len(events):
                prob[stop] = 0.
                forward += np.sum(prob*(m-d))*seats/rem
        # Unconditioned live mass can be trimmed only at the far tails.
        support = mass >= 1e-23
        if not support.any():
            break
        r, c = (int(np.flatnonzero(support.any(axis=k))[-1])+1 for k in (1, 0))
        mass = mass[:r, :c]
    if not seats:
        return first, float(m)
    paid += m*max(0., 1.-first.sum())
    if abs(paid-forward) > 1e-8:
        raise ArithmeticError("First-hit spending mismatch")
    return first, float(paid)


def replay(path, rates, methods):
    n = int(path[0]["n"])
    k = n//100
    for method in methods:
        high = method == "high"
        prefix = "high_" if high else ""
        events = [(int(r[prefix+"broken"]), int(r[prefix+"fixed"]), int(r["outside"]) if high else 0)
                  for r in path[1:]]
        seats = k if method == "audit" else 0
        population = n//5 if high else 10*k if seats else n
        for rate in rates:
            m = n*rate//1000
            hits, cost = first_hits(population, m, events, seats)
            yield dict(method=method, per_mille=rate, population=population, budget=m, paid=cost,
                       **{f"t{t}": v for t, v in enumerate(hits, 1)})
