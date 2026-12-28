"""Arithmetic on released model scores only. Order throughout is KO1..3, WT1..3."""
from itertools import product
from math import fsum
from statistics import variance

CUTS = (1, 5, 10)
FOLDS = tuple(product(range(3), repeat=2))
ORDER = [s+str(j) for s in ("ko", "wt") for j in (1, 2, 3)]
FIELDS = "wt ko target estimate target2 estimate2 cross".split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def call(v, inclusive):
    def merge(a):
        supported = min(a) >= .5 if inclusive else min(a) > .5
        return 1.0 if supported else fsum(a)/3
    k, w = merge(v[:3]), merge(v[3:])
    require(k > 0, "zero denominator in classification")
    return w > .5 and w/k > 1.5


def keep(depths, cut, w, k, rule):
    if rule == "all_six":
        return min(depths) >= cut
    require(rule == "other_four", rule)
    return all(c >= cut for i,c in enumerate(depths) if i not in (w+3,k))


def sums(values, w, k, overall_wt=None):
    wt = [v[3+w] for v in values]
    ko = [v[k] for v in values]
    y = [a-b for a,b in zip(wt,ko)]
    kw = [(i+3) for i in range(3) if i != w]
    kk = [i for i in range(3) if i != k]
    prior = [(v[kk[0]]+v[kk[1]])/2 for v in values]
    x = [(v[kw[0]]+v[kw[1]])/2-a for v,a in zip(values,prior)]
    out = dict(n=len(values), wt=fsum(wt), ko=fsum(ko), target=fsum(y), estimate=fsum(x),
               target2=fsum(t*t for t in y), estimate2=fsum(t*t for t in x),
               cross=fsum(a*b for a,b in zip(x,y)))
    out["wt_sse_saved"] = (fsum((t-overall_wt)**2-(t-p)**2 for t,p in zip(wt,prior))
                           if overall_wt is not None else "")
    return out


def per_site(v):
    """Nine-fold mean losses from a single row, independent of the fold implementation."""
    wt, ko = fsum(v[3:])/3, fsum(v[:3])/3
    spread = variance(v[3:])+variance(v[:3])
    return wt, ko, wt-ko, (wt-ko)**2+2*spread/3, 1.5*spread


def band(depth):
    # 1-4, 5-9, 10-19, 20-39, ... . Intervals nest both sensitivity cutoffs.
    return 1 if depth < 5 else 5 << ((depth//5).bit_length()-1)


def settings():
    for cut in CUTS:
        for rule in (("all_six",) if cut == 1 else ("all_six","other_four")):
            for w,k in FOLDS:
                yield cut, rule, w, k
