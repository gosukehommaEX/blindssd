"""Reference values for canary_post() (Gould and Wang, 2017; binomial
likelihood, metric "ratio") with a control prior Beta(a, b) whose first
shape parameter is below 1 (cases CS1 to CS3), for which canary_post()
integrates over the normal quantile of the prior of p_c.

The posterior is integrated on (s, v) = (log p_c, log R) with composite
Gauss-Legendre rules: s on [-60, 0) (dense panels on [-15, 0)), and for
each node of s, v on [mu - 12 sd, min(mu + 12 sd, -s)] (the truncation
R p_c <= 1 of the prior of R), split exactly at log(crit). The prior
density of s is p_c^a (1 - p_c)^(b - 1) / B(a, b). Below s = -60 the
likelihood is 1 up to about 1e-19 when there is no event, so the prior
mass I(exp(-60); a, b) of p_c is added with the prior distribution of R;
with events, the contribution below s = -60 is below exp(-60 y) and is
left out. Case C1 of ref_canary.py is recomputed in the same way as a
check of the method. The computation is repeated with twice as many
nodes, and the largest change is reported. Output:
ref_canary_shape_below1.json.
"""
import json
import numpy as np
from scipy import special, stats
from scipy.optimize import brentq

CASES = [
    # no event: the posterior of p_c keeps the heavy left tail of the prior
    {"id": "CS1", "y": 0, "n": 100, "k": 1, "prior_c": [0.01, 20],
     "crit": 1.0},
    {"id": "CS2", "y": 3, "n": 100, "k": 1, "prior_c": [0.01, 20],
     "crit": 1.0},
    {"id": "CS3", "y": 2, "n": 150, "k": 2, "prior_c": [0.5, 50],
     "crit": 2.0},
    # case C1 of ref_canary.py (check of the method)
    {"id": "C1", "y": 12, "n": 100, "k": 1, "prior_c": [1, 49],
     "crit": 1.0, "check_only": True},
]
S0 = -60.0


def lnorm_default(mean=1.0, lo=0.1, hi=10.0, p=0.95):
    def f(s):
        mu = np.log(mean) - s * s / 2
        return (stats.norm.cdf((np.log(hi) - mu) / s) -
                stats.norm.cdf((np.log(lo) - mu) / s) - p)
    s = brentq(f, 1e-3, 10, xtol=1e-15)
    return np.log(mean) - s * s / 2, s


def gl(a, b, q):
    """Gauss-Legendre rule on [a, b] for arrays a, b (one rule per row)."""
    x, w = np.polynomial.legendre.leggauss(q)
    a = np.asarray(a)[:, None]
    b = np.asarray(b)[:, None]
    return (b - a) / 2 * x + (b + a) / 2, (b - a) / 2 * w


def panels(edges, q):
    e = np.asarray(edges)
    X, W = gl(e[:-1], e[1:], q)
    return X.ravel(), W.ravel()


def compute(cs, mu, sd, scale):
    Y, N, k = cs["y"], cs["n"], cs["k"]
    a, b = cs["prior_c"]
    n1 = int(round(k / (k + 1) * N))
    n0 = N - n1
    xs = np.arange(max(0, Y - n0), min(Y, n1) + 1)
    lc = (special.gammaln(n1 + 1) - special.gammaln(xs + 1) - special.gammaln(n1 - xs + 1)
          + special.gammaln(n0 + 1) - special.gammaln(Y - xs + 1)
          - special.gammaln(n0 - Y + xs + 1))
    edges = np.concatenate([np.linspace(S0, -15, 45 * scale + 1)[:-1],
                            np.linspace(-15, 0, 300 * scale + 1)])
    s, ws = panels(edges, 16)
    lprior_s = a * s + (b - 1) * np.log1p(-np.exp(s)) - special.betaln(a, b)
    lo = mu - 12 * sd
    hi = np.minimum(mu + 12 * sd, -s)
    lcrit = np.log(cs["crit"])
    qv = 200 * scale
    tot = num = mpc = 0.0
    for part in (0, 1):
        # part 0: v below log(crit); part 1: v above log(crit)
        if part == 0:
            pa, pb = np.full_like(s, lo), np.minimum(hi, lcrit)
        else:
            pa, pb = np.maximum(lo, np.minimum(lcrit, hi)), hi
        V, WV = gl(pa, pb, qv)
        S = s[:, None]
        with np.errstate(divide="ignore", invalid="ignore"):
            lpt = S + V
            l1pt = np.log1p(-np.exp(np.minimum(lpt, 0)))
            l1pc = np.log1p(-np.exp(S))
            terms = [lc[i] + x * lpt + (n1 - x) * l1pt + (Y - x) * S +
                     (n0 - Y + x) * l1pc for i, x in enumerate(xs)]
            ll = np.logaddexp.reduce(np.stack(terms), axis=0)
            lpv = (stats.norm.logpdf(V, mu, sd) -
                   stats.norm.logcdf((-S - mu) / sd))
        L = ll + lpv + lprior_s[:, None]
        f = np.exp(L) * WV * ws[:, None]
        f[~np.isfinite(f)] = 0.0
        tot += f.sum()
        mpc += (f * np.exp(S)).sum()
        if part == 1:
            num += f.sum()
    tail = 0.0
    if Y == 0:
        tail = special.betainc(a, b, np.exp(S0))
        p_tail = stats.norm.sf((lcrit - mu) / sd)
        num += tail * p_tail
        mpc += a / (a + b) * special.betainc(a + 1, b, np.exp(S0))
        tot += tail
    return {"prob": num / tot, "mean_p_c": mpc / tot,
            "tail_mass": tail / tot}


mu, sd = lnorm_default()
results = []
for cs in CASES:
    r1 = compute(cs, mu, sd, 1)
    r2 = compute(cs, mu, sd, 2)
    change = max(abs(r2[key] - r1[key]) for key in ("prob", "mean_p_c"))
    out = {"id": cs["id"], "y": cs["y"], "n": cs["n"], "k": cs["k"],
           "prior_c": cs["prior_c"], "crit": cs["crit"],
           "prob": r2["prob"], "mean_p_c": r2["mean_p_c"],
           "tail_mass": r2["tail_mass"], "change": change}
    if cs.get("check_only"):
        out["check_only"] = True
    results.append(out)
    print(cs["id"], {key: out[key] for key in ("prob", "mean_p_c", "tail_mass", "change")})
json.dump({"metric_prior": [mu, sd], "results": results},
          open("ref_canary_shape_below1.json", "w"), indent=1)
