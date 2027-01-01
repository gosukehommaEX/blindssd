"""Reference values for multibin_post() where the integrand of the control
probability is not negligible at a limit of the integral.

Cases K1 to K3 and K5: all (or nearly all) subjects had the event, so that
the limit theta <= 1 / delta matters and the posterior density of
w = log(delta) has a kink at w = 0. Case K4: no events and a control prior
with a first shape parameter close to 0, so that the integral over
logit(theta) has a slowly decreasing tail.

The integrals over the control probability use composite Gauss-Legendre
rules in logit(theta) (w <= 0) or in the logit of the relative distance
1 - delta * theta from the upper limit (w > 0), over a range that follows
the exponential decrease of the integrand. The integral over w is split at
0, with panels of geometrically increasing length to the right of 0, and at
the threshold and the quantiles. Output: ref_multibin_limits.json.
"""
from multiprocessing import Pool, cpu_count
import numpy as np
from scipy.optimize import brentq
from scipy.special import betaln, log_expit, logsumexp
import ref_common as rc

# blinded studies: rows (y, n, k, a, b); unblinded studies: rows (y_c, n_c,
# y_d, n_d, a, b); log(delta) ~ N(0, 5^2)
CASES = [
    {"id": "K1", "blinded": [(12, 12, 1, 1, 1)], "unblinded": [], "rr0": 1.0},
    {"id": "K2", "blinded": [], "unblinded": [(10, 10, 10, 10, 1, 1)],
     "rr0": 1.0},
    {"id": "K3", "blinded": [], "unblinded": [(10, 10, 4, 10, 1, 1)],
     "rr0": 1.0},
    {"id": "K4", "blinded": [(0, 200, 1, 0.05, 5)], "unblinded": [],
     "rr0": 1.0},
    # not in ref_methods.csv: the error of the package is about 2e-5
    {"id": "K5", "blinded": [], "unblinded": [(10, 10, 10, 10, 0.5, 0.5)],
     "rr0": 1.0, "check_only": True},
]
GX, GW = np.polynomial.legendre.leggauss(24)


def panels(edges):
    edges = np.asarray(edges, float)
    h = np.diff(edges) / 2
    m = (edges[1:] + edges[:-1]) / 2
    return (h[:, None] * GX + m[:, None]).ravel(), (h[:, None] * GW).ravel()


def log_inner(w, y, n, r, a, b):
    """log of the integral of theta^(a + y - 1) (1 - theta)^(b - 1)
    (1 - c theta)^(n - y) / B(a, b), c = 1 - r + r exp(w)."""
    s1 = a + y
    if w > 0:
        # theta = exp(-w) (1 - s), s = expit(x)
        x, wt = panels(np.concatenate([
            np.linspace(-60, -15, 40), np.linspace(-15, 15, 90)[1:],
            np.linspace(15, 60 / s1 + 15, 60)[1:]]))
        ls, l1s = log_expit(x), log_expit(-x)
        l1t = np.log(-np.expm1(-w) + np.exp(-w + ls))
        one = (1 - r) * (-np.expm1(-w + l1s)) + r * np.exp(ls)
        f = s1 * (-w + l1s) + (b - 1) * l1t + ls
    else:
        c = 1 - r + r * np.exp(w)
        x, wt = panels(np.concatenate([
            np.linspace(-60 / s1 - 15, -15, 60),
            np.linspace(-15, 15, 90)[1:],
            np.linspace(15, 60 / b + 15, 60)[1:]]))
        l1, l0 = log_expit(x), log_expit(-x)
        one = np.exp(l0) + (1 - c) * np.exp(l1)
        f = s1 * l1 + b * l0
    if n > y:
        f = f + (n - y) * np.log(one)
    return logsumexp(f + np.log(wt)) - betaln(a, b)


def run_case(cs, m=0.0, v=5.0):
    def logpost(w):
        out = -0.5 * ((w - m) / v) ** 2
        for y, n, k, a, b in cs["blinded"]:
            r = k / (k + 1)
            out += log_inner(w, y, n, r, a, b)
            if y > 0:
                out += y * np.log(1 - r + r * np.exp(w))
        for y_c, n_c, y_d, n_d, a, b in cs["unblinded"]:
            out += y_d * w + log_inner(w, y_d, n_d, 1.0, a + y_c,
                                       b + n_c - y_c)
        return out
    lim = 9 * v
    base = np.concatenate([
        np.linspace(m - lim, -2, 40), np.linspace(-2, 0, 25),
        np.geomspace(1e-14, 1e-1, 28), np.linspace(0.1, 3, 36),
        np.linspace(3, m + lim, 40)])

    def nodes(lo, hi):
        e = np.unique(np.concatenate([base[(base > lo) & (base < hi)],
                                      [lo, hi]]))
        x, wt = panels(e)
        return x, np.array([logpost(w) for w in x]) + np.log(wt)
    k0 = np.log(cs["rr0"])
    x1, l1 = nodes(m - lim, k0)
    x2, l2 = nodes(k0, m + lim)
    x, lw = np.concatenate([x1, x2]), np.concatenate([l1, l2])
    top = lw.max()
    p = np.exp(lw - top)
    total = p.sum()
    out = {"id": cs["id"], "prob": float(np.exp(l2 - top).sum() / total),
           "mean_log_delta": float((x * p).sum() / total)}
    # quantiles: a few steps of the secant method between two edges of the
    # panels, with the panel split at the trial point
    e = np.unique(np.append(base, k0))
    cum = np.array([p[x < g].sum() for g in e]) / total
    q = []
    for pr in (0.025, 0.5, 0.975):
        j = np.searchsorted(cum, pr) - 1
        q.append(float(np.exp(brentq(
            lambda w: cum[j] - pr + np.exp(nodes(e[j], w)[1] - top).sum() /
            total, e[j] + 1e-15, e[j + 1], xtol=1e-12))))
    out["q"] = q
    if cs.get("check_only"):
        out["check_only"] = True
    return out


if __name__ == "__main__":
    with Pool(min(cpu_count(), len(CASES))) as pool:
        res = {"cases": CASES, "results": pool.map(run_case, CASES,
                                                   chunksize=1)}
    rc.dump(res, "ref_multibin_limits.json")
    for r in res["results"]:
        print(r)
