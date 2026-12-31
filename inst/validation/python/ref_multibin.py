"""Reference values for multibin_post() (Goren et al., 2020; with unblinded
studies and a weight of the blinded studies: Lin et al., 2020).

The posterior density of w = log(delta) is computed with nested adaptive
quadrature: for each w, the control probability of each study is
integrated out by scipy.integrate.quad on (0, min(1, exp(-w))); the outer
integrals over w use scipy.integrate.quad split at the mode and at the
threshold, over 12 prior standard deviations or more. Output:
ref_multibin.json.
"""
from multiprocessing import Pool, cpu_count
import numpy as np
from scipy import special, stats, integrate
from scipy.optimize import brentq
import ref_common as rc

CASES = [
    {"id": "G1", "y": [6, 10, 25, 47], "n": [200, 400, 800, 1600],
     "k": [1, 1, 1, 1], "prior_c": [(2, 98)] * 4, "lrr": [0, 5],
     "rr0": 1.0},
    {"id": "G2", "y": [3, 9], "n": [150, 300], "k": [1, 2],
     "prior_c": [(2, 98), (4, 196)], "lrr": [0, 2], "rr0": 1.5},
    # informative priors of log(delta) that conflict with the data: the
    # posterior lies far in the upper (G3) or lower (G4) tail of the prior
    {"id": "G3", "y": [60, 120], "n": [1000, 2000], "k": [1, 1],
     "prior_c": [(20, 1980), (40, 3960)], "lrr": [0, 0.1], "rr0": 1.5},
    {"id": "G4", "y": [2, 3], "n": [1000, 2000], "k": [1, 1],
     "prior_c": [(200, 19800), (400, 39600)], "lrr": [0, 0.1],
     "rr0": 0.8},
    # unblinded studies, rows (y_c, n_c, y_d, n_d), and the weight of the
    # blinded studies; U1 to U3: first example of Lin et al. (2020), U4:
    # event AA of their second example, U5: a study in which all subjects
    # with study drug had the event and one without events with control
    {"id": "U1", "y": [], "n": [], "k": [], "prior_c": [], "lrr": [0, 5],
     "rr0": 1.0, "weight": 1.0, "prior_u": [(1, 1)] * 3,
     "unblinded": [(0, 118, 8, 236), (1, 102, 3, 203), (4, 80, 16, 164)]},
    {"id": "U2", "y": [5, 6, 2, 7], "n": [307, 582, 68, 307],
     "k": [1, 1, 1, 2], "prior_c": [(7, 493)] * 4, "lrr": [0, 5],
     "rr0": 1.0, "weight": 1.0, "prior_u": [(1, 1)] * 3,
     "unblinded": [(0, 118, 8, 236), (1, 102, 3, 203), (4, 80, 16, 164)]},
    {"id": "U3", "y": [5, 6, 2, 7], "n": [307, 582, 68, 307],
     "k": [1, 1, 1, 2], "prior_c": [(7, 493), (7, 493), (3, 97), (8, 492)],
     "lrr": [0, 5], "rr0": 1.5, "weight": 0.5,
     "prior_u": [(0.5, 0.5), (1, 1), (2, 38)],
     "unblinded": [(0, 118, 8, 236), (1, 102, 3, 203), (4, 80, 16, 164)]},
    {"id": "U4", "y": [48, 61, 21], "n": [453, 399, 178], "k": [1, 2, 1],
     "prior_c": [(57, 789)] * 3, "lrr": [0, 5], "rr0": 2.0, "weight": 0.2,
     "prior_u": [(1, 1)] * 2,
     "unblinded": [(6, 120, 27, 230), (14, 179, 27, 195)]},
    {"id": "U5", "y": [4], "n": [40], "k": [1], "prior_c": [(2, 18)],
     "lrr": [0, 2], "rr0": 2.0, "weight": 0.8, "prior_u": [(1, 1)] * 2,
     "unblinded": [(2, 6, 6, 6), (0, 20, 3, 25)]},
]


def log_inner(w, y, n, r, a, b):
    c = 1 - r + r * np.exp(w)
    up = min(1.0, np.exp(-w))

    def g0(th):
        return ((a + y - 1) * np.log(th) + (b - 1) * np.log1p(-th) +
                (n - y) * np.log1p(-np.minimum(c * th, 1.0)))
    # mode on a grid for scaling and as a break point
    grid = np.linspace(up * 1e-6, up * (1 - 1e-9), 4001)
    with np.errstate(divide="ignore"):
        vals = g0(grid)
    m = vals.max()
    tm = grid[np.argmax(vals)]
    f = lambda th: np.exp(g0(th) - m)
    pts = [tm]
    v = (integrate.quad(f, 0, tm, limit=400, epsabs=0, epsrel=1e-12)[0] +
         integrate.quad(f, tm, up, limit=400, epsabs=0, epsrel=1e-12)[0])
    return np.log(v) + m - special.betaln(a, b) + y * np.log(c)


def log_inner_unblinded(w, y_c, n_c, y_d, n_d, a, b):
    """Likelihood of delta = exp(w) of one unblinded study: the binomial
    likelihoods of the two groups, integrated over the control
    probability."""
    d = np.exp(w)
    up = min(1.0, np.exp(-w))

    def g0(th):
        p = np.minimum(d * th, 1.0)
        return ((a - 1 + y_c) * np.log(th) +
                (b - 1 + n_c - y_c) * np.log1p(-th) + y_d * np.log(p) +
                ((n_d - y_d) * np.log1p(-p) if n_d > y_d else 0.0))
    grid = up * np.concatenate((np.logspace(-9, -3, 601),
                                np.linspace(1e-3, 1 - 1e-9, 4001)[1:]))
    with np.errstate(divide="ignore"):
        vals = g0(grid)
    m = vals.max()
    tm = grid[np.argmax(vals)]

    def f(th):
        return np.exp(g0(th) - m)
    v = (integrate.quad(f, 0, tm, limit=400, epsabs=0, epsrel=1e-12)[0] +
         integrate.quad(f, tm, up, limit=400, epsabs=0, epsrel=1e-12)[0])
    return np.log(v) + m - special.betaln(a, b)


def make_logpost(cs):
    r = [k / (k + 1) for k in cs["k"]]
    m, s = cs["lrr"]
    weight = cs.get("weight", 1.0)

    def lp(w):
        tot = stats.norm.logpdf(w, m, s)
        for y, n, rr, (a, b) in zip(cs["y"], cs["n"], r, cs["prior_c"]):
            tot += weight * log_inner(w, y, n, rr, a, b)
        for u, (a, b) in zip(cs.get("unblinded", []), cs.get("prior_u", [])):
            tot += log_inner_unblinded(w, *u, a, b)
        return tot
    return lp


def run_case(cs):
    lp = make_logpost(cs)
    ws = np.linspace(-6, 6, 241)
    lv = np.array([lp(w) for w in ws])
    wm = ws[np.argmax(lv)]
    c0 = lv.max()
    f = lambda w: np.exp(lp(w) - c0)
    q = lambda lo, hi: integrate.quad(f, lo, hi, limit=400, epsabs=0,
                                      epsrel=1e-10)[0]
    m, s = cs["lrr"]
    lo, hi = wm - 6, wm + 6
    # outer limits: 12 prior standard deviations, and at least the central
    # range around the mode (for an informative prior that conflicts with
    # the data)
    a_lo, b_hi = min(m - 12 * s, lo), max(m + 12 * s, hi)
    tails = (integrate.quad(f, a_lo, lo, limit=200, epsabs=0,
                            epsrel=1e-8)[0],
             integrate.quad(f, hi, b_hi, limit=200, epsabs=0,
                            epsrel=1e-8)[0])
    Z = q(lo, wm) + q(wm, hi) + tails[0] + tails[1]

    def cdf(w):
        if w <= lo:
            return integrate.quad(f, a_lo, w, limit=200)[0] / Z
        if w <= wm:
            return (tails[0] + q(lo, w)) / Z
        if w <= hi:
            return (tails[0] + q(lo, wm) + q(wm, w)) / Z
        return 1 - integrate.quad(f, w, b_hi, limit=200)[0] / Z
    out = {"id": cs["id"], "prob": 1 - cdf(np.log(cs["rr0"])),
           "tail_mass": [t / Z for t in tails]}
    out["q"] = [np.exp(brentq(lambda w: cdf(w) - p, lo, hi, xtol=1e-12))
                for p in [0.025, 0.5, 0.975]]
    wf = lambda w: w * f(w)
    out["mean_log_delta"] = (
        integrate.quad(wf, a_lo, lo, limit=200, epsabs=0,
                       epsrel=1e-8)[0] +
        integrate.quad(wf, lo, wm, limit=400)[0] +
        integrate.quad(wf, wm, hi, limit=400)[0] +
        integrate.quad(wf, hi, b_hi, limit=200, epsabs=0,
                       epsrel=1e-8)[0]) / Z
    return out


if __name__ == "__main__":
    with Pool(min(cpu_count(), len(CASES))) as pool:
        res = {"cases": CASES, "results": pool.map(run_case, CASES,
                                                   chunksize=1)}
    rc.dump(res, "ref_multibin.json")
    for r in res["results"]:
        print(r)
