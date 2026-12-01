"""Reference values for the functions of blindssd for sequential monitoring of
pooled counts and for control charts: bppt_post(), bppt_boundary(),
bppt_oc(), count_chart(), rr_prior(), rr_cdf() and elicit_prior() with a
given mean.

Arm sizes round(k n / (k + 1)) are rounded half to even, as round() of R.
Methods (they differ from the R code of the package):
  bppt_post(), bppt_boundary(): the Beta and Gamma survival functions of
    scipy.stats; the boundary by evaluating every count from 0 upwards;
  bppt_oc(): the distribution of the pooled count carried over the analyses
    with numpy.convolve (no truncation of the binomial counts; Poisson
    increments up to the 1 - 1e-18 quantile), and the cumulative probability
    of the first signal;
  count_chart(): scipy.stats.betabinom and scipy.stats.nbinom probabilities
    on the full support (Poisson: up to the 1 - 1e-18 quantile) convolved
    with numpy.convolve;
  rr_cdf(): scipy.integrate.quad over the control probability (binomial)
    or over the control rate (Poisson), with break points at quantiles of
    the control prior;
  rr_prior(): scipy.optimize.brentq (interquartile range) and
    scipy.optimize.fsolve (probabilities of the ratio);
  elicit_prior() with a mean: scipy.optimize.brentq.
Output: ref_sequential.csv (columns id, quantity, reference), read by
inst/validation/validate_sequential_python.R. Run from this folder:
    python3 -B ref_sequential.py
"""
import csv

import numpy as np
from scipy import integrate, optimize, stats

rows = []


def add(id_, quantity, value):
    rows.append([id_, quantity, repr(float(value))])


def upper(dist):
    # smallest count whose survival probability is below 1e-18
    top = int(dist.mean() + 10 * dist.std() + 10)
    while dist.sf(top) > 1e-18:
        top *= 2
    return top


# bppt_post() ---------------------------------------------------------------
def bppt_post(y, prior, crit, n=None, exposure=None, level=0.95):
    a, b = prior
    if n is not None:
        d = stats.beta(a + y, b + n - y)
    else:
        d = stats.gamma(a + y, scale=1.0 / (b + exposure))
    lo, hi = (1 - level) / 2, (1 + level) / 2
    return {"prob": d.sf(crit), "mean": d.mean(), "median": d.ppf(0.5),
            "lower": d.ppf(lo), "upper": d.ppf(hi)}


post_cases = [
    ("P1", dict(y=1, n=256, prior=(1, 1), crit=0.0022)),
    ("P2", dict(y=17, n=2200, prior=(0.1, 0.1), crit=0.005)),
    ("P3", dict(y=1, exposure=12.59, prior=(0.001, 0.001), crit=0.0045)),
    ("P4", dict(y=17, exposure=1660, prior=(0.001, 0.001), crit=0.0065)),
    ("P5", dict(y=30, n=200, prior=(2, 18), crit=0.10)),
]
for cid, c in post_cases:
    r = bppt_post(**c)
    for key in ("prob", "mean", "median", "lower", "upper"):
        add("PY_BPPT_%s_%s" % (cid, key), "bppt_post %s" % key, r[key])


# bppt_boundary() ------------------------------------------------------------
def boundary(sizes, prior, crit, cutoff, binomial=True):
    a, b = prior
    out = []
    for s in sizes:
        y = 0
        while True:
            if binomial:
                if y > s:
                    out.append(None)
                    break
                p = stats.beta.sf(crit, a + y, b + s - y)
            else:
                p = stats.gamma.sf(crit, a + y, scale=1.0 / (b + s))
            if p > cutoff:
                out.append(y)
                break
            y += 1
    return out


bnd_cases = [
    ("B1", list(range(20, 199, 2)), (2, 18), 0.10, 0.80, True),
    ("B2", list(range(40, 199, 2)), (4, 36), 0.10, 0.90, True),
    ("B3", list(range(10, 301, 10)), (0.001, 0.001), 0.0045, 0.80, False),
    ("B4", [1, 2, 5, 10, 20], (1, 1), 0.5, 0.99, True),
]
for cid, sizes, prior, crit, cut, binom in bnd_cases:
    yc = boundary(sizes, prior, crit, cut, binom)
    for s, y in zip(sizes, yc):
        # -1: no count up to n gives a signal (NA in R)
        add("PY_BPPT_%s_y%g" % (cid, s), "bppt_boundary y_crit",
            -1 if y is None else y)


# bppt_oc() -------------------------------------------------------------------
def oc(sizes, ycrit, rate_c, rate_d, k=1, allocation="fixed", binomial=True,
       n_max=None, probs=(0.25, 0.5, 0.75)):
    if n_max is None:
        n_max = sizes[-1]
    pooled = (rate_c + k * rate_d) / (k + 1)
    dist = np.array([1.0])
    prev_d = prev_c = 0
    prev = 0.0
    first = []
    for s, y in zip(sizes, ycrit):
        if binomial:
            if allocation == "fixed":
                nd = int(np.rint(k * s / (k + 1)))
                nc = s - nd
                inc = np.convolve(
                    stats.binom.pmf(np.arange(nd - prev_d + 1), nd - prev_d,
                                    rate_d),
                    stats.binom.pmf(np.arange(nc - prev_c + 1), nc - prev_c,
                                    rate_c))
                prev_d, prev_c = nd, nc
            else:
                dn = s - int(prev)
                inc = stats.binom.pmf(np.arange(dn + 1), dn, pooled)
        else:
            mu = (s - prev) * pooled
            top = upper(stats.poisson(mu))
            inc = stats.poisson.pmf(np.arange(top + 1), mu)
        prev = s
        dist = np.convolve(dist, inc)
        if y is None:
            first.append(0.0)
            continue
        first.append(dist[y:].sum())
        dist = dist[:y].copy()
        if len(dist) == 0:
            dist = np.array([0.0])
    first = np.array(first)
    cum = np.cumsum(first)
    prob = cum[-1]
    res = {"prob": prob,
           "expected": float(np.dot(sizes, first) + n_max * (1 - prob))}
    for q in probs:
        idx = np.where(cum >= q)[0]
        res["q%g" % q] = sizes[idx[0]] if len(idx) else n_max
    return res


scen = [(c, d) for d in (0.06, 0.10, 0.14, 0.18) for c in (0.08, 0.10, 0.12)]
ball = [(1, 20, 0.80), (2, 20, 0.90), (3, 40, 0.80), (4, 40, 0.90)]
for t, m, P in ball:
    sizes = list(range(m, 199, 2))
    yc = boundary(sizes, (0.1 * m, 0.9 * m), 0.10, P)
    for i, (c, d) in enumerate(scen, start=1):
        r = oc(sizes, yc, c, d, n_max=200)
        for key in ("prob", "expected", "q0.25", "q0.5", "q0.75"):
            add("PY_BPPT_T%d_%d_%s" % (t, i, key), "bppt_oc %s" % key, r[key])
# Table 5 of Ball (2011): modified SPRT boundary
sizes = list(range(20, 199, 2))
th0, th1 = 0.10, 0.14
yc = [int(np.ceil((np.log(2.7) + s * np.log((1 - th0) / (1 - th1))) /
                  np.log(th1 * (1 - th0) / (th0 * (1 - th1))) - 1e-9))
      for s in sizes]
for i, (c, d) in enumerate(scen, start=1):
    r = oc(sizes, yc, c, d, n_max=200)
    for key in ("prob", "expected", "q0.25", "q0.5", "q0.75"):
        add("PY_BPPT_T5_%d_%s" % (i, key), "bppt_oc %s" % key, r[key])
# other designs: random allocation, fixed allocation with k = 2, Poisson
other = [
    ("OR", list(range(30, 301, 30)), (1, 9), 0.10, 0.90, True, 2, "random",
     [(0.10, 0.10), (0.10, 0.20)]),
    ("OF", list(range(30, 301, 30)), (1, 9), 0.10, 0.90, True, 2, "fixed",
     [(0.10, 0.10), (0.10, 0.20)]),
    ("OP", list(range(50, 501, 50)), (0.5, 50), 0.01, 0.90, False, 1,
     "fixed", [(0.01, 0.01), (0.01, 0.03)]),
]
for cid, sizes, prior, crit, cut, binom, k, alloc, sc in other:
    yc = boundary(sizes, prior, crit, cut, binom)
    for i, (c, d) in enumerate(sc, start=1):
        r = oc(sizes, yc, c, d, k=k, allocation=alloc, binomial=binom)
        for key in ("prob", "expected", "q0.25", "q0.5", "q0.75"):
            add("PY_BPPT_%s_%d_%s" % (cid, i, key), "bppt_oc %s" % key,
                r[key])


# count_chart() ------------------------------------------------------------
def chart(n, prior_c, prior_d, k=1, likelihood="binomial",
          probs=(0.5, 0.95)):
    ac, bc = prior_c
    ad, bd = prior_d
    if likelihood == "binomial":
        nd = int(np.rint(k * n / (k + 1)))
        nc = n - nd
        px = stats.betabinom.pmf(np.arange(nd + 1), nd, ad, bd)
        py = stats.betabinom.pmf(np.arange(nc + 1), nc, ac, bc)
        mean = nd * ad / (ad + bd) + nc * ac / (ac + bc)
    else:
        ed, ec = n * k / (k + 1), n / (k + 1)
        qd, qc = bd / (bd + ed), bc / (bc + ec)
        ux = upper(stats.nbinom(ad, qd))
        uy = upper(stats.nbinom(ac, qc))
        px = stats.nbinom.pmf(np.arange(ux + 1), ad, qd)
        py = stats.nbinom.pmf(np.arange(uy + 1), ac, qc)
        mean = ed * ad / bd + ec * ac / bc
    ps = np.convolve(px, py)
    cdf = np.cumsum(ps)
    res = {"mean": mean}
    gaps = []
    for q in probs:
        s = int(np.where(cdf >= q)[0][0])
        res["q%g" % q] = s
        gaps.append(min(abs(cdf[s] - q), abs(cdf[s - 1] - q) if s > 0 else 1))
    res["gap"] = min(gaps)
    return res


chart_cases = [
    ("E1", "binomial", (52, 348), [(52, 348), (13, 87), (2.5, 5.14)]),
    ("E2", "binomial", (39, 1911), [(39, 1911), (11, 539), (3.2, 70)]),
    ("P1", "poisson", (59.2, 455.4), [(59.2, 455.4), (14.55, 111.92),
                                      (3.03, 10.5)]),
    ("P2", "poisson", (39.5, 1975), [(39.5, 1975), (9.46, 473),
                                     (2.95, 67.5)]),
]
min_gap = 1.0
for cid, lik, pc, pds in chart_cases:
    for j, pd in enumerate(pds, start=1):
        for n in (100, 500, 1000, 2000):
            r = chart(n, pc, pd, likelihood=lik)
            min_gap = min(min_gap, r["gap"])
            for key in ("mean", "q0.5", "q0.95"):
                add("PY_CHART_%s_A%d_n%d_%s" % (cid, j, n, key),
                    "count_chart %s" % key, r[key])
for n in (30, 301):
    r = chart(n, (5, 45), (1, 4), k=2)
    min_gap = min(min_gap, r["gap"])
    for key in ("mean", "q0.5", "q0.95"):
        add("PY_CHART_K2_n%d_%s" % (n, key), "count_chart %s" % key, r[key])
print("smallest distance of the cdf from a probability level: %.2e" % min_gap)


# rr_cdf() ---------------------------------------------------------------
def rr_cdf(r, prior_d, prior_c, likelihood="binomial"):
    ad, bd = prior_d
    ac, bc = prior_c
    if likelihood == "binomial":
        fc = stats.beta(ac, bc)
        fd = stats.beta(ad, bd)
        pts = sorted(set([x for x in fc.ppf([1e-10, 1e-4, 0.01, 0.5, 0.99,
                                              1 - 1e-4]) if 0 < x < 1] +
                         ([1 / r] if r > 1 else [])))
        edges = [0.0] + pts + [1.0]
        tot = 0.0
        for lo, hi in zip(edges[:-1], edges[1:]):
            tot += integrate.quad(lambda p: fd.cdf(min(r * p, 1.0)) *
                                  fc.pdf(p), lo, hi, epsabs=1e-15,
                                  epsrel=1e-13, limit=400)[0]
        return tot
    fc = stats.gamma(ac, scale=1.0 / bc)
    fd = stats.gamma(ad, scale=1.0 / bd)
    pts = list(fc.ppf([1e-10, 1e-4, 0.01, 0.5, 0.99, 1 - 1e-4, 1 - 1e-12]))
    edges = [0.0] + pts + [np.inf]
    tot = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        tot += integrate.quad(lambda x: fd.cdf(r * x) * fc.pdf(x), lo, hi,
                              epsabs=1e-15, epsrel=1e-13, limit=400)[0]
    return tot


cdf_cases = [
    ("C1", (2.5, 5.14), (52, 348), "binomial", (0.5, 1, 2, 4)),
    ("C2", (13, 87), (52, 348), "binomial", (0.5, 1, 2, 4)),
    ("C3", (0.5, 0.5), (0.5, 20), "binomial", (1, 3, 10)),
    ("C4", (3.03, 10.5), (59.2, 455.4), "poisson", (0.5, 1, 2, 4)),
]
for cid, pd, pc, lik, rs in cdf_cases:
    for r in rs:
        add("PY_RRCDF_%s_r%g" % (cid, r), "rr_cdf", rr_cdf(r, pd, pc, lik))


# rr_prior() -------------------------------------------------------------
def iqr(prior, lik):
    a, b = prior
    d = stats.beta(a, b) if lik == "binomial" else stats.gamma(a, scale=1 / b)
    return d.ppf(0.75) - d.ppf(0.25)


def rr_prior_iqr(prior_c, lik, ratio):
    a, b = prior_c
    if lik == "binomial":
        m, s0 = a / (a + b), a + b
        par = lambda s: (m * s, (1 - m) * s)
    else:
        m, s0 = a / b, a
        par = lambda s: (s, s / m)
    target = ratio * iqr(prior_c, lik)
    f = lambda ls: np.log(iqr(par(np.exp(ls)), lik)) - np.log(target)
    # the solution is on the decreasing branch of the interquartile range
    if ratio > 1:
        lo, hi = np.log(s0) - np.log(ratio) * 3, np.log(s0)
    else:
        lo, hi = np.log(s0), np.log(s0) - np.log(ratio) * 3
    s = np.exp(optimize.brentq(f, lo, hi, xtol=1e-15, rtol=1e-15))
    return par(s)


def rr_prior_ratio(prior_c, lik, start, r_crit=2, q_crit=0.5, r_max=4,
                   q_max=0.1):
    def eqs(x):
        pd = tuple(np.exp(x))
        return [rr_cdf(r_crit, pd, prior_c, lik) - q_crit,
                1 - rr_cdf(r_max, pd, prior_c, lik) - q_max]
    sol = optimize.fsolve(eqs, np.log(start), xtol=1e-12)
    res = np.exp(sol)
    # the equations hold to about 1e-12
    assert max(abs(v) for v in eqs(sol)) < 1e-11, eqs(sol)
    return tuple(res)


iqr_cases = [
    ("I1", (52, 348), "binomial", 2), ("I2", (39, 1911), "binomial", 2),
    ("I3", (59.2, 455.4), "poisson", 2), ("I4", (39.5, 1975), "poisson", 2),
    ("I5", (52, 348), "binomial", 0.5),
]
for cid, pc, lik, ratio in iqr_cases:
    pd = rr_prior_iqr(pc, lik, ratio)
    add("PY_RRPRIOR_%s_par1" % cid, "rr_prior first parameter", pd[0])
    add("PY_RRPRIOR_%s_par2" % cid, "rr_prior second parameter", pd[1])
ratio_cases = [
    ("R1", (52, 348), "binomial", (2.0, 5.0)),
    ("R2", (39, 1911), "binomial", (3.2, 70)),
    ("R3", (59.2, 455.4), "poisson", (3.03, 10.5)),
    ("R4", (39.5, 1975), "poisson", (2.95, 67.5)),
]
for cid, pc, lik, start in ratio_cases:
    pd = rr_prior_ratio(pc, lik, start)
    add("PY_RRPRIOR_%s_par1" % cid, "rr_prior first parameter", pd[0])
    add("PY_RRPRIOR_%s_par2" % cid, "rr_prior second parameter", pd[1])


# elicit_prior() with a mean ------------------------------------------------
def elicit_mean(q, p, family, mean):
    if family == "beta":
        par = lambda s: (mean * s, (1 - mean) * s)
        cdf = lambda x, s: stats.beta.cdf(x, *par(s))
    else:
        par = lambda s: (s, s / mean)
        cdf = lambda x, s: stats.gamma.cdf(x, s, scale=mean / s)
    f = lambda ls: cdf(q[1], np.exp(ls)) - cdf(q[0], np.exp(ls)) - p
    s = np.exp(optimize.brentq(f, -2, 12, xtol=1e-15, rtol=1e-15))
    return par(s)


el_cases = [
    ("M1", (0.10, 0.15), 0.85, "beta", 0.13),
    ("M2", (0.015, 0.03), 0.95, "beta", 0.02),
    ("M3", (0.10, 0.15), 0.85, "gamma", 0.13),
    ("M4", (0.015, 0.03), 0.95, "gamma", 0.02),
]
for cid, q, p, fam, mean in el_cases:
    pr = elicit_mean(q, p, fam, mean)
    add("PY_ELICIT_%s_par1" % cid, "elicit_prior first parameter", pr[0])
    add("PY_ELICIT_%s_par2" % cid, "elicit_prior second parameter", pr[1])

with open("ref_sequential.csv", "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["id", "quantity", "reference"])
    w.writerows(rows)
print("%d reference values written to ref_sequential.csv" % len(rows))
