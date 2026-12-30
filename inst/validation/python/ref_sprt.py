"""Reference values for sprt_boundary() and maxsprt_boundary() of blindssd.

Methods (they differ from the R code of the package):
  log likelihood ratios: differences of the log probabilities of
    scipy.stats.binom and scipy.stats.poisson (the maximized log likelihood
    ratio: at the maximum likelihood estimate and at rate0);
  sprt_boundary(): every count evaluated from 0 upwards;
  maxsprt_boundary(): the joint distribution of the pooled count and of the
    largest log likelihood ratio so far is carried over all analyses, without
    stopping at a signal. It gives the distribution of the largest log
    likelihood ratio of a trial under rate0, and the critical value is the
    smallest value that is reached with a probability of at most alpha.
    Poisson counts are used up to the 1 - 1e-18 quantile.
Output: ref_sprt.csv (columns id, quantity, reference), read by
inst/validation/validate_sequential_python.R. A boundary count that does not
exist is written as -1. Run from this folder:
    python3 -B ref_sprt.py
"""
import csv
import math

import numpy as np
from scipy import stats

rows = []


def add(id_, quantity, value):
    rows.append([id_, quantity, repr(float(value))])


def log_prob(y, size, rate, binomial):
    if binomial:
        return stats.binom.logpmf(y, size, rate)
    return stats.poisson.logpmf(y, size * rate)


# sprt_boundary() -----------------------------------------------------------
def sprt(size, rate0, rate1, crit, binomial):
    y = 0
    while True:
        llr = (log_prob(y, size, rate1, binomial)
               - log_prob(y, size, rate0, binomial))
        if llr >= crit:
            return y, llr
        if binomial and y == size:
            return -1, llr
        y += 1


sprt_cases = [
    # Ye et al. (2020), Table 2
    ("S1", [256, 426, 837, 1435, 1464], 0.0022, 0.0044,
     math.log(0.9 / 0.05), True),
    # Yao et al. (2013), Table 1
    ("S2", range(1, 81), 0.05, 0.21, math.log(0.8 / 0.05), True),
    # Poisson likelihood
    ("S3", range(10, 301, 10), 0.0045, 0.009, math.log(0.9 / 0.05), False),
    # Ball (2011), Table 5
    ("S4", range(20, 199, 2), 0.10, 0.14, math.log(2.7), True),
    # the example of the help page
    ("S5", range(40, 401, 40), 0.05, 0.075, math.log(0.9 / 0.05), True),
]
for cid, sizes, r0, r1, crit, binomial in sprt_cases:
    for size in sizes:
        y, llr = sprt(size, r0, r1, crit, binomial)
        add("PY_SPRT_%s_y%g" % (cid, size), "sprt_boundary count", y)
        add("PY_SPRT_%s_llr%g" % (cid, size),
            "sprt_boundary log likelihood ratio", llr)


# maxsprt_boundary() --------------------------------------------------------
def max_llr(y, size, rate0, min_events, binomial):
    """Maximized log likelihood ratio, 0 for a count that cannot signal."""
    if y < min_events or y <= size * rate0:
        return 0.0
    return (log_prob(y, size, y / size, binomial)
            - log_prob(y, size, rate0, binomial))


def maxsprt(sizes, rate0, alpha, min_events, binomial):
    top = []
    for s in sizes:
        if binomial:
            top.append(s)
        else:
            d = stats.poisson(s * rate0)
            t = int(d.mean() + 10 * d.std() + 10)
            while d.sf(t) > 1e-18:
                t *= 2
            top.append(t)
    llr = [np.array([max_llr(y, s, rate0, min_events, binomial)
                     for y in range(t + 1)]) for s, t in zip(sizes, top)]
    # the values of the log likelihood ratio, equal values (up to 1e-9)
    # joined
    values = np.unique(np.concatenate(llr))
    values = values[np.concatenate(([True], np.diff(values) > 1e-9))]
    # joint[y, i]: probability of the count y and of the maximum values[i]
    joint = np.zeros((1, len(values)))
    joint[0, 0] = 1.0
    prev = 0
    for s, t, v in zip(sizes, top, llr):
        x = np.arange(t + 1)
        if binomial:
            step = stats.binom.pmf(np.arange(s - prev + 1), s - prev, rate0)
        else:
            step = stats.poisson.pmf(x, (s - prev) * rate0)
        moved = np.zeros((t + 1, len(values)))
        for y0 in range(joint.shape[0]):
            m = min(len(step), t + 1 - y0)
            moved[y0:y0 + m] += np.outer(step[:m], joint[y0])
        joint = np.zeros_like(moved)
        idx = np.searchsorted(values, v + 1e-9) - 1
        for y in x:
            i = idx[y]
            joint[y, i] = moved[y, :i + 1].sum()
            joint[y, i + 1:] = moved[y, i + 1:]
        prev = s
    dist = joint.sum(axis=0)
    tail = np.cumsum(dist[::-1])[::-1]
    ok = np.flatnonzero((tail <= alpha) & (values > 0))
    i = ok[0]
    y_crit = []
    for s, v in zip(sizes, llr):
        hit = np.flatnonzero(v >= values[i] - 1e-9)
        if len(hit):
            y_crit.append((hit[0], v[hit[0]]))
        else:
            # the ratio of s events among s subjects, whatever min_events is
            y_crit.append((-1, max_llr(s, s, rate0, 1, binomial)))
    below = tail[i - 1] if values[i - 1] > 0 else 1.0
    return values[i], tail[i], below, y_crit


maxsprt_cases = [
    # two examples of the documentation of the R package Sequential
    ("M1", range(5, 26, 5), 1 / 4.5, 0.05, 1, True),
    ("M2", [10, 20, 35, 50], 1 / 4.5, 0.05, 1, True),
    # the example of the help page
    ("M3", range(40, 401, 40), 0.05, 0.05, 1, True),
    # smallest number of events, and analyses without a possible signal
    ("M4", range(10, 101, 10), 0.02, 0.05, 3, True),
    ("M5", [2, 4, 40, 80], 0.10, 0.025, 5, True),
    # Poisson likelihood, exposures of Ye et al. (2020), Table 3
    ("M6", [12.59, 27.58, 79.68, 213.5, 266.6], 0.0045, 0.05, 1, False),
    ("M7", range(50, 501, 50), 0.01, 0.05, 4, False),
    ("M8", range(50, 501, 50), 0.01, 0.025, 1, False),
]
for cid, sizes, r0, alpha, m, binomial in maxsprt_cases:
    crit, prob, below, y_crit = maxsprt(list(sizes), r0, alpha, m, binomial)
    add("PY_MAXSPRT_%s_crit" % cid, "maxsprt_boundary critical value", crit)
    add("PY_MAXSPRT_%s_prob" % cid,
        "probability of a signal under rate0", prob)
    add("PY_MAXSPRT_%s_below" % cid,
        "probability of a signal under rate0 at the next smaller value", below)
    for s, (y, v) in zip(sizes, y_crit):
        add("PY_MAXSPRT_%s_y%g" % (cid, s), "maxsprt_boundary count", y)
        add("PY_MAXSPRT_%s_llr%g" % (cid, s),
            "maxsprt_boundary log likelihood ratio", v)

with open("ref_sprt.csv", "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["id", "quantity", "reference"])
    w.writerows(rows)
print("%d reference values written to ref_sprt.csv" % len(rows))
