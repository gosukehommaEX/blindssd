"""Reference values for map_beta() where the likelihood of a historical arm
does not vanish at pi = 0 or pi = 1: arms without events and arms in which
all subjects had the event, with different follow-up times (Z1 to Z4), a
large arm with small ones, so that the Beta density of pi is much narrower
than the likelihood of the small arms (Z5), and a prior of a with small shape
parameters (T1).

All subjects of an arm have the same follow-up time t, so the marginal
likelihood of an arm with e events among m subjects is the finite sum
  sum_j (-1)^j C(e, j) B(s1, s2 + (m - e + j) t) / B(s1, s2),
which is computed with 50 digits (120 digits for Z5; mpmath). The integrals over logit(a) and
logit(b) use the trapezoidal rule, which converges exponentially because the
integrand is analytic and vanishes at both ends of the range. The
distribution function of the MAP prior is the sum of the Beta distribution
functions of SciPy. Output: ref_map_limits.json.
"""
from multiprocessing import Pool, cpu_count
import mpmath as mp
import numpy as np
from scipy import special
import ref_common as rc

mp.mp.dps = 50
STEP = mp.mpf(1) / 2  # of logit(a) and logit(b), if not given in the case
CASES = [
    {"id": "Z1", "events": [0, 0, 0], "n": [40, 40, 40], "t": [0.5, 1, 1.5]},
    {"id": "Z2", "events": [0, 1, 0], "n": [40, 40, 40], "t": [0.5, 1, 1.5]},
    {"id": "Z3", "events": [5, 5, 0], "n": [5, 5, 5], "t": [0.05, 1, 1.5]},
    {"id": "Z4", "events": [4, 0, 2], "n": [5, 5, 5], "t": [0.25, 2, 1]},
    {"id": "Z5", "events": [1, 1, 1, 50], "n": [5, 10, 10, 1000],
     "t": [0.5, 1, 1, 1.5], "dps": 120, "step_a": 0.1, "step_b": 0.25,
     "logit_a": [-16, 8]},
    {"id": "T1", "events": [0, 0, 0], "n": [40, 40, 40], "t": [1, 1, 1],
     "a_prior": [0.1, 0.1]},
]
CDF_AT = [0.001, 0.01, 0.1, 0.5]


def arm(s1, s2, e, m, t):
    return sum((-1) ** j * mp.binomial(e, j) *
               mp.beta(s1, s2 + (m - e + j) * t)
               for j in range(e + 1)) / mp.beta(s1, s2)


def run_row(args):
    """Terms of one value of logit(b): weights and shape parameters."""
    cs, ib = args
    mp.mp.dps = cs.get("dps", 50)
    step_a = mp.mpf(str(cs["step_a"])) if "step_a" in cs else STEP
    step_b = mp.mpf(str(cs["step_b"])) if "step_b" in cs else STEP
    a1, a2 = [mp.mpf(1) / 3] * 2
    if "a_prior" in cs:
        a1, a2 = [mp.mpf(str(v)) for v in cs["a_prior"]]
    b1 = b2 = mp.mpf(5)
    total_n = sum(cs["n"])
    # the density decreases at least like exp(-a1 |logit(a)|)
    half = int(mp.ceil(30 / min(a1, a2) / step_a))
    grid_a = range(-half, half + 1)
    if "logit_a" in cs:
        grid_a = range(*[int(round(v / cs["step_a"])) for v in cs["logit_a"]])
    b = 1 / (1 + mp.exp(-ib * step_b))
    out = []
    for ia in grid_a:
        a = 1 / (1 + mp.exp(-ia * step_a))
        ac = 1 / (1 + mp.exp(ia * step_a))
        s1, s2 = a * b * total_n, ac * b * total_n
        w = a ** a1 * ac ** a2 * b ** b1 * (1 - b) ** b2
        for e, m, t in zip(cs["events"], cs["n"], cs["t"]):
            w *= arm(s1, s2, e, m, mp.mpf(str(t)))
        # sums for the mean and the second moment, and floating-point values
        # for the distribution function and the mass outside logit(a) = +-40
        out.append((w, w * a, w * a * (s1 + 1) / (s1 + s2 + 1), float(s1),
                    float(s2), abs(ia * step_a) > 40))
    return out


def run_case(cs, pool):
    # logit(b) from -6.5 to 6.5
    half_b = int(round(6.5 / cs.get("step_b", 0.5)))
    rows = pool.map(run_row, [(cs, ib) for ib in range(-half_b, half_b + 1)],
                    chunksize=1)
    rows = [r for row in rows for r in row]
    total = mp.fsum(r[0] for r in rows)
    mean = mp.fsum(r[1] for r in rows) / total
    m2 = mp.fsum(r[2] for r in rows) / total
    w = np.array([float(r[0] / total) for r in rows])
    s1 = np.array([r[3] for r in rows])
    s2 = np.array([r[4] for r in rows])
    cdf = [float(np.sum(w * special.betainc(s1, s2, p))) for p in CDF_AT]
    return {"id": cs["id"], "mean": float(mean),
            "sd": float(mp.sqrt(m2 - mean ** 2)), "cdf_at": CDF_AT,
            "cdf": cdf,
            "mass_outside_40": float(w[[r[5] for r in rows]].sum())}


if __name__ == "__main__":
    with Pool(cpu_count()) as pool:
        res = {"cases": CASES, "results": [run_case(c, pool) for c in CASES]}
    rc.dump(res, "ref_map_limits.json")
    for r in res["results"]:
        print(r)
