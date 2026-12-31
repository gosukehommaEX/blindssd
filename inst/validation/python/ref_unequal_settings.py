"""Reference values for cases in which the arms, or the priors of the two
parameters of the study drug, are not interchangeable.

With k = 1, or with the same settings for two parameters, an error that swaps
the arms or the parameters does not change a result. These cases have k = 3,
or different settings, so that such an error is seen.

llbern_post(): the engine of ref_llbern.py with different rates of the priors
of mu_d and sigma_d. canary_post() with Poisson counts: run_pois() of
ref_canary.py with k = 3. count_chart(): sum over the mixing distributions of
the two arms (scipy.stats.nbinom on the full support), k = 3. count_oc():
convolution of the probability functions of the two arms, k = 3.
signal_count(): the posterior probability of canary_post() (ratio, binomial)
for every count from 0 upwards and every number of subjects from 20 to 120, by
composite Gauss-Legendre rules on (logit p_c, log R) with separate rules below
and above R = 1. Output: ref_unequal_settings.json.
"""
from math import comb
import numpy as np
from scipy import special, stats
import ref_common as rc
import ref_canary as rcan
import ref_llbern as rll
import ref_misc as rmisc


def nodes(lo, hi, panels, m=16):
    x, w = np.polynomial.legendre.leggauss(m)
    e = np.linspace(lo, hi, panels + 1)
    h = (e[1:] - e[:-1]) / 2
    c = (e[1:] + e[:-1]) / 2
    return ((c[:, None] + h[:, None] * x).ravel(),
            (h[:, None] * w).ravel())


def llbern_case():
    eng = rll.make(1.0, 6.0, 0.8, 200.0, 1.0, 104.0, md_pr=(12.0, 2.0),
                   sd_pr=(4.0, 5.0))
    out = {}
    for n in (40, 48):
        o = eng(n, [1.0], want_means=True)
        o["prob"] = o.pop("probs")[0]
        out["nodes_%d" % n] = {k: float(v) for k, v in o.items()}
    return out


def chart_poisson(n, prior_c, prior_d, k, probs):
    ac, bc = prior_c
    ad, bd = prior_d
    ed, ec = n * k / (k + 1), n / (k + 1)
    top = int(20 * (ed * ad / bd + ec * ac / bc) + 200)
    px = stats.nbinom.pmf(np.arange(top + 1), ad, bd / (bd + ed))
    py = stats.nbinom.pmf(np.arange(top + 1), ac, bc / (bc + ec))
    cdf = np.cumsum(np.convolve(px, py)[:top + 1])
    q = [int(np.argmax(cdf >= p)) for p in probs]
    gap = min(min(cdf[s] - p, p - cdf[s - 1]) for s, p in zip(q, probs))
    return {"mean": ed * ad / bd + ec * ac / bc, "q": q, "gap": float(gap)}


def ratio_probs(n, a, b, k=1, cutoff=0.8, nx=20, nz=12):
    """P(R > 1) for the counts 0, 1, ... up to the first count above cutoff."""
    mu, sd = rcan.lnorm_default()
    x, wx = nodes(special.logit(stats.beta.ppf(1e-14, a, b)),
                  special.logit(stats.beta.ppf(1 - 1e-14, a, b)) + 1.5, nx)
    pc = special.expit(x)
    wx = wx * np.exp(stats.beta.logpdf(pc, a, b)) * pc * (1 - pc)
    top = -np.log(pc)
    norm = stats.norm.cdf((top - mu) / sd)
    n1 = int(round(k / (k + 1) * n))
    n0 = n - n1
    parts = []
    for side in (0, 1):
        s, ws = nodes(0.0, 1.0, nz)
        lo = np.where(side == 0, mu - 10 * sd, 0.0) * np.ones(x.size)
        hi = np.where(side == 0, 0.0, 1.0) * np.minimum(top, mu + 10 * sd)
        z = lo[:, None] + (hi - lo)[:, None] * s
        w = ((hi - lo)[:, None] * ws * stats.norm.pdf(z, mu, sd) /
             norm[:, None] * wx[:, None])
        parts.append((np.minimum(pc[:, None] * np.exp(z), 1.0), w))
    logs = [(np.log(pt), np.log1p(-np.minimum(pt, 1 - 1e-16)))
            for pt, w in parts]
    lpc, lqc = np.log(pc)[:, None], np.log1p(-pc)[:, None]
    out = []
    for y in range(n + 1):
        tot = []
        for (pt, w), (lp, lq) in zip(parts, logs):
            lik = np.zeros(pt.shape)
            for j in range(max(0, y - n0), min(y, n1) + 1):
                lik += np.exp(np.log(float(comb(n1, j) * comb(n0, y - j))) +
                              j * lp + (n1 - j) * lq + (y - j) * lpc +
                              (n0 - y + j) * lqc)
            tot.append(float((lik * w).sum()))
        out.append(tot[1] / (tot[0] + tot[1]))
        if out[-1] > cutoff:
            break
    return out


if __name__ == "__main__":
    res = {}
    res["llbern"] = llbern_case()
    print(res["llbern"])
    cs = {"id": "K3", "y": 12, "n": 100, "k": 3, "prior_c": [2, 100],
          "likelihood": "poisson", "metric": "ratio", "crit": 1.0}
    res["canary_poisson_k3"] = rcan.run_pois(cs)
    print(res["canary_poisson_k3"])
    res["count_chart_poisson_k3"] = {
        str(n): chart_poisson(n, (59.2, 455.4), (3.03, 10.5), 3, (0.5, 0.95))
        for n in (100, 500)}
    print(res["count_chart_poisson_k3"])
    res["count_oc_fixed_k3"] = [rmisc.count_oc_fixed(6, 100, 0.02, pd, 3)
                                for pd in (0.02, 0.04, 0.08)]
    print(res["count_oc_fixed_k3"])
    # the case of ref_misc.py, computed again as a check
    chk = ratio_probs(100, 20, 980)
    print("check of ratio_probs, n = 100:", chk[5:], "finer rule:",
          ratio_probs(100, 20, 980, nx=30, nz=20)[5:])
    crit, prob, below = [], [], []
    for n in range(20, 121):
        p = ratio_probs(n, 20, 980)
        crit.append(len(p) - 1)
        prob.append(p[-1])
        below.append(p[-2])
    res["signal_count_20_120"] = {"n": list(range(20, 121)), "y_crit": crit,
                                  "prob": prob, "prob_below": below}
    print("smallest distance from the cutoff:",
          min(min(prob) - 0.8, 0.8 - max(below)))
    close = [(n, c, round(p, 5)) for n, c, p in
             zip(range(20, 121), crit, prob) if p < 0.805]
    print("within 0.005 above the cutoff:", close)
    rc.dump(res, "ref_unequal_settings.json")
