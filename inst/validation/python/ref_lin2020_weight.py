"""Four readings of the weight of the blinded studies in Lin et al. (2020).

Equations (5) and (6) of the article raise the product of the likelihood of
the blinded studies and the prior density of their control probabilities
theta to the power w, but do not state how theta is integrated out. This
script computes Figure 3 and event AA of Figure 5 with four readings:

integrated  power w of the likelihood of delta after integration over theta
            (used by multibin_post())
beta        likelihood to the power w and prior Beta(w a, w b)
likelihood  likelihood to the power w and prior Beta(a, b) (the usual power
            prior)
density     product of the likelihood and the prior density of theta to the
            power w, integrated over theta

and counts the published values within the tolerance of
inst/reproduce/reproduce_Lin2020.R (three standard errors of 4000 independent
draws plus 0.005). It also gives P(delta > 1) for a small weight in a
constructed example with a control probability of 0.4 (figure "example"),
where the published column holds the value without the blinded studies.

All integrals are sums over dense grids of logit(theta) and log(delta), an
algorithm that differs from that of the package. The settings (N(0, 5^2) prior
of log(delta), Beta(7, 493) control prior) are those of
reproduce_Lin2020.R. Output: ref_lin2020_weight.csv. Run with python3 -B from
this folder (seconds).
"""
import csv
import numpy as np

LD = np.linspace(-30, np.log(300), 1500)
D = np.exp(LD)


def set_grid(lo, hi, size):
    """Grid of logit(theta), with log(theta) and log(1 - theta)."""
    global TH, LTH, L1
    u = np.linspace(lo, hi, size)
    LTH, L1 = -np.log1p(np.exp(-u)), -np.log1p(np.exp(u))
    TH = np.exp(LTH)


def log_sum(a):
    m = a.max(axis=0)
    return m + np.log(np.exp(a - m).sum(axis=0))


def unblinded(y_c, n_c, y_d, n_d):
    p = TH[:, None] * D[None, :]
    lik = np.where(p < 1, y_d * np.log(p) + (n_d - y_d) *
                   np.log1p(-np.minimum(p, 1 - 1e-15)), -np.inf)
    return log_sum(lik + ((1 + y_c) * LTH + (1 + n_c - y_c) * L1)[:, None])


def blinded(y, n, r, a, b, w):
    """Likelihood to the power w, prior Beta(a, b), theta integrated out."""
    p = TH[:, None] * (1 - r + r * D[None, :])
    lik = np.where(TH[:, None] * D[None, :] <= 1, w * (
        y * np.log(p) + (n - y) * np.log1p(-np.minimum(p, 1 - 1e-15))),
        -np.inf)
    return log_sum(lik + (a * LTH + b * L1)[:, None])


READINGS = {
    "integrated": lambda s, a, b, w: w * blinded(*s, a, b, 1),
    "beta": lambda s, a, b, w: blinded(*s, w * a, w * b, w),
    "likelihood": lambda s, a, b, w: blinded(*s, a, b, w),
    "density": lambda s, a, b, w: blinded(*s, w * (a - 1) + 1,
                                          w * (b - 1) + 1, w)}


def summaries(loglik):
    """Posterior summaries and standard errors of 4000 draws."""
    q = loglik - 0.5 * (LD / 5) ** 2
    p = np.exp(q - q.max())
    p /= p.sum()
    c = np.cumsum(p) - p / 2

    def quant(v):
        return np.exp(np.interp(v, c, LD))
    out = {}
    m = (p * D).sum()
    out["mean"] = (m, np.sqrt(((p * D * D).sum() - m * m) / 4000))
    for name, v in (("lower", 0.025), ("median", 0.5), ("upper", 0.975)):
        slope = (quant(v + 0.004) - quant(v - 0.004)) / 0.008
        out[name] = (quant(v), slope * np.sqrt(v * (1 - v) / 4000))
    pr = 1 - np.interp(0, LD, c)
    out["prob"] = (pr, np.sqrt(pr * (1 - pr) / 4000))
    return out


STI = {"figure": "Figure 3", "prior": (7, 493),
       "unblinded": [(0, 118, 8, 236), (1, 102, 3, 203), (4, 80, 16, 164)],
       "blinded": [(5, 307, 1 / 2), (6, 582, 1 / 2), (2, 68, 1 / 2),
                   (7, 307, 2 / 3)],
       "names": ("mean", "lower", "upper", "prob"),
       "published": {0: (1.91, 0.84, 4.04, 0.93), 0.2: (1.80, 0.84, 3.53, 0.93),
                     0.5: (1.71, 0.85, 3.12, 0.93),
                     0.8: (1.66, 0.86, 2.88, 0.93),
                     1: (1.63, 0.88, 2.75, 0.94)}}
AA = {"figure": "Figure 5", "prior": (57, 789),
      "unblinded": [(6, 120, 27, 230), (14, 179, 27, 195)],
      "blinded": [(48, 453, 1 / 2), (61, 399, 2 / 3), (21, 178, 1 / 2)],
      "names": ("median", "lower", "upper"),
      "published": {0: (1.80, 1.14, 2.97), 0.2: (2.01, 1.35, 3.02),
                    0.5: (2.19, 1.58, 3.03), 0.8: (2.29, 1.72, 3.00),
                    1: (2.33, 1.79, 2.99)}}

if __name__ == "__main__":
    rows = []
    set_grid(-13, 6, 1300)
    for ex in (STI, AA):
        lu = sum(unblinded(*s) for s in ex["unblinded"])
        for reading, fun in READINGS.items():
            for w, pub in ex["published"].items():
                lb = sum(fun(s, *ex["prior"], w)
                         for s in ex["blinded"]) if w > 0 else 0.0
                res = summaries(lu + lb)
                for name, v in zip(ex["names"], pub):
                    val, se = res[name]
                    tol = 3 * se + 0.005
                    rows.append([reading, ex["figure"], w, name, v,
                                 "%.4f" % val, "%.4f" % tol,
                                 int(abs(val - v) <= tol)])
    # constructed example: control probability 0.4, one unblinded and three
    # identical blinded studies; the grid is wide because the shape parameters
    # w a and w b are small
    set_grid(-120, 80, 8000)
    lu = unblinded(20, 50, 22, 50)
    p0 = summaries(lu)["prob"][0]
    for reading, fun in READINGS.items():
        for w in (0.01, 0.1):
            lb = 3 * fun((40, 100, 1 / 2), 40, 60, w)
            rows.append([reading, "example", w, "prob", "%.4f" % p0,
                         "%.4f" % summaries(lu + lb)["prob"][0], "", ""])
    with open("ref_lin2020_weight.csv", "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["reading", "figure", "weight", "quantity", "published",
                      "computed", "tolerance", "within"])
        out.writerows(rows)
    for reading in READINGS:
        for fig in ("Figure 3", "Figure 5"):
            sel = [r for r in rows if r[0] == reading and r[1] == fig]
            print(reading, fig, sum(r[7] for r in sel), "of", len(sel))
    for r in rows:
        if r[1] == "example":
            print(*r[:6])
