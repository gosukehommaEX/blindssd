# blindssd: Safety Signal Detection for Blinded Clinical Trial Data

The package computes the posterior probability of a safety signal from
blinded clinical trial data with published Bayesian methods:

- the Poisson-based model BDRIBS of Mukhopadhyay et al. (2018) with the
  total exposure time or the total time at risk, as specified by
  Duncan (2026)
  ([`bdribs_post`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)),
  and the tools of Waterhouse et al. (2022) for it
  ([`bdribs_grid`](https://gosukehommaex.github.io/blindssd/reference/bdribs_grid.md),
  [`pooled_ratio`](https://gosukehommaex.github.io/blindssd/reference/pooled_ratio.md));

- the binomial model of Ball and Schnell (2016)
  ([`binbeta_post`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md))
  and the model of Goren et al. (2020) for several studies
  ([`multibin_post`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md)),
  also with completed studies that have been unblinded (Lin et al.,
  2020);

- the method of Gould and Wang (2017)
  ([`canary_post`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md));

- the exponential Bernoulli and log-logistic Bernoulli mixture models of
  Duncan (2026)
  ([`expbern_post`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md),
  [`llbern_post`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md));

- the exposure-time Poisson model of Schnell and Ball (2016)
  ([`exptime_post`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md));

- the meta-analytic predictive prior and mixture likelihood of Brock et
  al. (2023)
  ([`map_beta`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md),
  [`mapbern_post`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md));

- the Bayesian posterior probability threshold (BPPT) method for the
  pooled event proportion or rate of Ball (2011) and Ye et al. (2020),
  with the exact operating characteristics of continuous monitoring
  ([`bppt_post`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md),
  [`bppt_boundary`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md),
  [`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md));

- the control charts of the total event count of Gould (2016)
  ([`count_chart`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md),
  [`rr_prior`](https://gosukehommaex.github.io/blindssd/reference/rr_prior.md),
  [`rr_cdf`](https://gosukehommaex.github.io/blindssd/reference/rr_cdf.md)).

All posterior quantities are obtained by numerical integration or in
closed form, so no Markov chain Monte Carlo sampling is needed.

For comparison, two frequentist rules for the pooled event count are
included: the sequential probability ratio test (SPRT), applied to
blinded data by Yao et al. (2013) and Ye et al. (2020)
([`sprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md)),
and the maximized SPRT of Kulldorff et al. (2011)
([`maxsprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)).

## Names of the arguments

The arguments follow the notation of the articles, so the same role can
have different names:

- the critical value of the tested quantity is `rr0` for a ratio,
  `rate0`
  ([`exptime_post()`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md),
  [`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md))
  or `p0`
  ([`binbeta_post()`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md))
  for the parameter of the study drug, and `crit` for the metric of
  [`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md)
  and for the pooled proportion or rate of the `bppt_*()` functions. In
  [`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md)
  and
  [`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md),
  `rate0` is the pooled proportion or rate under the null hypothesis;

- `cutoff` is always the threshold of the posterior probability;

- the discount factor of the historical data is `df` in
  [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)
  and
  [`expbern_post()`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md),
  and `df_p` in
  [`llbern_post()`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md);

- the group without the study drug is called placebo in the models of
  Duncan (2026) and control elsewhere;

- [`rr_cdf()`](https://gosukehommaex.github.io/blindssd/reference/rr_cdf.md)
  has the prior of the study drug before that of the control. The other
  functions have `prior_c` first. Use the names of the arguments when
  both are given.

## References

Duncan, B. (2026). Robust safety monitoring and signal detection using
alternatives to the standard Poisson distribution. *Journal of
Biopharmaceutical Statistics*, 36(2), 227–244.
[doi:10.1080/10543406.2024.2395532](https://doi.org/10.1080/10543406.2024.2395532)

Kulldorff, M., Davis, R. L., Kolczak, M., Lewis, E., Lieu, T. and Platt,
R. (2011). A maximized sequential probability ratio test for drug and
vaccine safety surveillance. *Sequential Analysis*, 30(1), 58–78.
[doi:10.1080/07474946.2011.539924](https://doi.org/10.1080/07474946.2011.539924)

Mukhopadhyay, S., Waterhouse, B., and Hartford, A. (2018). Bayesian
detection of potential risk using inference on blinded safety data.
*Pharmaceutical Statistics*, 17(6), 823–834.
[doi:10.1002/pst.1898](https://doi.org/10.1002/pst.1898)

Yao, B., Zhu, L., Jiang, Q. and Xia, H. A. (2013). Safety monitoring in
clinical trials. *Pharmaceutics*, 5(1), 94–106.
[doi:10.3390/pharmaceutics5010094](https://doi.org/10.3390/pharmaceutics5010094)

## See also

Useful links:

- <https://github.com/gosukehommaEX/blindssd>

- <https://gosukehommaex.github.io/blindssd/>

- Report bugs at <https://github.com/gosukehommaEX/blindssd/issues>

## Author

**Maintainer**: Gosuke Homma <my.name.is.gosuke@gmail.com>
([ORCID](https://orcid.org/0000-0002-6854-5627))

Authors:

- Gosuke Homma <my.name.is.gosuke@gmail.com>
  ([ORCID](https://orcid.org/0000-0002-6854-5627))

Other contributors:

- Md Nazir Uddin \[contributor\]
