# Package index

## Posterior probability of a safety signal

Posterior distributions under the models of the package, and the methods
for their results.

- [`bdribs_post()`](https://gosukehommaex.github.io/bssd/reference/bdribs_post.md)
  : Posterior probability of a safety signal under the BDRIBS model
- [`binbeta_post()`](https://gosukehommaex.github.io/bssd/reference/binbeta_post.md)
  : Posterior of the event proportions under the blinded binomial model
- [`multibin_post()`](https://gosukehommaex.github.io/bssd/reference/multibin_post.md)
  : Posterior of the rate ratio from blinded event counts of several
  studies
- [`canary_post()`](https://gosukehommaex.github.io/bssd/reference/canary_post.md)
  : Posterior of the risk elevation from the total event count
- [`expbern_post()`](https://gosukehommaex.github.io/bssd/reference/expbern_post.md)
  : Posterior probability of a safety signal under the EXP_BERN model
- [`llbern_post()`](https://gosukehommaex.github.io/bssd/reference/llbern_post.md)
  : Posterior probability of a safety signal under the LL_BERN model
- [`exptime_post()`](https://gosukehommaex.github.io/bssd/reference/exptime_post.md)
  : Posterior of the event rates under the exposure-time Poisson model
- [`mapbern_post()`](https://gosukehommaex.github.io/bssd/reference/mapbern_post.md)
  : Posterior probability of a higher event probability on study drug
  with a meta-analytic predictive prior
- [`map_beta()`](https://gosukehommaex.github.io/bssd/reference/map_beta.md)
  : Meta-analytic predictive prior of an event probability
- [`print(`*`<bssd_post>`*`)`](https://gosukehommaex.github.io/bssd/reference/print.bssd_post.md)
  : Print a posterior summary for safety signal detection
- [`plot(`*`<bssd_post>`*`)`](https://gosukehommaex.github.io/bssd/reference/plot.bssd_post.md)
  : Plot the posterior distribution of the tested quantity
- [`summary(`*`<bssd_post>`*`)`](https://gosukehommaex.github.io/bssd/reference/summary.bssd_post.md)
  : Summarize a posterior for safety signal detection as a data frame

## Monitoring the pooled count

The BPPT method with its boundaries and the exact operating
characteristics of continuous monitoring, and the control charts of the
total event count with the priors of the study drug parameter.

- [`bppt_post()`](https://gosukehommaex.github.io/bssd/reference/bppt_post.md)
  : Posterior of the pooled event proportion or rate (BPPT)
- [`bppt_boundary()`](https://gosukehommaex.github.io/bssd/reference/bppt_boundary.md)
  : Smallest pooled count with a BPPT signal
- [`bppt_oc()`](https://gosukehommaex.github.io/bssd/reference/bppt_oc.md)
  : Exact operating characteristics of continuous monitoring of a pooled
  count
- [`count_chart()`](https://gosukehommaex.github.io/bssd/reference/count_chart.md)
  : Control chart of the blinded total event count
- [`rr_prior()`](https://gosukehommaex.github.io/bssd/reference/rr_prior.md)
  : Prior of the study drug parameter for control charts
- [`rr_cdf()`](https://gosukehommaex.github.io/bssd/reference/rr_cdf.md)
  : Distribution function of the ratio of the study drug and control
  parameters
- [`print(`*`<bssd_boundary>`*`)`](https://gosukehommaex.github.io/bssd/reference/print.bssd_boundary.md)
  : Print a boundary of event counts
- [`plot(`*`<bssd_boundary>`*`)`](https://gosukehommaex.github.io/bssd/reference/plot.bssd_boundary.md)
  : Plot a boundary of event counts
- [`print(`*`<bssd_oc>`*`)`](https://gosukehommaex.github.io/bssd/reference/print.bssd_oc.md)
  : Print the operating characteristics of monitoring a pooled count
- [`plot(`*`<bssd_oc>`*`)`](https://gosukehommaex.github.io/bssd/reference/plot.bssd_oc.md)
  : Plot the operating characteristics of monitoring a pooled count
- [`print(`*`<bssd_chart>`*`)`](https://gosukehommaex.github.io/bssd/reference/print.bssd_chart.md)
  : Print a control chart of the total event count
- [`plot(`*`<bssd_chart>`*`)`](https://gosukehommaex.github.io/bssd/reference/plot.bssd_chart.md)
  : Plot a control chart of the total event count

## Monitoring tools

Grids of BDRIBS results, pooled trials, decision boundaries for event
counts and their exact operating characteristics, and elicitation of
priors.

- [`bdribs_grid()`](https://gosukehommaex.github.io/bssd/reference/bdribs_grid.md)
  : Posterior probabilities of the BDRIBS model on a grid of data
- [`pooled_ratio()`](https://gosukehommaex.github.io/bssd/reference/pooled_ratio.md)
  : Randomization ratio of blinded data pooled from several studies
- [`signal_count()`](https://gosukehommaex.github.io/bssd/reference/signal_count.md)
  : Smallest event count that gives a signal
- [`count_oc()`](https://gosukehommaex.github.io/bssd/reference/count_oc.md)
  : Probability that the blinded event count reaches a critical value
- [`elicit_prior()`](https://gosukehommaex.github.io/bssd/reference/elicit_prior.md)
  : Prior parameters from two quantiles

## Exposure and the log-logistic distribution

- [`time_at_risk()`](https://gosukehommaex.github.io/bssd/reference/time_at_risk.md)
  : Total exposure time and total time at risk
- [`ll_cdf()`](https://gosukehommaex.github.io/bssd/reference/ll_cdf.md)
  : Cumulative incidence of the log-logistic distribution
- [`ll_mu()`](https://gosukehommaex.github.io/bssd/reference/ll_mu.md) :
  Location parameter of the log-logistic distribution for a given
  incidence

## Simulation

- [`sim_blinded()`](https://gosukehommaex.github.io/bssd/reference/sim_blinded.md)
  : Simulate blinded clinical trial data on an adverse event
- [`sim_oc()`](https://gosukehommaex.github.io/bssd/reference/sim_oc.md)
  : Operating characteristics of the signal detection models by
  simulation
- [`print(`*`<bssd_sim>`*`)`](https://gosukehommaex.github.io/bssd/reference/print.bssd_sim.md)
  : Print the operating characteristics of the models by simulation
- [`plot(`*`<bssd_sim>`*`)`](https://gosukehommaex.github.io/bssd/reference/plot.bssd_sim.md)
  : Plot the operating characteristics of the models by simulation
- [`compare_oc()`](https://gosukehommaex.github.io/bssd/reference/compare_oc.md)
  : Compare the operating characteristics of the models by simulation
- [`print(`*`<bssd_compare>`*`)`](https://gosukehommaex.github.io/bssd/reference/print.bssd_compare.md)
  : Print a comparison of the operating characteristics of the models
- [`plot(`*`<bssd_compare>`*`)`](https://gosukehommaex.github.io/bssd/reference/plot.bssd_compare.md)
  : Plot a comparison of the operating characteristics of the models
