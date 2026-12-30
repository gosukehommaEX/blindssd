# Package index

## Posterior probability of a safety signal

Posterior distributions under the models of the package, and the methods
for their results.

- [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)
  : Posterior probability of a safety signal under the BDRIBS model
- [`binbeta_post()`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md)
  : Posterior of the event proportions under the blinded binomial model
- [`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md)
  : Posterior of the rate ratio from blinded event counts of several
  studies
- [`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md)
  : Posterior of the risk elevation from the total event count
- [`expbern_post()`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md)
  : Posterior probability of a safety signal under the EXP_BERN model
- [`llbern_post()`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md)
  : Posterior probability of a safety signal under the LL_BERN model
- [`exptime_post()`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md)
  : Posterior of the event rates under the exposure-time Poisson model
- [`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md)
  : Posterior probability of a higher event probability on study drug
  with a meta-analytic predictive prior
- [`map_beta()`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md)
  : Meta-analytic predictive prior of an event probability
- [`print(`*`<blindssd_post>`*`)`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_post.md)
  : Print a posterior summary for safety signal detection
- [`plot(`*`<blindssd_post>`*`)`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_post.md)
  : Plot the posterior distribution of the tested quantity
- [`summary(`*`<blindssd_post>`*`)`](https://gosukehommaex.github.io/blindssd/reference/summary.blindssd_post.md)
  : Summarize a posterior for safety signal detection as a data frame

## Monitoring the pooled count

The BPPT method with its boundaries and the exact operating
characteristics of continuous monitoring, the frequentist rules SPRT and
MaxSPRT for comparison, and the control charts of the total event count
with the priors of the study drug parameter.

- [`bppt_post()`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md)
  : Posterior of the pooled event proportion or rate (BPPT)
- [`bppt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md)
  : Smallest pooled count with a BPPT signal
- [`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
  : Exact operating characteristics of continuous monitoring of a pooled
  count
- [`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md)
  : Smallest pooled count with a signal of the sequential probability
  ratio test
- [`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)
  : Smallest pooled count with a signal of the maximized sequential
  probability ratio test
- [`count_chart()`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md)
  : Control chart of the blinded total event count
- [`rr_prior()`](https://gosukehommaex.github.io/blindssd/reference/rr_prior.md)
  : Prior of the study drug parameter for control charts
- [`rr_cdf()`](https://gosukehommaex.github.io/blindssd/reference/rr_cdf.md)
  : Distribution function of the ratio of the study drug and control
  parameters
- [`print(`*`<blindssd_boundary>`*`)`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_boundary.md)
  : Print a boundary of event counts
- [`plot(`*`<blindssd_boundary>`*`)`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_boundary.md)
  : Plot a boundary of event counts
- [`print(`*`<blindssd_oc>`*`)`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_oc.md)
  : Print the operating characteristics of monitoring a pooled count
- [`plot(`*`<blindssd_oc>`*`)`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_oc.md)
  : Plot the operating characteristics of monitoring a pooled count
- [`print(`*`<blindssd_chart>`*`)`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_chart.md)
  : Print a control chart of the total event count
- [`plot(`*`<blindssd_chart>`*`)`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_chart.md)
  : Plot a control chart of the total event count

## Monitoring tools

Grids of BDRIBS results, pooled trials, decision boundaries for event
counts and their exact operating characteristics, and elicitation of
priors.

- [`bdribs_grid()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_grid.md)
  : Posterior probabilities of the BDRIBS model on a grid of data
- [`pooled_ratio()`](https://gosukehommaex.github.io/blindssd/reference/pooled_ratio.md)
  : Randomization ratio of blinded data pooled from several studies
- [`signal_count()`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md)
  : Smallest event count that gives a signal
- [`count_oc()`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md)
  : Probability that the blinded event count reaches a critical value
- [`elicit_prior()`](https://gosukehommaex.github.io/blindssd/reference/elicit_prior.md)
  : Prior parameters from two quantiles

## Exposure and the log-logistic distribution

- [`time_at_risk()`](https://gosukehommaex.github.io/blindssd/reference/time_at_risk.md)
  : Total exposure time and total time at risk
- [`ll_cdf()`](https://gosukehommaex.github.io/blindssd/reference/ll_cdf.md)
  : Cumulative incidence of the log-logistic distribution
- [`ll_mu()`](https://gosukehommaex.github.io/blindssd/reference/ll_mu.md)
  : Location parameter of the log-logistic distribution for a given
  incidence

## Simulation

- [`sim_blinded()`](https://gosukehommaex.github.io/blindssd/reference/sim_blinded.md)
  : Simulate blinded clinical trial data on an adverse event
- [`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
  : Operating characteristics of the signal detection models by
  simulation
- [`print(`*`<blindssd_sim>`*`)`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_sim.md)
  : Print the operating characteristics of the models by simulation
- [`plot(`*`<blindssd_sim>`*`)`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_sim.md)
  : Plot the operating characteristics of the models by simulation
- [`compare_oc()`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md)
  : Compare the operating characteristics of the models by simulation
- [`print(`*`<blindssd_compare>`*`)`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_compare.md)
  : Print a comparison of the operating characteristics of the models
- [`plot(`*`<blindssd_compare>`*`)`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_compare.md)
  : Plot a comparison of the operating characteristics of the models
