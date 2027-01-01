# Reproduction of published results

The scripts in this folder reproduce numerical results of the articles whose
methods are implemented in blindssd, with the functions of the package.

| Script | Article | Run time |
|---|---|---|
| `reproduce_Mukhopadhyay2018.R` | Mukhopadhyay, Waterhouse and Hartford (2018), Pharmaceutical Statistics 17(6):823-834: Table 1, hypothetical examples 1 and 2, operating characteristics in Section 5 | about one minute |
| `reproduce_Duncan2026.R` | Duncan (2026), Journal of Biopharmaceutical Statistics 36(2):227-244: Table 1, the descriptions of the scenarios in Section 4, Figure 1 | a few seconds |
| `reproduce_Duncan2026_simulation.R` | Duncan (2026): simulations for Figures 2 to 10 and the false positive rates in Section 4.2 (assumptions in the header of the script) | about one hour with 1000 simulated trials per scenario and 20 cores (`n_cores`, after `devtools::install()`), about five hours on one core |
| `reproduce_Duncan2026_figures.R` | Duncan (2026): figures and judgements from the simulation results | seconds |
| `reproduce_Duncan2026_prior_simulation.R` | Duncan (2026): simulations for Figures 4 to 6 with other priors of BDRIBS and EXP_BERN than in the main simulation, which explain the differences in the statements D_Q_F5a and D_Q_F6a (settings in the header of the script) | about ten minutes with 2000 simulated trials per scenario and 7 or more cores (`n_cores`, after `devtools::install()`) |
| `reproduce_Duncan2026_prior.R` | Duncan (2026): judgements from the results of `reproduce_Duncan2026_prior_simulation.R`; the priors were chosen after the comparison of the main simulation with the article, so the PASS items show that such priors explain the figures, not that the article used them | seconds |
| `reproduce_Schnell2016.R` | Schnell and Ball (2016), Therapeutic Innovation & Regulatory Science 50(6):833-838: the priors in the text and the posterior summaries of Table 2 (simulated case study) | about one minute |
| `reproduce_Schnell2016_simulation.R` | Schnell and Ball (2016): simulation of Table 1 for the control rate 0.0130 (design in the header of the script) | two to three hours on one core |
| `reproduce_Schnell2016_table1.R` | Schnell and Ball (2016): judgements from the results of `reproduce_Schnell2016_simulation.R` | seconds |
| `reproduce_Gould2017.R` | Gould and Wang (2017), Statistics in Medicine 36(1):92-104: the prior parameters of Table I, the critical counts of Tables III and V, and the probabilities of Table V | about ten minutes |
| `reproduce_Brock2023_simulation.R` | Brock et al. (2023), Pharmaceutical Statistics 22(2):378-395: simulation of Tables 1 and 3 for the heterogeneity levels None and High | about six hours on one core |
| `reproduce_Brock2023.R` | Brock et al. (2023): judgements from the results of `reproduce_Brock2023_simulation.R` | seconds |
| `reproduce_Brock2023_mixture.R` | Brock et al. (2023): the same trials for rare events with 120 historical subjects (16 settings of Table 3), with the prior of the control probability approximated by a mixture that is fitted with RBesT to draws of the authors' Stan model, as in the article; requires the R package bssd (version 0.5.2 or later) from CRAN, which installs rstan and RBesT | about 30 minutes on one core |
| `reproduce_Goren2020.R` | Goren et al. (2020), Therapeutic Innovation & Regulatory Science 54:1557-1565: the posterior probabilities of Table 4 (real data) | seconds |
| `reproduce_Goren2020_simulation.R` | Goren et al. (2020): simulation of Table 2 | 30 to 50 minutes on one core |
| `reproduce_Goren2020_table2.R` | Goren et al. (2020): judgements from the results of `reproduce_Goren2020_simulation.R` | seconds |
| `reproduce_Lin2020.R` | Lin et al. (2020), Contemporary Clinical Trials 95:106068: the meta-analyses of blinded and unblinded studies in Figures 2 to 5 (the values of Figure 4 were read from the figure into `Lin2020_digitized.csv`) and, for comparison only, the relative risks of the single studies in Figure 1 | about two minutes |
| `reproduce_Waterhouse2022.R` | Waterhouse et al. (2022), Pharmaceutical Statistics 21(2):372-385: the probabilities, exposures and the pooled randomization ratio of Examples 1 to 3 | seconds |
| `reproduce_Ball2011.R` | Ball (2011), Contemporary Clinical Trials 32(Suppl. 1):S11-S17: the operating characteristics of continuous monitoring in Tables 1 to 5 (exact values from `bppt_oc()` against the published simulation results) | seconds |
| `reproduce_Ye2020.R` | Ye et al. (2020), Therapeutic Innovation & Regulatory Science 54:1175-1184: the BPPT posterior probabilities, the SPRT critical numbers of events and the MaxSPRT log likelihood ratios of Tables 2, 3 and 6 | seconds |
| `reproduce_Yao2013.R` | Yao et al. (2013), Pharmaceutics 5(1):94-106: the SPRT boundary for blinded data of Table 1 | seconds |
| `reproduce_Kulldorff2017.R` | Kulldorff and Silva (2017), REVSTAT Statistical Journal 15(3):373-394: the critical values of the MaxSPRT for Poisson data in Table 1, the power in Table 2 and the type I errors in Table 4 (upper limits up to 100) | less than a minute |
| `reproduce_Gould2016.R` | Gould (2016), Statistics in Medicine 35(30):5561-5578: the prior parameters of Section 4 (control priors and the study drug priors of approaches 2 and 3) | about ten seconds |
| `summarize.R` | collects the judgements into `results/SUMMARY.md` | seconds |

The run times of the simulations of Schnell and Ball (2016), Brock et al.
(2023) and Goren et al. (2020) on one core were measured with short runs on
2026-12-30 on Linux servers. The saved results of these simulations were
computed with 20 cores of a laptop (Intel Core Ultra 7 155H, 22 logical
processors, Windows) in 3.9, 1.6 and 0.6 hours (element `run_time` of the
RDS files), so many cores of a laptop need not be faster than one core of a
server. The times of the simulations of Duncan (2026) are estimates from short
runs on the same laptop on 2026-11-28. All simulation scripts can use several
cores (`n_cores`, after `devtools::install()`).

`schnell2016_data.R` generates the simulated data of Schnell and Ball
(2016) with the same calls to the random number generator as the authors'
code, so that a seed gives the same data; it is sourced by the two scripts
of that article. The simulations (`*_simulation.R`) are not rerun unless the
model code changes; the scripts that judge their results read the saved
`results/*_simulation.rds`.

Run the scripts from the package root after `devtools::load_all()` (or
`library(blindssd)`), in the order of the table, for example
`source("inst/reproduce/reproduce_Duncan2026.R")`.

Each script writes `results/reproduce_<Article>.csv` with one row per item and
the judgement:

- PASS: the reproduced value agrees with the published value within the
  tolerance given in the script.
- EXPLAINED: the values differ, and the reason is registered in
  `explained.csv`.
- FAIL: the values differ without an identified reason, or the reproduced
  value is NA.
- NOT JUDGED: there is a published value, but no tolerance, because the
  article does not report the settings or the data that are needed to judge
  it (for example the simulations of Duncan, 2026, whose published values are
  read from the figures in `Duncan2026_digitized.csv`). The values are shown
  for comparison only.
- NO REFERENCE: there is no published value to compare with.

Each script ends with a self-check that shifts the published values of the
PASS items by five times their tolerance and stops unless all of them become
FAIL, so that the tolerances are not too loose to detect a difference. The
self-check also stops when no item is PASS (for example, when all tolerances
are NA by mistake), because the judgement is then vacuous.
`judge.R` contains the shared functions.

## Published values that are not reproduced

**Brock et al. (2023), EXPLAINED.** The mean of the posterior probability over
the simulated trials is reproduced in 81 of the 96 settings of Tables 1 and 3,
and the differences in the other 15 settings have the direction and the size of
the effect of two approximations of the MAP prior in the article. The article
does not describe the following aspects of the simulation. They were inferred
from the agreement of the results.

- Follow-up times of the historical subjects. The test data sets of the package
  bssd of the authors (<https://github.com/openpharma/bssd>) have historical
  arms with 0.5, 1 and 1.5 years of follow-up, in the order of the multipliers
  of the hazard. `reproduce_Brock2023_simulation.R` uses these times. Version
  0.2.0 of blindssd assumed one year for all historical subjects, and 41 of the
  96 means were not reproduced.
- Constraint of the mixture approximation. The article fits a mixture of beta
  densities to the MCMC draws of the prior of the control probability with
  RBesT 1.6-1 and does not report the settings. Since version 1.6-0, RBesT
  constrains the shape parameters to be greater than 1 by default. With zero to
  two historical events, which are frequent for rare events with 120 historical
  subjects, the constrained mixture is much closer to zero than the prior, and
  the posterior probability is too large.
- MCMC draws of the prior. With the default settings of the sampler, the draws of
  the authors' Stan model contain too few values close to zero when there are
  few historical events, which makes the effect of the constraint smaller. The
  article does not report the settings of the sampler.

`reproduce_Brock2023_mixture.R` fits constrained mixtures to draws of the
authors' Stan model (`bssd::stan_map_patient_data()`). With them, the means of
all 16 settings with rare events and 120 historical subjects agree with the
published means within the tolerance (items `*_RBEST`). With independent draws from the correct prior, which have no
sampling error of MCMC, the constrained mixtures give means that are too high in
several of these settings (column `note`), so both approximations are needed
for the agreement. blindssd integrates the prior without them.

**Lin et al. (2020), EXPLAINED.** The article states the control prior
Beta(8, 492) for the blinded studies of the first example. With this prior,
13 of the 16 values of Figure 2 are not reproduced (items `LI_F2S_*`). With
Beta(7, 493), all values of Figures 2 and 3 are reproduced, so a prior close to
it was probably used; other priors with a mean near 1.4% and a prior sample size
near 500 give similar values. Three other settings were chosen because
they give the published values: the prior N(0, 5^2) of the logarithm of the
rate ratio, which is not reported; the definition of the weight of the blinded
studies, because the formula and the text of the article define it differently
and neither definition reproduces the figures
(`inst/validation/python/ref_lin2020_weight.py` compares four readings); and
posterior medians as point estimates in Figures 4 and 5. The
relative risks of the single studies in Figure 1 are NOT JUDGED, because the
article does not state how they were computed. The events BB, CC and DD of
Figure 5 have no data in the article.

**Duncan (2026), NOT JUDGED and one FAIL.** The proportions of trials with a
signal and the mean risk differences in Figures 2 to 10 and Section 4.2 differ
from the published values, in some scenarios by much
(`results/SUMMARY.md` gives the median and the largest difference for each
figure). The article does not report the priors and all settings of the
simulations, and another prior changes the results by as much
(`reproduce_Duncan2026_prior.R`), so these values are not judged. The
statements of the article about the figures (items `D_Q_*`) are judged; one of
them (`D_Q_F8b`) is FAIL.

**Ye et al. (2020), NOT JUDGED.** The article does not report the settings of
the critical values of the MaxSPRT in Tables 3 and 6. The values of
`maxsprt_boundary()` for analyses at the exposures of the tables are higher by
0.6 to 0.8.

**Gould (2016), Schnell and Ball (2016) and Waterhouse et al. (2022), NOT
JUDGED.** Some items refer to a single simulated data set, to values given only
approximately, or to priors that the article does not use; the column `note` of
the results gives the reason for each.
