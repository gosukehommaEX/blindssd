# Reproduction of published results

The scripts in this folder reproduce numerical results of the articles whose
methods are implemented in blindssd, with the functions of the package.

| Script | Article | Run time |
|---|---|---|
| `reproduce_Mukhopadhyay2018.R` | Mukhopadhyay, Waterhouse and Hartford (2018), Pharmaceutical Statistics 17(6):823-834: Table 1, hypothetical examples 1 and 2, operating characteristics in Section 5 | about one minute |
| `reproduce_Duncan2026.R` | Duncan (2026), Journal of Biopharmaceutical Statistics 36(2):227-244: Table 1, the descriptions of the scenarios in Section 4, Figure 1 | a few seconds |
| `reproduce_Duncan2026_simulation.R` | Duncan (2026): simulations for Figures 2 to 10 and the false positive rates in Section 4.2 (assumptions in the header of the script) | about one hour with 1000 simulated trials per scenario and 20 cores (`n_cores`, after `devtools::install()`), about five hours on one core |
| `reproduce_Duncan2026_figures.R` | Duncan (2026): figures and judgements from the simulation results | seconds |
| `reproduce_Duncan2026_prior_simulation.R` | Duncan (2026): simulations for Figures 4 to 6 with other priors of BDRIBS and EXP_BERN than in the main simulation, which explain the failed statements D_Q_F5a and D_Q_F6a (settings in the header of the script) | about ten minutes with 2000 simulated trials per scenario and 7 or more cores (`n_cores`, after `devtools::install()`) |
| `reproduce_Duncan2026_prior.R` | Duncan (2026): judgements from the results of `reproduce_Duncan2026_prior_simulation.R` | seconds |
| `reproduce_Schnell2016.R` | Schnell and Ball (2016), Therapeutic Innovation & Regulatory Science 50(6):833-838: the priors in the text and the posterior summaries of Table 2 (simulated case study) | about one minute |
| `reproduce_Schnell2016_simulation.R` | Schnell and Ball (2016): simulation of Table 1 for the control rate 0.0130 (design in the header of the script) | about two hours with 20 cores (`n_cores`, after `devtools::install()`), about 20 hours on one core |
| `reproduce_Schnell2016_table1.R` | Schnell and Ball (2016): judgements from the results of `reproduce_Schnell2016_simulation.R` | seconds |
| `reproduce_Gould2017.R` | Gould and Wang (2017), Statistics in Medicine 36(1):92-104: the prior parameters of Table I, the critical counts of Tables III and V, and the probabilities of Table V | about ten minutes |
| `reproduce_Brock2023_simulation.R` | Brock et al. (2023), Pharmaceutical Statistics 22(2):378-395: simulation of Tables 1 and 3 for the heterogeneity levels None and High | about one hour with 20 cores (`n_cores`, after `devtools::install()`), about four hours on one core |
| `reproduce_Brock2023.R` | Brock et al. (2023): judgements from the results of `reproduce_Brock2023_simulation.R` | seconds |
| `reproduce_Goren2020.R` | Goren et al. (2020), Therapeutic Innovation & Regulatory Science 54:1557-1565: the posterior probabilities of Table 4 (real data) | seconds |
| `reproduce_Goren2020_simulation.R` | Goren et al. (2020): simulation of Table 2 | about 30 minutes with 20 cores (`n_cores`, after `devtools::install()`), one to two hours on one core |
| `reproduce_Goren2020_table2.R` | Goren et al. (2020): judgements from the results of `reproduce_Goren2020_simulation.R` | seconds |
| `reproduce_Waterhouse2022.R` | Waterhouse et al. (2022), Pharmaceutical Statistics 21(2):372-385: the probabilities, exposures and the pooled randomization ratio of Examples 1 to 3 | seconds |
| `reproduce_Ball2011.R` | Ball (2011), Contemporary Clinical Trials 32(Suppl. 1):S11-S17: the operating characteristics of continuous monitoring in Tables 1 to 5 (exact values from `bppt_oc()` against the published simulation results) | seconds |
| `reproduce_Ye2020.R` | Ye et al. (2020), Therapeutic Innovation & Regulatory Science 54:1175-1184: the BPPT posterior probabilities, the SPRT critical numbers of events and the MaxSPRT log likelihood ratios of Tables 2, 3 and 6 | seconds |
| `reproduce_Yao2013.R` | Yao et al. (2013), Pharmaceutics 5(1):94-106: the SPRT boundary for blinded data of Table 1 | seconds |
| `reproduce_Kulldorff2017.R` | Kulldorff and Silva (2017), REVSTAT Statistical Journal 15(3):373-394: the critical values of the MaxSPRT for Poisson data in Table 1, the power in Table 2 and the type I errors in Table 4 (upper limits up to 100) | less than a minute |
| `reproduce_Gould2016.R` | Gould (2016), Statistics in Medicine 35(30):5561-5578: the prior parameters of Section 4 (control priors and the study drug priors of approaches 2 and 3) | about ten seconds |
| `summarize.R` | collects the judgements into `results/SUMMARY.md` | seconds |

The run times of the simulations with 20 cores were extrapolated on
2026-11-28 from two short runs of each script on a laptop (Intel Core Ultra 7
155H, 22 logical processors, Windows), and the times on one core were
estimated from the times per trial or per call on the same day. Full runs can
take longer, because the processor slows down under a long full load.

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
- FAIL: the values differ without a registered reason, or the reproduced
  value is NA.
- INFO: no published value to compare with, or a value shown for comparison
  only (the simulation results of Duncan, 2026, whose settings are not fully
  reported; the published values are read from the figures in
  `Duncan2026_digitized.csv`), or an item whose published value is too
  imprecise, or whose data or settings are not fully given, to be judged
  (the reason is in the column `note`).

Each script ends with a self-check that shifts the published values of the
PASS items by five times their tolerance and stops unless all of them become
FAIL, so that the tolerances are not too loose to detect a difference. The
self-check also stops when no item is PASS (for example, when all tolerances
are NA by mistake), because the judgement is then vacuous.
`judge.R` contains the shared functions.

## Items that are not reproduced

The FAIL items in `results/SUMMARY.md` are means of the posterior
probability over the simulated trials of Brock et al. (2023) in some
settings of Tables 1 and 3. They are kept as FAIL, because their reason has
not been identified. For single data sets, the posterior probability of
`mapbern_post()` agrees with an independent Python computation that
integrates the model over the parameters of the meta-analytic predictive
prior without the mixture approximation (items `PY_MAPBERN_MS1_*` to
`PY_MAPBERN_MS7_*` of `inst/validation/validate_methods_python.R`) and with
MCMC in JAGS (items `J2_MAPBERN_*` of
`inst/validation/validate_jags_methods.R`), so the differences are not
errors of the numerical integration of blindssd. The article offers the R code
of its simulations on request; it was not obtained.
