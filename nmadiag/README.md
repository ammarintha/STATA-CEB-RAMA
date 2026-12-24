# nmadiag — Network Meta-Analysis of Diagnostic Test Accuracy

nmadiag is a Stata package for network meta-analysis (NMA) of diagnostic test accuracy. From the 2x2 tables (TP, FP, FN, TN) of several index tests against one reference standard, it builds pseudo-individual patient data and fits mixed-effects logistic models with `melogit`. It reports each test's diagnostic odds ratio (DOR), relative DORs between tests, summary sensitivity and specificity, likelihood ratios, HSROC curves and the area under each HSROC curve, all in one command.

Version 0.9.26 (24 December 2026).

## Features

- **One command from 2x2 data.** You supply one row per study and index test with TP FP FN TN. nmadiag expands the data and fits all models itself. The data in memory are left unchanged. If any cell of a 2x2 table is 0, 0.5 is added to all four cells of that table when the study-level log DOR is calculated for the inconsistency test and network map. The `melogit` models use the observed counts, so they need no correction.
- **Test results are coded for you.** You do not supply a test-result variable. nmadiag creates `test_result` itself (`egen test_result = group(test Result)`), so each test has two categories: negative (odd number) and positive (even number). The numbers follow the sorted order of the tests in the analysed data. With five tests:

  | Test | Negative | Positive |
  |---|---|---|
  | 1 PHQ-9 | 1 | 2 |
  | 2 PHQ-2 | 3 | 4 |
  | 3 HADS-D | 5 | 6 |
  | 4 CES-D | 7 | 8 |
  | 5 BDI-II | 9 | 10 |

  A run with one test (e.g. `if test==3`) always uses 1 = negative and 2 = positive.

  *Reading the `melogit` output* (default and `model(random-intercept)`): category 1 (first test, negative) is the base, so `_cons` is the log odds of the target condition in that category, and each `i.test_result` coefficient is the log odds in that category minus that in category 1. A test's log DOR is its positive coefficient minus its negative one: for test 1 it is the `2.test_result` coefficient itself; for test 2 it is `4.test_result` − `3.test_result`; and so on. Exponentiate to get the DOR that nmadiag reports.

  `model(study)` and `model(dor)` read differently: they use two indicators per test and no constant. The first (`_dt_tj`) is the log odds of the target condition among test j negatives; the second (`_dt_rj`) is test j's log DOR directly.
- **Random-effects model with a likelihood-ratio test.** The default model has a random intercept (study) and a random slope (test result). It is compared with the random-intercept model by an LR test with a boundary-corrected p-value. Every model includes at least the random study intercept.
- **Pooled and relative DORs** for every test and every pair of tests.
- **Bivariate and HSROC summaries:** sensitivity, specificity, false-positive and false-negative rates, LR+ and LR−, HSROC curves and HSROC AUC (Harbord et al. 2007).
- **Single-test meta-analysis** as well as networks, e.g. `if test==1`.
- **Postestimation commands** that reuse the stored results without refitting.

## Requirements

- Stata 16 or later (nmadiag stores study-level results in a data frame, and frames were introduced in Stata 16)
- For `nmadiag networkmap` and `nmadiag incons` only: the **network** package (White IR), which uses **mvmeta**. Install both from SSC:

```stata
ssc install network
ssc install mvmeta
```

All other features use official Stata commands only.

## Installation

Install the latest release directly from GitHub:

```stata
net install nmadiag, from("https://raw.githubusercontent.com/ammarintha/STATA-CEB-RAMA/main/nmadiag/") replace
```

Or download `nmadiag.ado` and `nmadiag.sthlp` from the [nmadiag folder](https://github.com/ammarintha/STATA-CEB-RAMA/tree/main/nmadiag) and copy them to your personal ado folder (`C:\ado\personal\` on Windows, `~/ado/personal/` on Mac/Linux).

After installation, type `help nmadiag` in Stata to verify.

## Data

One row per study and index test, with the four cells of the 2x2 table against the reference standard, in this order: true positives, false positives, false negatives, true negatives. Give the index-test variable value labels (for example `1 "PHQ-9"`) and they are used in all output.

| study | test | TP | FP | FN | TN |
|---|---|---|---|---|---|
| 1 | 1 | 45 | 30 | 5 | 220 |
| 1 | 2 | 40 | 25 | 10 | 225 |
| 2 | 1 | ... | ... | ... | ... |

Do not expand the data or run `melogit` yourself.

## Command

### nmadiag

**Syntax**

```stata
nmadiag TP FP FN TN [if] [in], study(varname) index_test(varname) [options]
```

**Key options**

| Option | Description |
|---|---|
| `study(varname)` | Study identifier, numeric or string (required) |
| `index_test(varname)` | Index test, positive integer codes (required) |
| `model(name)` | Random-effects model. Default: random intercept + random slope. Also `random-intercept`, `study` and `dor` |
| `nolrtest` | Skip the default LR test against the random-intercept model |
| `summary(list)` | Any of `sens spec fp fn lrp lrn hsroc`, or `all` (default) |
| `nohsroc` | Leave HSROC out of the default `summary(all)` |
| `auc(hsroc\|sroc)` | Area summary in the table: HSROC AUC (default) or the summary ROC value at sensitivity = specificity |
| `level(#)` | Confidence level; default 95 |
| `log` | Show the `melogit` iteration log (hidden by default) |
| `meoptions(string)` | Extra options passed to `melogit`, e.g. `intpoints(3)` |
| `networkmap forest rank inconsistency` | Run these extras at the end of the main analysis |
| `reps(#)` `seed(#)` | Replications (default 5000) and seed for `rank` |
| `saveipd(filename)` `savedor(filename)` `replace` | Save the pseudo-IPD or the study-level log DOR |

## Postestimation commands

Run these after `nmadiag`. They use the stored results, so the model is not refitted.

| Command | Description |
|---|---|
| `nmadiag networkmap` | Network map (needs the network package) |
| `nmadiag forest [, measure(dor\|sens\|spec\|auc)]` | Forest plot of all tests vs the reference standard |
| `nmadiag sroc` | Table: summary ROC (SROC) value at sensitivity = specificity, from each pooled DOR |
| `nmadiag srocplot` | Plot: symmetric SROC curves from the pooled DORs |
| `nmadiag hsroc` | Table: area under the HSROC curve (HSROC AUC) of each test |
| `nmadiag hsrocplot` | Plot: HSROC curves and summary points |
| `nmadiag fagan, index_test(code\|label) [prev(#)]` | Fagan nomogram for one test; default pre-test probability is the overall prevalence in the data analysed |
| `nmadiag rank [, reps(#) seed(#)]` | SUCRA ranking of tests by DOR; default 5000 replications |
| `nmadiag incons` | Design-by-treatment inconsistency test (needs the network package) |
| `nmadiag model` | Shows which `melogit` model ran (also press F9 after a run) |

## Example

```stata
use "mydata.dta", clear
label define tool 1 "PHQ-9" 2 "PHQ-2" 3 "HADS-D" 4 "CES-D" 5 "BDI-II"
label values test tool

* Main analysis
nmadiag TP FP FN TN, study(study_id) index_test(test)

* Postestimation
nmadiag networkmap
nmadiag forest
nmadiag hsrocplot
nmadiag fagan, index_test(1) prev(0.2)
nmadiag rank, seed(2026)
nmadiag incons

* One test on its own
nmadiag TP FP FN TN if test==1, study(study_id) index_test(test)
```

## How to cite

Please cite as:

> Thakkinstian A. **nmadiag**: Stata module for network meta-analysis of diagnostic test accuracy. Version 0.9.26. 2026. Available from: https://github.com/ammarintha/STATA-CEB-RAMA/tree/main/nmadiag

## References

- Fagan TJ. Nomogram for Bayes's theorem. *N Engl J Med* 1975;293(5):257.
- Harbord RM, Deeks JJ, Egger M, Whiting P, Sterne JAC. A unification of models for meta-analysis of diagnostic accuracy studies. *Biostatistics* 2007;8(2):239-251.
- Harbord RM, Whiting P. metandi: meta-analysis of diagnostic accuracy using hierarchical logistic regression. *Stata Journal* 2009;9(2):211-229.
- Reitsma JB, Glas AS, Rutjes AWS, Scholten RJPM, Bossuyt PM, Zwinderman AH. Bivariate analysis of sensitivity and specificity produces informative summary measures in diagnostic reviews. *J Clin Epidemiol* 2005;58(10):982-990.
- Rutter CM, Gatsonis CA. A hierarchical regression approach to meta-analysis of diagnostic test accuracy evaluations. *Stat Med* 2001;20(19):2865-2884.

## Author

**Ammarin Thakkinstian, PhD**

Department of Clinical Epidemiology and Biostatistics
Faculty of Medicine Ramathibodi Hospital
Mahidol University
Bangkok, Thailand
Email: ammarin.tha@mahidol.ac.th

For questions, bug reports or feature requests, please open an issue on the [GitHub repository](https://github.com/ammarintha/STATA-CEB-RAMA/issues) or contact the author by email.
