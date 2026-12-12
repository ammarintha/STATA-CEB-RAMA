# cNMA — Component Network Meta-Analysis

cNMA is a Stata package for component network meta-analysis (cNMA). It decomposes treatment effects in a network meta-analysis into their constituent component effects under an additive model, using multivariate meta-regression via mvmeta.

## What's New in v2.5

### Support

1. **Aggregated input data** (summary statistics required):
   - **Continuous outcomes** — provide mean, standard deviation, and sample size (`mean sd n`)
   - **Dichotomous outcomes** — provide event count and sample size (`d n`)
   - Data can be either wide or long format
2. **Precomputed effect sizes** — provide MD, SMD, lnRR, lnOR, or lnHR together with their standard errors

All three input modes produce the same set of post-estimation commands and reports.

### Post-estimation for all data types

All four post-estimation commands now work consistently across every input type:

- `cnma_map` — network map showing component combinations
- `cnma_forest` — forest plot of component and combination effects
- `cnma_test` — likelihood-ratio test of the additive assumption; interaction sub-model via `interaction()`
- `cnma_rank` — component ranking for both observed and unobserved combinations

### Heterogeneity

All outputs now report **I²** alongside τ² to characterise between-study heterogeneity.

### Estimation methods

Version 2.5 supports **reml** (default, restricted maximum likelihood) and **ml** (full maximum likelihood). The earlier mm1/mm2/mm method-of-moments options have been removed.

## Requirements

- Stata 16 or later
- The **mvmeta** package (White IR). Install with:

```stata
net install mvmeta, from(https://www.mrc-bsu.cam.ac.uk/wp-content/uploads/mvmeta/)
```

## Installation

Install the latest release directly from GitHub:

```stata
net install cnma, from(https://raw.githubusercontent.com/ammarin-th/cnma/main/) replace
```

Or download the files from the [Releases page](https://github.com/ammarin-th/cnma/releases) and copy them to your personal ado folder (`C:\ado\personal\` on Windows, `~/ado/personal/` on Mac/Linux).

After installation, type `help cnma` in Stata to verify.

## Commands

### cnma

Main estimation command. Fits the additive component network meta-analysis model.

**Syntax**

```stata
cnma varlist [if] [in], treat(varname) ///
    [ netsplit(varname) ref(string) method(reml|ml) ///
      commontau commontau0 noconst ]
```

**Input types**

| Input | Required variables | Option |
| --- | --- | --- |
| Effect size + SE already computed | `_ES _seES` | (default) |
| Continuous: mean SD n | `mean sd n` | `continuous` |
| Dichotomous: events n | `d n` | `dichotomous` |
| Precomputed MD / SMD / lnRR / lnOR / lnHR + SE | `es se` | `precomputed(md\|smd\|lnrr\|lnor\|lnhr)` |

**Key options**

| Option | Description |
| --- | --- |
| `treat(varname)` | Variable identifying the treatment arm (required) |
| `ref(string)` | Reference treatment (default: alphabetical first) |
| `method(reml\|ml)` | Estimation method (default: reml) |
| `commontau` | Assume common τ² across all comparisons |
| `commontau0` | Constrain τ² = 0 (fixed effects) |
| `noconst` | Suppress the intercept |

After `cnma`, estimated results are stored and can be passed to any post-estimation command without re-running `cnma`.

### cnma_smdfix

Helper program for aggregated continuous data. Internally called by `cnma` when `continuous` is specified; also available directly for advanced users.

## Post-Estimation Commands

All four post-estimation commands work with any input type (individual patient data, aggregated continuous, aggregated dichotomous, or precomputed effect sizes) and must be run after `cnma`.

### cnma_map

Displays a network map showing the components and their connections.

```stata
cnma_map [, scheme(string) saving(filename)]
```

### cnma_forest

Produces a forest plot of component effects with 95% CI, τ², and I².

```stata
cnma_forest [, scale(real) label(string) saving(filename)]
```

### cnma_test

Tests for heterogeneity and inconsistency. Reports Cochran's Q, τ², I², and p-values.

```stata
cnma_test
```

Outputs: global test for heterogeneity (Q statistic, degrees of freedom, p-value), I² across all comparisons, and τ² (between-study variance).

### cnma_rank

Ranks treatments (or treatment combinations) by their estimated effects using P-scores.

```stata
cnma_rank [, outcome(higher_better|lower_better) saving(filename)]
```

**Recommended order:** Run `cnma_map` first to verify the network structure, then `cnma_forest` to inspect component effects, then `cnma_test` to assess heterogeneity, and finally `cnma_rank` to rank treatments.

## How to Cite

Please cite as:

> Thakkinstian A. **cNMA**: Stata module for component network meta-analysis. Version 2.5. 2026. Available from: https://github.com/ammarin-th/cnma

## Author

**Ammarin Thakkinstian, PhD**

Department of Clinical Epidemiology and Biostatistics  
Faculty of Medicine Ramathibodi Hospital  
Mahidol University  
Bangkok, Thailand

For questions, bug reports, or feature requests, please open an issue on the [GitHub repository](https://github.com/ammarin-th/cnma).
