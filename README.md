# toda.yamamoto
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20517153.svg)](https://doi.org/10.5281/zenodo.20517153)

Toda–Yamamoto (1995) Granger non-causality test for VAR models estimated in levels with R.

`toda.yamamoto()` takes a VAR fitted with `vars::VAR()`, re-estimates it as a lag-augmented VAR (LA-VAR) with `p + d.max` lags and, for every ordered pair of variables, computes the modified Wald test of the null hypothesis that the first `p` lags of the *cause* variable have zero coefficients in the equation of the *effect* variable. Under the null hypothesis the statistic is asymptotically chi-squared with `p` degrees of freedom, whether the series are stationary, integrated or cointegrated, so no pre-test for cointegration is needed.

## Method in brief

1. Choose the number of lags `p` of the VAR in levels (for example with `vars::VARselect()`) and check that the residuals show no serial correlation.
2. Choose `d.max`, the maximum order of integration suspected among the variables (for example from unit root tests).
3. Estimate a VAR with `p + d.max` lags. Test only the coefficients of the first `p` lags of the cause variable; the extra `d.max` lags are estimated but not restricted.

Validity condition: Toda and Yamamoto (1995) show that the chi-squared limit holds as long as the order of integration does not exceed the true lag length of the VAR. The function warns when `p < d.max`.

## Installation

The function is a single file. Load it from a local copy or directly from GitHub:

```r
install.packages(c("vars", "aod"))   # dependencies

source("toda.yamamoto.R")
# or
source("https://raw.githubusercontent.com/emmanuel-anguianopita/Toda_yamamoto_causality_test_R/main/toda.yamamoto.R")
```

It is not yet distributed through CRAN.

## Usage

```r
library(vars)

data(Canada)

# 1. Number of lags p. VARselect() returns the selected p, not p - 1.
p <- as.integer(VARselect(Canada, lag.max = 8, type = "const")$selection["AIC(n)"])

# 2. VAR in levels with p lags
fit <- VAR(Canada, p = p, type = "const")

# 3. Toda-Yamamoto test, assuming at most I(1) variables
res <- toda.yamamoto(fit, d.max = 1)
res
```

Important: `var.model` must be estimated with the final number of lags `p`. The function adds `d.max` lags itself.

### Arguments

| Argument    | Description |
|-------------|-------------|
| `var.model` | A `varest` object created by `vars::VAR()`, with the series in levels. Models with restrictions, seasonal dummies (`season`) or exogenous regressors (`exogen`) are not supported (see Limitations). |
| `d.max`     | Maximum order of integration suspected (non-negative whole number, default 1). With `d.max = 0` the function computes the conventional Wald test of the levels VAR. |
| `verbose`   | If `TRUE`, a message lists the coefficients restricted in each test (default `FALSE`). |
| `bg.lags`   | Lags of the multivariate Breusch–Godfrey serial correlation test on the LA-VAR (default 12). Use `NULL` to skip it. If the test cannot be computed, for example with a short sample, a warning is issued. |

### Output

`toda.yamamoto()` returns an object of class `"toda.yamamoto"`. Printing it shows the test for each ordered pair, the adjusted R-squared of each equation and the Breusch–Godfrey test. Assigning the result prints nothing; print the object to see the output. Components:

| Component         | Content |
|-------------------|---------|
| `ty.results`      | Data frame with `cause`, `effect`, `chisq`, `pvalue` and `df` for every ordered pair |
| `ty.augmented_var`| The estimated LA-VAR (`varest`) |
| `ty.wald`         | List of `aod::wald.test` objects, named `cause_causes_effect` |
| `ty.bg`, `ty.bg.lags` | Breusch–Godfrey test object (or `NULL`) and the lags used |
| `ty.regressors`   | Names of the regressors of the LA-VAR |
| `ty.r2`           | Adjusted R-squared of each equation |
| `ty.p`, `ty.d.max`, `ty.lags`, `ty.type` | `p`, `d.max`, `p + d.max` and the deterministic terms |

```r
res$ty.results          # one row per ordered pair
res$ty.wald[["e_causes_U"]]
```

## Limitations

- **Exogenous regressors (`exogen`) are not supported.** The function re-estimates the VAR from the series stored in `var.model` with `p + d.max` lags and the same deterministic terms (`type`). It does not carry exogenous regressors into the lag-augmented VAR, so a model fitted with `exogen` returns an error instead of a test that ignores them.
- **Seasonal dummies (`season`) are not supported**, for the same reason. A model fitted with `season` returns an error. Deterministic terms are limited to those of the `type` argument of `vars::VAR()` (`"const"`, `"trend"`, `"both"` or `"none"`).
- **Restricted VARs are not supported.** A model modified with `vars::restrict()` returns an error.
- At least two variables with unique column names are required.

## Interpretation

- The null hypothesis of each test is that the `cause` variable does not Granger-cause the `effect` variable, conditional on the other variables of the system.
- Each row tests one cause in one equation; blocks of variables are not tested.
- The choice of `p` and `d.max` is the user's responsibility. A `d.max` that is too low can distort the size of the test; a higher `d.max` costs some power. Check the residuals of the VAR for serial correlation.
- Granger causality is predictive precedence, not structural causality.

## Reference

Toda, H. Y. and Yamamoto, T. (1995). Statistical inference in vector autoregressions with possibly integrated processes. *Journal of Econometrics*, 66(1–2), 225–250. https://doi.org/10.1016/0304-4076(94)01616-8

## Citation and licence

Cite as: Anguiano Pita, J. E. (2026). *toda.yamamoto: Toda-Yamamoto (1995) Granger non-causality test in R* (version 1.1.0). Zenodo. https://doi.org/10.5281/zenodo.20517153

Licence: GPL-3.0-only. See `LICENSE`.