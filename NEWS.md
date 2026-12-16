# toda.yamamoto 1.1.0

## Bug fixes

* Coefficients of the tested variable are now selected by exact name (`x.l1`, `x.l2`, ...). Version 1.0.0 selected them with `grep()`, which returned the wrong coefficients, and therefore wrong statistics, when one variable name contained another (for example `x` and `x2`).

## Changes

* The function returns an object of class `toda.yamamoto` with a `print` method. Output and messages are in English. Assigning the result no longer prints it.
* New argument `bg.lags` (default 12) sets the lags of the Breusch-Godfrey test; `NULL` skips it. A failure of the test produces a warning instead of an error.
* New components in the result: `ty.bg.lags`, `ty.p`, `ty.d.max`, `ty.lags`, `ty.type` and `call`. Existing components keep their names.
* A warning is issued when the number of lags of the VAR is smaller than `d.max`.
* Arguments are validated. VAR models with restrictions, seasonal dummies (`season`) or exogenous regressors (`exogen`) now return an error; version 1.0.0 silently ignored them.
* `require()` calls were removed; the function uses `vars::` and `aod::`.
* Documentation in roxygen2 format, with an example.
* README rewritten: the model passed to the function is estimated with `p` lags, not `p - 1`.

