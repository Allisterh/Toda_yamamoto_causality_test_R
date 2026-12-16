#' Toda-Yamamoto Granger Non-Causality Test
#'
#' Tests Granger non-causality between every ordered pair of variables of a
#' vector autoregression (VAR) estimated in levels, using the modified Wald test
#' of Toda and Yamamoto (1995). The test remains valid when the variables are
#' integrated or cointegrated, without pre-testing for cointegration.
#'
#' @details
#' The function re-estimates the VAR in \code{var.model} as a lag-augmented VAR
#' (LA-VAR) with \code{p + d.max} lags, where \code{p} is the number of lags of
#' \code{var.model}. For each ordered pair (cause, effect) it computes the Wald
#' statistic for the joint null hypothesis that the coefficients of the first
#' \code{p} lags of the cause variable are zero in the equation of the effect
#' variable. The \code{d.max} additional lags are estimated but not restricted.
#' Under the null hypothesis the statistic is asymptotically chi-squared with
#' \code{p} degrees of freedom.
#'
#' Toda and Yamamoto (1995) show that this holds as long as the order of
#' integration of the process does not exceed the true lag length of the VAR. A
#' warning is issued when \code{p < d.max}.
#'
#' Choose \code{p} beforehand with an information criterion (see
#' \code{\link[vars]{VARselect}}) and check that the residuals of the VAR in
#' \code{var.model} show no serial correlation. Choose \code{d.max} with unit
#' root tests applied to every variable. The user is responsible for the
#' specification of both.
#'
#' Each test is bivariate in the sense that it restricts the lags of one
#' variable in one equation, conditional on the remaining variables of the
#' system. Blocks of variables are not tested.
#'
#' VAR models with seasonal dummies, exogenous regressors or coefficient
#' restrictions are not supported and produce an error.
#'
#' @param var.model An object of class \code{"varest"} created by
#'   \code{\link[vars]{VAR}} with the series in levels. It must contain the
#'   final number of lags \code{p}, not \code{p - 1}.
#' @param d.max A non-negative whole number: the maximum order of integration
#'   suspected among the variables. Defaults to 1. With \code{d.max = 0} the
#'   function computes the conventional Wald test of the levels VAR.
#' @param verbose Logical. If \code{TRUE}, a message lists the coefficients
#'   restricted in each test. Defaults to \code{FALSE}.
#' @param bg.lags A positive whole number: the number of lags of the
#'   multivariate Breusch-Godfrey serial correlation test on the LA-VAR, or
#'   \code{NULL} to skip the test. Defaults to 12.
#'
#' @return An object of class \code{"toda.yamamoto"}, a list with components:
#' \describe{
#'   \item{\code{ty.results}}{A data frame with one row per ordered pair and
#'     columns \code{cause}, \code{effect}, \code{chisq} (Wald statistic),
#'     \code{pvalue} and \code{df} (degrees of freedom, equal to \code{p}).}
#'   \item{\code{ty.augmented_var}}{The estimated LA-VAR, an object of class
#'     \code{"varest"}.}
#'   \item{\code{ty.wald}}{A named list of the \code{\link[aod]{wald.test}}
#'     objects, one per pair, named \code{"cause_causes_effect"}.}
#'   \item{\code{ty.bg}}{The \code{\link[vars]{serial.test}} object of the
#'     Breusch-Godfrey test, or \code{NULL} if it was skipped or could not be
#'     computed.}
#'   \item{\code{ty.bg.lags}}{Lags used in the Breusch-Godfrey test, or
#'     \code{NULL}.}
#'   \item{\code{ty.regressors}}{Names of the regressors of the LA-VAR.}
#'   \item{\code{ty.r2}}{Adjusted R-squared of each equation of the LA-VAR.}
#'   \item{\code{ty.p}, \code{ty.d.max}, \code{ty.lags}, \code{ty.type}}{The
#'     number of lags \code{p}, \code{d.max}, the lags of the LA-VAR
#'     (\code{p + d.max}) and the deterministic terms of the model.}
#'   \item{\code{call}}{The matched call.}
#' }
#' Printing the object shows the test results, the adjusted R-squared of each
#' equation and the serial correlation test.
#'
#' @references
#' Toda, H. Y. and Yamamoto, T. (1995). Statistical inference in vector
#' autoregressions with possibly integrated processes. \emph{Journal of
#' Econometrics}, 66(1-2), 225-250. \doi{10.1016/0304-4076(94)01616-8}
#'
#' @seealso \code{\link[vars]{VAR}}, \code{\link[vars]{VARselect}},
#'   \code{\link[vars]{causality}}
#'
#' @examples
#' library(vars)
#'
#' # Two simulated I(1) series
#' set.seed(42)
#' Y <- apply(matrix(rnorm(200 * 2), 200, 2), 2, cumsum)
#' colnames(Y) <- c("x1", "x2")
#'
#' # Step 1: choose the number of lags p
#' p.opt <- as.integer(VARselect(Y, lag.max = 8, type = "const")$selection["AIC(n)"])
#'
#' # Step 2: estimate the VAR in levels with p lags
#' var.fit <- VAR(Y, p = p.opt, type = "const")
#'
#' # Step 3: Toda-Yamamoto test with d.max = 1
#' res <- toda.yamamoto(var.fit, d.max = 1)
#' res
#' res$ty.results
#'
#' @importFrom stats coef vcov
#' @export
toda.yamamoto <- function(var.model, d.max = 1L, verbose = FALSE, bg.lags = 12L) {

  # ---- argument checks ----
  if (!inherits(var.model, "varest")) {
    stop("'var.model' must be an object of class 'varest' created with vars::VAR().",
         call. = FALSE)
  }
  if (!is.numeric(d.max) || length(d.max) != 1L || is.na(d.max) ||
      d.max < 0 || d.max != round(d.max)) {
    stop("'d.max' must be a single non-negative whole number.", call. = FALSE)
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("'verbose' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(bg.lags) &&
      (!is.numeric(bg.lags) || length(bg.lags) != 1L || is.na(bg.lags) ||
       bg.lags < 1 || bg.lags != round(bg.lags))) {
    stop("'bg.lags' must be NULL or a single positive whole number.", call. = FALSE)
  }
  if (!is.null(var.model$restrictions) ||
      !is.null(var.model$call[["season"]]) || !is.null(var.model$call[["exogen"]])) {
    stop("VAR models with restrictions, seasonal dummies or exogenous regressors ",
         "are not supported.", call. = FALSE)
  }
  d.max <- as.integer(d.max)

  p <- var.model$p
  type <- var.model$type
  Y <- var.model$y
  varnames <- colnames(Y)
  if (is.null(varnames) || anyDuplicated(varnames) > 0L) {
    stop("The variables of 'var.model' must have unique column names.", call. = FALSE)
  }
  K <- length(varnames)
  if (K < 2L) {
    stop("At least two variables are required.", call. = FALSE)
  }
  if (p < d.max) {
    warning("The VAR has p = ", p, " lags, fewer than d.max = ", d.max, ". ",
            "The procedure requires that the maximum order of integration does not ",
            "exceed the true lag length of the VAR (Toda and Yamamoto, 1995).",
            call. = FALSE)
  }

  # ---- lag-augmented VAR with p + d.max lags (Toda and Yamamoto, 1995) ----
  lags <- p + d.max
  augmented <- vars::VAR(Y, p = lags, type = type)
  regressors <- setdiff(colnames(augmented$datamat), colnames(augmented$y))

  # ---- Wald test for each ordered pair (cause, effect) ----
  results <- vector("list", K * (K - 1L))
  wald <- list()
  n <- 0L
  for (k in seq_len(K)) {
    eq <- augmented$varresult[[k]]
    b <- stats::coef(eq)
    V <- stats::vcov(eq)
    coef.names <- gsub("`", "", names(b), fixed = TRUE)
    for (j in seq_len(K)) {
      if (j == k) next
      restricted <- paste0(varnames[j], ".l", seq_len(p))
      idx <- match(restricted, coef.names)
      if (anyNA(idx)) {
        stop("Could not identify the coefficients of '", varnames[j],
             "' in the equation of '", varnames[k], "'.", call. = FALSE)
      }
      if (verbose) {
        message("Restrictions (", varnames[j], " => ", varnames[k], "): ",
                paste(restricted, collapse = ", "))
      }
      w <- aod::wald.test(b = b, Sigma = V, Terms = idx)
      n <- n + 1L
      wald[[paste0(varnames[j], "_causes_", varnames[k])]] <- w
      results[[n]] <- data.frame(cause = varnames[j], effect = varnames[k],
                                 chisq = as.numeric(w$result$chi2[1]),
                                 pvalue = as.numeric(w$result$chi2[3]),
                                 df = as.integer(w$result$chi2[2]),
                                 stringsAsFactors = FALSE)
    }
  }
  results <- do.call(rbind, results)

  # ---- adjusted R-squared by equation ----
  r2 <- vapply(augmented$varresult,
               function(eq) summary(eq)$adj.r.squared, numeric(1))

  # ---- multivariate Breusch-Godfrey test on the LA-VAR ----
  bg <- NULL
  if (!is.null(bg.lags)) {
    bg <- tryCatch(
      vars::serial.test(augmented, lags.pt = bg.lags, type = "BG"),
      error = function(e) {
        warning("The Breusch-Godfrey test could not be computed: ",
                conditionMessage(e), call. = FALSE)
        NULL
      })
  }

  structure(list(ty.results       = results,
                 ty.augmented_var = augmented,
                 ty.wald          = wald,
                 ty.bg            = bg,
                 ty.bg.lags       = bg.lags,
                 ty.regressors    = regressors,
                 ty.r2            = r2,
                 ty.p             = p,
                 ty.d.max         = d.max,
                 ty.lags          = lags,
                 ty.type          = type,
                 call             = match.call()),
            class = "toda.yamamoto")
}

#' @describeIn toda.yamamoto Prints the test results, the adjusted R-squared of
#'   each equation and the Breusch-Godfrey test.
#' @param x An object of class \code{"toda.yamamoto"}.
#' @param digits Number of digits for the statistics.
#' @param ... Further arguments, currently ignored.
#' @export
print.toda.yamamoto <- function(x, digits = 4L, ...) {
  stars <- function(pv) {
    ifelse(pv < 0.01, "***", ifelse(pv < 0.05, "**", ifelse(pv < 0.10, "*", "")))
  }
  rule <- strrep("-", 57)
  res <- x$ty.results
  K <- length(x$ty.r2)

  cat("\nToda-Yamamoto (1995) Granger non-causality test\n")
  cat(rule, "\n", sep = "")
  cat(sprintf("LA-VAR(%d+%d=%d) | K = %d variables | deterministic terms: \"%s\" | observations: %d\n",
              x$ty.p, x$ty.d.max, x$ty.lags, K, x$ty.type, x$ty.augmented_var$obs))
  cat("H0: 'cause' does not Granger-cause 'effect'\n")
  cat("Significance: *** p<0.01  ** p<0.05  * p<0.10\n\n")

  w <- max(nchar(c(res$cause, res$effect)))
  for (i in seq_len(nrow(res))) {
    cat(sprintf("%-*s => %-*s | Chi2(%d) = %s | p = %s %s\n",
                w, res$cause[i], w, res$effect[i], res$df[i],
                formatC(res$chisq[i], digits = digits, format = "f", width = digits + 4L),
                formatC(res$pvalue[i], digits = digits, format = "f"),
                stars(res$pvalue[i])))
  }

  cat("\n", rule, "\n", sep = "")
  cat("Adjusted R-squared by equation:\n\n")
  for (nm in names(x$ty.r2)) {
    cat(sprintf("  %-*s R2 adj = %s\n", w, nm,
                formatC(x$ty.r2[[nm]], digits = digits, format = "f")))
  }

  if (!is.null(x$ty.bg)) {
    bg <- x$ty.bg$serial
    cat("\n", rule, "\n", sep = "")
    cat("Multivariate Breusch-Godfrey test (", x$ty.bg.lags, " lags)\n", sep = "")
    cat("H0: no serial correlation up to the tested lag\n")
    cat(sprintf("BG = %s | df = %d | p-value = %s %s\n",
                formatC(as.numeric(bg$statistic), digits = digits, format = "f"),
                as.integer(bg$parameter),
                formatC(as.numeric(bg$p.value), digits = digits, format = "f"),
                stars(as.numeric(bg$p.value))))
  }
  invisible(x)
}

