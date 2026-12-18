#' Creates a latent variable correlation matrix from fitted lavaan measurement
#' models
#'
#' `sem.cor` takes CFA outputs and produces a correlation matrix between latent
#' variables.
#'
#' @inheritParams sem.check
#' @param fit_y A named list of CFA or bi-factor fitted objects.
#' @param fit_x
#' 'NULL' or a named list of CFA or bi-factor fitted objects to be correlated
#' with fit_y variables. Defaults to 'NULL'.
#' @param items
#' A vector of single-item variables to correlate with `fit_y` latent variables.
#' Must not include any items contributing to the measurement of a `fit_y`
#' latent variable.
#' @param item_loadings `r lifecycle::badge("deprecated")`
#' When single items are specified, items are included in models with single
#' item latent variables. `item_loadings` used to set the loading of the item on
#' the factor but it is now deprecated.
#' Use `item_rel` to specify standardised item reliability instead.
#' @param item_rel
#' Either a single number to set all item reliabilities or a vector of
#' length equal to the length of `items`.
#' The default (`NULL`) allows the value to be free (which assumes perfect
#' reliability).
#' `item_rel` values must be between 0 and 1.
#' If longer than length 1, reliabilities must be in the order of `items`.
#' Irrelevant if `items = NULL`.
#' @param name
#' A string indicating a subdirectory where model outputs will be saved when
#' `save_out = TRUE` and checked against when `check = TRUE`.
#' Defaults to "cors".
#' Irrelevant if both `save_out = FALSE` and `check = FALSE`.
#' The name should be unique for each set of models, or outputs from calls with
#' the same name will be overwritten.
#' @param nagy
#' Logical. Indicates whether to use Nagy and colleagues' (2017) extension
#' procedure instead of Burt's (1976) 2-stage procedure.
#'
#' @return
#' Returns a list of length 4-7 depending on option selections.
#' All versions include fitted lavaan models (`fit`);
#' a correlation matrix (`cor_mat`);
#' p-values of the correlations (`pvalues`); and
#' a list of upper and lower 95% confidence intervals of the correlations
#' (`ci`).
#' If `fit_save = TRUE`, a list of fit measures is also returned
#' (`fit_measures`), and,
#' if `nagy = TRUE`, matrices of residual correlations, their p-values, and
#' lists of their 95% confidence intervals are also returned (`residual_cors`).
#' If both `fit_y` and `fit_x` are specified, then there is one set of residual
#' correlation results for the items from each set of factors
#' (i.e., `residual_cors_x` and `residual_cors_y` for the items of 'x' and 'y'
#' factors, respectively).
#'
#' @details
#' The function computes correlations between latent variables from fitted CFA
#' or bi-factor models.
#' If both `fit_x = NULL` and `items = NULL`, then correlations between all
#' `fit_y` latent variables are computed. If either `fit_x` or `items`
#' are specified, then correlations will be computed between `fit_y` latent
#' variables and any specified `fit_x` latent variables and `items`.
#' Items are treated as single item latent variables with reliability of
#' `item_rel`, if specified, or freely estimated otherwise.
#' Item reliabilities indicate the r-squared of the item or 1 less the item's
#' unique variance.
#' Hierarchical models are not supported and the function will exit with an
#' error if included.
#'
#' Correlation are calculated in separate models.
#' This approach avoids convergence issues and ensures that correlations can be
#' calculated with typical sample sizes in a manageable time frame compared to
#' including everything in one model.
#'
#' To control for interpretational confounding (Burt, 1976), the function uses
#' either Loh and Rosseel's Local Structure-After-Measurement (SAM) procedure
#' (`nagy = FALSE`) or Nagy and colleagues' (2017) extension procedure
#' (`nagy = TRUE`).
#' See the Interpretational Confounding section below for more on
#' interpretational confounding and the methods to address it.
#'
#' When CFA input models include correlated residuals, they are included as free
#' parameters.
#' Although the effect of correlated residuals on model performance has not been
#' tested with Nagy and colleagues' method (i.e., when `nagy = TRUE`), they have
#' been included because it is likely the best option (i.e., better than
#' employing Burt's method, omitting them, or ignoring interpretational
#' confounding).
#'
#' If Nagy and colleagues' (2017) method is selected (with `nagy = TRUE`),
#' correlations between factors and item residuals will be included in the
#' output and may provide useful insight into idiosyncratic item variance
#' (Nagy et al., 2017). `nagy = TRUE` is not currently supported for measurement
#' models with more than one latent variable.
#' Any such models (except for hierarchical models, which are not supported at
#' all) will be switched to use Rosseel and Loh's method with a warning.
#' If all included measurement models included more than one latent variable,
#' then outputs will be switched to match `nagy = FALSE` with a warning.
#'
#' Which method should be used?
#' Rosseel and Loh's method is faster, whereas Nagy and colleagues' method
#' produces correlations between item residuals and factors (noted
#' above).
#' Therefore, Rosseel and Loh's method should be used unless the item residual
#' correlations are of interest.
#'
#' @section Non-Positive Definite Correlation Matrix Warning:
#'
#' It is possible for latent variable correlations to produce a non-positive
#' definite correlation matrix between variables included in `fit_y` (when
#' `fit_x` and `items` are not specified), especially when closely related
#' factors are included.
#' Whenever the matrix of latent variables is not positive definite, the matrix
#' is adjusted to the nearest positive definite matrix using the
#' [Matrix::nearPD()] function, which employs the method developed by Higham
#' (2002).
#' In such cases, a message states that the matrix was adjusted, and what the
#' maximum adjustment to any cell was.
#' Confidence intervals are adjusted by the same amount as the corresponding
#' cell of the correlation matrix.
#' P-values are not adjusted, so they are very slightly incorrect in these
#' instances.
#' In general, inaccuracies in p-values are most likely for larger correlations
#' (i.e., ones more likely to be highly significant) so these adjustments rarely
#' or never make any material difference.
#'
#' @section save_out and check:
#'
#' The model relies on [sem.check()] for the back-end of running the models,
#' which enables saving inputs and outputs from model runs (with
#' `save_out = TRUE`) and checking to see if anything has changed from prior
#' runs before running again (with `check = TRUE`).
#' The functionality was included for when a number of very slow models or a lot
#' of faster models must be run, such that time spent rerunning them would be
#' onerous.
#' In the case of `sem.cor`, the number of correlations can add up quickly.
#' When `nagy = TRUE`, the number of unique combinations of scales and items
#' adds up quickly and a function call can take some time to run.
#' In these cases, the check-and-save functionality may be useful.
#' For further details on how this works, see the [sem.check()] function
#' documentation.
#'
#' @inheritSection esem.from.keys Interpretational Confounding
#'
#' @seealso
#' [sem.check], [lavaan::sem], [matrixcalc::is.positive.definite],
#' [Matrix::nearPD]
#'
#' @importFrom matrixcalc is.positive.definite
#' @importFrom Matrix nearPD
#' @export
#'
#' @references
#' Burt, R. S. (1976).
#' Interpretational confounding of unobserved variables in Structural Equation
#' Models. Sociological Methods & Research, 5(1), 3-52.
#' https://doi.org/10.1177/004912417600500101.
#'
#' Higham, N. J. (2002).
#' Computing the nearest correlation matrix—a problem from finance.
#' IMA Journal of Numerical Analysis, 22(3), 329-343.
#' https://doi.org/10.1093/imanum/22.3.329.
#'
#' Rosseel, Y. & Loh, W. W. (2022).
#' A structural after measurement approach to structural equation modeling.
#' Psychological Methods, 29(3), 561-588.
#' https://doi.org/10.1037/met0000503.
#'
#' Nagy, G., Brunner, M., Lüdtke, O., and Greiff, S. (2017).
#' Extension Procedures for Confirmatory Factor Analysis.
#' Journal of Experimental Education, 85(4), 574-596.
#' https://doi.org/10.1080/00220973.2016.1260524.
#'
#' @examples
#' # Create CFA keys
#' keys <- list(
#'   grit_p = paste0("grit_p_", 1:6),
#'   grit_c = paste0("grit_c_", 1:6),
#'   hope_a = paste0("hope_a_", 1:4),
#'   hope_p = paste0("hope_p_", 1:4)
#' )
#' # Run CFA models
#' cfa_fit <- cfa.from.keys(keys, BFIGritHope, check = FALSE, fit_save = FALSE)
#' # Find correlations between all cfa_fit constructs.
#' cors <- sem.cor(BFIGritHope, cfa_fit$fit, nagy = FALSE)
#' # View the correlation matrix
#' cors$cor_mat
#'
#' # Correlations of grit facets with hope facets and the first item from each
#' # Big Five factor.
#' items <- c("bfi_e1_1", "bfi_a1_1", "bfi_c1_1", "bfi_n1_1", "bfi_o1_1")
#' cors2 <- sem.cor(
#'   BFIGritHope, cfa_fit$fit[1:2], cfa_fit$fit[3:4], items, nagy = FALSE
#' )
#' # View correlations
#' cors2$cor_mat

sem.cor <- function(
    data, fit_y, fit_x = NULL, items = NULL, item_rel = NULL, nagy = TRUE,
    conf_level = .95, fit_save = FALSE, fit_measures = "all", progress = TRUE,
    miss = "default", est = "default",
    name = "cors", check = FALSE, save_out = FALSE, item_loadings = NULL
) {
  if (!is.null(item_loadings)) {
    lifecycle::deprecate_stop(
      when = "0.6.9020",
      what = "sem.cor(item_loadings)",
      details = paste(
        "'item_loadings' has been replaced by 'item_rel'.",
        "\nSee '?sem.cor' for details."
      )
    )
  }
  if (!nagy) {
    rlang::warn(
      paste(
        "'sem.cor()' uses the SAM method when 'nagy = FALSE' instead of Burt's",
        "method as of version 0.6.0.9013.",
        "\nSee '?sem.cor' for details."
      ),
      .frequency = "once",
      .frequency_id = "cor_SAM_adopted"
    )
  }
  if (nagy) {
    rlang::warn(
      paste(
        "Future versions of 'semFromKeys' may change the default method from",
        "'nagy = TRUE' to 'nagy = FALSE'.",
        "\nIf you wish to use Nagy's method, please set 'nagy = TRUE' for all",
        "'sem.cor()' calls to avoid the method changing unexpectedly after an",
        "update.",
        "\nThe change will not be made before 31-03-2027."
      ),
      .frequency = "once",
      .frequency_id = "Nagy_F_change"
    )
  }
  if (any(item_rel < 0) | any(item_rel > 1)) {
    stop(
      paste(
        "'item_rel' must be a single value between 0 and 1 or a vector of",
        "values between 0 and 1 of the same length as 'items'."
      )
    )
  }
  # Single model instead of list.
  if (!is.list(fit_y) & inherits(fit_y, "lavaan")) {
    fit_y <- list(factor_y = fit_y)
  }
  if (sum(sapply(fit_y, function(x) !inherits(x, "lavaan"))) > 0) {
    stop(
      paste(
        "At least one of the elements of 'fit_y' is not an object of class",
        "lavaan."
      )
    )
  }
  if (!is.null(items)) {
    if (sum(!items %in% names(data)) > 0) {
      item_miss <- items[!items %in% names(data)]
      stop(
        paste0(
          "The following item(s) in 'items' are not in 'data':\n  ",
          paste(item_miss, collapse = "\n  ")
        )
      )
    }
    if (sum(items %in% names(fit_y)) > 0) {
      item_overlap <- items[items %in% names(fit_y)]
      stop(
        paste0(
          "The following item(s) in 'items' are included as a name of a fitted",
          " model in 'fit_y'. ",
          "Please ensure item names do not conflict with latent variable ",
          "names.\n    ",
          paste(item_overlap, collapse = "\n    ")
        )
      )
    }
    if (!is.null(item_loadings)) {
      if (length(item_loadings) != 1 & length(items) != length(item_loadings)) {
        stop(
          paste(
            "'item_loadings' must be either 'NULL', length 1, or length equal",
            "to the length of 'items'."
          )
        )
      }
    }
    if (!is.null(item_rel)) {
      if (length(item_rel) != 1 & length(items) != length(item_rel)) {
        stop(
          paste(
            "When 'items' is specified, 'item_rel' must be either 'NULL',",
            "length 1, or length equal to the length of 'items'."
          )
        )
      }
    }
  }
  if (!is.null(fit_x)) {
    # Single model instead of list.
    if (!is.list(fit_x) & inherits(fit_x, "lavaan")) {
      fit_x <- list(factor_x = fit_x)
    }
    if (sum(sapply(fit_x, function(x) !inherits(x, "lavaan"))) > 0) {
      stop(
        paste(
          "At least one of the elements of 'fit_x' is not an object of class",
          "lavaan."
        )
      )
    }
    if (sum(items %in% names(fit_x)) > 0) {
      item_overlap <- items[items %in% names(fit_x)]
      stop(
        paste0(
          "The following item(s) in 'items' are included as a name of a fitted",
          " model in 'fit_x'. ",
          "Please ensure item names do not conflict with latent variable ",
          "names.\n    ",
          paste(item_overlap, collapse = "\n    ")
        )
      )
    }
  }
  if (length(fit_y) <= 1 & is.null(items) & is.null(fit_x)) {
    stop(
      paste(
        "'fit_y' is not at least length 2, and 'fit_x' and items are not",
        "specified.",
        "At least one measurement model and one item or two measurement",
        "models must be specified to calculate correlations with or between",
        "latent variables."
      )
    )
  }
  par_y <- lapply(fit_y, parameterEstimates)
  if (!is.null(fit_x)) {
    par_x <- lapply(fit_x, parameterEstimates)
    par_yx <- c(par_y, par_x)
    sel_yx <- c(rep("fit_y", length(par_y)), rep("fit_x", length(par_x)))
    names(sel_yx) <- c(names(par_y), names(par_x))
  } else {
    par_yx <- par_y
    sel_yx <- rep("fit_y", length(par_y))
    names(sel_yx) <- names(par_y)
  }
  mapply(
    par = par_yx, sel = sel_yx,
    function(par, sel) {
      nm <- unique(par$lhs[par$op == "=~"])
      if (sum(par$op == "|") > 0) {
        stop(
          paste0(
            "The '", sel, "' model including '",
            paste(nm, collapse = "' and '"),
            "' includes ordinal variables, which are not currently ",
            "supported in 'sem.cor'."
          )
        )
      }
      var_lhs <- par$lhs[par$op == "=~"]
      var_rhs <- par$rhs[par$op == "=~"]
      sapply(
        var_lhs,
        function(x) {
          if (x %in% var_rhs) {
            stop(
              paste0(
                "The '", sel, "' model including '",
                paste(nm, collapse = "' and '"),
                "' appears to be a hierarchical model (i.e., there is at ",
                "least one variable that is both a latent variable and ",
                "contributes to a latent variable's measurement). ",
                "Hierarchical models are not currently supported in 'sem.cor'."
              )
            )
          }
        }
      )
    }
  )
  nagy_sel <- rep(nagy, length(par_yx))
  names(nagy_sel) <- names(par_yx)
  if (nagy) {
    for (par_n in names(par_yx)) {
      par <- par_yx[[par_n]]
      sel <- sel_yx[[par_n]]
      nm <- unique(par$lhs[par$op == "=~"])
      if (length(nm) > 1) {
        nagy_sel[par_n] <- FALSE
        warning(
          paste0(
            " The '", sel, "' model including '",
            paste(nm, collapse = "' and '"),
            "' includes more than one latent variable.\n   ",
            "Measurement models with more than one latent variable are not ",
            "currently supported in 'sem.cor' with 'nagy = TRUE'.\n   ",
            "Models including these variables have been switched to the SAM ",
            "method."
          )
        )
      } else {
        if (nrow(par[par$op == "=~", ]) < 3) {
          nagy_sel[par_n] <- FALSE
          withr::with_options(
            list(warn = 1),
            warning(
              paste0(
                " The '", sel, "' model including '",
                paste(nm, collapse = "' and '"),
                "' includes fewer than three items.\n   ",
                "This is not supported with 'nagy = TRUE'.\n   ",
                "Model including these variables have been switched to the ",
                "SAM method."
              )
            )
          )
        }
      }
    }
  }
  if (is.null(fit_x) & is.null(items)) {
    pars <- lapply(
      stats::setNames(
        seq_along(par_y[-length(par_y)]),
        names(par_y)[seq_along(par_y[-length(par_y)])]
      ),
      function(y) {
        lapply(
          stats::setNames(
            (y + 1):length(par_y), names(par_y)[(y + 1):length(par_y)]
          ),
          function(x) {
            x0 <- par_y[[x]]
            y0 <- par_y[[y]]
            list(x0 = x0, y0 = y0)
          }
        )
      }
    )
  }
  if (!is.null(fit_x)) {
    pars <- sapply(
      par_y,
      function(y) {
        sapply(par_x, function(x) list(x0 = x, y0 = y), simplify = FALSE)
      },
      simplify = FALSE
    )
  }
  if ((is.null(fit_x) & is.null(items)) | !is.null(fit_x)) {
    mod_key <- mapply(
      p0 = pars, yn = names(pars), SIMPLIFY = FALSE,
      FUN = function(p0, yn) {
        tmp <- mapply(
          p = p0, xn = names(p0), SIMPLIFY = FALSE,
          FUN = function(p, xn) {
            x <- p[["x0"]]
            y <- p[["y0"]]
            x1 <-
              x[x$se != 0 & (x$op == "=~" | (x$op == "~~" & x$lhs != x$rhs)), ]
            x2 <- x[x$se == 0 & x$op != "~1" & x$lhs != x$rhs, ]
            y1 <-
              y[y$se != 0 & (y$op == "=~" | (y$op == "~~" & y$lhs != y$rhs)), ]
            y2 <- y[y$se == 0 & y$op != "~1" & y$lhs != y$rhs, ]
            xfn <- unique(x$lhs[x$op == "=~"])
            yfn <- unique(y$lhs[y$op == "=~"])
            key_x <- unique(x$rhs[x$op == "=~"])
            if (length(key_x) < 3) {
              stop(
                paste0(
                  "The measurement model for '", xfn, "' has fewer than 3 ",
                  "items, which is currently not supported."
                )
              )
            }
            key_y <- unique(y$rhs[y$op == "=~"])
            if (length(key_y) < 3) {
              stop(
                paste0(
                  "The measurement model for '", yfn, "' has fewer than 3 ",
                  "items, which is currently not supported."
                )
              )
            }
            key0 <- unique(c(key_y, key_x))
            ns <- sum(nagy_sel[c(xn, yn)]) == 2
            # Any shared items?
            i <- unique(x$lhs[x$lhs %in% y$lhs])
            if (length(i) != 0) {
              if (ns) {
                stop(
                  paste0(
                    "The following item(s) are in both the '", yn,
                    "' and '", xn, "' models.\n  ",
                    "This is not supported when 'nagy = TRUE'.\n\n    ",
                    paste(i, collapse = "; ")
                  )
                )
              }
              if (length(i) >= min(length(key_x), length(key_y))) {
                if (length(key_x) < length(key_y)) {
                  shorter_f <- xn
                  longer_f <- yn
                }
                if (length(key_x) > length(key_y)) {
                  shorter_f <- yn
                  longer_f <- xn
                }
                if (length(key_x) == length(key_y)) {
                  stop(
                    paste0(
                      "All items between '", yn, "' and '", xn, "' are shared.",
                      "\nHave you included the same latent variable twice by ",
                      "mistake?"
                    )
                  )
                }
                stop(
                  paste0(
                    "All the items in '", shorter_f, "' are included in '",
                    longer_f, "'.\n",
                    "Finding correlations between such latent variables does ",
                    "not make sense."
                  )
                )
              }
              warning(
                paste0(
                  "The following item(s) are in both the '", yn, "' and '", xn,
                  "' models.\n   Is this intended?\n\n     ",
                  paste(i, collapse = "; ")
                )
              )
            }
            if (!ns) {
              mod0 <- paste0(
                c(
                  # CFA1
                  paste(x1$lhs, x1$op, x1$rhs, collapse = "\n"),
                  if (nrow(x2) > 0) {
                    paste(x2$lhs, x2$op, x2$est, "*", x2$rhs, collapse = "\n")
                  },
                  # CFA2
                  paste(y1$lhs, y1$op, y1$rhs, collapse = "\n"),
                  if (nrow(y2) > 0) {
                    paste(y2$lhs, y2$op, y2$est, "*", y2$rhs, collapse = "\n")
                  }
                ),
                collapse = "\n"
              )
              return(
                list(
                  mod = mod0, key = key0,
                  xn = xn, yn = yn, xfn = xfn, yfn = yfn, ns = ns
                )
              )
            } else {
              x1l <- x[x$op == "=~", ]
              y1l <- y[y$op == "=~", ]
              x1u <- x[x$op == "~~" & x$lhs != xn & x$lhs == x$rhs, ]
              y1u <- y[y$op == "~~" & y$lhs != yn & y$lhs == y$rhs, ]
              x1v <- x[x$lhs == x$rhs & x$lhs == xn, ]
              y1v <- y[y$lhs == y$rhs & y$lhs == yn, ]
              x1e <- x[x$op == "~~" & x$lhs != x$rhs, ]
              y1e <- y[y$op == "~~" & y$lhs != y$rhs, ]
              mod0 <- paste0(
                # CFA1
                paste0(
                  x1l$lhs, x1l$op, "lx", seq_along(key_x), "*start(", x1l$est,
                  ")*", x1l$rhs,
                  collapse = "\n"
                ),
                ifelse(x1l$est[1] >= 0, "\nlx1>0\n", "\nlx1<0\n"),
                paste0(
                  x1u$lhs, x1u$op, "dx", seq_along(key_x), "*start(", x1u$est,
                  ")*", x1u$rhs,
                  collapse = "\n"
                ),
                "\n",
                paste0(x1v$lhs, x1v$op, x1v$est, "*", x1v$rhs),
                "\n",
                if (nrow(x1e) > 0) {
                  paste0(
                    x1e$lhs, x1e$op, "start(", x1e$est, ")*", x1e$rhs, "\n"
                  )
                },
                # CFA2
                paste0(
                  y1l$lhs, y1l$op, "ly", seq_along(key_y), "*start(", y1l$est,
                  ")*", y1l$rhs,
                  collapse = "\n"
                ),
                ifelse(y1l$est[1] >= 0, "\nly1>0\n", "\nly1<0\n"),
                paste0(
                  y1u$lhs, y1u$op, "dy", seq_along(key_y), "*start(", y1u$est,
                  ")*", y1u$rhs,
                  collapse = "\n"
                ),
                "\n",
                paste0(y1v$lhs, y1v$op, y1v$est, "*", y1v$rhs),
                "\n",
                if (nrow(y1e) > 0) {
                  paste0(
                    y1e$lhs, y1e$op, "start(", y1e$est, ")*", y1e$rhs, "\n"
                  )
                },
                # Extension parameters
                paste0(
                  mapply(
                    ye = key_y, yes = seq_along(key_y),
                    FUN = function(ye, yes) paste0(ye, "~~pxy", yes, "*", xn)
                  ),
                  collapse = "\n"
                ),
                "\n",
                paste0(
                  mapply(
                    xe = key_x, xes = seq_along(key_x),
                    FUN = function(xe, xes) paste0(xe, "~~pyx", xes, "*", yn)
                  ),
                  collapse = "\n"
                ),
                "\n",
                # Model constraints
                paste0(
                  "0==",
                  paste0(
                    sapply(
                      seq_along(key_y),
                      function(ys) {
                        paste0("ly", ys, "*pxy", ys, "/dy", ys)
                      }
                    ),
                    collapse = "+"
                  )
                ),
                "\n",
                paste0(
                  "0==",
                  paste0(
                    sapply(
                      seq_along(key_x),
                      function(xs) paste0("lx", xs, "*pyx", xs, "/dx", xs)
                    ),
                    collapse = "+"
                  )
                )
              )
              return(
                list(
                  mod = mod0, key = key0,
                  xn = xn, yn = yn, xfn = xfn, yfn = yfn, ns = ns
                )
              )
            }
          }
        )
        mod1 <- lapply(tmp, function(x) x$mod)
        key1 <- lapply(tmp, function(x) x$key)
        xn <- sapply(tmp, function(x) x$xn)
        yn <- sapply(tmp, function(x) x$yn)
        xfn <- lapply(tmp, function(x) x$xfn)
        yfn <- lapply(tmp, function(x) x$yfn)
        ns <- sapply(tmp, function(x) x$ns)
        return(
          list(
            mod = mod1, key = key1,
            xn = xn, yn = yn, xfn = xfn, yfn = yfn, ns = ns
          )
        )
      }
    )
    mods <- unlist(lapply(mod_key, function(x) x$mod), recursive = FALSE)
    key <- unlist(lapply(mod_key, function(x) x$key), recursive = FALSE)
    xn <- unlist(lapply(mod_key, function(x) x$xn), recursive = FALSE)
    yn <- unlist(lapply(mod_key, function(x) x$yn), recursive = FALSE)
    xfn <- unlist(lapply(mod_key, function(x) x$xfn), recursive = FALSE)
    yfn <- unlist(lapply(mod_key, function(x) x$yfn), recursive = FALSE)
    ns <- unlist(lapply(mod_key, function(x) x$ns), recursive = FALSE)
  } else {
    mods <- NULL
    key <- NULL
  }
  if (!is.null(items)) {
    # Correlations with single items
    mod_key_i <- mapply(
      y = par_y, ns = nagy_sel[names(fit_y)], yn = names(par_y),
      SIMPLIFY = FALSE,
      FUN = function(y, ns, yn) {
        y1 <-
          y[y$se != 0 & (y$op == "=~" | (y$op == "~~" & y$lhs != y$rhs)), ]
        y2 <- y[y$se == 0 & y$op != "~1", ]
        yfn <- unique(y$lhs[y$op == "=~"])
        if (ns) {
          y1l <- y[y$op == "=~", ]
          y1u <- y[y$op == "~~" & y$lhs != yn, ]
          y1v <- y[y$lhs == y$rhs & y$lhs == yn, ]
          y1e <- y[y$op == "~~" & y$lhs != y$rhs, ]
        }
        key_y <- unique(y1$rhs[y1$op == "=~"])
        if (length(key_y) < 3) {
          stop(
            paste0(
              "The measurement model for '", yfn, "' has fewer than 3 ",
              "items, which is currently not supported."
            )
          )
        }
        item_overlap <- items[items %in% y$rhs]
        if (length(item_overlap) > 0) {
          stop(
            paste0(
              "The following item(s) are in both 'items' and contributes ",
              "to the measurement of the '", yn, "' latent variable.\n  ",
              "This is not supported.\n  ",
              "Either remove the item(s) from 'items' or ",
              "(if appropriate) remove the item(s) from the latent ",
              "measurement of '", yn, "'.\n    ",
              paste(item_overlap, collapse = "\n    ")
            )
          )
        }
        if (length(item_loadings) == length(items)) {
          names(item_loadings) <- items
        }
        if (length(item_rel) == length(items)) {
          names(item_rel) <- items
        }
        tmp <- lapply(
          stats::setNames(nm = items),
          function(i) {
            i_l <- paste0(i, "_l")
            if (!is.null(item_rel)) {
              if (length(item_rel) == length(items)) {
                uv <- 1 - item_rel[i]
                cv <- item_rel[i]
              } else {
                uv <- 1 - item_rel
                cv <- item_rel
              }
              i_ld <- "1 *"
              i_r <- paste(
                c(
                  paste(i_l, "~~ cv *", i_l),
                  paste(i, "~~ uv *", i),
                  paste("uv == cv *", uv / cv)
                ),
                collapse = "\n"
              )
            } else {
              i_r <- ""
              if (!is.null(item_loadings)) {
                if (length(item_loadings) == length(items)) {
                  i_ld <- paste(item_loadings[i], "*")
                } else {
                  i_ld <- paste(item_loadings, "*")
                }
              } else {
                i_ld <- ""
              }
            }
            key0 <- c(y$rhs[y$op == "=~" & !y$rhs %in% unlist(yfn)], i)
            if (!ns) {
              mod0 <- paste0(
                c(
                  # CFA
                  paste(y1$lhs, y1$op, y1$rhs, collapse = "\n"),
                  paste(y2$lhs, y2$op, y2$est, "*", y2$rhs, collapse = "\n"),
                  paste(i_l, "=~", i_ld, i),
                  i_r
                ),
                collapse = "\n"
              )
            } else {
              mod0 <- paste0(
                c(
                  # CFA
                  paste0(
                    y1l$lhs, y1l$op, "ly", seq_along(key_y), "*start(", y1l$est,
                    ")*", y1l$rhs,
                    collapse = "\n"
                  ),
                  ifelse(y1l$est[1] >= 0, "\nly1>0\n", "\nly1<0\n"),
                  paste0(
                    y1u$lhs, y1u$op, "dy", seq_along(key_y), "*start(", y1u$est,
                    ")*", y1u$rhs,
                    collapse = "\n"
                  ),
                  paste0(y1v$lhs, y1v$op, y1v$est, "*", y1v$rhs),
                  # Item latent variable
                  paste(i_l, "=~", i_ld, i),
                  i_r,
                  # Correlation
                  paste0(yn, "~~", paste0(i_l, collapse = "+")),
                  if (nrow(y1e) > 0) {
                    paste0(y1e$lhs, y1e$op, "start(", y1e$est, ")*", y1e$rhs, "\n")
                  },
                  # Extension parameters
                  paste0(
                    mapply(
                      ye = key_y, yes = seq_along(key_y),
                      FUN = function(ye, yes) paste0(ye, "~~piy", yes, "*", i_l)
                    ),
                    collapse = "\n"
                  ),
                  # Model constraints
                  paste0(
                    "0==",
                    paste0(
                      sapply(
                        seq_along(key_y),
                        function(ys) paste0("ly", ys, "*piy", ys, "/dy", ys)
                      ),
                      collapse = "+"
                    )
                  )
                ),
                collapse = "\n"
              )
            }
            return(list(mod = mod0, key = key0))
          }
        )
        mod1 <- lapply(tmp, function(x) x$mod)
        key1 <- lapply(tmp, function(x) x$key)
        return(
          list(
            mod = mod1, key = key1,
            yfn =
              stats::setNames(rep(list(yfn), each = length(items)), nm = items),
            ns = rep(ns, each = length(items))
          )
        )
      }
    )
    mods_i <- unlist(lapply(mod_key_i, function(x) x$mod), recursive = FALSE)
    key_i <- unlist(lapply(mod_key_i, function(x) x$key), recursive = FALSE)
    yfn_i <- unlist(lapply(mod_key_i, function(x) x$yfn), recursive = FALSE)
    yn_i <- unlist(lapply(mod_key_i, function(x) x$yn), recursive = FALSE)
    ns_i <- unlist(lapply(mod_key_i, function(x) x$ns), recursive = FALSE)
    if (is.null(mods)) {
      mods <- mods_i
      key <- key_i
      ns <- ns_i
    } else {
      mods <- c(mods, mods_i)
      key <- c(key, key_i)
      ns <- c(ns, ns_i)
    }
  }
  if (nagy & sum(ns) == 0) {
    nagy <- FALSE
    warning(
      paste(
        "All correlations include a measurement model with more than one",
        "latent variable or a factor with fewer than 3 items, which are not",
        "currently supported with 'nagy = TRUE'.\n   ",
        "Therefore, 'nagy' has been switch to 'FALSE'."
      )
    )
  }
  fit <- sem.check(
    mods,
    data,
    name = name,
    keys_s = key,
    conf_level = conf_level,
    progress = progress,
    fit_save = fit_save,
    fit_measures = fit_measures,
    miss = miss,
    est = est,
    check = check,
    save_out = save_out,
    std.lv = TRUE,
    ordered = NULL,
    use_sam = !ns
  )
  extract <- c("est.std", "ci.lower", "ci.upper", "pvalue")
  if (!is.null(fit_x) | (length(fit_y) > 1 & is.null(items))) {
    cors_y <- sapply(
      extract,
      function(ext) {
        if (!is.null(items)) {
          sel <- !grepl(
            paste0("\\.", items, "$", collapse = "|"), names(fit$par_std)
          )
        } else {
          sel <- names(fit$par_std)
        }
        tmp <- do.call(
          rbind,
          mapply(
            x = fit$par_std[sel],
            xn0 = xfn,
            yn0 = yfn,
            FUN = function(x, xn0, yn0) {
              selr <- x$lhs %in% c(xn0, yn0) & x$rhs %in% c(xn0, yn0)
              selc <- c("lhs", "rhs", ext)
              x[selr, selc]
            },
            SIMPLIFY = FALSE
          )
        )
        tmp[!duplicated(tmp), ]
      },
      simplify = FALSE
    )
    if (is.null(fit_x)) {
      cor_mat_y <- sapply(
        extract,
        function(ext_n) {
          ext <- cors_y[[ext_n]]
          sapply(
            stats::setNames(nm = unique(unlist(c(yfn, xfn)))),
            function(x) {
              sapply(
                stats::setNames(nm = unique(unlist(c(yfn, xfn)))),
                function(y) {
                  sel <- (ext$lhs == x & ext$rhs == y) |
                    (ext$lhs == y & ext$rhs == x)
                  # Multi-factor measurement models end up in multiple
                  # correlation models and are repeated.
                  # Given the methods used these will differ by rounding errors
                  # (or not at all).
                  # Take the average in such cases
                  # (and all cases as the mean of a single number is the
                  # number).
                  mean(ext[[ext_n]][sel])
                }
              )
            }
          )
        },
        simplify = FALSE
      )
    } else {
      cor_mat_y <- sapply(
        extract,
        function(ext_n) {
          ext <- cors_y[[ext_n]]
          tmp <- sapply(
            stats::setNames(nm = unique(unlist(yfn))),
            function(y) {
              sapply(
                stats::setNames(nm = unique(unlist(xfn))),
                function(x) {
                  sel <- (ext$lhs == x & ext$rhs == y) |
                    (ext$lhs == y & ext$rhs == x)
                  # Multi-factor measurement models end up in multiple
                  # correlation models and are repeated.
                  # Given the methods used these will differ by rounding errors
                  # (or not at all).
                  # Take the average in such cases
                  #  # (and all cases as the mean of a single number is the
                  # number).
                  mean(ext[[ext_n]][sel])
                }
              )
            }
          )
          if (is.vector(tmp) & length(unique(unlist(xfn))) == 1) {
            tmp <- matrix(tmp, nrow = 1)
            colnames(tmp) <- unique(unlist(yfn))
            rownames(tmp) <- unique(unlist(xfn))
          }
          return(tmp)
        },
        simplify = FALSE
      )
    }
  }
  if (!is.null(items)) {
    cor_mat_yi <- sapply(
      extract,
      function(ext) {
        sel <- grepl(
          paste0("\\.", items, "$", collapse = "|"), names(fit$par_std)
        )
        tmp0 <- do.call(
          rbind,
          mapply(
            x = fit$par_std[sel],
            i0 = rep(items, length(yfn_i) / length(items)),
            yn0 = yfn_i,
            FUN = function(x, i0, yn0) {
              i <- paste0(i0, "_l")
              selr <- x$lhs %in% yn0 & x$rhs == i
              selc <- c("lhs", "rhs", ext)
              x[selr, selc]
            },
            SIMPLIFY = FALSE
          )
        )
        tmp0 <- tmp0[!duplicated(tmp0), ]
        tmp <- sapply(
          unique(unlist(yfn_i)),
          function(y) {
            sapply(
              items,
              function(i0) {
                i <- paste0(i0, "_l")
                tmp0[[ext]][tmp0$lhs == y & tmp0$rhs == i]
              }
            )
          }
        )
        if (is.vector(tmp)) {
          if (length(items) == 1) {
            tmp <- matrix(tmp, nrow = 1)
          } else {
            tmp <- matrix(tmp, ncol = 1)
          }
          rownames(tmp) <- items
          colnames(tmp) <- yfn_i
        }
        return(tmp)
      },
      simplify = FALSE
    )
  }
  if (is.null(fit_x) & is.null(items)) {
    if (!is.positive.definite(cor_mat_y$est.std)) {
      cor_mat_y0 <- as.matrix(nearPD(cor_mat_y$est.std, corr = TRUE)$mat)
      dif_mat <- cor_mat_y$est.std - cor_mat_y0
      cor_mat_y$est.std <- cor_mat_y0
      cor_mat_y$ci.lower <- cor_mat_y$ci.lower - dif_mat
      cor_mat_y$ci.upper <- cor_mat_y$ci.upper - dif_mat
      max_adj <- round(max(abs(dif_mat)), 3)
      max_adj <- ifelse(
        max_adj == 0, "< .001", format(max_adj, scientific = FALSE)
      )
      warning(
        paste0(
          "The correlation matrix between 'fit_y' constructs has been adjusted",
          " from initial estimates with the 'Matrix::nearPD' function ",
          "to ensure it is positive definite.\n  ",
          "The maximum adjustment to any cell was ", max_adj, ".\n  ",
          "'ci_lower' and 'ci_upper' were adjusted by the same absolute amount",
          " as the primary correlation matrix.\n  ",
          "p-values were not adjusted. In most cases, they would be extremely ",
          "similar, but if the maximum adjustment noted above is large, use ",
          "with caution."
        )
      )
    }
  }
  if (is.null(items)) {
    cor_mat <- cor_mat_y$est.std
    ci_lower <- cor_mat_y$ci.lower
    ci_upper <- cor_mat_y$ci.upper
    pvalue_mat <- cor_mat_y$pvalue
  } else if (is.null(fit_x)) {
    cor_mat <- cor_mat_yi$est.std
    ci_lower <- cor_mat_yi$ci.lower
    ci_upper <- cor_mat_yi$ci.upper
    pvalue_mat <- cor_mat_yi$pvalue
  } else {
    cor_mat <- rbind(cor_mat_y$est.std, cor_mat_yi$est.std)
    ci_lower <- rbind(cor_mat_y$ci.lower, cor_mat_yi$ci.lower)
    ci_upper <- rbind(cor_mat_y$ci.upper, cor_mat_yi$ci.upper)
    pvalue_mat <- rbind(cor_mat_y$pvalue, cor_mat_yi$pvalue)
  }
  if (nagy) {
    if ((length(fit_y) > 1 & is.null(items)) | !is.null(fit_x)) {
      if (!is.null(items)) {
        ns2 <- c(ns, ns_i)
      } else {
        ns2 <- ns
      }
    } else {
      ns2 <- ns_i
    }
    nagy_par <- fit$par_std[ns2]
    rcy0 <- sapply(
      extract,
      function(ext) {
        sapply(
          names(fit_y)[nagy_sel[names(fit_y)]],
          function(y0) {
            ptn <- paste0("^", y0, "\\.|\\.", y0, "$")
            y <- fit$par_std[ns2][grep(ptn, names(fit$par_std[ns2]))]
            do.call(
              cbind,
              lapply(
                y,
                function(y1) {
                  y2 <- y1[grepl("p((x|i)y|yx)", y1$label) & y1$lhs != y0, ]
                  y3 <- data.frame(y2[[ext]], row.names = y2$rhs)
                  names(y3) <- y2$lhs[[1]]
                  y3
                }
              )
            )
          },
          simplify = FALSE
        )
      },
      simplify = FALSE
    )
    if (!is.null(fit_x) | !is.null(items)) {
      rcy <- sapply(
        rcy0,
        function(rcy1) {
          names(rcy1) <- NULL
          do.call(rbind, rcy1)
        },
        simplify = FALSE
      )
    } else {
      rcy <- sapply(
        rcy0,
        function(rcy1) {
          rcy2 <- do.call(
            cbind,
            lapply(
              names(rcy1),
              function(y) {
                y1 <- rcy1[names(rcy1) != y]
                names(y1) <- rep("", length(y1))
                y2 <- do.call(rbind, lapply(y1, function(x) x[names(x) == y]))
                y3 <- y2[unique(unlist(key)), , drop = FALSE]
                rownames(y3) <- unique(unlist(key))
                y3
              }
            )
          )
          # Don't include items only in Burt models
          rcy2[rowSums(!is.na(rcy2)) != 0, ]
        },
        simplify = FALSE
      )
    }
    if (!is.null(fit_x)) {
      rcx <- sapply(
        extract,
        function(ext) {
          rcx1 <- sapply(
            names(fit_x)[nagy_sel[names(fit_x)]],
            function(x0) {
              ptn <- paste0("^", x0, "\\.|\\.", x0, "$")
              x <- fit$par_std[ns2][grep(ptn, names(fit$par_std[ns2]))]
              do.call(
                cbind,
                lapply(
                  x,
                  function(x1) {
                    x2 <- x1[grepl("pyx", x1$label), ]
                    x3 <- data.frame(x2[[ext]], row.names = x2$rhs)
                    names(x3) <- x2$lhs[[1]]
                    x3
                  }
                )
              )
            },
            simplify = FALSE
          )
          names(rcx1) <- NULL
          do.call(rbind, rcx1)
        },
        simplify = FALSE
      )
      if (fit_save) {
        return(
          list(
            fit = fit$fit,
            cor_mat = cor_mat, pvalues = pvalue_mat,
            ci = list(ci_lower = ci_lower, ci_upper = ci_upper),
            fit_measures = fit$fit_measures,
            residual_cors_y = rcy,
            residual_cors_x = rcx
          )
        )
      } else {
        return(
          list(
            fit = fit$fit,
            cor_mat = cor_mat, pvalues = pvalue_mat,
            ci = list(ci_lower = ci_lower, ci_upper = ci_upper),
            residual_cors_y = rcy,
            residual_cors_x = rcx
          )
        )
      }
    }
    if (fit_save) {
      return(
        list(
          fit = fit$fit,
          cor_mat = cor_mat, pvalues = pvalue_mat,
          ci = list(ci_lower = ci_lower, ci_upper = ci_upper),
          fit_measures = fit$fit_measures,
          residual_cors = rcy
        )
      )
    } else {
      return(
        list(
          fit = fit$fit,
          cor_mat = cor_mat, pvalues = pvalue_mat,
          ci = list(ci_lower = ci_lower, ci_upper = ci_upper),
          residual_cors = rcy
        )
      )
    }
  }
  if (fit_save) {
    return(
      list(
        fit = fit$fit,
        cor_mat = cor_mat, pvalues = pvalue_mat,
        ci = list(ci_lower = ci_lower, ci_upper = ci_upper),
        fit_measures = fit$fit_measures
      )
    )
  } else {
    return(
      list(
        fit = fit$fit,
        cor_mat = cor_mat, pvalues = pvalue_mat,
        ci = list(ci_lower = ci_lower, ci_upper = ci_upper)
      )
    )
  }
}
