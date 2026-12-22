#' Run incremental validity analysis using latent variables
#'
#' @description
#' Incremental validity using standard linear regressions is invalid with less
#' than perfect (or close to perfect) reliability (Westfall & Yarkoni, 2016).
#' Latent variable models must be used instead.
#' However, this is difficult, especially if confidence intervals (CIs) are
#' required, which can only be created with bootstrap sampling.
#'
#' `r2.change` streamlines the process of running incremental validity
#' analyses with latent variables, including generating bootstrap confidence
#' intervals.
#'
#' The function was inspired by work from Hayes (2021) and uses
#' `boot:::norm.inter` copied from `boot`.
#'
#' @inheritParams sem.check
#' @param X A string of the name of the the variable being tested.
#' @param Y A string of the name of the outcome variable.
#' @param Z
#' A character vector of the set of variables that X is being pitted against.
#' @param boot
#' Numeric or `NULL`.
#' If `NULL`, then bootstrap confidence intervals are not calculated.
#' If numeric, then bootstrap confidence intervals are calculated with a number
#' of bootstrap samples equal to the value of `boot`.
#' @param seed
#' A number used in [set.seed()] for bootstrap data selection.
#' Defaults to `NA` indicating a random
#' @param keys
#' A named list of items in uni-dimensional factors.
#' These can be names of single-factor latent variables or group factor latent
#' variables in a bifactor model.
#' Each list element must be a vector of items that load on the latent variable.
#' @param keys_g
#' A named list of items in general factors.
#' Names must be the names of the general factors.
#' Each list element must be a vector of items that load on the general factors.
#' `keys_g` must be the same length as `keys_b`.
#' Leave `keys_g = NULL` when no bifactor models are required.
#' @param keys_b
#' A named list of group factors in general factors.
#' Names must be the names of the general factors.
#' Each list element must be a vector of group factors.
#' `keys_b` must be the same length as `keys_g`.
#' Leave `keys_b = NULL` when no bi-factor models are required.
#' @param extra
#' A string or vector of strings of lavaan code to be appended to the model.
#' The argument can be used to set constraints, fix parameters to specific
#' values, or allow correlations between item residuals.
#' @param item_rel
#' Either a single number or a named vector of reliabilities and items.
#' The default (`NULL`) allows all item reliabilities to to be freely estimated
#' (which assumes perfect reliability).
#' `item_rel` values must be between 0 and 1.
#' If longer than length 1, `item_rel` names must correspond to item names
#' included in `X`, `Y`, or `Z`.
#' Irrelevant if no single-item indicators are included in the model.
#' @param boot_ci
#' Numeric or `NULL`.
#' If numeric, the confidence interval proportion for bootstrap CIs; must be
#' greater than 0 and less than 1.
#' If `NULL`, `boot_ci` will be set equal to `conf_level`.
#' Defaults to `NULL`.
#' Largely superseded by `conf_level` but it can be used to set different
#' confidence levels for the bootstrap CIs and the structural model CIs.
#'
#' @return
#' A list of length X.
#' Elements include the fitted lavaan objects for the full and reduced models;
#' estimates of R-squared and R-squared change; and data frames of covariate
#' effect sizes from both the full and reduced models.
#'
#' @details
#' `r2.change()` runs incremental validity analyses with latent variables.
#' The function takes data, keys, and names for the focal variable (X), the
#' outcome variable (Y), and variables to test against (Z) as inputs, and
#' produces an r-squared change figure, optionally with bootstrap confidence
#' intervals.
#' Various other outputs of the process are also returned (see `Value`).
#'
#' The function works by estimating "full" and "reduced" models.
#' The full model includes X and Z variables as predictors of the outcome, Y,
#' and the reduced model includes Z variables as predictors of the outcome, Y,
#' with X correlated with Y's residual (see Hayes, 2021, for further
#' explanation).
#'
#' Models are estimated with Loh and Rosseel's (2022)
#' Sturctural-After-Measurement (SAM) approach to account for interpretational
#' confounding. Bootstrap confidence intervals estimate only the full model and
#' compute the reduced r-squared from the full model to save time.
#' For further details, see the "Bootstrap Confidence Intervals" and
#' "Interpretational Confounding" sections.
#'
#' Ordinal variables are supported with the `ordered` argument, which works
#' identically to the `ordered` argument in [lavaan::sam()].
#' Ordinal variables will trigger the "global" SAM method to be used instead of
#' the "local" SAM method since it supports ordinal estimators in the structural
#' model.
#' Not all estimators that typically work with ordinal variable in `lavaan` work
#' with [lavaan::sam()] and, by extension, with `r2.change()`.
#' Ordinal single-item indicator variables are currently only supported for Y
#' variables.
#'
#' The function supports single-item indicators, which can be included in X, Y,
#' or Z.
#' These are treated as single-item latent variables in the structural models.
#' The latent variable of single-item indicator are labelled as item_l where
#' item indicates the item name.
#' Single items' reliabilities can be set with the `item_rel` argument.
#' If it is a single value all items are assumed to have that reliability.
#' To set different reliabilities for different items, `item_rel` must be a
#' named vector where names are the item names and values are the reliability
#' values (see examples).
#'
#' `extra` can be used to add "extra" `lavaan` code to the model.
#' Typically, this would be used to add correlated residuals between items
#' of the same latent variable.
#' There are a few things to note with how code functions in [lavaan::sam()]
#' when straying beyond the standard case.
#' First, [lavaan::sam()] does not freely estimate correlations between an
#' item residual and another factor.
#' If these are freed in code, they remain fixed at 0.
#' They can fixed to another value in `extra` if that is desireable for some
#' reason.
#' Second, allowing correlated residuals between two items on different factors
#' merges the measurement models.
#' In general, this should not be done unless the items come from conceptually
#' related scales where the correlation is expected (e.g., facets of a broader
#' scale) because doing so undermines the treatment of interpretational
#' confounding.
#' Moreover, the main reason to do so would be to improve model fit but that is
#' not an issue for the model nor its purpose--the `r2.change()` function aims
#' to determine incremental validity, not to find a good fit of the data, and
#' the SAM method resolves measurement issues with poor fit at the structural
#' level.
#'
#' @section Bootstrap Confidence Intervals:
#'
#' Bootstrap confidence intervals can be specified by setting `boot` equal to
#' the number of bootstraps you would like to use.
#' Fewer than 20 bootstraps will cause an error but far more than 20 should be
#' used applications beyond testing (e.g., 200-1000).
#'
#' For the bootstrap samples, only the full model is fit and the r-squared of
#' the reduced model is calculated from the model-implied correlation matrix
#' between structural variables.
#' The r-squared change is the difference between these values.
#'
#' If using bootstrap confidence intervals, the function can take a very long
#' time to run (e.g., 8 latent variables N ~ 350 and `boot = 1000` has taken
#' 4:30 hours to run in testing).
#' As a result, it is highly recommended that you use `save_out = TRUE` and
#' `check = TRUE`, especially for more complex models.
#' `save_out = TRUE` causes the function to save model inputs and outputs, and
#' `check = TRUE` checks to see if anything has changed from the last run when
#' `save_out = TRUE`.
#' If nothing has changed, then the bootstrap models will not have to run again
#' and the confidence intervals will be recalculated from the r-squared change
#' values of the last time the analysis was run.
#' The method requires setting up a cache directory with [cache.setup()] to tell
#' the function where to save inputs and outputs.
#' The functionality can be helpful if code needs to occasionally be re-run to
#' check results or if something has been changed in earlier code and it is
#' unclear whether it affects the bootstrap models.
#' If it did not, then running the code will be quick and you will know that it
#' is still accurate.
#'
#' @section Latent Variable Incremental Validity Analysis:
#'
#' Incremental validity analyses and 2-stage regressions are invalid when using
#' mean or sum scores (Westfall & Yarkoni, 2016). To illustrate, take two
#' separate scales that measure the same construct. Neither scale should have
#' incremental validity over the other. However, unique item variance means that
#' they will not correlate at 1 and any uncertainty in the measurement due to
#' unique items variance (and indicated by reliability) is obscured from the
#' model as only a single variable is included as input.
#' Thus, the standard errors of scales' covariance is incorrectly too narrow and
#' the likelihood of false positives increases.
#' The chance of a false positive increases with sample size and lower
#' reliabilities (down to .5), such that with reliability of .7 and a modest
#' N = 300, the Type I error rate is already over 70% (Westfall & Yarkoni,
#' 2016).
#'
#' To solve this issue, latent variables must be used (Westfall & Yarkoni,
#' 2016). Latent variable models have two advantages over aggregate scores in
#' this context. First, they measure relationships between the shared variance
#' of their respective items, preserving the possibility of correlations of 1
#' and drastically reducing the impact of idiosyncratic item variance.
#' Second, poorer reliability increases the uncertainty in the measurement, such
#' that, as the correlation between two different scales of the same construct
#' becomes smaller, uncertainty increases. Together these factors mean that
#' separate scales measuring the same construct should fail to demonstrate
#' incremental validity at an appropriate rate, even for large N.
#'
#' Traditionally incremental validity analyses rely on two models.
#' A reduced model regresses Y on Z and a full model adds X as a predictor.
#' R-squared change between the models is used to assess the incremental
#' validity of X predicting Y beyond Z.
#' Such a method cannot be used naively with latent variables because excluding
#' X from the reduced model can change the structural model such that the
#' r-squared values cannot be compared.
#' This problem is drastically reduced by using the SAM method (or other methods
#' to limit interpretational confounding) but may not be eliminated.
#'
#' Hayes (2021) discussed the different approaches to the issue and describes
#' why some are appropriate and others are not.
#' One valid method leaves the X variable in the reduced model but allows
#' it to correlate with Y's residual.
#' Another method calculates r-squared for the reduced model using correlations
#' from the full model.
#'
#' `r2.change()` uses the first of these approaches to produce a regression
#' table for the reduced model (so it can be included in a table, for example),
#' and it uses the second approach to calculate r-squared changes both in the
#' base models and bootstrap samples. The latter method means that minor changes
#' in the models' convergence (despite being equivalent) do not affect the
#' r-squared estimates.
#'
#' @inheritSection esem.from.keys Interpretational Confounding
#'
#' @seealso
#' [cache.setup()] [sem.check()] [cfa.from.keys()] [bifactor.from.keys()]
#'
#' @importFrom lavaan lavInspect
#' @importFrom stats qnorm
#' @importFrom stats na.omit
#' @export
#'
#' @references
#' Burt, R. S. (1976).
#' Interpretational confounding of unobserved variables in Structural Equation
#' Models. Sociological Methods & Research, 5(1), 3-52.
#' https://doi.org/10.1177/004912417600500101.
#'
#' Hayes, T. (2021).
#' R-squared change in structural equation models with latent variables and
#' missing data. Behavior Research Methods, 53(5), 2127-2157.
#' https://doi.org/10.3758/s13428-020-01532-y.
#'
#' Westfall, J., and Yarkoni, T. (2016).
#' Statistically controlling for confounding constructs is harder than you
#' think. PLoS ONE, 11(3), 1-23.
#' https://doi.org/10.1371/journal.pone.0152719.
#'
#' @examples
#' # Test incremental validity of grit_c over hope predicting grit_p
#' # Create keys
#' keys <- list(
#'   grit_p = paste0("grit_p_", 1:6),
#'   grit_c = paste0("grit_c_", 1:6),
#'   hope_p = paste0("hope_p_", 1:4)
#' )
#' keys_g <- list(hope = c(keys$hope_p, paste0("hope_a_", 1:4)))
#' keys_b <- list(hope = "hope_p")
#' dr2 <- r2.change(
#'   BFIGritHope, X = "grit_c", Y = "grit_p",
#'   Z = c("hope", "bfi_c2_2", "bfi_c3_1"),
#'   # Specify reliabilities of single-item indicators
#'   item_rel = c(bfi_c2_2 = .65, bfi_c3_1 = .7),
#'   keys = keys, keys_g = keys_g, keys_b = keys_b, fit_save = FALSE
#' )
#' dr2$dr2

r2.change <- function(
    data, X, Y, Z, keys, keys_g = NULL, keys_b = NULL, extra = NULL,
    item_rel = NULL, boot = NULL, conf_level = .95, seed = NULL,
    fit_save = TRUE, fit_measures = "all", progress = TRUE,
    std.lv = TRUE, miss = "default", est = "default", ordered = NULL,
    name = "dr2", check = FALSE, save_out = FALSE, boot_ci = NULL
  ) {
  rlang::warn(
    paste(
      "'r2.change()' uses the SAM method instead of Burt's method as of",
      "version 0.6.0.9017.\nSee '?r2.change' for details."
    ),
    .frequency = "once",
    .frequency_id = "r2_SAM_adopted"
  )
  if (!X %in% c(names(keys), names(keys_g), names(data))) {
    stop("'X' is not included in 'keys', 'keys_g', or 'data'.")
  }
  if (!Y %in% c(names(keys), names(keys_g), names(data))) {
    stop("'Y' is not included in 'keys', 'keys_g', or 'data'.")
  }
  if (sum(!Z %in% c(names(keys), names(keys_g), names(data))) > 0) {
    stop(
      paste0(
        "The following elements of 'Z' are not included in 'keys', 'keys_g', ",
        "or 'data'.\n    ",
        paste(
          Z[!Z %in% c(names(keys), names(keys_g), names(data))],
          collapse = "\n   "
        )
      )
    )
  }
  if (!is.null(keys_g) & is.null(keys_b)) {
    stop(
      paste(
        "'keys_g' is specified and 'keys_b' is not. Both or neither must be",
        "specified."
      )
    )
  }
  if (is.null(keys_g) & !is.null(keys_b)) {
    stop(
      paste(
        "'keys_b' is specified and 'keys_g' is not. Both or neither must be",
        "specified."
      )
    )
  }
  if (sum(names(keys) %in% names(keys_g)) > 0) {
    stop(
      paste(
        "At least one element of 'keys' has the same name as an element of",
        "'keys_g'. General factor latent variables need different names to",
        "CFA or group factor names."
      )
    )
  }
  if (!is.null(keys_g)) {
    if (sum(names(keys_g) != names(keys_b)) > 0) {
      stop(
        paste(
          "Names of 'keys_g' do not match names of 'keys_b'.",
          "Check keys are correctly specified and that they have not been",
          "mixed up with 'keys'."
        )
      )
    }
  }
  if (!is.numeric(conf_level) | conf_level <= 0 | conf_level >= 1) {
    stop("'conf_level' must be numeric between 0 and 1.")
  }
  if (length(item_rel) == 1) {
    if (item_rel > 1 | item_rel <= 0) {
      stop("'item_rel' must be greater than 0 and no more than 1.")
    }
  }
  if (length(item_rel) > 1) {
    if (length(item_rel) != length(names(item_rel))) {
      stop(
        paste(
          "When 'item_rel' is greater than length 1, all 'item_rel' elements",
          "must be named."
        )
      )
    }
    if (any(item_rel > 1 | item_rel <= 0)) {
      stop(
        "All elements of 'item_rel' must be greater than 0 and no more than 1."
      )
    }
  }
  if (!is.null(boot)) {
    if (is.null(boot_ci)) {
      boot_ci <- conf_level
    }
    if (!is.numeric(boot_ci) | boot_ci <= 0 | boot_ci >= 1) {
      stop("'boot_ci' must be greater than 0 and less than 1.")
    }
    if (nrow(data) < 200) {
      warning(
        paste(
          "'data' has < 200 rows.",
          "Using bootstraps may results in many models that fail to converge",
          "or other issues. Please examine the results carefully."
        )
      )
    }
    if (boot < 20) {
      stop(
        paste(
          "The number of bootstraps is extremely small. The function will not",
          "work with boot < 20 to insure bootstrap CIs are not too unreliable.",
          "\n  However, consider setting boot = 200, 500, or 1000 to get",
          "reliable results."
        )
      )
    }
  }
  # To keep items (below) separate from user specified items (items_sp)
  if (length(item_rel) > 1) {
    items_sp <- names(item_rel)
  } else {
    items_sp <- NULL
  }
  # Only keep required models
  keys_g <- keys_g[names(keys_g) %in% c(X, Y, Z)]
  keys_b <- keys_b[names(keys_b) %in% c(X, Y, Z)]
  keys_c <- keys[names(keys) %in% c(X, Y, Z) &
                   !names(keys) %in% c(names(keys_g), names(keys_b))]
  items <- c(X, Y, Z)[c(X, Y, Z) %in% names(data)]
  items_o <- items[items %in% ordered]
  if (!is.null(keys_c)) {
    item_miss_c <- unlist(keys_c)[!unlist(keys_c) %in% names(data)]
    if (length(item_miss_c) > 0) {
      stop(
        paste(
          "The following items from 'keys' do not appear to be in 'data'.",
          "\n  Check that 'keys' is correctly specified and that the correct",
          "data file has been included.\n    ",
          paste(item_miss_c, collapse = "\n    ")
        )
      )
    }
  }
  if (!is.null(keys_g)) {
    item_miss_g <- unlist(keys_g)[!unlist(keys_g) %in% names(data)]
    if (length(item_miss_g) > 0) {
      stop(
        paste(
          "The following items from 'keys_g' do not appear to be in 'data'.",
          "\n  Check that 'keys_g' is correctly specified and that the correct",
          "data file has been included.\n    ",
          paste(item_miss_g, collapse = "\n    ")
        )
      )
    }
  }
  if (length(items_o) > 0) {
    if (items_o %in% c(X, Z)) {
      stop(
        paste(
          "Ordinal single-item indicator variables are currently only",
          "supported for Y variables."
        )
      )
    }
    items <- items[!items %in% items_o]
  }
  if (length(item_rel) > 1) {
    if (any(!items %in% items_sp)) {
      items_ns <- items[!items %in% items_sp]
      warning(
        paste0(
          "The following items were included in X, Y, or Z, but were not ",
          "included in 'item_rel'.",
          "\n  Their parameters were freely estimated (reliabilities ",
          "assumed to be 1).",
          "\n     ", paste(items_ns, collapse = "\n   ")
        )
      )
    }
    if (any(!items_sp %in% items)) {
      items_ni <- items_sp[!items_sp %in% items]
      warning(
        paste0(
          "The following items were included in 'item_rel' but were not ",
          "included in X, Y, or Z.",
          "\n  If this was not expected, check that all items intended to be ",
          "in X, Y, and Z were included and that 'item_rel' names are correct.",
          "\n    ", paste(items_ni, collapse = "\n   ")
        )
      )
    }
    item_rel <- item_rel[items[items %in% items_sp]]
  }
  keys_s <- c(unlist(keys_g), unlist(keys_c), items, items_o)
  if (X %in% items) {
    X <- paste0(X, "_l")
  }
  if (Y %in% items) {
    Y <- paste0(Y, "_l")
  }
  Z[Z %in% items] <- paste0(Z[Z %in% items], "_l")
  data1 <- data[unlist(keys_s)]
  if (sum(items %in% unlist(keys_c)) > 0) {
    item_in_cfa <- items[items %in% unlist(keys_c)]
    stop(
      paste(
        "The following variables have been identified as single-item",
        "indicators that are also in a CFA measurement model.",
        "\n  Single-item indicators must not be an indicator of a latent",
        "variable.\n    ",
        paste(item_in_cfa, collapse = "\n    ")
      )
    )
  }
  if (sum(items %in% unlist(keys_g)) > 0) {
    items_in_bif <- items[items %in% unlist(keys_g)]
    stop(
      paste(
        "The following variables have been identified as single-item",
        "indicators that are also in a bi-factor measurement model.",
        "\\n  Single-item indicators must not be an indicator of a latent",
        "variable.\n    ",
        paste(items_in_bif, collapse = "\n    ")
      )
    )
  }
  if (!is.null(extra)) {
    extra <- unlist(lapply(extra, function(y) stringr::str_split(y, "\n")))
    ex_fac <- grepl("=~", extra)
    if (any(ex_fac)) {
      stop(
        paste0(
          "The following 'extra' code included '=~', which is currently not ",
          "supported. ",
          "\n  Please include items that define factors in 'keys' or 'keys_g' ",
          "instead.\n    ", paste(extra[ex_fac], collapse = "\n   ")
        )
      )
    }
    # Removal all fixed values and parameter names; remove punctuation
    extra_vars <- lapply(
      extra,
      function(y) {
        tmp0 <- ifelse(grepl("==|>|<", y), NA, y)
        tmp <- stringr::str_split(
          gsub("((\\+|~~|~).*?(\\*))", " ", tmp0), "\\+|~|\n| ",
          simplify = TRUE
        )
        tmp[tmp != ""]
      }
    )
    ex_sel <- sapply(extra_vars, function(x) any(!is.na(x)))
    extra_vars <- extra_vars[ex_sel]
    extra_con <- extra[!ex_sel]
    extra <- extra[ex_sel]
    error_factor <- mapply(
      x = extra_vars, y = extra,
      FUN = function(x, y) {
        any(x %in% c(names(keys_c), names(keys_g))) & !grepl("\\*", y)
      }
    )
    if (any(error_factor)) {
      stop(
        paste(
          "Including latent variables in 'extra' is rarely useful in",
          "'r2.change()'.",
          "\n  Allowing correlations with item residuals and latent",
          "variables does not free them (as 'lavaan::sam()' fixes them at 0",
          "regardless),\n  and all structural parameters are included in the",
          "models by default.",
          "\n  The option is available only so correlations with latent",
          "variables can be fixed, which is not the case for the following",
          "element(s) of 'extra':\n    ",
          paste(extra[error_factor], collapse = "\n   ")
        )
      )
    }
    if (sum(unlist(extra_vars) %in% items) > 0) {
      ex_i0 <- unlist(extra_vars)[unlist(extra_vars) %in% items]
      # Items with unspecified reliability or items with reliability of 1
      # cannot be included in extra.
      if (is.null(item_rel)) {
        ex_i <- ex_i0
      } else if (length(item_rel) == 1) {
        if (item_rel == 1) {
          ex_i <- ex_i0
        } else {
          ex_i <- NULL
        }
      } else {
        ex_i <- c(
          ex_i0[(!ex_i0 %in% items_sp)], ex_i0[names(item_rel)[item_rel == 1]]
        )
      }
      if (length(ex_i) >= 1) {
        extra_vars <- lapply(
          extra_vars,
          function(x) {
            if (sum(x %in% ex_i) >= 1) {
              NULL
            } else {
              x
            }
          }
        )
        extra <- sapply(
          extra,
          function(x) {
            if (grepl(paste0(ex_i, collapse = "|"), x)) {
              NULL
            } else {
              x
            }
          }
        )
        warning(
          paste0(
            "Single-item variables with unspecified reliability or ",
            "reliability of 1 cannot be correlated with any other ",
            "variables in 'extra'. ",
            "\n  The following items fail this condition, so any 'extra' ",
            "code including them has been excluded from the models.",
            "\n    ", paste(ex_i, collapse = "\n    ")
          )
        )
      }
    }
    # 'extra' might have become NULL due to changes above
    if (!is.null(extra)) {
      ex_2i <- sapply(
        extra_vars,
        function(x) ifelse(sum(items %in% x) >= 2, TRUE, FALSE)
      )
      if (sum(ex_2i) >= 1) {
        warning(
          paste0(
            "Multiple single-item indicators cannot be included in the same ",
            "equation in 'extra'. ",
            "\n  The following code includes an item that fails this ",
            "condition and has been excluded from the models.",
            "\n    ", paste(extra[ex_2i], collapse = "\n   ")
          )
        )
        extra_vars <- extra_vars[!ex_2i]
        extra <- extra[!ex_2i]
      }
    }
    # 'extra' might have become NULL due to changes above
    if (!is.null(extra)) {
      extra_vars1 <- unique(unlist(extra_vars))
      extra_vars2 <-
        extra_vars1[!extra_vars1 %in%
                      c(unlist(keys_s), names(keys_g), names(keys))]
      if (length(extra_vars2) > 0) {
        warning(
          paste0(
            "The following items were found in 'extra' but do not match ",
            "either a variable name in a keys list, an X, Y, or Z variable, ",
            "or a variable in 'data'.",
            "\n  Code with the variables has not been included in the models.",
            "\n    ", paste(extra_vars2, collapse = "\n    ")
          )
        )
        extra_vars <- lapply(
          extra_vars,
          function(x) {
            if (sum(x %in% extra_vars2)) {
              NULL
            } else {
              x
            }
          }
        )
        extra <- sapply(
          extra,
          function(x) {
            if (grep(paste0(extra_vars2, collapse = "|"), x)) {
              NULL
            } else {
              x
            }
          }
        )
      }
    }
    if (!is.null(extra)) {
      warn_difkey <- sapply(
        extra_vars,
        function(x) {
          any(
            sapply(
              c(keys_c, keys_g),
              function(k) {
                tmp <- x %in% k
                # All in k or none in k = FALSE, else TRUE
                ifelse(length(tmp) == sum(tmp) | sum(tmp) == 0, FALSE, TRUE)
              }
            )
          )
        }
      )
      if (any(warn_difkey)) {
        warning(
          paste(
            "Items from different keys were included in the same equation in",
            "'extra'.",
            "\n  This merges measurement models and it is generally not",
            "advisable.",
            "\n  Consider removing the following elements of 'extra':\n   ",
            paste(extra[warn_difkey], collapse = "\n    ")
          )
        )
      }
    }
    ex_con_term <- sapply(extra_con, function(y) gsub(" |(==|>|<).*", "", y))
    mod_extra_c <- unlist(
      sapply(
        keys_c,
        function(k) {
          tmp <- mapply(
            xv = extra_vars, x = extra,
            FUN = function(xv, x) {
              if (sum(!xv %in% k) == 0) {
                x
              } else {
                ""
              }
            }
          )
          tmp[tmp != ""]
        }
      )
    )
    mod_con_c <- unlist(
      sapply(
        mod_extra_c,
        function(m) {
          tmp <- mapply(
            xt = ex_con_term, x = extra_con,
            FUN = function(xt, x) {
              if (grepl(paste0("\\b", xt, "\\b"), m)) {
                x
              } else {
                ""
              }
            }
          )
          tmp[tmp != ""]
        }
      )
    )
    mod_extra_b <- unlist(
      sapply(
        keys_g,
        function(k) {
          tmp <- mapply(
            xv = extra_vars, x = extra,
            FUN = function(xv, x) {
              if (sum(!xv %in% k) == 0) {
                x
              } else {
                ""
              }
            }
          )
          tmp[tmp != ""]
        }
      )
    )
    mod_con_b <- unlist(
      sapply(
        mod_extra_b,
        function(m) {
          tmp <- mapply(
            xt = ex_con_term, x = extra_con,
            FUN = function(xt, x) {
              if (grepl(paste0("\\b", xt, "\\b"), m)) {
                x
              } else {
                ""
              }
            }
          )
          tmp[tmp != ""]
        }
      )
    )
    extra_x <- extra[!extra %in% c(mod_extra_c, mod_extra_b)]
    if (length(extra_x) > 0) {
      mod_con_x <- mapply(
        xt = ex_con_term, x = extra_con,
        FUN = function(xt, x) {
          if (
            grepl(
              paste0("\\b", xt, "\\b"),
              extra[!extra %in% c(mod_extra_c, mod_extra_b)]
            )
          ) {
            x
          } else {
            ""
          }
        }
      )
      mod_con_x <- mod_con_x[mod_con_x != ""]
    } else {
      mod_con_x <- NULL
    }
    con_exclude <- extra_con[!extra_con %in% c(mod_con_c, mod_con_b, mod_con_x)]
    if (length(con_exclude) > 0) {
      warning(
        paste(
          "The following code in 'extra' appears be a constraint and was not",
          "included in the final model because the term did not match another",
          "term in 'extra'.",
          "\n  This may have been due to a typo or its partner being excluded",
          "earlier.",
          "\n  Check other warnings to find omitted code or examine the below",
          "code carefully for errors.\n   ",
          paste(con_exclude, collapse = "\n   ")
        )
      )
    }
    mod_extra_gen <- unlist(
      sapply(
        extra, function(x) x[!x %in% c(mod_extra_c, mod_extra_b, mod_con_x)]
      )
    )
  } else {
    mod_extra_c <- NULL
    mod_con_c <- NULL
    mod_extra_b <- NULL
    mod_con_b <- NULL
    mod_extra_gen <- NULL
    mod_con_x <- NULL
  }
  mods_c <- paste(
    c(
      mapply(
        kc = keys_c, kcn = names(keys_c),
        FUN = function(kc, kcn) paste(kcn, "=~", paste(kc, collapse = " + "))
      ),
      mod_extra_c,
      mod_con_c
    ),
    collapse = "\n"
  )
  mods_b <- paste(
    c(
      mapply(
        kg = keys_g, kb = keys_b, kgn = names(keys_g),
        FUN = function(kg, kb, kgn) {
          k <- keys[kb]
          c(
            paste(kgn, "=~", paste(kg, collapse = " + ")),
            sapply(
              kb,
              function(b) paste(b, "=~", paste(k[[b]], collapse = " + "))
            ),
            paste(kgn, "~~", paste("0 *", kb, collapse = " + ")),
            if (length(kb) > 1) {
              sapply(
                seq_along(kb[-1]),
                function(j) {
                  paste(kb[j], "~~", paste("0 *", kb[-(1:j)], collapse = " + "))
                }
              )
            }
          )
        }
      ),
      mod_extra_b,
      mod_con_b
    ),
    collpse = ""
  )
  if (is.null(item_rel)) {
    mods_i <- sapply(items, function(i) paste0(i, "_l =~ ", i))
  } else {
    mods_i <- mapply(
      i = items, is = seq_along(items),
      FUN = function(i, is) {
        i_l <- paste0(i, "_l")
        if (length(item_rel) == 1) {
          uv <- 1 - item_rel
          cv <- item_rel
          paste(
            c(
              paste0(i_l, " =~ 1 * ", i),
              paste0(i_l, " ~~ cv", is, " * ", i_l),
              paste0(i, " ~~ uv", is, " * ", i),
              paste0("uv", is, " == cv", is, " * ", uv / cv)
            ),
            collapse = "\n"
          )
        } else {
          if (i %in% names(item_rel)) {
            uv <- 1 - item_rel[i]
            cv <- item_rel[i]
            paste(
              c(
                paste0(i_l, " =~ 1 * ", i),
                paste0(i_l, " ~~ cv", is, " * ", i_l),
                paste0(i, " ~~ uv", is, " * ", i),
                paste0("uv", is, " == cv", is, " * ", uv / cv)
              ),
              collapse = "\n"
            )
          } else {
            paste(i_l, "=~", i)
          }
        }
      }
    )
  }
  base_m <- as.list(
    paste0(
      if (!is.null(keys_c)) {paste(paste(mods_c, collapse = "\n"), "\n")},
      if (!is.null(keys_g)) {
        paste0(
          paste(mods_b, collapse = "\n"), "\n",
          paste(Y, "~~", paste(unlist(keys_b), collapse = " + ")), "\n"
        )
      },
      if (length(items) >= 1) {paste0(paste(mods_i, collapse = "\n"), "\n")},
      paste(mod_extra_gen, collapse = "\n"), "\n",
      c(
        paste(Y, "~", paste(Z, collapse = " + "), "+", X),
        paste0(Y, " ~ ", paste(Z, collapse = " + "), "\n", Y, " ~~ ", X)
      )
    )
  )
  names(base_m) <- c("full", "reduced")
  ks <- stats::setNames(rep(list(keys_s), 2), names(base_m))
  if (progress) message("Running baseline models")
  base_f <- sem.check(
    base_m, data1, keys_s = ks,
    fit_save = fit_save, fit_measures = fit_measures,
    miss = miss, est = est, ordered = ordered, conf_level = conf_level,
    name = name, check = check, save_out = save_out, use_sam = TRUE
  )
  pc <- sapply(base_f$fit, lavInspect, what = "post.check")
  if (sum(!pc) > 0) {
    warning(
      paste(
        "A sensible solution to at least one of the baseline models was not",
        "found. Please review and resolve the issues and try again."
      )
    )
    return(base_f)
  }

  ext.r2 <- function(par, Y) {
    ##### Adapted from sem.path #####
    xr <- par[par$op == "~~" & par$lhs == par$rhs & par$lhs %in% Y, ]
    r2 <- data.frame(
      R2 = 1 - xr$est.std,
      se = xr$se,
      ci.lower = 1 - xr$ci.upper,
      ci.upper = 1 - xr$ci.lower
    )
    b <- par[par$op == "~", -(1:2)]
    names(b)[1] <- "Variable"
    r <- par[par$op == "~~" & par$lhs != par$rhs &
               (par$lhs %in% c(X, Y, Z) & (par$rhs %in% c(X, Y, Z))), ]
    list(r2 = r2, b = b, r = r)
    ##### Adapted from sem.path #####
  }

  full_out <- ext.r2(base_f$par_std$full, Y)
  cm <- lavaan::lavInspect(base_f$fit$full, what = "cor.all")
  yy <- cm[Y, Y, drop = FALSE]
  zz <- cm[Z, Z, drop = FALSE]
  zy <- cm[Z, Y, drop = FALSE]
  b <- solve(zz, zy)
  r2_reduced <- colSums(b * zy)/diag(yy)
  dr2 <- full_out$r2$R2 - r2_reduced
  reduced <- ext.r2(base_f$par_std$reduced, Y)
  structural <- full_out
  structural$r2 <- rbind(full = full_out$r2, reduced = reduced$r2)
  structural$b <- list(full = full_out$b, reduced = reduced$b)
  structural$r <- list(full = full_out$r, reduced = reduced$r)
  base_dr2 <- c(
    base_f,
    structural = list(structural),
    dr2 = list(c(r2 = r2_reduced[[1]], dr2 = dr2[[1]]))
  )
  if (is.null(boot)) return(base_dr2)
  if (check | save_out) {
    found <- FALSE
    for (i in 1:5) {
      env <- parent.frame(i)
      if (exists(".cache_env", envir = env)) {
        found <- TRUE
        break
      }
    }
    if (!found) {
      stop(
        paste(
          "A cache directory is not configured so cannot be used.",
          "Use the 'cache.setup()' function to configure a cache directory."
        )
      )
    }
    cache_dir <- get("cache_dir", envir = get(".cache_env", envir = env))
    params <- list(
      miss = miss, est = est, std = NULL, std.lv = std.lv, orthogonal = NULL,
      ordered = ordered, seed = seed
    )
  }
  if (check) {
    check_b <- check.cache(
      name = paste0(name, "_ci"),
      miss = miss,
      est = est,
      std.lv = std.lv,
      ordered = ordered,
      data = data1,
      keys_s = c(unlist(keys), unlist(keys_g), unlist(keys_b)),
      seed = seed
    )
    if (check_b$param_test & check_b$d_test) {
      if (
        file.exists(
          file.path(cache_dir, paste0(name, "_ci"), paste0(name, "_ci_dr2.rds"))
        )
      ) {
        boot_dr2 <- readRDS(
          file.path(cache_dir, paste0(name, "_ci"), paste0(name, "_ci_dr2.rds"))
        )
        run <- FALSE
      } else {
        run <- TRUE
      }
    } else {
      run <- TRUE
    }
  } else {
    run <- TRUE
  }
  if (run) {
    # Select bootstrap samples
    if (!is.null(seed)) set.seed(seed)
    boot_samples <- sapply(
      1:boot, function(x) sample(nrow(data1), nrow(data1), TRUE)
    )

    ##### Copied from sem.check #####
    if (!is.null(miss)) {
      if (miss == "default") {
        if (is.null(ordered)) {
          miss <- "ML"
        } else {
          miss <- "pairwise"
        }
      }
    }
    if (length(est) == 1) {
      est_c <- est
      est_o <- est
    } else {
      est_c <- est[grep("con", names(est))]
      est_o <- est[grep("ord", names(est))]
    }
    ##### Copied from sem.check #####

    message("Running bootstrap models")
    # Bootstrap models run with sam rather than sem.check because I do not want
    # to clog up people's cache or RAM with 1000s of models when save_out = TRUE
    # and this way is quicker, given there's no need to return actual models.
    boot_dr2 <- mapply(
      s = as.data.frame(boot_samples), b = 1:boot,
      FUN = function(s, b) {
        if (progress & b %in% round((0:(boot/10)*10) + 1, 0)) {
          message(b, " / ", boot)
        }

        ##### Adapted from sem.check #####
        m1 <- if (is.null(ordered)) {
          if (est_c == "default") {
            sam(
              model   = base_m$full,
              data    = data1[s, ],
              missing = miss,
              std.lv  = TRUE
            )
          } else {
            sam(
              model   = base_m$full,
              data    = data1[s, ],
              missing = miss,
              mm_args = list(estimator = est_c),
              struc_args = list(estimator = est_c),
              std.lv  = TRUE
            )
          }
        } else {
          if (est_o == "default") {
            sam(
              model   = base_m$full,
              data    = data1[s, ],
              missing = miss,
              std.lv  = TRUE,
              ordered = ordered,
              sam_method = "global"
            )
          } else {
            sam(
              model   = base_m$full,
              data    = data1[s, ],
              missing = miss,
              mm_args = list(estimator = est_o),
              struc_args = list(estimator = est_o),
              std.lv  = TRUE,
              ordered = ordered,
              sam_method = "global"
            )
          }
        }
        ##### Adapted from sem.check #####

        pc <- lavInspect(m1, what = "post.check")
        if (!pc > 0) return(FALSE)
        ss <- standardizedSolution(m1)
        out <- ext.r2(ss, Y)
        cm <- lavaan::lavInspect(m1, what = "cor.all")
        yy <- cm[Y, Y, drop = FALSE]
        zz <- cm[Z, Z, drop = FALSE]
        zy <- cm[Z, Y, drop = FALSE]
        b <- solve(zz, zy)
        r2_r <- colSums(b * zy)/diag(yy)
        out$r2$R2 - r2_r[[1]]
      }
    )
  }
  if (save_out) {
    if (!dir.exists(file.path(cache_dir, paste0(name, "_ci")))) {
      dir.create(file.path(cache_dir, paste0(name, "_ci")))
    }
    hash_d <- md5(paste(data1, collapse = ""))
    saveRDS(
      boot_dr2,
      file.path(cache_dir, paste0(name, "_ci"), paste0(name, "_ci_dr2.rds"))
    )
    saveRDS(
      params,
      file.path(cache_dir, paste0(name, "_ci"), paste0(name, "_ci_params.rds"))
    )
    saveRDS(
      hash_d,
      file.path(cache_dir, paste0(name, "_ci"), paste0(name, "_ci_hash.rds"))
    )
  }
  alp <- (1 + c(-boot_ci, boot_ci))/2

  ##### Copied from boot's internal function, i.e., boot:::norm.inter #####
  norm.inter <- function (t, alpha) {
    t <- t[is.finite(t)]
    R <- length(t)
    rk <- (R + 1) * alpha
    if (!all(rk > 1 & rk < R)) {
      warning("extreme order statistics used as endpoints")
    }
    k <- trunc(rk)
    inds <- seq_along(k)
    out <- inds
    kvs <- k[k > 0 & k < R]
    tstar <- sort(t, partial = sort(union(c(1, R), c(kvs, kvs + 1))))
    ints <- (k == rk)
    if (any(ints)) {
      out[inds[ints]] <- tstar[k[inds[ints]]]
    }
    out[k == 0] <- tstar[1L]
    out[k == R] <- tstar[R]
    not <- function(v) xor(rep(TRUE, length(v)), v)
    temp <- inds[not(ints) & k != 0 & k != R]
    temp1 <- qnorm(alpha[temp])
    temp2 <- qnorm(k[temp]/(R + 1))
    temp3 <- qnorm((k[temp] + 1)/(R + 1))
    tk <- tstar[k[temp]]
    tk1 <- tstar[k[temp] + 1L]
    out[temp] <- tk + (temp1 - temp2)/(temp3 - temp2) * (tk1 - tk)
    cbind(round(rk, 2), out)
  }
  ##### Copied from boot's internal function, i.e., boot:::norm.inter #####

  dr2_ci <- norm.inter(na.omit(boot_dr2), alp)[, 2]
  cv <- sum(!is.na(boot_dr2))
  base_dr2$dr2 <- data.frame(
    c(
      base_dr2$dr2, lower_ci = list(dr2_ci[1]), upper_ci = list(dr2_ci[2]),
      converged = list(cv)
    )
  )
  base_dr2
}
