#' Runs an SEM path model based on CFA model outputs
#'
#' `sem.path()` runs latent variable structural equation models in lavaan.
#' The function takes lists of fitted CFA lavaan model objects
#' for the measurement models and lavaan code for the structural model and uses
#' these to create the model and estimate parameter values.
#'
#' @inheritParams sem.check
#' @param path
#' Regression or paths between latent variables or single-item indicators in
#' lavaan code.
#' @param cfa_fit
#' A named list of fitted lavaan objects of CFA models.
#' Can be `NULL` if `bif_fit` is not `NULL`.
#' @param bif_fit
#' A named list of fitted lavaan objects of bi-factor models.
#' Can be `NULL` if `cfa_fit` is not `NULL`.
#' @param name
#' A string indicating a subdirectory where model outputs will be saved when
#' `save_out = TRUE` and checked against when `check = TRUE`.
#' Defaults to "sem".
#' Should never be "" or `NULL` but otherwise irrelevant if both
#' `save_out = FALSE` and `check = FALSE`.
#' The name should be unique for each set of models, or outputs from calls with
#' the same name will be overwritten.
#' @param extra
#' A string of lavaan code to be appended to the model.
#' The argument can be used to set constraints, fix parameters to
#' specific values, or allow correlations between item residuals.
#'
#' @return
#' Returns a list of length 5 (if `fit_save = FALSE`) or
#' 6 (if `fit_save = TRUE`).
#' The elements of the list are: a lavaan model output object (fit);
#' a data frame of standardised parameter estimates (par_std);
#' a vector of fit measures for the model if `fit_save = TRUE` (fit_measures);
#' a data frame of structural regression parameters (b);
#' a data frame of R-squared values (r2); and
#' a data frame of structural correlation parameters (cors).
#'
#' @details
#' The function runs an SEM with fitted CFA models, a specified path, and,
#' optionally, 'extra' lavaan code.
#' The function uses Rosseel and Loh's (2022) "Structure-After-Measurement"
#' (SAM) procedure to control for interpretational confounding.
#' Specifically, `sem.path()` uses the local SAM method not the global SAM method
#' because Rosseel and Loh (2022) "recommend local SAM over global SAM whenever
#' possible." (p. 21 of the pre-print version).
#'
#' Like lavaan, `sem.path()` models assume independent variables in the structural
#' model should be allowed to correlate by default but extends the treatment to
#' single-item variables. As a corollary, if you do not want any combination of
#' independent variables to correlate freely, you will have to specify that in
#' 'extra' (see examples).
#'
#' The model relies on [sem.check()] for the back-end of running the models.
#' This enables saving inputs and outputs from model runs (with
#' `save_out = TRUE`) and checking to see if anything has changed from prior
#' runs before running again (with `check = TRUE`).
#' The functionality was included for a number of very slow models or a lot of
#' faster models, such that time spent rerunning them would be onerous.
#' Given `sem.path()` runs a single model at a time, it is unlikely to be
#' necessary except for extremely complex models.
#' For further details on how this works, see the [sem.check()] function
#' documentation.
#'
#' Note that latent variables that are included in a measurement model that are
#' not part of a regression path are assumed (by [lavaan::sam()]) to be
#' unrelated, even if explicitly freed in the code.
#' In most cases, you would not want such variables; however, if you include a
#' bi-factor model, group variables that are not part of the structural path
#' model will be assumed to be unrelated to other structural variables,
#' so `sem.path()` cannot work with bi-factor models in its current form.
#' Similarly, if you are attempting to follow Hayes (2021) recommendations for
#' incremental validity, then there is no way to force the focal variable to
#' correlate with the outcome using SAM and, by extension, `sem.path()`.
#' In this case, [r2.change()] should be used instead.
#'
#' Finally, the function also does not currently work correctly with ESEM.
#' The latest lavaan version (0.7-2 at time of writing) and earlier incorrectly
#' treats factor covariances as equal in SAM with `sam_method = "local"`.
#' In the future, the function may change to allow users to select
#' `sem_method = "global"` or to select "global" dynamically when an ESEM is
#' included but neither of these is currently implemented, so you should also
#' *NOT* include ESEM in `sem.path()` models.
#'
#' @inheritSection esem.from.keys Interpretational Confounding
#'
#' @seealso [lavaan::sam()], [sem.check()], [r2.change()]
#'
#' @importFrom stringr str_split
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
#' missing data, 53(5), 2127-2157.
#' https://doi.org/10.3758/s13428-020-01532-y.
#'
#' Nagy, G., Brunner, M., Lüdtke, O., and Greiff, S. (2017).
#' Extension Procedures for Confirmatory Factor Analysis.
#' Journal of Experimental Education, 85(4).
#' https://doi.org/10.1080/00220973.2016.1260524.
#'
#' Rosseel, Y. & Loh, W. W. (2022).
#' A structural after measurement approach to structural equation modeling.
#' Psychological Methods, 29(3), 561-588.
#' https://doi.org/10.1037/met0000503.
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
#'
#' # Run a path model with grit_c allowed to correlate with hope_p's residual
#' # and the correlation between hope_a and grit_c constrained to 0.
#' # Note: "\n" indicates a new line and is interpreted identically to an new
#' # line by lavaan.
#' sem_fit <- sem.path(
#'   path = "grit_p ~ grit_c + hope_p + bfi_c1_1\nhope_p ~ hope_a",
#'   data = BFIGritHope,
#'   cfa_fit = cfa_fit$fit,
#'   extra = "grit_c ~~ hope_p\nhope_a ~~ 0*grit_c"
#' )
#' # Examine results
#' summary(sem_fit)      # Standard lavaan summary
#' sem_fit$b             # Standardised regression path coefficients
#' sem_fit$r2            # R^2 values
#' sem_fit$cors          # Correlations
#' sem_fit$fit_measures  # Fit measures

sem.path <- function(
    path, data, cfa_fit = NULL, bif_fit = NULL, extra = NULL,
    fit_save = TRUE, fit_measures = "all", progress = TRUE,
    miss = "default", est = "default", conf_level = .95,
    name = "sam", check = FALSE, save_out = FALSE
) {

  ##### Below adapted from esem.from.mods() #####
  if (!is.null(cfa_fit)) {
    if (!is.list(cfa_fit) & inherits(cfa_fit, "lavaan")) {
      cfa_fit <- list(factor = cfa_fit)
    }
    if (sum(sapply(cfa_fit, function(x) !inherits(x, "lavaan"))) > 0) {
      stop(
        paste0(
          "The below elements of 'cfa_fit' are not objects of type lavaan.",
          "\n    ",
          paste0(
            names(cfa_fit)[sapply(cfa_fit, function(x) !inherits(x, "lavaan"))],
            collapse = "\n    "
          )
        )
      )
    }
  }
  if (!is.null(bif_fit)) {
    # Single model instead of list.
    if (!is.list(bif_fit) & inherits(bif_fit, "lavaan")) {
      bif_fit <- list(bifactor = bif_fit)
    }
    if (sum(sapply(bif_fit, function(x) !inherits(x, "lavaan"))) > 0) {
      stop(
        paste0(
          "The below elements of 'bif_fit' are not objects of type lavaan.",
          "\n    ",
          paste0(
            names(bif_fit)[sapply(bif_fit, function(x) !inherits(x, "lavaan"))],
            collapse = "\n    "
          )
        )
      )
    }
  }
  if (!is.null(cfa_fit)) {
    cfa_par <- sapply(cfa_fit, parameterEstimates, simplify = FALSE)
    cfa_keys <- sapply(cfa_par, function(x) x$rhs[x$op == "=~"])
    cfa_names <- sapply(
      cfa_par,
      function(x) {
        x1 <- unique(x$lhs[x$op == "=~"])
        if (length(x1) > 1) {
          stop(
            paste(
              "A CFA containing more than one latent variable has been found.",
              "Currently, the function only supports CFAs included in separate",
              "models.\n    ",
              paste(x1, collapse = "\n    ")
            )
          )
        }
        return(x1)
      }
    )
    if (!is.null(names(cfa_fit))) {
      if (sum(names(cfa_fit) != cfa_names) > 0) {
        warning(
          paste(
            "At least one of the names of 'cfa_fit' does not match its factor",
            "name.",
            "Names of returned objects are based on factor names",
            "so they will not match the names of 'cfa_fit' in all cases."
          )
        )
      }
    }
    names(cfa_fit) <- names(cfa_par) <- names(cfa_keys) <- cfa_names
    if (sum(sapply(cfa_par, function(x) sum(x$op == "|") > 0)) > 0) {
      warning(
        paste(
          "At least one element of 'cfa_fit' is a model with ordinal",
          "variables, which are not currently supported in 'sem.path'.",
          "The model treated all variables as continuous."
        )
      )
    }
    if (sum(table(names(cfa_keys)) > 1) > 0) {
      stop(
        paste(
          "At least two different models in 'cfa_fit' have factors with the",
          "same name.",
          "Please ensure that all factor names are unique."
        )
      )
    }
  } else {
    cfa_keys <- NULL
  }
  if (!is.null(bif_fit)) {
    bif_par <- sapply(bif_fit, parameterEstimates, simplify = FALSE)
    bif_keys <- lapply(bif_par, function(x) unique(x$rhs[x$op == "=~"]))
    bif_names <- mapply(
      x = bif_par, y = bif_keys,
      FUN = function(x, y) {
        tmp <- table(x$lhs[x$op == "=~" & x$rhs %in% y])
        names(tmp)[tmp == max(tmp)]
      }
    )
    lapply(
      bif_par,
      function(x) {
        if (sum(x$op == "|") > 0) {
          stop(
            paste(
              "At least one element of 'bif_fit' is a model with ordinal",
              "variables, which are not currently supported in",
              "'esem.from.mods'. To use the function, re-run the input models",
              "with all variables treated as continuous."
            )
          )
        }
      }
    )
    if (!is.null(names(bif_fit))) {
      if (sum(names(bif_fit) != bif_names) > 0) {
        warning(
          paste(
            "At least one of the names of 'bif_fit' does not match its general",
            "factor name.",
            "Names of returned objects are based on factor names",
            "so they will not match the names of 'bif_fit'."
          )
        )
      }
    }
    names(bif_fit) <- names(bif_par) <- names(bif_keys) <- bif_names
    bif_b_keys <- lapply(bif_par, function(x) unique(x$lhs[x$op == "=~"]))
    bif_groups <- unlist(bif_b_keys)[!unlist(bif_b_keys) %in% names(bif_b_keys)]
    if (sum(table(names(bif_keys)) > 1) > 0) {
      stop(
        paste(
          "At least two different models in 'bif_fit' have general factors",
          "with the same name.",
          "Please ensure that all factor names are unique."
        )
      )
    }
  } else {
    bif_b_keys <- NULL
    bif_keys <- NULL
    bif_groups <- NULL
  }
  if (!is.null(cfa_fit) & !is.null(bif_fit)) {
    if (sum(names(cfa_keys) %in% unlist(bif_b_keys)) > 0) {
      stop(
        paste(
          "The following models in 'cfa_fit' have identically named",
          "factor(s) in 'bif_fit':\n   ",
          paste(
            names(cfa_fit)[names(cfa_fit) %in% unlist(bif_b_keys)],
            collapse = "\n    "
          ),
          "\n\n  Please ensure that facets are not included as both group",
          "factors in 'bif_fit' and stand-alone factors in 'cfa_fit'."
        )
      )
    }
  }
  ##### Above adapted from esem.from.mods() #####

  # Check which variables are outcomes and need free residual variance.
  path_vars0 <- gsub("((\\+|~~|~).*?(\\*))", " ", path)
  # Remove punctuation
  path_vars1 <- gsub("\\+|~|\n", " ", path_vars0)
  path_vars2 <- unique(unlist(stringr::str_split(path_vars1, " +")))
  path_vars <- path_vars2[path_vars2 != ""]
  if (sum(path_vars %in% bif_groups) > 0) {
    pvg <- path_vars[path_vars %in% bif_groups]
    warning(
      paste(
        "A bi-factor group factor is included as a path variable.",
        "\n  Bi-factor groups represent the variance of the group items not",
        "captured by the general factor, so they are hard to interpret.",
        "\n  In general, they should NOT be included as path variables.",
        "However, if this is intended, this warning can be ignored."
      )
    )
  }
  y_vars <-
    unlist(sapply(path_vars, function(x) x[grep(paste0(x, "( |)~"), path)]))
  x_vars <- path_vars[!path_vars %in% y_vars]
  items_s <- path_vars[!path_vars %in% c(names(cfa_fit), unlist(bif_b_keys))]
  if (length(items_s) > 0) {
    item_miss <- items_s[!items_s %in% names(data)]
    if (length(item_miss) > 0) {
      stop(
        paste0(
          "'", item_miss[1], "' is in 'path' but does not match ",
          "either a latent variable name, nor a variable name in 'data'."
        )
      )
    }
    item_in_mm <- items_s[items_s %in% c(unlist(cfa_keys), unlist(bif_fit))]
    if (length(item_in_mm) > 0) {
      stop(
        paste0(
          "'", item_in_mm[1], "' is a structural variable but is also an ",
          "item in a CFA or bi-factor measurement model. ",
          "Items that contribute to a measurement model cannot also be a ",
          "structural variable in 'sem.path()'."
        )
      )
    }
  }
  if (!is.null(extra)) {
    # Removal all fixed values and parameter names
    extra_vars0 <- gsub("((\\+|~~|~).*?(\\*))", " ", extra)
    # Remove punctuation
    extra_vars1 <- gsub("\\+|~|\n", " ", extra_vars0)
    extra_vars2 <- unique(unlist(stringr::str_split(extra_vars1, " +")))
    extra_vars <- extra_vars2[!extra_vars2 %in% c(x_vars, y_vars)]
    if (length(extra_vars) > 0) {
      items_m <- extra_vars[!extra_vars %in% c(names(cfa_keys), bif_b_keys)]
      items <- c(items_s, items_m)
      if (length(items_m) > 0) {
        item_miss_m <- items_m[!items_m %in% names(data)]
        if (length(item_miss_m) > 0) {
          stop(
            paste0(
              "'", item_miss_m[1], "' is in 'extra' but does not match ",
              "either a latent variable name, nor a variable name in 'data'."
            )
          )
        }
      }
    } else {
      items <- items_s
    }
  } else {
    items <- items_s
    extra_vars <- NULL
  }
  if (sum(!names(cfa_fit) %in% c(path_vars, extra_vars)) > 0) {
    cfa_ex <- names(cfa_fit)[!names(cfa_fit) %in% c(path_vars, extra_vars)]
    cfa_fit <- cfa_fit[!names(cfa_fit) %in% cfa_ex]
    cfa_par <- cfa_par[!names(cfa_par) %in% cfa_ex]
    cfa_keys <- cfa_keys[!names(cfa_keys) %in% cfa_ex]
    if (length(cfa_ex) == 1) {
      warning(
        paste0(
          "'", cfa_ex, "' in 'cfa_fit' is not ",
          "included in 'path' or 'extra' and it has been excluded from the ",
          "model.\n  To include it, ensure it is part of 'path' or 'extra'."
        )
      )
    } else {
      warning(
        paste0(
          "'", paste(cfa_ex, collapse = "' and '"), "' in 'cfa_fit' are not ",
          "included in 'path' or 'extra' and they have been excluded from the ",
          "model.",
          "\n  To include them, ensure they are part of 'path' or 'extra'."
        )
      )
    }
  }
  if (
    sum(
      !sapply(bif_b_keys, function(x) sum(x %in% c(path_vars, extra_vars)) > 0)
    ) > 0
  ) {
    bif_ex_sel <- !sapply(
      bif_b_keys, function(x) sum(x %in% c(path_vars, extra_vars)) > 0
    )
    bif_ex <- names(bif_fit)[bif_ex_sel]
    bif_fit <- bif_fit[!names(bif_fit) %in% bif_ex]
    bif_par <- bif_par[!names(bif_par) %in% bif_ex]
    bif_keys <- bif_keys[!names(bif_keys) %in% bif_ex]
    bif_b_keys <- bif_b_keys[!names(bif_b_keys) %in% bif_ex]
    if (length(bif_ex) == 1) {
      warning(
        paste0(
          "None of the factors in '", bif_ex, "' in 'bif_fit' are ",
          "included in 'path' or 'extra', so the measurement model has been ",
          "excluded from the model.",
          "\n  To include it, ensure at least one factor of '", bif_ex,
          "' is part of 'path' or 'extra'."
        )
      )
    } else {
      warning(
        paste0(
          "None of the factors in '", paste(bif_ex, collapse = "' and '"),
          "' in 'cfa_fit' are included in 'path' or 'extra', so the ",
          "measurement models have been excluded from the model.",
          "\n  To include them, ensure that at least one factor from the ",
          "relevant models are part of 'path' or 'extra'."
        )
      )
    }
  }
  if (length(x_vars) > 1) {
    x_cors <- paste(
      sapply(
        seq_along(x_vars[-length(x_vars)]),
        function(x) {
          paste0(
            x_vars[x], " ~~ ",
            paste0(x_vars[(x + 1):length(x_vars)], collapse = " + ")
          )
        }
      ),
      collapse = "\n"
    )
  } else {
    x_cors <- NULL
  }
  # Any bi-factor factors in y?
  bif_y <- sapply(bif_b_keys, function(y) y[y %in% y_vars])
  # Full structural model
  if (!is.null(cfa_fit)) {
    mod_cfa <- paste0(
      sapply(
        cfa_par,
        function(x) {
          x <- x[x$op %in% "=~", ]
          i <- unique(x$lhs[x$op == "=~"])
          xi <- lapply(i, function(y) x$rhs[x$lhs == y])
          paste(
            mapply(
              function(j, k) paste(j, "=~", paste(k, collapse = " + ")),
              j = i, k = xi, SIMPLIFY = FALSE
            ),
            collapse = "\n"
          )
        }
      ),
      collapse = "\n"
    )
  } else {
    mod_cfa <- NULL
  }
  if (!is.null(bif_fit)) {
    mod_bif <- paste0(
      mapply(
        x = bif_par, y = bif_y,
        FUN = function(x, y) {
          if (length(y) > 0) {
            x1 <- x[x$op == "=~" |
                      (x$op == "~~" & !(x$lhs %in% y | x$rhs %in% y)), ]
            x2 <- x[x$op == "~~" & (x$lhs %in% y | x$rhs %in% y), ]
            paste0(
              paste(x1$lhs, x1$op, x1$est, "*", x1$rhs, collapse = "\n"),
              "\n",
              paste(x2$lhs, x2$op, x2$rhs, collapse = "\n")
            )
          } else {
            x1 <- x[x$op == "=~", ]
            xn <- unique(x1$lhs)
            x2 <- x[x$lhs %in% xn & x$rhs %in% xn & x$op == "~~", ]
            paste0(
              paste(x1$lhs, x1$op, x1$rhs, collapse = "\n"), "\n",
              paste(x2$lhs, x2$op, x2$est, "*", x2$rhs, collapse = "\n")
            )
          }
        }
      ),
      collapse = "\n"
    )
  } else {
    mod_bif <- NULL
  }
  mod1 <- paste0(c(mod_cfa, mod_bif, x_cors, path, extra), collapse = "\n")
  mod <- list(mod1)
  names(mod) <- name
  keys_s <- list(c(unlist(cfa_keys), unlist(bif_keys), items))
  names(keys_s) <- name
  fit <- sem.check(
    mod, data = data, keys_s = keys_s,
    fit_save = fit_save, fit_measures = fit_measures, progress = progress,
    miss = miss, est = est, std = TRUE, ordered = NULL, conf_level = conf_level,
    name = name, check = check, save_out = save_out, use_sam = TRUE
  )
  x <- fit$par_std[[name]]
  xr <- x[x$op == "~~" & x$lhs == x$rhs & x$lhs %in% y_vars, ]
  r2 <- data.frame(
    y_var = xr$lhs,
    R2 = 1 - xr$est.std,
    se = xr$se,
    ci.lower = 1 - xr$ci.upper,
    ci.upper = 1 - xr$ci.lower
  )
  b <- x[x$op == "~", -2]
  names(b)[1] <- "y_var"
  names(b)[2] <- "x_var"
  cors <- x[x$op == "~~" & x$lhs != x$rhs, ]
  if (fit_save) {
    if (nrow(cors) != 0) {
      return(
        list(
          fit = fit$fit[[name]],
          par_std = fit$par_std[[name]],
          fit_measures = fit$fit_measures[name, ],
          b = b,
          r2 = r2,
          cors = cors
        )
      )
    } else {
      return(
        list(
          fit = fit$fit[[name]],
          par_std = fit$par_std[[name]],
          fit_measures = fit$fit_measures[name, ],
          b = b,
          r2 = r2
        )
      )
    }
  } else {
    if (nrow(cors) != 0) {
      return(
        list(
          fit = fit$fit[[name]],
          par_std = fit$par_std[[name]],
          b = b,
          r2 = r2,
          cors = cors
        )
      )
    } else {
      return(
        list(
          fit = fit$fit[[name]],
          par_std = fit$par_std[[name]],
          b = b,
          r2 = r2
        )
      )
    }
  }
}
