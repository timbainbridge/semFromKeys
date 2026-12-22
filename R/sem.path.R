#' Runs an SEM path model based on CFA model outputs
#'
#' `sem.path()` runs latent variable structural equation models in lavaan.
#' The function takes lists of fitted CFA lavaan model objects
#' for the measurement models and lavaan code for the structural model and uses
#' these to create the model and estimate parameter values.
#'
#' @inheritParams sem.check
#' @inheritParams r2.change item_rel
#' @param path
#' A string or a vector of strings of lavaan code indicating regression paths
#' between latent variables or single-item indicators.
#' Line breaks can be indicated with separate strings, actual line breaks in a
#' string, or "\n".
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
#' A string or a vector of strings of lavaan code to be appended to the model.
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
#' (SAM) procedure to control for Interpretational Confounding (Burt, 1976, see
#' the Interpretational Confounding section below).
#' Specifically, `sem.path()` uses the local SAM method not the global SAM
#' method because Rosseel and Loh (2022) "recommend local SAM over global SAM
#' whenever possible." (p. 21 of the pre-print version).
#'
#' The function supports single-item indicators, which can be included in `path`
#' or `extra`.
#' These are treated as single-item latent variables in the structural models.
#' The latent variable of single-item indicator are labelled as item_l where
#' item indicates the item name.
#' Single items' reliabilities can be set with the `item_rel` argument.
#' If it is a single value all items are assumed to have that reliability.
#' To set different reliabilities for different items, `item_rel` must be a
#' named vector where names are the item names and values are the reliability
#' values (see examples).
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
#' ESEM components are not currently supported in `sem.path()`.
#' The function currently uses Local SAM and [lavaan::sam()] incorrectly treats
#' factor covariances as equal (up to version 0.7-4 at time of writing).
#' There are plans (https://github.com/timbainbridge/semFromKeys/issues/48) to
#' dynamically switch to the Global SAM method when an ESEM is included but the
#' functionality has not yet been implemented.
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
    path, data, cfa_fit = NULL, bif_fit = NULL, extra = NULL, item_rel = NULL,
    fit_save = TRUE, fit_measures = "all", progress = TRUE,
    miss = "default", est = "default", conf_level = .95,
    name = "sam", check = FALSE, save_out = FALSE
) {

  ##### Below adapted from esem.from.mods() #####
  if (!is.null(cfa_fit)) {
    if (!is.list(cfa_fit) & inherits(cfa_fit, "lavaan")) {
      cfa_name_change <- TRUE
      cfa_fit <- list(factor = cfa_fit)
    } else {
      cfa_name_change <- FALSE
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
      bif_name_change <- TRUE
      bif_fit <- list(bifactor = bif_fit)
    } else {
      bif_name_change <- FALSE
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
    cfa_keys <- lapply(cfa_par, function(x) x$rhs[x$op == "=~"])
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
      if (!cfa_name_change & (sum(names(cfa_fit) != cfa_names) > 0)) {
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
    if (sum(sapply(bif_par, function(x) sum(x$op == "|") > 0)) > 0) {
      warning(
        paste(
          "At least one element of 'bif_fit' is a model with ordinal",
          "variables, which are not currently supported in",
          "'esem.from.mods()'. The model treated all variables as continuous."
        )
      )
    }
    if (!is.null(names(bif_fit))) {
      if (!bif_name_change & (sum(names(bif_fit) != bif_names) > 0)) {
        warning(
          paste(
            "At least one of the names of 'bif_fit' does not match its",
            "general factor name.",
            "\n  Names of returned objects are based on factor names",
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
    cfa_in_bif <- sapply(
      cfa_keys, function(x) sum(x %in% unlist(bif_keys)) == length(x)
    )
    if (any(cfa_in_bif)) {
      stop(
        paste(
          "All the items in the following CFA models are in a bi-factor model.",
          "This is not permitted.\n    ",
          paste(names(cfa_in_bif), collapse = "\n    ")
        )
      )
    }
  }
  ##### Above adapted from esem.from.mods() #####

  if (!is.numeric(conf_level) | conf_level <= 0 | conf_level >= 1) {
    stop("'conf_level' must be numeric between 0 and 1.")
  }
  if (length(item_rel) == 1) {
    if (item_rel > 1 | item_rel <= 0) {
      stop("'item_rel' must be greater than 0 and no more than 1.")
    }
  }
  if (length(item_rel) > 1) {
    item_rel_n <- names(item_rel)[names(item_rel) != ""]
    if (length(item_rel) != length(item_rel_n)) {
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
  if (any(grepl("~~|==|>|<", path))) {
    stop(
      paste(
        "Correlations ('~~') and constraints ('==', '>', and '<') should be",
        "specified in 'extra' not in 'path'."
      )
    )
  }
  if (any(grepl("=~", path))) {
    stop(
      paste(
        "Factor specifications ('=~') should be included in measurement",
        "models (i.e., 'cfa_fit' and 'bif_fit') not 'path'.",
        "\n  Constrained factor loadings are currently not supported in",
        "'sem.path'."
      )
    )
  }
  path <- paste(path, collapse = "\n")
  path_vars1 <- stringr::str_split(
    gsub("((\\+|~).*?(\\*))", " ", path), "\\+|~|\n| ", simplify = TRUE
  )
  path_vars <- unique(path_vars1[path_vars1 != ""])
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
          "a latent variable name or a variable name in 'data'."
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
    extra <- unlist(lapply(extra, function(y) stringr::str_split(y, "\n")))
    ex_fac <- grepl("=~", extra)
    if (any(ex_fac)) {
      stop(
        paste(
          "Factor specifications ('=~') should be included in measurement",
          "models (i.e., 'cfa_fit' and 'bif_fit') not 'extra'.",
          "\n  Constrained factor loadings are currently not supported in",
          "'sem.path()'."
        )
      )
    }
    # Removal all fixed values and parameter names; remove punctuation
    extra_vars <- lapply(
      extra,
      function(y) {
        tmp0 <- ifelse(grepl("==|>|<", y), NA, y)
        tmp <- stringr::str_split(
          gsub("((\\+|~~|~).*?(\\*))", " ", tmp0), "\\+|~|~~| ",
          simplify = TRUE
        )
        tmp[tmp != ""]
      }
    )
    ex_sel <- sapply(extra_vars, function(x) any(!is.na(x)))
    # extra and extra_vars can be length 0 after the following
    extra_vars <- extra_vars[ex_sel]
    extra_con <- extra[!ex_sel]
    extra <- extra[ex_sel]
    if (length(extra_vars) == 0) {
      extra_vars <- NULL
    }
    if (length(extra) == 0) {
      extra <- NULL
    }
    if (length(extra_con) == 0) {
      extra_con <- NULL
    }
    if (length(extra_vars) > 0) {
      items_x_sel <- !unlist(extra_vars) %in%
        c(
          unlist(cfa_keys), unlist(bif_keys),
          names(cfa_keys), unlist(bif_b_keys)
        )
      items_x <- unlist(extra_vars)[items_x_sel]
      items <- unique(c(items_s, items_x))
      if (length(items_x) > 0) {
        item_miss_x <- items_x[!items_x %in% names(data)]
        if (length(item_miss_x) > 0) {
          stop(
            paste0(
              "'", item_miss_x[1], "' is in 'extra' but does not match ",
              "an item in a CFA or bi-factor measruement model, a latent ",
              "variable name, or a variable name in 'data'."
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
    extra_con <- NULL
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
          "' in 'bif_fit' are included in 'path' or 'extra', so the ",
          "measurement models have been excluded from the model.",
          "\n  To include them, ensure that at least one factor from the ",
          "relevant models are part of 'path' or 'extra'."
        )
      )
    }
  }
  keys_s <- list(c(unlist(cfa_keys), unlist(bif_keys), items))
  names(keys_s) <- name
  # To keep items (below) separate from user specified items in path or extra
  if (length(item_rel) > 1) {
    items_sp <- names(item_rel)
  } else {
    items_sp <- NULL
  }
  if (length(names(item_rel)) > 0) {
    if (any(!items %in% items_sp)) {
      items_ns <- items[!items %in% items_sp]
      warning(
        paste0(
          "The following items were included in 'path' or 'extra' but were not",
          " included in 'item_rel'.",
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
          "included in 'path' or 'extra'.",
          "\n  If this was not expected, check that all items intended to be ",
          "in 'path' or 'extra' were included and that 'item_rel' names are ",
          "correct.\n    ", paste(items_ni, collapse = "\n   ")
        )
      )
    }
    item_rel <- item_rel[items[items %in% items_sp]]
  }
  if (!is.null(extra)) {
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
            "reliability of 1 cannot be related to any other ",
            "variable in 'extra'. ",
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
      if (length(ex_2i) > 0) {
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
    }
    if (!is.null(extra) | !is.null(extra_con)) {
      extra_vars1 <- unique(unlist(extra_vars))
      extra_vars2 <-
        extra_vars1[!extra_vars1 %in%
                    c(unlist(keys_s), names(keys_g), names(keys))]
      if (length(extra_vars2) > 0) {
        warning(
          paste0(
            "The following items were found in 'extra' but do not match ",
            "either a variable name in 'data'.",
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
              c(cfa_keys, bif_keys),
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
    mod_extra_c <- unlist(
      sapply(
        cfa_keys,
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
    mod_extra_b <- unlist(
      sapply(
        bif_keys,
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
  }
  if (!is.null(extra_con)) {
    ex_con_term <- sapply(extra_con, function(y) gsub(" |(==|>|<).*", "", y))
    if (!is.null(extra)) {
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
      mod_con_x <- mapply(
        xt = ex_con_term, x = extra_con,
        FUN = function(xt, x) {
          if (grepl(paste0("\\b", xt, "\\b"), extra)) {
            x
          } else {
            ""
          }
        }
      )
      mod_con_x <- mod_con_x[mod_con_x != ""]
    } else {
      mod_con_c <- NULL
      mod_con_b <- NULL
      mod_con_x <- NULL
    }
    mod_con_p <- mapply(
      xt = ex_con_term, x = extra_con,
      FUN = function(xt, x) {
        if (grepl(paste0("\\b", xt, "\\b"), path)) {
          x
        } else {
          ""
        }
      }
    )
    mod_con_p <- mod_con_p[mod_con_p != ""]
    con_exclude <-
      extra_con[!extra_con %in% c(mod_con_c, mod_con_b, mod_con_p, mod_con_x)]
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
          paste(con_exclude, collapse = "\n    ")
        )
      )
    }
    mod_extra_gen <- unlist(
      sapply(
        extra, function(x) x[!x %in% c(mod_extra_c, mod_extra_b, mod_con_p)]
      )
    )
  } else {
    mod_extra_c <- NULL
    mod_con_c <- NULL
    mod_extra_b <- NULL
    mod_con_b <- NULL
    mod_con_p <- NULL
    mod_con_x <- NULL
    mod_extra_gen <- NULL
  }
  x_vars <- ifelse(x_vars %in% items, paste0(x_vars, "_l"), x_vars)
  for (i in items) {
    path <- gsub(paste0("\\b", i, "\\b"), paste0(i, "_l"), path)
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
      c(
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
        mod_extra_c,
        mod_con_c
      ),
      collapse = "\n"
    )
  } else {
    mod_cfa <- NULL
  }
  if (!is.null(bif_fit)) {
    mod_bif <- paste0(
      c(
        mapply(
          x = bif_par, b = bif_b_keys, y = bif_y,
          FUN = function(x, b, y) {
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
        mod_extra_b,
        mod_con_b
      ),
      collapse = "\n"
    )
  } else {
    mod_bif <- NULL
  }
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
  mod1 <- paste0(
    c(
      mod_cfa, mod_bif, mods_i, x_cors, path, mod_con_p,
      mod_extra_gen, mod_con_x
    ),
    collapse = "\n"
  )
  mod <- list(mod1)
  names(mod) <- name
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
