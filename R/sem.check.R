#' Runs lavaan models after checking for code or data changes.
#'
#' @description
#' `sem.check` takes a model list, keys lists, and data, and
#' produces outputs from a series of lavaan models.
#' The function is primarily used as a function to be called by other function
#' within the package but it can also be run independently.
#'
#' `check.cache` looks at previously save model input and outputs and returns
#' tests for whether anything has changed. `check.cache` is primarily used by
#' `sem.check` to test whether to re-run models (see details).
#'
#' @param mods A named list of lavaan models to run.
#' @param data
#' A data frame or object coercible to a data frame.
#' Data must include all observed variables used in any of the models.
#' @param keys_s A named keys list matching the names and length of mod.
#' @param keys_e A named keys list of the factors in an ESEM to be included.
#' @param std
#' Logical.
#' If `TRUE`, standardised parameter estimates are saved.
#' If `FALSE`, unstandardised parameters estimates are saved.
#' @param fit_save
#' Logical.
#' If `TRUE`, model fit measures are included in the output.
#' If `FALSE`, model fit measures are not be included in the output.
#' `FALSE` may be desirable when fit measures are of little interest and when
#' they may take a long time to estimate.
#' Fit can still be examined for individual models with,
#' `lavaan::fitMeasures(fit$fit$[model name])`.
#' @param fit_measures
#' A vector of fit measures to save or 'all' to select all fit measures,
#' as per the `fit.measures` parameter from lavaan's [lavaan::fitMeasures]
#' function.
#' Defaults to 'all'. Irrelevant if `fit_save = FALSE`.
#' @param target
#' A matrix indicating a rotation target, as used in the `rotation.args`
#' argument in lavaan (see [lavaan::efa]).
#' If `NULL` (default), target is not specified and lavaan uses default
#' behaviour.
#' Irrelevant when the model does not include an EFA or ESEM.
#' @param name
#' A string indicating a subdirectory where model outputs will be saved when
#' `save_out = TRUE` and checked against when `check = TRUE`.
#' Defaults to "sem".
#' The name should be unique for each set of models, or outputs from calls with
#' the same name will be overwritten.
#' @param orthogonal
#' Logical.
#' Sets the `orthogonal` parameter, as per lavaan (see [lavaan::lavOptions]).
#' If `TRUE`, unspecified latent variable correlations should be fixed at 0.
#' If `FALSE`, unspecified latent variable correlations should be freely
#' estimated.
#' Defaults to `FALSE`.
#' @param miss
#' A string.
#' Sets the `missing` parameter, as per lavaan (see [lavaan::lavOptions]).
#' Defaults to 'default', which uses 'ML' for `ordered = NULL` and 'pairwise'
#' for any other value of `ordered`.
#' @param est
#' A string or a length 2 named vector of strings with names continuous and
#' ordered.
#' Sets the `estimator` parameter, as per lavaan (see [lavaan::lavOptions]).
#' The default ('default') uses the lavaan default for the model being run.
#' If a single string, the method will be applied to all models.
#' If length 2, the names should be `continuous` and `ordered`.
#' `continuous` sets the estimator for models with no ordinal variables, and
#' `ordered` sets the estimator for models with at least one ordinal variable.
#' The length 2 option is only relevant if at least one ordinal variable is
#' specified in `ordered`.
#' @param std.lv
#' Logical.
#' Sets the `std.lv` parameter, as per lavaan (see [lavaan::lavOptions]).
#' If `TRUE`, factor variances are fixed to 1.
#' If `FALSE`, the loading of each factor's first item is fixed to 1.
#' Defaults to `TRUE`.
#' @param ordered
#' A character vector or `NULL`, as per the `ordered` lavaan argument of the
#' same name (see, e.g., [lavaan::sem]).
#' `NULL` indicates that all variables should be treated as continuous.
#' Otherwise, variables matching an element of the vector will be treated as
#' continuous. Defaults to `NULL`.
#' @param conf_level
#' A number in the range (0, 1).
#' The confidence interval level. Defaults to .95.
#' @param progress
#' If `TRUE`, messages showing progress on individual models are printed.
#' If `FALSE`, general messages on progress and warning and error messages for
#' individual models are printed.
#' Defaults to `TRUE`.
#' By default, lots of models will result in extensive messages being printed.
#' To include only bare-bones progress (e.g., "Fitting models", "Generating
#' parameter estimates"), errors, and warnings, set `progress = FALSE`.
#' @param check
#' Logical.
#' If `TRUE`, inputs are compared to previous inputs and, if they exist,
#' the model will not be rerun if nothing has changed.
#' If `FALSE`, the model will be run regardless of the existence of previous
#' inputs.
#' @param save_out
#' Logical.
#' If `TRUE`, model code, a hash of the data, input parameter values, and output
#' are saved.
#' If `FALSE`, nothing is saved.
#' Selecting `save_out = TRUE` enables the function to not rerun models next
#' time if `check = TRUE` and nothing has changed in the meantime.
#' @param use_sam
#' Logical, either length 1 or the same length as `mods`.
#' If `TRUE`, the [lavaan::sam()] function is used for model estimation instead
#' of the standard [lavaan::sem()].
#' If `FALSE`, the standard [lavaan::sem()] function is used for model
#' estimation.
#' If a vector, then models corresponding with `TRUE` will use [lavaan::sam()]
#' and models correponding with `FALSE` will use [lavaan::sem()].
#' @param seed
#' Numeric.
#' Sets a seed for bootstrap sampling (used in [r2.change]).
#' Checked it has not changed since last model run in `check.cache`.
#'
#' @return
#' Returns a list of length 2 (if `fit_save = FALSE`) or
#' 3 (if `fit_save = TRUE`).
#' The elements of the list are: a list of lavaan model output objects;
#' a list of parameter estimates from the models (standardized if `std = TRUE`);
#' and, if `fit_save = TRUE`, a matrix of fit measures for each model.
#'
#' @details
#' Both `sem.check` and `check.cache` are largely intended to be used as helper
#' functions to upstream functions.
#' `sem.check` is the backbone of the package and takes models and keys inputs
#' and runs the models; `check.cache` generates tests for whether models need to
#' be run when `check = TRUE`.
#'
#' Matching the philosophy of the package, `sem.check` is designed to run for
#' multiple models with a similar design. If you are using the function for a
#' single model, transform inputs into lists as appropriate or simply use lavaan
#' without the assistance of semFromKeys.
#'
#' `sem.check` includes functionality designed to save time re-running code.
#' To do this, when `save_out = TRUE` and a cache directory has been set,
#' various inputs and outputs from the function call are saved, and,
#' when `check = TRUE`, `check.cache` is used (within `sem.check`) to look for
#' any previously saved outputs from earlier model runs in the same cache
#' directory and only run again if nothing has changed.
#' In cases where something has changed, then the function will re-run the
#' models where something has changed but it will load the previous output where
#' nothing has changed.
#' Changes to arguments that influence all lavaan model runs (e.g., miss or est)
#' will trigger all models to be re-run.
#'
#' For either `save_out = TRUE` or `check = TRUE`,
#' both functions will look for a cache directory, set and created by the
#' [cache.setup] function.
#' If a cache directory has not been set for the current session, then the
#' function will exit with an error suggesting that either [cache.setup] be run
#' or `save_out` and `check` set to `FALSE`.
#'
#' When the cache directory is found and output from previous runs are detected,
#' the comparisons performed are for:
#' * model code;
#' * hashes of the data (using [openssl::md5]);
#' * values of the `miss`, `est`, `std`, `std.lv`, `orthogonal`, `ordered`,
#' `conf_level`, and `seed` parameters;
#' * the class of model objects (i.e., class lavaan); and,
#' * the class of parameter estimates (i.e., class lavaan.data.frame).
#'
#' For most applications, the checking feature can be safely ignored by not
#' saving outputs (i.e., `fit_save = FALSE`) and not checking for past saves
#' (i.e., `check = FALSE`, both default).
#' However, the functionality may be beneficial in cases with lots of models or
#' very slow models, especially in [r2.change] and [sem.cor].
#'
#' @seealso
#' [cfa.from.keys] [efa.from.keys] [bifactor.from.keys] [esem.from.mods]
#' [esem.from.keys] [sem.cor] [sem.path] [r2.change] [cache.setup] [lavaan::sem]
#' [lavaan::sam] [lavaan::efa] [lavaan::parameterEstimates]
#' [lavaan::standardizedSolution] [lavaan::fitMeasures] [openssl::md5]
#' [lavaan::lavOptions]
#'
#' @importFrom stringr str_replace_all
#' @importFrom lavaan sem
#' @importFrom lavaan sam
#' @importFrom lavaan standardizedSolution
#' @importFrom lavaan parameterEstimates
#' @importFrom lavaan fitMeasures
#' @importFrom lavaan summary
#' @importFrom openssl md5
#' @importFrom withr with_options
#' @export
#'
#' @examples
#' # Create CFA keys
#' keys <- list(
#'   grit_p = paste0("grit_p_", 1:6),
#'   grit_c = paste0("grit_c_", 1:6),
#'   hope_a = paste0("hope_a_", 1:4),
#'   hope_p = paste0("hope_p_", 1:4)
#' )
#' # Create model code
#' mods <- mapply(
#'   x = keys, y = names(keys), SIMPLIFY = FALSE,
#'   FUN = function(x, y) paste(y, "=~", paste(x, collapse = " + "))
#' )
#' # Edit model code to add correlated residuals
#' mods[[2]] <- paste0(mods[[2]], "\ngrit_c_1 ~~ grit_c_2")
#' # Estimate the models with sem.check()
#' cfa_fit <- sem.check(mods, BFIGritHope, keys, name = "cfa", check = FALSE)

sem.check <- function(
    mods, data, keys_s = NULL, keys_e = NULL,
    fit_save = FALSE, fit_measures = "all",
    miss = "default", est = "default", std.lv = TRUE, std = TRUE,
    ordered = NULL, orthogonal = FALSE, target = NULL, progress = TRUE,
    conf_level = .95, name = "sem", check = FALSE, save_out = FALSE,
    use_sam = FALSE
) {
  if (!is.logical(fit_save)) {
    stop("'fit_save' is not logical. It should be 'TRUE' or 'FALSE'.")
  }
  if (fit_save & !is.character(fit_measures)) {
    stop("'fit_measures' is not a character vector.")
  }
  if (!is.logical(check)) {
    stop("'check' is not logical. It should be 'TRUE' or 'FALSE'.")
  }
  if (!is.logical(save_out)) {
    stop("'save_out' is not logical. It should be 'TRUE' or 'FALSE'.")
  }
  if (length(est) > 2) {
    stop("'est' can only be length 1 or 2.")
  }
  if (length(est) == 2) {
    if (
      (sum(!grepl("con", names(est))) != 1) |
      (sum(!grepl("ord", names(est))) != 1)
    ) {
      stop(
        paste(
          "When 'est' is specified as a length 2 vector, it must be named with",
          "'continuous' (or at least 'con') and 'ordered' (or at least 'ord')."
        )
      )
    }
  }
  if (save_out | check) {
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
    if (!is.character(name)) {
      stop("'name' is not a character string.")
    }
  }
  if (!is.logical(std)) {
    stop("'std' is not logical. It should be 'TRUE' or 'FALSE'.")
  }
  if (!is.logical(orthogonal)) {
    stop("'orthogonal' is not logical. It should be 'TRUE' or 'FALSE'.")
  }
  if (!is.logical(std.lv)) {
    stop("'std.lv' is not logical. It should be 'TRUE' or 'FALSE'.")
  }
  if (!is.logical(use_sam)) {
    stop(
      paste(
        "'use_sam' is not logical. It should be 'TRUE', 'FALSE', or a vector",
        "of TRUE and FALSE the same length as the number of models being run."
      )
    )
  }
  if (length(use_sam) == 1) {
    use_sam <- rep(use_sam, length(mods))
  }
  if (!is.numeric(conf_level) | conf_level <= 0 | conf_level >= 1) {
    stop("'conf_level' must be numeric between 0 and 1.")
  }
  if (!is.list(mods)) {
    stop(
      paste(
        "'mods' is not a list.",
        "If you are trying to run a single model, you will have to make a",
        "length 1 list",
        "(e.g., 'mods = list(mod_name = mod)')"
      )
    )
  }
  data <- as.data.frame(data)
  if (is.null(keys_s) & is.null(keys_e)) {
    stop("At least one of 'keys_s' or 'keys_e' must be specified.")
  }
  if (!is.list(keys_s) & !is.null(keys_s)) {
    stop(
      paste(
        "'keys_s' is not a list.",
        "Please ensure that keys_s is specified correctly.",
        "See the function's help for further information."
      )
    )
  }
  if (!is.null(keys_s)) {
    if (length(mods) != length(keys_s)) {
      stop(
        paste(
          "'keys_s' and 'mods' are not the same length.",
          "If 'keys_s' is supposed to be specified, then it should be the same",
          "length as 'mods'."
        )
      )
    }
    if (sum(names(keys_s) != names(mods)) > 0) {
      stop(
        paste(
          "Names of 'keys_s' and names of 'mods' do not match.",
          "Please ensure they match to allow the function to run."
        )
      )
    }
    if (sum(table(names(keys_s)) > 1) > 0) {
      stop(
        paste(
          "At least two elements of 'keys_s' share the same name.",
          "Please ensure that all model names are unique."
        )
      )
    }
  }
  if (!is.list(keys_e) & !is.null(keys_e)) {
    stop(
      paste(
        "'keys_e' is not a list.",
        "Please ensure that keys_s is specified correctly.",
        "See the function's help for further information."
      )
    )
  }
  if (!is.null(keys_e)) {
    if (sum(table(names(keys_e)) > 1) > 0) {
      stop(
        paste(
          "At least two elements of 'keys_e' share the same name.",
          "Please ensure that all model names are unique."
        )
      )
    }
    if (sum(sapply(keys_e, function(x) length(x) < 2)) > 0) {
      short_factors <-
        names(keys_e)[sapply(keys_e, function(x) length(x) == 1)]
      warning(
        paste(
          paste0("    ", short_factors, collapse = "    \n"),
          "\n\nThe above factors have only 1 item.",
          "This is not necessarily a problem",
          "(assuming no more serious errors have occured)",
          "but it is unusual for EFAs and may not be what you intended to do."
        )
      )
    }
  }
  if (sum(!(unlist(keys_s)) %in% colnames(data)) > 0) {
    una_items <- unlist(keys_s)[!(unlist(keys_s)) %in% colnames(data)]
    stop(
      paste0(
        "The following items are in a key but they are not in 'data':",
        "\n      ",
        paste0(una_items, collapse = "\n      "),
        paste0(
          "\n\nIf using bifactor.from.keys, ensure that you have not swapped ",
          "keys inadvertently (e.g., keys_g for keys_b)."
        )
      )
    )
  }
  if (sum(!(unlist(keys_e)) %in% colnames(data)) > 0) {
    una_items <- unlist(keys_e)[!(unlist(keys_e)) %in% colnames(data)]
    message(paste0("  ", una_items, collapse = "  \n"))
    stop("The above items are in a key but they are not in 'data'.")
  }
  if (is.null(ordered)) {
    ordered_key <- NA
  } else {
    if (is.null(keys_s)) {
      ordered_key <- list(ordered[ordered %in% unlist(keys_e)])
    } else {
      ordered_key <- sapply(
        keys_s,
        function(x) {
          x1 <- ordered[ordered %in% c(x, unlist(keys_e))]
          if (length(x1) == 0) NA else x1
        },
        simplify = FALSE
      )
    }
  }
  if (!is.logical(progress)) {
    progress <- TRUE
    warning(
      "'progress' is not logical. Models will run as though 'progress = TRUE'"
    )
  }
  if (save_out) {
    if (!dir.exists(file.path(cache_dir, name))) {
      dir.create(file.path(cache_dir, name))
    }
  }
  if (check) {
    checkout <- check.cache(
      name = name, mods = mods, miss = miss, est = est, std = std,
      std.lv = std.lv, orthogonal = orthogonal, ordered = ordered,
      conf_level = conf_level, data = data, keys_s = keys_s, keys_e = keys_e
    )
    m_test <- checkout$m_test
    d_test <- checkout$d_test
    param_test <- checkout$param_test
    fit_type <- checkout$fit_type
    par_type <- checkout$par_type
    cl_test <- checkout$cl_test
    if (sum(m_test) > 0 & sum(d_test) > 0 & param_test & sum(fit_type) > 0) {
      if (file.exists(file.path(cache_dir, name, paste0(name, "_fit.rds")))) {
        fit0 <- readRDS(file.path(cache_dir, name, paste0(name, "_fit.rds")))
      }
      if (sum(par_type) > 0) {
        if (file.exists(file.path(cache_dir, name, paste0(name, "_par.rds")))) {
          par0 <- readRDS(file.path(cache_dir, name, paste0(name, "_par.rds")))
        } else {
          # Legacy support for old file names
          par0 <- readRDS(
            file.path(cache_dir, name, paste0(name, "_par_std.rds"))
          )
        }
      }
      if (file.exists(file.path(cache_dir, name, paste0(name, "_fit_m.rds")))) {
        fit_m0 <- readRDS(
          file.path(cache_dir, name, paste0(name, "_fit_m.rds"))
        )
      }
    }
  } else {
    m_test <- FALSE
    d_test <- FALSE
    param_test <- FALSE
    fit_type <- FALSE
    par_type <- FALSE
    fit_m0 <- FALSE
    cl_test <- FALSE
  }
  if (save_out) {
    # Create objects for saving
    hash_d <- sapply(
      names(mods),
      function(x) {
        md5(paste(data[c(keys_s[[x]], unlist(keys_e))], collapse = ""))
      }
    )
    params <- list(
      miss = miss, est = est, std = std, std.lv = std.lv,
      orthogonal = orthogonal, ordered = ordered
    )
  }
  if (miss == "default") {
    if (is.null(ordered)) {
      miss <- "ML"
    } else {
      miss <- "pairwise"
    }
  }
  if (length(est) == 1) {
    est_c <- est
    est_o <- est
    if (!is.null(ordered) & est != "default") {
      ord_warn <- TRUE
      ord_warn_txt <- paste(
        "Ordered variables were specified with a non-default, length 1 option",
        "for 'est', but one of the models being run does not include any",
        "ordinal variables.\n ",
        "This may mean you have an inappropriate estimator for this model,",
        "which could cause an error or other issues.\n ",
        "If you need to specify a separate estimator for models with an",
        "without ordinal variables, specify 'est' with values for 'continuous'",
        "and 'ordered'.\n ",
        "See 'est' in the 'Arguments' section of the help for details."
      )
    } else {
      ord_warn <- FALSE
    }
  } else {
    est_c <- est[grep("con", names(est))]
    est_o <- est[grep("ord", names(est))]
    ord_warn <- FALSE
  }
  # Run
  # Warnings required to be printed immediately so people know which model
  # caused the issue -> use with_options.
  message("Fitting models")
  fit <- with_options(
    list(warn = 1),
    mapply(
      function(m1, d1, n_mod, mods1, ft, n, ord_k, sam0) {
        if (d1 & m1 & ft & param_test) {
          fit0[[n_mod]]
        } else {
          if (progress) {
            if (length(mods) <= 100) {
              # Print progress for every model
              message(paste(n, "/", length(mods), " ", n_mod))
            } else {
              # Print progress for every 10th model (starting from 1)
              if (n %in% round((0:(length(mods)/10)*10) + 1, 0)) {
                message(paste(n, "/", length(mods), " ", n_mod))
              }
            }
          }
          withCallingHandlers(
            {
              if (is.null(target)) {
                if (!sam0) {
                  if (is.na(ord_k[1])) {
                    if (est_c == "default") {
                      sem(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        missing = miss,
                        std.lv  = std.lv,
                        orthogonal = orthogonal
                      )
                    } else {
                      if (ord_warn) warning(ord_warn_txt)
                      sem(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        missing = miss,
                        estimator = est_c,
                        std.lv  = std.lv,
                        orthogonal = orthogonal
                      )
                    }
                  } else {
                    if (est_o == "default") {
                      sem(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        missing = miss,
                        std.lv  = std.lv,
                        orthogonal = orthogonal,
                        ordered = ord_k
                      )
                    } else {
                      sem(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        missing = miss,
                        estimator = est_o,
                        std.lv  = std.lv,
                        orthogonal = orthogonal,
                        ordered = ord_k
                      )
                    }
                  }
                } else {
                  if (is.na(ord_k[1])) {
                    if (est_c == "default") {
                      sam(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        missing = miss,
                        std.lv  = std.lv
                      )
                    } else {
                      if (ord_warn) warning(ord_warn_txt)
                      sam(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        mm_args = list(estimator = est_c),
                        struc_args = list(estimator = est_c),
                        missing = miss,
                        std.lv  = std.lv
                      )
                    }
                  } else {
                    if (est_o == "default") {
                      # Local SAM appears to use ML for structural parameters
                      # that include ordinal variables when estimator is not
                      # specified. This not correct.
                      sam(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        missing = miss,
                        std.lv  = std.lv,
                        ordered = ord_k,
                        sam_method = "global"
                      )
                    } else {
                      # As above, except now errors are produced because it
                      # cannot use the specified estimator
                      sam(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        mm_args = list(estimator = est_o),
                        struc_args = list(estimator = est_o),
                        missing = miss,
                        std.lv  = std.lv,
                        ordered = ord_k,
                        sam_method = "global"
                      )
                    }
                  }
                }
              } else {
                if (!sam0) {
                  if (is.na(ord_k[1])) {
                    if (est_c == "default") {
                      sem(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        missing = miss,
                        std.lv  = std.lv,
                        rotation = "target",
                        rotation.args = list(
                          rstarts = 30, row.weights = "none", algorithm = "gpa",
                          std.ov = TRUE, target = target,
                          orthogonal = orthogonal
                        )
                      )
                    } else {
                      if (ord_warn) warning(ord_warn_txt)
                      sem(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        missing = miss,
                        estimator = est_c,
                        std.lv  = std.lv,
                        rotation = "target",
                        rotation.args = list(
                          rstarts = 30, row.weights = "none", algorithm = "gpa",
                          std.ov = TRUE, target = target,
                          orthogonal = orthogonal
                        )
                      )
                    }
                  } else {
                    if (est_o == "default") {
                      sem(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        missing = miss,
                        std.lv  = std.lv,
                        ordered = ord_k,
                        rotation = "target",
                        rotation.args = list(
                          rstarts = 30, row.weights = "none", algorithm = "gpa",
                          std.ov = TRUE, target = target,
                          orthogonal = orthogonal
                        )
                      )
                    } else {
                      sem(
                        model   = mods1,
                        data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                        missing = miss,
                        estimator = est_o,
                        std.lv  = std.lv,
                        ordered = ord_k,
                        rotation = "target",
                        rotation.args = list(
                          rstarts = 30, row.weights = "none", algorithm = "gpa",
                          std.ov = TRUE, target = target,
                          orthogonal = orthogonal
                        )
                      )
                    }
                  }
                } else {
                  if (!is.na(ord_k[1])) {
                    warning(
                      paste(
                        "The SAM method, used to estimate the latent variable",
                        "model you are attempting to run, does not support",
                        "'ordered' variables in ESEM.",
                        "Therefore, the model will be run as though",
                        "'ordered = NULL'."
                      )
                    )
                  }
                  if (est_c == "default") {
                    sam(
                      model   = mods1,
                      data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                      # Local method sets factor covariances equal
                      # (lavaan v0.7-2).
                      # Likely a bug.
                      # Parameter estimates with the global method match Burt's
                      # method exactly for CFA models.
                      sam_method = "global",
                      missing = miss,
                      std.lv  = std.lv,
                      rotation = "target",
                      rotation.args = list(
                        rstarts = 30, row.weights = "none", algorithm = "gpa",
                        std.ov = TRUE, target = target, orthogonal = orthogonal
                      )
                    )
                  } else {
                    if (ord_warn) warning(ord_warn_txt)
                    sam(
                      model   = mods1,
                      data    = data[c(keys_s[[n_mod]], unlist(keys_e))],
                      mm_args = list(estimator = est_c),
                      struc_args = list(estimator = est_c),
                      # Local method sets factor covariances equal
                      # (lavaan v0.7-2).
                      # Likely a bug.
                      # Parameter estimates with the global method match Burt's
                      # method exactly.
                      sam_method = "global",
                      missing = miss,
                      estimator = est_c,
                      std.lv  = std.lv,
                      rotation = "target",
                      rotation.args = list(
                        rstarts = 30, row.weights = "none", algorithm = "gpa",
                        std.ov = TRUE, target = target, orthogonal = orthogonal
                      )
                    )
                  }
                }
              }
            },
            error = function(e) message("Error in '", n_mod, "':"),
            warning = function(w) {
              if (
                grepl(
                  "browne.residual.nt.model.*nonlinear equality",
                  conditionMessage(w)
                )
              ) {
                invokeRestart("muffleWarning")
              } else {
                message("Warning in '", n_mod, "':")
              }
            }
          )
        }
      },
      mods1 = mods,
      m1 = m_test,
      d1 = d_test,
      n_mod = names(mods),
      ft = fit_type,
      n = seq_along(mods),
      ord_k = ordered_key,
      sam0 = use_sam,
      SIMPLIFY = FALSE
    )
  )
  message("Generating parameter estimates")
  par <- mapply(
    function(m1, d1, n_mod, fit1, pt, n) {
      if (d1 & m1 & pt & param_test & cl_test) {
        out <- par0[[n_mod]]
      } else {
        if (progress) {
          if (length(fit) <= 100) {
            # Print progress for every model
            message(paste(n, "/", length(fit), " ", n_mod))
          } else {
            # Print progress for every 10th model (starting from 1)
            if (n %in% round((0:(length(fit)/10)*10) + 1, 0)) {
              message(paste0(n, "/", length(fit), " ", n_mod))
            }
          }
        }
        # Not sure whether parameter estimates throw any warnings or errors if
        # there were problems with the model estimation, but better safe than
        # sorry.
        withCallingHandlers(
          {
            if (std) {
              standardizedSolution(fit1, level = conf_level)
            } else {
              parameterEstimates(fit1, standardized = TRUE, level = conf_level)
            }
          },
          error = function(e) message("Error in '", n_mod, "':"),
          warning = function(w) message("Warning in '", n_mod, "':")
        )
      }
    },
    fit1 = fit,
    m1 = m_test,
    d1 = d_test,
    n_mod = names(fit),
    pt = par_type,
    n = seq_along(fit),
    SIMPLIFY = FALSE
  )
  if (fit_save) {
    message("Generating model fit statistics")
    fit_m1 <- with_options(
      list(warn = 1),
      mapply(
        function(m1, d1, n_mod, fit1, n) {
          # If the model's the same and fit measures exist...
          if (d1 & m1 & param_test) {
            # If fit_measures == "all"
            if (fit_measures[1] == "all") {
              # If existing fit_m0 includes all fit stats...
              if (length(fit_m0[n_mod, ]) >= 55) {
                # Return existing
                fit_m0[n_mod, ]
              } else {
                # Else, recalculate
                if (progress) message(paste(n, "/", length(fit), " ", n_mod))
                withCallingHandlers(
                  fitMeasures(fit1),
                  error = function(e) message("Error in '", n_mod, "':"),
                  warning = function(w) message("Warning in '", n_mod, "':")
                )
              }
            } else {
              # If fit_m0 includes all required fit measures
              if (
                sum(fit_measures %in% names(fit_m0[n_mod, ])) ==
                length(fit_measures)
              ) {
                # Return existing (with only required fit measures)
                fit_m0[n_mod, fit_measures]
              } else {
                # Else, recalculate with required fit measures
                if (progress) message(paste(n, "/", length(fit), " ", n_mod))
                withCallingHandlers(
                  fitMeasures(fit1, fit.measures = fit_measures),
                  error = function(e) message("Error in '", n_mod, "':"),
                  warning = function(w) message("Warning in '", n_mod, "':")
                )
              }
            }
          } else {
            # If the model has changed, recalculate with required fit measures
            if (progress) {
              if (length(fit) <= 100) {
                # Print progress for every model
                message(paste(n, "/", length(fit), " ", n_mod))
              } else {
                # Print progress for every 10th model (starting from 1)
                if (n %in% round((0:(length(fit)/10)*10) + 1, 0)) {
                  message(paste0(n, "/", length(fit), " ", n_mod))
                }
              }
            }
            withCallingHandlers(
              {
                if (fit_measures[1] == "all") {
                  fitMeasures(fit1)
                } else {
                  fitMeasures(fit1, fit.measures = fit_measures)
                }
              },
              error = function(e) message("Error in '", n_mod, "':"),
              warning = function(w) message("Warning in '", n_mod, "':")
            )
          }
        },
        fit1 = fit,
        m1 = m_test,
        d1 = d_test,
        n_mod = names(fit),
        n = seq_along(fit),
        SIMPLIFY = FALSE
      )
    )
    if (length(unlist(fit_m1)) == 0) {
      warning(
        "All the fit measures you have specified are not recognised by lavaan."
      )
    } else {
      # Occasionally something goes wrong with fit measures in one or more
      # models and a warning was created here.
      # I believe lavaan's fit outputs may just exclude indices that cannot be
      # calculated, resulting in different lengths for different models.
      # This created problems when putting all fit measures into a data frame.
      # The following ensures all have the same length before merging into a
      # single data frame.
      fit_length <- sapply(fit_m1, length)
      if (max(fit_length) != min(fit_length)) {
        fit_names <- unique(unlist(sapply(fit_m1, names)))
        fit_m1 <- lapply(
          fit_m1, function(x) stats::setNames(x[fit_names], nm = fit_names)
        )
      }
      fit_m1 <- do.call(rbind, args = fit_m1)
      if (ncol(fit_m1) != length(fit_measures) & fit_measures[1] != "all") {
        warning(
          paste(
            "The following fit measures that you specified are not recognised",
            "by lavaan:\n     ",
            paste(
              fit_measures[!fit_measures %in% colnames(fit_m1)],
              collapse = "\n      "
            ),
            collapse = ""
          )
        )
      }
    }
  }
  # Save models (so they can be read in next time)
  if (save_out) {
    saveRDS(fit, file.path(cache_dir, name, paste0(name, "_fit.rds")))
    saveRDS(par, file.path(cache_dir, name, paste0(name, "_par.rds")))
    if (fit_save) {
      saveRDS(fit_m1, file.path(cache_dir, name, paste0(name, "_fit_m.rds")))
    }
    # Save mod + hash + params + conf_level
    saveRDS(mods, file.path(cache_dir, name, paste0(name, "_mod.rds")))
    saveRDS(hash_d, file.path(cache_dir, name, paste0(name, "_hash.rds")))
    saveRDS(params, file.path(cache_dir, name, paste0(name, "_params.rds")))
    saveRDS(
      conf_level, file.path(cache_dir, name, paste0(name, "_conf_level.rds"))
    )
  }
  # Return
  if (std) {
    if (fit_save) {
      return(list(fit = fit, par_std = par, fit_measures = fit_m1))
    } else {
      return(list(fit = fit, par_std = par))
    }
  } else {
    if (fit_save) {
      return(list(fit = fit, par = par, fit_measures = fit_m1))
    } else {
      return(list(fit = fit, par = par))
    }
  }
}

#' @rdname sem.check
#' @export check.cache

check.cache <- function(
    name, mods = NULL,
    miss = NULL, est = NULL, std = NULL, std.lv = NULL, orthogonal = NULL,
    ordered = NULL, conf_level = NULL,
    data = NULL, keys_s = NULL, keys_e = NULL, seed = NULL
) {
  # Find the cache directory if set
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
    miss = miss, est = est, std = std, std.lv = std.lv, orthogonal = orthogonal,
    ordered = ordered, seed = seed
  )
  # If the specific folder does not exist, then checks must fail to find matches
  if (!dir.exists(file.path(cache_dir, name))) {
    # If mods is specified then they fail. If mods is not specified, then they
    # don't need to be checked (so <- NULL)
    if (!is.null(mods)) {
      m_test <- FALSE
      fit_type <- FALSE
      par_type <- FALSE
    } else {
      m_test <- NULL
      fit_type <- NULL
      par_type <- NULL
    }
    if (sum(sapply(params, function(x) !is.null(x))) == 0) {
      param_test <- NULL
    } else {
      param_test <- FALSE
    }
    if (!is.null(data)) {
      d_test <- FALSE
    } else {
      d_test <- NULL
    }
    if (!is.null(conf_level)) {
      cl_test <- FALSE
    } else {
      cl_test <- NULL
    }
    return(
      list(
        m_test = m_test, param_test = param_test, d_test = d_test,
        fit_type = fit_type, par_type = par_type, cl_test = cl_test
      )
    )
  }
  if (!is.null(data) & !is.null(mods) & is.null(keys_s) & is.null(keys_e)) {
    stop(
      paste(
        "If 'data' and 'mods' are specified, then at least one of 'keys_s' and",
        "'keys_e' must be specified."
      )
    )
  }
  if (!is.null(data) & !is.null(mods) & !is.null(keys_s)) {
    if (sum(names(keys_s) != names(mods)) > 0) {
      stop(
        paste(
          "Names of 'keys_s' and names of 'mods' do not match.",
          "Please ensure they match to allow the function to run."
        )
      )
    }
  }
  if (!is.null(mods)) {
    if (file.exists(file.path(cache_dir, name, paste0(name, "_mod.rds")))) {
      # Remove spaces
      m0 <- lapply(
        readRDS(file.path(cache_dir, name, paste0(name, "_mod.rds"))),
        function(x) gsub(" ", "", x)
      )
      # Remove spaces for comparison
      mods0 <- lapply(mods, function(x) gsub(" ", "", x))
      if (length(m0) != 1 | m0[[1]] != FALSE) {
        m_test <- sapply(
          names(mods0),
          function(x) {
            ifelse(
              x %in% names(m0),
              # Only check to 4-decimal places.
              str_replace_all(
                mods0[[x]],
                "([0-9]+\\.[0-9]+)",
                ~format(round(as.numeric(.x), 4), nsmall = 4)
              ) == str_replace_all(
                m0[[x]],
                "([0-9]\\.[0-9]+)",
                ~format(round(as.numeric(.x), 4), nsmall = 4)
              ),
              FALSE
            )
          }
        )
      } else {
        m_test <- FALSE
      }
    } else {
      m_test <- FALSE
    }
  } else {
    m_test <- NULL
  }
  if (!is.null(params)) {
    if (file.exists(file.path(cache_dir, name, paste0(name, "_params.rds")))) {
      params0 <- readRDS(
        file.path(cache_dir, name, paste0(name, "_params.rds"))
      )
      if (length(unlist(params0)) == length(unlist(params))) {
        param_test <- ifelse(
          sum(unlist(params0) != unlist(params)) > 0, FALSE, TRUE
        )
      } else {
        param_test <- FALSE
      }
    } else {
      param_test <- FALSE
    }
  } else {
    param_test <- NULL
  }
  if (!is.null(data)) {
    if (file.exists(file.path(cache_dir, name, paste0(name, "_hash.rds")))) {
      hash_d0 <- readRDS(file.path(cache_dir, name, paste0(name, "_hash.rds")))
      # Create hashes
      if (!is.null(mods)) {
        hash_d <- sapply(
          names(mods),
          function(x) {
            md5(paste(data[c(keys_s[[x]], unlist(keys_e))], collapse = ""))
          }
        )
        d_test <- ifelse(
          names(mods) %in% names(hash_d0),
          hash_d[names(mods)] == hash_d0[names(mods)],
          FALSE
        )
      } else {
        hash_d <- md5(paste(data, collapse = ""))
        if (length(hash_d) == 1 & length(hash_d0) == 1) {
          d_test <- hash_d == hash_d0
        } else {
          d_test <- FALSE
        }
      }
    } else {
      d_test <- FALSE
    }
  } else {
    d_test <- NULL
  }
  if (!is.null(mods)) {
    # Load old objects if they exists
    if (file.exists(file.path(cache_dir, name, paste0(name, "_fit.rds")))) {
      fit0 <- readRDS(file.path(cache_dir, name, paste0(name, "_fit.rds")))
    } else {
      fit0 <- FALSE
    }
    if (file.exists(file.path(cache_dir, name, paste0(name, "_par.rds")))) {
      par0 <- readRDS(file.path(cache_dir, name, paste0(name, "_par.rds")))
    } else {
      # Legacy support for files saved with std = TRUE (prior to 0.5.7)
      if (
        file.exists(file.path(cache_dir, name, paste0(name, "_par_std.rds"))) &
        std == TRUE
      ) {
        par0 <- readRDS(
          file.path(cache_dir, name, paste0(name, "_par_std.rds"))
        )
      } else {
        par0 <- FALSE
      }
    }
    if (file.exists(file.path(cache_dir, name, paste0(name, "_fit_m.rds")))) {
      fit_m0 <- readRDS(
        file.path(cache_dir, name, paste0(name, "_fit_m.rds"))
      )
    }
    # If hashes are correct but the fitted object is moved or deleted, then the
    # fit0 object will be FALSE. To ensure this doesn't break everything, check
    # that the fit0 object is a lavaan object. If not, run again.
    fit_type <- ifelse(
      names(mods) %in% names(fit0),
      sapply(fit0[names(mods)], inherits, "lavaan"),
      FALSE
    )
    par_type <- ifelse(
      names(mods) %in% names(par0),
      sapply(par0[names(mods)], inherits, "lavaan.data.frame"),
      FALSE
    )
  } else {
    fit_type <- NULL
    par_type <- NULL
  }
  if (!is.null(conf_level)) {
    if (
      file.exists(file.path(cache_dir, name, paste0(name, "_conf_level.rds")))
    ) {
      conf_level0 <- readRDS(
        file.path(cache_dir, name, paste0(name, "_conf_level.rds"))
      )
    } else {
      conf_level0 <- FALSE
    }
    cl_test <- conf_level0 == conf_level
  } else {
    cl_test <- NULL
  }
  return(
    list(
      m_test = m_test, param_test = param_test, d_test = d_test,
      fit_type = fit_type, par_type = par_type, cl_test = cl_test
    )
  )
}
