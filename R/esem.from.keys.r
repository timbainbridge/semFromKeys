#' Runs ESEM based on CFA and EFA model outputs.
#'
#' `esem.from.keys` and `efa.from.mods` run exploratory structural equation
#' models (ESEM) in lavaan where exploratory factor analysis (EFA) factors
#' predict confirmatory factor analysis (CFA) factors.
#'
#' @inheritParams sem.check
#' @param data
#' A dataframe or object coercible to a dataframe.
#' Data must include all observed variables in keys.
#' @param keys_e
#' A named list of keys. Names must be factor names, elements must be
#' vectors of items that should be targeted to load on the factor.
#' @param keys
#' A named list of items in uni-dimensional factors.
#' Names must be the names of the factors.
#' List element must be a vector of items that load on the factors.
#' For bi-factor models, these should be group factor names and items.
#' @param extra
#' A vector of strings of residuals to correlate in lavaan code (e.g.,
#' `"item1 ~~ item2"`).
#' Strings of code can be in any order.
#' Whenever a model includes all items in a string, the string will be appended
#' to the model code.
#' Currently the argument only supports allowing correlations between item
#' residuals.

# SAM does not currently work with efa and bifactor models.
# Keep this here in case it does at some stage.
# @param keys_b
# A named list of group factors in general factors.
# Names must be the names of the general factors.
# List element must be a vector of group factors, matching factors in `keys`.
# Defaults to `NULL` and should be `NULL` if only single factor models are
# included.

#' @param efa_fit `r lifecycle::badge("deprecated")`
#' In general, `keys_e` should be used instead of `efa_fit`.
#' A fitted lavaan object of an EFA model.
#' If both `keys_e` and `efa_fit` are specified, then `efa_fit` will be ignored.
#' Including only `efa_fit` indicates that EFA parameters should be fixed to
#' their measurement model values.
#' Including `keys_e` indicates that EFA parameters should be estimated with
#' `sam()`.
#' These methods should result in similar point estimates but using `keys_e`
#' will result in more appropriate standard errors and confidence intervals than
#' `efa_fit`.
#' @param cfa_fit
#' A named list of fitted lavaan objects of CFA models.
#' Can be `NULL` if `bif_fit` is not `NULL`.
#' @param bif_fit
#' A named list of fitted lavaan objects of bifactor models.
#' Can be `NULL` if `cfa_fit` is not `NULL`.
#' @param name
#' A string indicating a subdirectory where model outputs will be saved when
#' `save_out = TRUE` and checked against when `check = TRUE`.
#' Defaults to "esam" for `esem.from.keys` and "esem" for `esem.from.mods`.
#' Irrelevant if both `save_out = FALSE` and `check = FALSE`.
#' The name should be unique for each set of models, or outputs from calls with
#' the same name will be overwritten.

#' @return
#' Returns a list of length 4 (if `fit_save = FALSE`) or
#' 5 (if `fit_save = TRUE`).
#' The elements of the list are: a list of lavaan model output objects;
#' a list of parameter estimates from the models (standardized if `std = TRUE`);
#' if `fit_save = TRUE`, a matrix of fit measures for each model;
#' a list of regression beta parameters from each model;
#' and a data frame of R-squared values from each model.
#'
#' @details
#' `esem.from.keys()` and `esem.from.mods()` streamline running exploratory
#' structural equation models (ESEM) where EFA factors predict a series of
#' latent variables in separate models, similar to the primary analyses of
#' Bainbridge, Ludeke, and Smillie (2022).
#' The functions are designed to determine how well a broad instrument, such as
#' the BFI-2 (Soto & John, 2017) or the HEXACO-PI (Lee & Ashton, 2004) can
#' describe scales' variance.
#'
#' `esem.from.keys()` takes keys lists EFA, CFA, and bi-factor measurement
#' models as inputs. `esem.from.mods()` takes keys as inputs for the EFA
#' measurement model and fitted measurement models for the CFA and bi-factor
#' measurement models.
#'
#' To prevent interpretational confounding (Burt, 1976), both functions
#' primarily use Rosseel and Loh's (2022) "Structural-After-Measurement" (SAM)
#' method. However, the SAM method does not currently work for bi-factor models
#' when one of the bi-factor factors is an outcome.
#' As a result, bi-factor measurement model parameters are fixed in
#' `esem.from.mods()` with all other variables estimated within the
#' [lavaan::sam()] function.
#' This is not ideal because it biases standard errors, p-values, and confidence
#' intervals but it is currently the least worst solution without recreating
#' much of the back-end of [lavaan::sam()].
#' For the contexts where `esem.from.mods()` is likely to be used, it is good
#' enough.
#' This method has not been implemented for `esem.from.keys()`, so bi-factor
#' models are not available for the function.
#'
#' For legacy reasons, `efa_fit` is an optional argument in `esem.from.mods()`.
#' Including it results in EFA parameter values being fixed.
#' It is strongly recommended to leave `efa_fit = NULL`.
#'
#' Either function can be used whenever only single-factor models are included.
#' `esem.from.mods()` must be used for bi-factor models.
#'
#' The SAM method includes "local" and "global" versions (see the
#' Interpretational Confounding section).
#' Although Local SAM is preferable in most circumstances, as implemented in
#' lavaan it currently (as at version 0.7-4) incorrectly sets ESEM factor
#' covariances as equal, so it is not appropriate for ESEM models, including
#' those implemented by `esem.from.keys()` and `esem.from.mods()`.
#' Therefore, both functions use Global SAM.
#'
#' The functions rely on [sem.check()] for the back-end of running the models.
#' This enables saving inputs and outputs from model runs (with
#' `save_out = TRUE`) and checking to see if anything has changed from prior
#' runs before running again (with `check = TRUE`).
#' The functionality was included for a number of very slow models or a lot of
#' faster models, such that time spent rerunning them would be onerous.
#' For further details on how this works, see the [sem.check()] function
#' documentation.
#'
#' When using `esem.from.keys()` with `fit_save = TRUE`, lavaan will produce a
#' warning for every fit calculation (at version 0.7-4).
#' The warning notes that, "the behaviour of fit measures in this context has
#' not been studied, and they should be interpreted with caution."
#' As fit statistics are used to determine if a model approximates a complete
#' description of the data, this should not be an issue for `esem.from.keys()`
#' as the goal of the function is to assess the overlap between ESEM factors and
#' independent scales with the better measurement of latent variable models, not
#' to create a model that describes the data adequately.
#' Moreover, given interpretational confounding has been dealt with and all
#' structural paths are specified, fit is entirely determined by the measurement
#' models and unspecified correlations between item residuals, neither of which
#' can affect the structural parameters given interpretation confounding has
#' been addressed. Therefore, fit is entirely uninformative for the parameters
#' of interest.
#'
#' @section Interpretational Confounding:
#'
#' In Structural Equation Models (SEM), standard methods do not distinguish
#' between measurement and structural parameters.
#' As a result, measurement model parameters can change with the addition of
#' theoretically separate constructs in a structural model, and can change
#' differently for different sets of separate constructs.
#' This means that the theoretically separate constructs are changing the
#' interpretation of the latent variable, which Burt (1976) labelled
#' "interpretational confounding".
#'
#' There are various ways to deal with interpretational confounding.
#' The standard solution (other than ignoring it) is to create measurement
#' models with good fit first, then freely estimate the structural model with
#' checks to ensure adequate fit of the model and that measurement parameters do
#' not change substantially with different combinations of factors.
#' This is sometimes a good solution, but if, for example, the measurement model
#' was for a well-established scale and it requires changing, then it loses easy
#' comparison with past research.
#'
#' An alternative solution, proposed by Burt (1976), is to fix measurement model
#' parameters in the model estimating structural parameters.
#' This method means that unspecified complexity in or between measurement
#' models cannot affect other measurement models and that the interpretation of
#' measured constructs cannot change based on unrelated factors.
#' However, it is not a perfect solution---by fixing measurement parameters,
#' uncertainty in their estimation is neglected (Nagy et al., 2017), which
#' results in biased standard errors and fit statistics.
#'
#' A third option was proposed by Nagy and colleagues (2017), who introduced an
#' extension procedure such that item residuals are allowed to correlate with
#' external variables or factors.
#' To make the model identifiable, these relationships are constrained using
#' one of a number of methods.
#' One of those methods minimises the sums of squares of correlations between
#' each factor's items' residuals and each external factor, which preserves
#' measurement parameters without having to constrain them directly.
#' As a result, unbiased standard errors are preserved while simultaneously
#' eliminating interpretational confounding.
#' Unfortunately, estimating these models becomes increasingly slow with more
#' items and factors, and the method only works with correlations, not
#' regressions, so some method to run regressions using the correlations needs
#' to be implemented whenever more complicated structural models are required.
#' These methods will typically bias the estimates due to ignored uncertainty in
#' the correlation estimates, thereby undermining the primary benefit of the
#' method.
#'
#' A final solution to interpretation confounding was proposed by Rosseel and
#' Loh (2022) with their "Structural-After-Measurement" (SAM) approach.
#' This method essentially follows Burt's (1976) method but adjust the procedure
#' to overcome its issues.
#' They distinguish two SAM varieties--"local SAM" and "global SAM".
#' Local SAM uses the observed summary statistics of the parameters of the
#' measurement models to generate mean and covariance matrices to use in the
#' structural model, thereby preserving the structure of the measurement models
#' while also preserving the uncertainty.
#' Global SAM treats the measurement parameters as given, but corrects the
#' standard errors of the structural model to account for the uncertainty in
#' their measurement.
#'
#' @section Bi-factor Measurement Models:
#'
#' [lavaan::sam()]---the lavaan function that implements the SAM method--does
#' not currently work with bi-factor models when a bi-factor factor is an
#' outcome--as is the case here.
#' Bi-factor models require orthogonal relationships between the general and
#' group factors and when a factor is an outcome of a regression in a structural
#' model, it is not possible to include such a constraint because the
#' instructions normally used to do so instead constrain residual variance.
#' There currently no way to tell [lavaan::sam()] to change how the factor name
#' is interpreted between the measurement and structural steps.
#'
#' As a result, bi-factor measurement models are specified with fixed parameter
#' values per Burt's method, and the EFA parameters are estimated with the
#' [lavaan::sam()] function.
#' This means that standard errors and fit statistics are biased, but it is
#' preferable to using Burt's method in its entirety, so it is the least worst
#' option.
#'
#' Bi-factor models do come with a further complication. Because of the
#' orthogonal requirement between the general and group factors, it is not
#' possible to explicitly preserve the orthogonal relationship between the
#' general and group factors in the structural model.
#' However, given the parameters from the measurement model are fixed in the
#' structural model, the measurement model parameters cannot change to allow
#' factor correlations to change.
#' As a result, the parameter can be relaxed for the structural model, and
#' implied correlations between the group and general factors should remain very
#' close to zero.
#' Given that `esem.from.mods()` already uses the 2-stage procedure, this method
#' is employed when bi-factor models are used.
#'
#' @seealso
#' [sem.check()], [lavaan::sam()]
#'
#' @references
#' Bainbridge, T. F., Ludeke, S. G., & Smillie, L. D. (2022).
#' Evaluating the Big Five as an organizing framework for commonly used
#' psychological trait scales.
#' Journal of Personality and Social Psychology, 122(4), 749-777.
#' https://doi.org/10.1037/pspp0000395.
#'
#' Burt, R. S. (1976).
#' Interpretational confounding of unobserved variables in Structural Equation
#' Models.
#' Sociological Methods & Research, 5(1), 3-52.
#' https://doi.org/10.1177/004912417600500101.
#'
#' Lee, K. & Ashton, M. C. (2004).
#' Psychometric Properties of the HEXACO Personality Inventory.
#' Multivariate Behavioral Research, 39(2), 329-358.
#' https://doi.org/10.1207/s15327906mbr3902_8.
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
#' Soto, C. J. & John, O. P. (2017).
#' The next Big Five Inventory (BFI-2): Developing and assessing a hierarchical
#' model with 15 facets to enhance bandwidth, fidelity, and predictive power.
#' Journal of Personality and Social Psychology, 113(1), 117-143.
#' https://doi.org/10.1037/pspp0000096.
#'
#' @importFrom lavaan summary
#' @export
#'
#' @examples
#' # Create CFA keys
#' keys <- list(
#'   hope_a = paste0("hope_a_", 1:4),
#'   hope_p = paste0("hope_p_", 1:4)
#' )
#' # Create EFA keys
#' # Using only 3 factors and fewer items to save time for a simple example
#' # (This results in a less than ideal solution but it doesn't matter for an
#' # example)
#' keys_e <- list(
#'   bfi_e = c(
#'     paste0("bfi_e", c("1_1", "1_2", "2_1", "2_2", "3_1", "3_2"))
#'   ),
#'   bfi_a = c(
#'     paste0("bfi_a", c("1_1", "1_2", "2_1", "2_2", "3_1", "3_2"))
#'   ),
#'   bfi_c = c(
#'     paste0("bfi_c", c("1_1", "1_2", "2_1", "2_2", "3_1", "3_2"))
#'   )
#' )
#'
#' # Run 'esem.from.keys' models
#' esam_fit <- esem.from.keys(
#'   BFIGritHope, keys_e, keys,
#'   extra = c("hope_a_1 ~~ hope_a_2", "hope_p_1 ~~ hope_p_2")
#' )
#' # Examine results
#' summary(esam_fit$fit$hope_a)  # Standard lavaan summary
#' esam_fit$r2                   # R-squareds
#' esam_fit$b                    # Betas
#'
#' # Run 'esem.from.mods' models
#' # First, create fitted objects to use as inputs
#' cfa_fit <- cfa.from.keys(keys, BFIGritHope, fit_save = FALSE)
#' # Run models
#' esem_fit <- esem.from.mods(
#'   keys_e, cfa_fit$fit, data = BFIGritHope, fit_save = FALSE
#' )
#' # Examine results
#' summary(esem_fit$fit$hope_a)  # Standard lavaan summary
#' esem_fit$r2                   # R-squareds
#' esem_fit$b                    # Betas

esem.from.keys <- function(
    data, keys_e, keys, extra = NULL,
    fit_save = FALSE, fit_measures = "all", progress = TRUE,
    miss = "default", est = "default", conf_level = .95,
    name = "esam", check = FALSE, save_out = FALSE
) {
  if (sum(sapply(keys, function(x) length(x) != 1)) == 0) {
    if (sum(sapply(keys, function(x) !(x %in% names(data)))) == 0) {
      warning(
        paste0(
          "'keys' appears to be a vector of items rather than a keys list and ",
          "has been converted into a length 1 keys list with the name 'factor'."
        )
      )
      keys <- list(factor = keys)
    }
  }
  if (!is.list(keys)) stop("'keys' is not a list.")
  # Keys must be named
  if (any(names(keys_e) == "")) {
    stop("At least one element of 'keys_e' has an empty name.")
  }
  if (any(names(keys) == "")) {
    stop("At least one element of 'keys' has an empty name.")
  }

  ####### Modified from sem.path #######
  if (!is.null(extra)) {
    # Removal all fixed values and parameter names; remove punctuation
    extra_vars <- lapply(
      extra,
      function(y) {
        tmp <- stringr::str_split(
          gsub("((\\+|~~|~).*?(\\*))", " ", y), "\\+|~|=|\n| ", simplify = TRUE
        )
        tmp[tmp != ""]
      }
    )
    extra_vars1 <- unique(unlist(extra_vars))
    extra_vars2 <- extra_vars1[!extra_vars1 %in% unlist(c(keys, keys_e))]
    if (length(extra_vars2) > 0) {
      if (length(extra_vars2) > 1) {
        stop(
          paste0(
            "The following items were found in 'extra' but do not match ",
            "either a variable name in 'keys' or 'keys_e', or standard lavaan ",
            "code.\n\n     ",
            paste(extra_vars2, collapse = ", ")
          )
        )
      } else {
        stop(
          paste0(
            "'", extra_vars2, "' was found in 'extra' but does not match ",
            "either a variable name in 'keys' or 'keys_e', or standard lavaan ",
            "code."
          )
        )
      }
    }
  ####### Modified from sem.path #######

    mod_extra <- mapply(
      k = keys, kn = names(keys),
      FUN = function(k, kn) {
        tmp <- mapply(
          xv = extra_vars, x = extra,
          FUN = function(xv, x) {
            if (sum(!(xv %in% c(k, kn, unlist(keys_e), names(keys_e)))) == 0) {
              x
            } else ""
          }
        )
        paste0(tmp[tmp != ""], collapse = "\n")
      }
    )
  }

  ####### Modified from efa.from.keys #######
  target <- sapply(keys_e, function(y) ifelse(!unlist(keys_e) %in% y, 0, NA))
  mod_efa <- paste(
    paste0(
      paste0('efa("', name, '")*', names(keys_e), collapse = " + "),
      " =~\n",
      paste(unlist(keys_e), collapse = " + ")
    )
  )
  ####### Modified from efa.from.keys #######

  mods_cfa <- mapply(
    function(x, xn) paste(xn, "=~", paste(x, collapse = " + ")),
    x = keys, xn = names(keys), SIMPLIFY = FALSE
  )
  regr_cfa <- sapply(
    names(keys),
    function(x) paste(x, "~", paste0(names(keys_e), collapse = " + ")),
    simplify = FALSE
  )
  if (is.null(extra)) {
    mods <- mapply(
      function(x, y) paste0(x, "\n", mod_efa, "\n", y),
      x = mods_cfa, y = regr_cfa, SIMPLIFY = FALSE
    )
  } else {
    mods <- mapply(
      function(x, y, z) paste0(x, "\n", mod_efa, "\n", y, "\n", z),
      x = mods_cfa, y = regr_cfa, z = mod_extra, SIMPLIFY = FALSE
    )
  }
  mod_out <- sem.check(
    mods,
    data,
    name = name,
    keys_s = keys,
    keys_e = keys_e,
    progress = progress,
    std = TRUE,  # For r2 calcs.
    fit_save = fit_save,
    fit_measures = fit_measures,
    miss = miss,
    est = est,
    std.lv = TRUE,
    ordered = NULL,
    conf_level = conf_level,
    check = check,
    save_out = save_out,
    use_sam = TRUE,
    target = target
  )
  r2 <- do.call(
    rbind,
    mapply(
      function(x, xn) {
        tmp <- x[x$op == "~~" & x$lhs == xn & x$rhs == xn, ]
        c(
          R2 = 1 - tmp$est.std,
          se = tmp$se,
          ci.lower = 1 - tmp$ci.upper,
          ci.upper = 1 - tmp$ci.lower
        )
      },
      x = mod_out$par_std, xn = names(mod_out$par_std), SIMPLIFY = FALSE
    )
  )
  b <- lapply(
    mod_out$par_std,
    function(x, xn) {
      tmp <- x[x$op == "~", ]
      tmp[-(1:2)]
    }
  )
  if (fit_save) {
    return(
      list(
        fit = mod_out$fit,
        par_std = mod_out$par_std,
        fit_measures = mod_out$fit_measures,
        b = b,
        r2 = r2
      )
    )
  } else {
    return(
      list(
        fit = mod_out$fit,
        par_std = mod_out$par_std,
        b = b,
        r2 = r2
      )
    )
  }
}

#' @rdname esem.from.keys
#' @export

esem.from.mods <- function(
    data, keys_e = NULL, cfa_fit = NULL, bif_fit = NULL, extra = NULL,
    fit_save = FALSE, fit_measures = "all", progress = TRUE,
    miss = "default", est = "default", conf_level = .95,
    name = "esem", check = FALSE, save_out = FALSE, efa_fit = NULL
) {
  rlang::warn(
    paste(
      "'esem.from.mods()' uses the SAM method instead of Burt's method as of",
      "version 0.6.0.9018.",
      if (!is.null(bif_fit)) {
        paste(
          "\nFor bi-factor models, a 'Partial' SAM method is employed that",
          "fixes bi-factor model parameters to their measurement model values",
          "(as per Burt's method), but leaves EFA parameters to be estimated",
          "by lavaan's 'sam()' function."
        )
      },
      "\nSee '?esem.from.mods' for details."
    ),
    .frequency = "once",
    .frequency_id = "esem_SAM_adopted"
  )
  if (!is.null(efa_fit)) {
    lifecycle::deprecate_warn(
      when = "0.6.9018",
      what = "esem.from.keys(efa_fit)",
      details = paste(
        "'efa_fit' has been superseded by 'keys_e' and may be removed in the",
        "future.\nSee '?esem.from.mods' for details."
      )
    )
  }
  if (is.null(cfa_fit) & is.null(bif_fit)) {
    stop("At least one of 'cfa_fit' and 'bif_fit' must be specified.")
  }
  if (any(names(keys_e) == "")) {
    stop("At least one element of 'keys_e' has an empty name.")
  }
  if (!is.null(cfa_fit)) {
    # Single model instead of list.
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
  if (is.null(efa_fit) & is.null(keys_e)) {
    stop(
      paste(
        "Both 'keys_e' and 'efa_fit' are NULL. At least one must be specified."
      )
    )
  }
  if (!is.null(efa_fit) & is.null(keys_e)) {
    if (!inherits(efa_fit, "lavaan")) {
      stop("'efa_fit' is not an object of type lavaan.")
    }
  }
  if (!is.null(keys_e)) {
    # Keys must be named
    if (any(names(keys_e) == "")) {
      stop("At least one element of 'keys_e' has an empty name.")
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
              "models.",
              "Please either use 'bif_fit' and a model supported there,",
              "or separate the CFAs into separate measurement models.",
              "The offending factors are:\n",
              "    ",
              paste(x1, collapse = "\n    ")
            )
          )
        }
        return(x1)
      }
    )
    if (sum(sapply(cfa_par, function(x) sum(x$op == "|") > 0)) > 0) {
      warning(
        paste(
          "At least one element of 'cfa_fit' is a model with ordinal",
          "variables, which are not currently supported in",
          "'esem.from.mods()'. The model treated all variables as continuous."
        )
      )
    }
    if (!is.null(names(cfa_fit))) {
      if (sum(names(cfa_fit) != cfa_names) > 0) {
        warning(
          paste(
            "The names of 'cfa_fit' do not match the general factor names.",
            "Names of returned objects are based on factor names",
            "so they will not match the names of 'cfa_fit'."
          )
        )
      }
    }
    names(cfa_fit) <- names(cfa_par) <- names(cfa_keys) <- cfa_names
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
      if (sum(names(bif_fit) != bif_names) > 0) {
        warning(
          paste(
            "The names of 'bif_fit' do not match the general factor names.",
            "Names of returned objects are based on factor names",
            "so they will not match the names of 'bif_fit'."
          )
        )
      }
    }
    names(bif_fit) <- names(bif_keys) <- names(bif_par) <- bif_names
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
    bif_keys <- NULL
  }
  if (!is.null(cfa_fit) & !is.null(bif_fit)) {
    if (sum(names(cfa_keys) %in% names(bif_keys)) > 0) {
      stop(
        paste(
          "The following models in 'cfa_fit' have identically named",
          "factor(s) in 'bif_fit':\n    ",
          paste(
            names(cfa_fit)[names(cfa_fit) %in% names(bif_fit)], collapse = "\n"
          ),
          "\n\n  Please ensure that CFA factors and bifactor general factors",
          "have unique names."
        )
      )
    }
  }

  ####### Modified from sem.path #######
  if (!is.null(extra)) {
    # Removal all fixed values and parameter names; remove punctuation
    extra_vars <- lapply(
      extra,
      function(y) {
        tmp <- stringr::str_split(
          gsub("((\\+|~~|~).*?(\\*))", " ", y), "\\+|~|=|\n| ", simplify = TRUE
        )
        tmp[tmp != ""]
      }
    )
    extra_vars1 <- unique(unlist(extra_vars))
    extra_vars2 <-
      extra_vars1[!extra_vars1 %in% unlist(c(cfa_keys, bif_keys, keys_e))]
    if (length(extra_vars2) > 0) {
      if (length(extra_vars2) > 1) {
        stop(
          paste0(
            "The following items were found in 'extra' but do not match ",
            "either a variable name in 'cfa_fit', 'bif_fit', or 'keys_e', or ",
            "standard lavaan code.\n\n     ",
            paste(extra_vars2, collapse = ", ")
          )
        )
      } else {
        stop(
          paste0(
            "'", extra_vars2, "' was found in 'extra' but does not match ",
            "either a variable name in 'cfa_fit', 'bif_fit', or 'keys_e', or ",
            "standard lavaan code."
          )
        )
      }
    }
    ####### Modified from sem.path #######

    mod_extra <- mapply(
      k = c(cfa_keys, bif_keys), kn = names(c(cfa_keys, bif_keys)),
      FUN = function(k, kn) {
        tmp <- mapply(
          xv = extra_vars, x = extra,
          FUN = function(xv, x) {
            if (sum(!(xv %in% c(k, kn, unlist(keys_e), names(keys_e)))) == 0) {
              x
            } else ""
          }
        )
        paste0(tmp[tmp != ""], collapse = "\n")
      }
    )
  }
  if (is.null(keys_e) & !is.null(efa_fit)) {
    efa_par <- parameterEstimates(efa_fit)
    if (sum(efa_par$op == "|") > 0) {
      warning(
        paste(
          "At least one element of 'efa_fit' is a model with ordinal",
          "variables, which are not currently supported in",
          "'esem.from.mods()'. The model treated all variables as continuous."
        )
      )
    }
    efa_par1 <-
      efa_par[efa_par$op %in% c("=~", "~~"), c("lhs", "op", "rhs", "est")]
    efa_mod <- paste(
      efa_par1$lhs, efa_par1$op, efa_par1$est, "*", efa_par1$rhs, collapse = "\n"
    )
    efa_facs <- unique(efa_par$lhs[efa_par$op == "=~"])
    efa_items <- unique(efa_par$rhs[efa_par$op == "=~"])
    efa_keys0 <- as.data.frame(
      t(
        sapply(
          efa_items,
          function(x) {
            tmp <- efa_par[efa_par$op == "=~" & efa_par$rhs == x, ]
            unlist(tmp[abs(tmp$est) == max(abs(tmp$est)), c("lhs", "rhs")])
          }
        )
      )
    )
    efa_keys <- sapply(
      efa_facs, function(x) efa_keys0$rhs[efa_keys0$lhs == x], simplify = FALSE
    )
    efa_n <- names(efa_keys)
    target <- NULL
  } else {

    ####### Modified from efa.from.keys #######
    target <- sapply(keys_e, function(y) ifelse(!unlist(keys_e) %in% y, 0, NA))
    efa_mod <- paste(
      paste0(
        paste0('efa("', name, '")*', names(keys_e), collapse = " + "),
        " =~\n",
        paste(unlist(keys_e), collapse = " + ")
      )
    )
    ####### Modified from efa.from.keys #######

    efa_n <- names(keys_e)
    efa_keys <- keys_e
  }
  if (!is.null(cfa_fit)) {
    mods_cfa <- sapply(
      names(cfa_keys),
      function(x) {
        x0 <- cfa_par[[x]]
        x1 <- x0[x0$op %in% c("=~", "~~"), c("lhs", "op", "rhs", "est")]
        x2 <- x1[!(x == x1$lhs & x == x1$rhs), ]
        x3 <- paste0(paste(x2$lhs, x2$op, x2$rhs, collapse = "\n"))
        paste0(
          c(efa_mod, x3, paste(x, "~", paste0(efa_n, collapse = " + "))),
          collapse = "\n"
        )
      },
      simplify = FALSE
    )
  }
  if (!is.null(bif_fit)) {
    mods_bif <- sapply(
      names(bif_keys),
      function(x) {
        x0 <- bif_par[[x]]
        x1 <- x0[x0$op %in% c("=~", "~~"), c("lhs", "op", "rhs", "est")]
        x2 <- x1[!(x == x1$lhs & x1$op == "~~"), ]
        x3 <- paste0(paste(x2$lhs, x2$op, x2$est, "*", x2$rhs, collapse = "\n"))
        groupf <- unique(x0$lhs[x0$op == "=~" & !(x0$lhs %in% x)])
        paste0(
          c(
            efa_mod, x3,
            # Regression
            paste(x, "~", paste0(names(efa_keys), collapse = " + ")),
            # Correlations with group factors
            paste(
              paste(groupf, collapse = " + "),
              "~~",
              paste0(names(efa_keys), collapse = " + "),
              "+",
              x
            )
          ),
          collapse = "\n"
        )
      },
      simplify = FALSE
    )
  }
  if (!is.null(bif_fit) & !is.null(cfa_fit)) {
    mods0 <- c(mods_cfa, mods_bif)
    keys_s <- c(cfa_keys, bif_keys)
  } else if (!is.null(cfa_fit)) {
    mods0 <- mods_cfa
    keys_s <- cfa_keys
  } else {
    mods0 <- mods_bif
    keys_s <- bif_keys
  }
  if (is.null(extra)) {
    mods <- mods0
  } else {
    mods <- mapply(
      function(x, y) ifelse(y == "", x, paste0(c(x, y), collapse = "\n")),
      x = mods0, y = mod_extra, SIMPLIFY = FALSE
    )
  }
  mod_out <- sem.check(
    mods,
    data,
    name = name,
    keys_s = keys_s,
    keys_e = efa_keys,
    progress = progress,
    std = TRUE,  # For r2 calcs.
    fit_save = fit_save,
    fit_measures = fit_measures,
    miss = miss,
    est = est,
    std.lv = FALSE,  # Params are set from measurement models.
    ordered = NULL,
    conf_level = conf_level,
    check = check,
    save_out = save_out,
    target = target,
    use_sam = ifelse(!is.null(keys_e), TRUE, FALSE)
  )
  r2 <- do.call(
    rbind,
    mapply(
      function(x, xn) {
        tmp <- x[x$op == "~~" & x$lhs == xn & x$rhs == xn, ]
        c(
          R2 = 1 - tmp$est.std,
          se = tmp$se,
          ci.lower = 1 - tmp$ci.upper,
          ci.upper = 1 - tmp$ci.lower
        )
      },
      x = mod_out$par_std, xn = names(mod_out$par_std), SIMPLIFY = FALSE
    )
  )
  b <- lapply(
    mod_out$par_std,
    function(x, xn) {
      tmp <- x[x$op == "~", ]
      tmp[-(1:2)]
    }
  )
  if (fit_save) {
    return(
      list(
        fit = mod_out$fit,
        par_std = mod_out$par_std,
        fit_measures = mod_out$fit_measures,
        b = b,
        r2 = r2
      )
    )
  } else {
    return(
      list(
        fit = mod_out$fit,
        par_std = mod_out$par_std,
        b = b,
        r2 = r2
      )
    )
  }
}
