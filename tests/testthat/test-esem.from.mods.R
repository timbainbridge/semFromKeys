test_that(
  "Test normal behaviour: EFA, CFA only, and extra",
  {
    esem_fit <- esem.from.mods(
      BFIGritHope, keys_e, cfa_fit, fit_save = FALSE,
      extra = c("hope_a_1 ~~ hope_a_2", "grit_c_1 ~~ bfi_c2_1")
    )
    expect_equal(length(esem_fit), 4)
    expect_equal(length(esem_fit$fit), length(keys))
    expect_equal(length(esem_fit$par), length(keys))
    expect_equal(
      sum(sapply(esem_fit$fit, function(x) !inherits(x, "lavaan"))), 0
    )
    expect_equal(length(esem_fit$b), length(keys))
    expect_equal(nrow(esem_fit$r2), length(keys))
    par <- esem_fit$par_std$grit_c
    expect_equal(nrow(par[par$lhs == "bfi_c2_1" & par$rhs == "grit_c_1", ]), 1)
    par1 <- esem_fit$par_std$hope_a
    expect_equal(
      nrow(par1[par1$lhs == "hope_a_1" & par1$rhs == "hope_a_2", ]), 1
    )
  }
)
test_that(
  "Test normal behaviour: EFA and bifactor only",
  {
    esem_fit <- esem.from.mods(
      keys_e, bif_fit = bif_fit, data = BFIGritHope, fit_save = FALSE
    )
    expect_equal(length(esem_fit), 4)
    expect_equal(length(esem_fit$fit), length(keys_g))
    expect_equal(length(esem_fit$par), length(keys_g))
    expect_equal(
      sum(sapply(esem_fit$fit, function(x) !inherits(x, "lavaan"))), 0
    )
    expect_equal(length(esem_fit$b), length(keys_g))
    expect_equal(nrow(esem_fit$r2), length(keys_g))
  }
)
test_that(
  "Test normal behaviour: EFA and both CFA and bifactor with fit_save = TRUE",
  {
    esem_fit <- esem.from.mods(
      BFIGritHope, keys_e, cfa_fit = cfa_fit, bif_fit = bif_fit,
      fit_save = TRUE
    )
    expect_equal(length(esem_fit), 5)
    expect_equal(length(esem_fit$fit), length(keys_g) + length(keys))
    expect_equal(length(esem_fit$par), length(keys_g) + length(keys))
    expect_equal(
      sum(sapply(esem_fit$fit, function(x) !inherits(x, "lavaan"))), 0
    )
    expect_equal(nrow(esem_fit$fit_measures), length(keys_g) + length(keys))
    expect_equal(length(esem_fit$b), length(keys_g) + length(keys))
    expect_equal(nrow(esem_fit$r2), length(keys_g) + length(keys))
  }
)
test_that(
  "Test normal behaviour: EFA and CFA only with efa_fit",
  {
    esem_fit <- esem.from.mods(
      BFIGritHope, cfa_fit = cfa_fit, efa_fit = efa_fit, fit_save = FALSE
    )
    expect_equal(length(esem_fit), 4)
    expect_equal(length(esem_fit$fit), length(keys))
    expect_equal(length(esem_fit$par), length(keys))
    expect_equal(
      sum(sapply(esem_fit$fit, function(x) !inherits(x, "lavaan"))), 0
    )
    expect_equal(length(esem_fit$b), length(keys))
    expect_equal(nrow(esem_fit$r2), length(keys))
  }
)
test_that(
  "Test normal behaviour: EFA and bifactor only with efa_fit",
  {
    esem_fit <- esem.from.mods(
      BFIGritHope, bif_fit = bif_fit, efa_fit = efa_fit, fit_save = FALSE
    )
    expect_equal(length(esem_fit), 4)
    expect_equal(length(esem_fit$fit), length(keys_g))
    expect_equal(length(esem_fit$par), length(keys_g))
    expect_equal(
      sum(sapply(esem_fit$fit, function(x) !inherits(x, "lavaan"))), 0
    )
    expect_equal(length(esem_fit$b), length(keys_g))
    expect_equal(nrow(esem_fit$r2), length(keys_g))
  }
)
test_that(
  "Test normal behaviour: EFA and both CFA and bifactor with efa_fit",
  {
    esem_fit <- esem.from.mods(
      BFIGritHope, efa_fit = efa_fit, cfa_fit = cfa_fit, bif_fit = bif_fit,
      fit_save = FALSE
    )
    expect_equal(length(esem_fit), 4)
    expect_equal(length(esem_fit$fit), length(keys_g) + length(keys))
    expect_equal(length(esem_fit$par), length(keys_g) + length(keys))
    expect_equal(
      sum(sapply(esem_fit$fit, function(x) !inherits(x, "lavaan"))), 0
    )
    expect_equal(length(esem_fit$b), length(keys_g) + length(keys))
    expect_equal(nrow(esem_fit$r2), length(keys_g) + length(keys))
  }
)
test_that(
  "Neither cfa_fit nor bif_fit set",
  {
    expect_error(
      esem.from.mods(BFIGritHope, keys_e),
      "one of 'cfa_fit' and 'bif_fit' must be specified"
    )
  }
)
test_that(
  "Non-lavaan object inputs",
  {
    expect_error(
      esem.from.mods(BFIGritHope, keys_e, cfa_fit = list(a = 1:2, b = 3:4)),
      "'cfa_fit' are not objects of type lavaan"
    )
    expect_error(
      esem.from.mods(BFIGritHope, keys_e, bif_fit = list(a = 1:2, b = 3:4)),
      "'bif_fit' are not objects of type lavaan"
    )
    expect_error(
      esem.from.mods(
        BFIGritHope, efa_fit = list(a = 1:2, b = 3:4), cfa_fit = cfa_fit
      ),
      "'efa_fit' is not an object of type lavaan"
    )
  }
)
test_that(
  "efa_fit and keys_e are NULL",
  {
    expect_error(
      esem.from.mods(BFIGritHope, cfa_fit = cfa_fit),
      "Both 'keys_e' and 'efa_fit' are NULL"
    )
  }
)
test_that(
  "Multi-factor CFA",
  {
    cfa2_mod <- paste0(
      mapply(
        x = keys[1:2], y = names(keys[1:2]),
        FUN = function(x, y) paste(y, "=~", paste(x, collapse = " + "))
      ),
      collapse = "\n"
    )
    cfa2_fit <- list(grit = lavaan::cfa(cfa2_mod, BFIGritHope))
    expect_error(
      esem.from.mods(BFIGritHope, efa_fit, cfa2_fit),
      "CFA containing more than one latent variable has been found"
    )
  }
)
test_that(
  "Factors with the same names",
  {
    expect_error(
      esem.from.mods(BFIGritHope, keys_e, cfa_fit[c(1, 1:4)]),
      "two different models in 'cfa_fit' have factors with the same name"
    )
    expect_error(
      esem.from.mods(BFIGritHope, keys_e, bif_fit = bif_fit[c(1, 1:2)]),
      "different models in 'bif_fit' have general factors with the same name"
    )
  }
)
test_that(
  "CFA factor with the same name as a bifactor general factor",
  {
    keys2 <- keys
    names(keys2)[1] <- "grit"
    cfa_fit2 <- cfa.from.keys(keys2, BFIGritHope, fit_save = FALSE)$fit
    expect_error(
      esem.from.mods(BFIGritHope, keys_e, cfa_fit2, bif_fit),
      "models in 'cfa_fit' have identically named factor"
    )
  }
)
test_that(
  "Names do not match",
  {
    fit_c <- cfa_fit[1]
    names(fit_c)[1] <- "Hello"
    fit_b <- bif_fit[1]
    names(fit_b)[1] <- "Hello"
    expect_warning(
      esem.from.mods(BFIGritHope, keys_e, fit_c, fit_save = FALSE),
      "The names of 'cfa_fit' do not match the general factor names"
    )
    expect_warning(
      esem.from.mods(BFIGritHope, keys_e, bif_fit = fit_b, fit_save = FALSE),
      "The names of 'bif_fit' do not match the general factor names"
    )
  }
)
# Item in a group factor but not in the general factor should be sorted during
# bifactor creation, not here.
test_that(
  "No error from items in group factor not in general factor",
  {
    keys_g2 <- keys_g
    keys_g2$grit <- keys_g2$grit[-1]
    bif_fit2 <- suppressWarnings(  # In preamble, not important for the test.
      bifactor.from.keys(
        keys_g2, keys_b, keys, BFIGritHope, fit_save = FALSE
      )$fit
    )
    expect_no_error(esem.from.mods(BFIGritHope, keys_e, bif_fit = bif_fit2))
  }
)
test_that(
  "Test 'save_out = TRUE' file creation and 'check = TRUE' correctly loading",
  {
    cache_dir <- cache.setup("tests/testthat", interactive = FALSE)
    name <- "esem"
    check_fit <- esem.from.mods(
      BFIGritHope, keys_e, cfa_fit, check = TRUE, save_out = TRUE,
      fit_save = TRUE, name = name
    )
    expect_all_true(
      c(
        file.exists(file.path(cache_dir, name, paste0(name, "_fit.rds"))),
        file.exists(file.path(cache_dir, name, paste0(name, "_par.rds"))),
        file.exists(file.path(cache_dir, name, paste0(name, "_fit_m.rds"))),
        file.exists(file.path(cache_dir, name, paste0(name, "_mod.rds"))),
        file.exists(file.path(cache_dir, name, paste0(name, "_hash.rds")))
      )
    )
    check_fit2 <- expect_no_message(
      esem.from.mods(
        BFIGritHope, keys_e, cfa_fit, check = TRUE, save_out = TRUE,
        fit_save = TRUE, name = name
      ),
      message = "\\d / \\d"
    )
    expect_identical(check_fit, check_fit2)
  }
)
test_that(
  "'ordered' used in input models",
  {
    cfa_fit_ord <- cfa.from.keys(
      keys[1:2], BFIGritHope, fit_save = FALSE, ordered = names(BFIGritHope)
    )$fit
    bif_fit_ord <- bifactor.from.keys(
      keys_g, keys_b, keys, BFIGritHope, fit_save = FALSE,
      ordered = names(BFIGritHope)
    )$fit
    efa_fit_ord <- efa.from.keys(
      keys_e, BFIGritHope, fit_save = FALSE, ordered = names(BFIGritHope)
    )$fit
    expect_warning(
      esem.from.mods(BFIGritHope, keys_e, cfa_fit_ord),
      "one element of 'cfa_fit' is a model with ordinal variables"
    )
    expect_warning(
      esem.from.mods(BFIGritHope, keys_e, bif_fit = bif_fit_ord),
      "one element of 'bif_fit' is a model with ordinal variables"
    )
    expect_warning(
      esem.from.mods(BFIGritHope, efa_fit = efa_fit_ord, cfa_fit = cfa_fit),
      "one element of 'efa_fit' is a model with ordinal variables"
    )
  }
)
test_that(
  "Correlated residuals in CFA input",
  {
    cfa_fit <- cfa.from.keys(
      keys[3:4], BFIGritHope, extra = "hope_a_1 ~~ hope_a_2"
    )
    esem_fit <- esem.from.mods(BFIGritHope, keys_e, cfa_fit$fit)
    pars <- esem_fit$par_std$hope_a
    expect_equal(
      nrow(
        pars[pars$lhs == "hope_a_1" &
               pars$op == "~~" &
               pars$rhs == "hope_a_2", ]
      ),
      1
    )
  }
)
test_that(
  "Items in extra not in models",
  {
    expect_error(
      esem.from.mods(
        BFIGritHope, keys_e, cfa_fit, fit_save = FALSE,
        extra = c("Hello ~~ hope_a_2", "grit_c_1 ~~ bfi_c2_1")
      ),
      "was found in 'extra' but does not match either a variable name"
    )
    expect_error(
      esem.from.mods(
        BFIGritHope, keys_e, cfa_fit, fit_save = FALSE,
        extra = c("Hello ~~ hope_a_2", "World ~~ bfi_c2_1")
      ),
      "were found in 'extra' but do not match either a variable name"
    )
  }
)
