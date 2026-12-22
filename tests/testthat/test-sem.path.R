test_that(
  "'sem.path' works with correlation between x var and y residual",
  {
    path <- "grit_p ~ grit_c + hope_p + bfi_c1_1\nhope_p ~ hope_a"
    extra <- "grit_c ~~ hope_p"
    sem_fit <-
      sem.path(path, BFIGritHope, cfa_fit, extra = extra, fit_save = TRUE)
    expect_equal(length(sem_fit), 6)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 4)
    expect_equal(nrow(sem_fit$r2), 2)
    expect_equal(nrow(sem_fit$cors), 4)
  }
)
test_that(
  "'sem.path' works with a fixed 0 correlation between x vars",
  {
    path <- "grit_p ~ grit_c + hope_p + bfi_c1_1\nhope_p ~ hope_a"
    extra <- "grit_c ~~ 0 * hope_a"
    sem_fit <-
      sem.path(path, BFIGritHope, cfa_fit, extra = extra, fit_save = FALSE)
    expect_equal(length(sem_fit), 5)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 4)
    expect_equal(nrow(sem_fit$r2), 2)
    expect_equal(nrow(sem_fit$cors), 3)
    expect_equal(sem_fit$cors$est.std[sem_fit$cors$rhs == "hope_a"], 0)
  }
)
test_that(
  "'sem.path' works with fixed non-zero path",
  {
    path <- "
      grit_p ~ .5 * grit_c + .5 * hope_p + bfi_c1_1
      hope_p ~ hope_a
    "
    sem_fit <- sem.path(path, BFIGritHope, cfa_fit, fit_save = FALSE)
    expect_equal(length(sem_fit), 5)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 4)
    expect_equal(nrow(sem_fit$r2), 2)
    expect_equal(nrow(sem_fit$cors), 3)
    par <- parameterEstimates(sem_fit$fit)
    expect_all_equal(
      c(
        par$est[par$lhs == "grit_p" & par$rhs == "grit_c"],
        par$est[par$lhs == "grit_p" & par$rhs == "hope_p"]
      ),
      .5
    )
  }
)
test_that(
  "'sem.path' works with constraints",
  {
    path <- "grit_p ~ equ * grit_c + hope_p + bfi_c1_1\nhope_p ~ hope_a"
    extra <- c("grit_c ~~ ineq * hope_a", "ineq < .5\nequ == .2")
    sem_fit <-
      sem.path(path, BFIGritHope, cfa_fit, extra = extra, fit_save = FALSE)
    expect_equal(length(sem_fit), 5)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 4)
    expect_equal(nrow(sem_fit$r2), 2)
    expect_equal(nrow(sem_fit$cors), 3)
    expect_lt(sem_fit$cors$est.std[sem_fit$cors$rhs == "hope_a"], .5)
    para <- parameterEstimates(sem_fit$fit, remove_step1 = FALSE)
    expect_equal(
      round(para$est[para$lhs == "grit_p" & para$rhs == "grit_c"], 5), .2
    )
  }
)
test_that(
  "'sem.path' with a specified estimator",  # Few work
  {
    path <- "grit_p ~ grit_c + hope_p\nhope_p ~ hope_a"
    sem_fit <-
      sem.path(path, BFIGritHope, cfa_fit, est = "ULS", miss = "listwise")
    expect_equal(length(sem_fit), 6)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 3)
    expect_equal(nrow(sem_fit$r2), 2)
    expect_equal(nrow(sem_fit$cors), 1)
  }
)
test_that(
  "'sem.path' works with bif_fit, specified as single object",
  {
    path <- "grit ~ hope_p + bfi_c1_1\nhope_p ~ hope_a"
    extra <- "grit ~~ hope_a"
    sem_fit <- sem.path(
      path, BFIGritHope, cfa_fit[3:4], bif_fit[["grit"]], extra = extra,
      fit_save = TRUE
    )
    expect_equal(length(sem_fit), 6)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 3)
    expect_equal(nrow(sem_fit$r2), 2)
    expect_equal(nrow(sem_fit$cors), 9)
    # SE for standardised par ! necessarily = 0
    par <- parameterEstimates(sem_fit$fit, remove_step1 = FALSE)
    expect_equal(par$est[par$lhs == "grit_c" & par$rhs == "grit_p"], 0)
    expect_all_equal(par$se[grepl("grit", par$lhs) & par$op == "=~"], 0)
    path <- "hope_p ~ grit + bfi_c1_1 + hope_a"
    sem_fit <- sem.path(path, BFIGritHope, cfa_fit[3:4], bif_fit["grit"])
    par <- parameterEstimates(sem_fit$fit, remove_step1 = FALSE)
    expect_all_false(par$se[grepl("grit", par$lhs) & par$op == "=~"] == 0)
  }
)
test_that(
  "'sem.path' works with bif_fit where a group factor is involved",
  {
    path <- "grit_p ~ hope_p + bfi_c1_1"
    extra <- "grit_p ~~ hope_a"
    expect_error(
      sem.path(
        path, BFIGritHope, cfa_fit[["hope_a"]], bif_fit = bif_fit,
        extra = extra, fit_save = TRUE
      ),
      "items in the following CFA models are in a bi-factor model"
    )
    expect_warning(
      sem.path(
        path, BFIGritHope, bif_fit = bif_fit, fit_save = TRUE
      ),
      "A bi-factor group factor is included as a path variable."
    )
    sem_fit <- suppressWarnings(
      sem.path(path, BFIGritHope, bif_fit = bif_fit, fit_save = TRUE
      )
    )
    expect_equal(length(sem_fit), 6)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 2)
    expect_equal(nrow(sem_fit$r2), 1)
    expect_equal(nrow(sem_fit$cors), 12)
  }
)
test_that(
  "Variable in 'path' not in data or a latent variable",
  {
    path <- "grit_p ~ grit_c + hope_p + bfi_n1_10 + bfi_c1_1\nhope_p ~ hope_a"
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit), "'bfi_n1_10' is in 'path'"
    )
    path <- "grit_p1 ~ grit_c + hope_p + bfi_n10_1 + bfi_c1_1\nhope_p ~ hope_a"
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit), "'grit_p1' is in 'path'"
    )
    path <- "grit_p ~ grit_c1 + hope_p + bfi_n10_1 + bfi_c1_1\nhope_p ~ hope_a"
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit), "'grit_c1' is in 'path'"
    )
  }
)
test_that(
  "'extra' variable not a factor nor in data",
  {
    path <- "grit_p ~ grit_c + hope_p + bfi_n1_1 + bfi_c1_1\nhope_p ~ hope_a"
    extra <- "grit_p1 ~~ hope_a"
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit, extra = extra),
      "'grit_p1' is in 'extra'"
    )
  }
)
test_that(
  "Structural item also a measurement indicator",
  {
    path <- "grit_p ~ grit_c + hope_p + hope_a_1 + bfi_c1_1\nhope_p ~ hope_a"
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit),
      "'hope_a_1' is a structural variable"
    )
  }
)
test_that(
  "'sem.path' with no correlations",
  {
    path <- "grit_p ~ hope_p\nhope_p ~ hope_a"
    sem_fit <- sem.path(path, BFIGritHope, cfa_fit[2:4])
    expect_equal(length(sem_fit), 5)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 2)
    expect_equal(nrow(sem_fit$r2), 2)
    expect_true(!"cors" %in% names(sem_fit))
  }
)
test_that(
  "'sem.path' with no correlations",
  {
    path <- "grit_p ~ hope_p\nhope_p ~ hope_a"
    sem_fit <- sem.path(path, BFIGritHope, cfa_fit[2:4], fit_save = FALSE)
    expect_equal(length(sem_fit), 4)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 2)
    expect_equal(nrow(sem_fit$r2), 2)
    expect_true(!"cors" %in% names(sem_fit))
  }
)
test_that(
  "Multi-line extra with correlated item-residuals",
  {
    path <- "grit_p ~ grit_c + hope_p\nhope_p ~ hope_a"
    extra <- "grit_c ~~ hope_a\ngrit_c_1 ~~ grit_p_1"
    expect_warning(
      sem.path(path, BFIGritHope, cfa_fit, extra = extra),
      "Items from different keys were included in the same equation in 'extra'"
    )
    sem_fit <- suppressWarnings(
      sem.path(path, BFIGritHope, cfa_fit, extra = extra)
    )
    expect_equal(length(sem_fit), 6)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 3)
    expect_equal(nrow(sem_fit$r2), 2)
    expect_equal(nrow(sem_fit$cors), 2)
  }
)
test_that(
  "Not objects of type 'lavaan'",
  {
    path <- "grit_p ~ grit_c + hope_p\nhope_p ~ hope_a"
    fit_c <- cfa_fit
    fit_c[2] <- "Hello"
    fit_b <- bif_fit["hope"]
    fit_b[1] <- "HelloWorld"
    expect_error(
      sem.path(path, BFIGritHope, fit_c), "not objects of type lavaan"
    )
    path <- "grit_p ~ grit_c + hope_p\nhope_p ~ hope_a"
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit, fit_b), "not objects of type lavaan"
    )
  }
)
test_that(
  "Same name CFAs",
  {
    path <- "grit_p ~ grit_c + hope_p\nhope_p ~ hope_a"
    fit <- cfa_fit
    fit[2] <- cfa_fit[1]
    expect_error(
      suppressWarnings(sem.path(path, BFIGritHope, fit)),
      "two different models in 'cfa_fit' have factors with the same name."
    )
  }
)
test_that(
  "Model with more than 1 factor",
  {
    path <- "grit_p ~ grit_c + hope_p\nhope_p ~ hope_a"
    expect_error(
      sem.path(path, BFIGritHope, bif_fit),
      "A CFA containing more than one latent variable has been found"
    )
  }
)
test_that(
  "Non-list single CFA as cfa_fit input",
  {
    path <- "grit_p ~ grit_c_1 + hope_p_1\nhope_p_1 ~ hope_a_1"
    sem_fit <- sem.path(path, BFIGritHope, cfa_fit[[2]], fit_save = FALSE)
    expect_equal(length(sem_fit), 5)
    expect_true(inherits(sem_fit$fit, "lavaan"))
    expect_true(inherits(sem_fit$par_std, "lavaan.data.frame"))
    expect_equal(nrow(sem_fit$b), 3)
    expect_equal(nrow(sem_fit$r2), 2)
    expect_equal(nrow(sem_fit$cors), 1)
  }
)
test_that(
  "'ordered' used in input models",
  {
    cfa_fit_ord <- cfa.from.keys(
      keys, BFIGritHope, fit_save = FALSE, ordered = names(BFIGritHope)
    )$fit
    bif_fit_ord <- bifactor.from.keys(
      keys_g, keys_b, keys, BFIGritHope, fit_save = FALSE,
      ordered = names(BFIGritHope)
    )$fit
    path <- "grit_p ~ grit_c + hope_p\nhope_p ~ hope_a"
    path2 <- "grit ~ hope"
    expect_warning(
      sem.path(path, BFIGritHope, cfa_fit_ord),
      "one element of 'cfa_fit' is a model with ordinal variables"
    )
    expect_warning(
      sem.path(path2, BFIGritHope, bif_fit = bif_fit_ord),
      "one element of 'bif_fit' is a model with ordinal variables"
    )
  }
)
test_that(
  "Bi-factor names",
  {
    b_fit <- bif_fit
    names(b_fit)[1] <- "Hello"
    path <- "grit ~ hope"
    expect_warning(
      sem.path(path, BFIGritHope, bif_fit = b_fit),
      "one of the names of 'bif_fit' does not match its general factor name"
    )
    b_fit <- bif_fit
    b_fit[2] <- bif_fit[1]
    names(b_fit)[2] <- "hope"
    expect_error(
      suppressWarnings(sem.path(path, BFIGritHope, bif_fit = b_fit)),
      "two.*models in 'bif_fit' have general factors with the same name"
    )
  }
)
test_that(
  "Unnecessary measurement models included",
  {
    path <- "grit ~ hope_p"
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit, bif_fit, fit_save = FALSE),
      "models in 'cfa_fit' have identically named factor\\(s\\) in 'bif_fit'"
    )
    expect_warning(
      sem.path(
        path, BFIGritHope, cfa_fit[3:4], bif_fit["grit"], fit_save = FALSE
      ),
      "'hope_a' in 'cfa_fit' is not included in 'path' or 'extra'"
    )
    path <- "grit_p ~ hope_p"
    expect_warning(
      sem.path(
        path, BFIGritHope, cfa_fit, fit_save = FALSE
      ),
      " in 'cfa_fit' are not included in 'path' or 'extra'"
    )
    path <- "grit ~ bfi_c2_2"
    expect_warning(
      sem.path(path, BFIGritHope, bif_fit = bif_fit, fit_save = FALSE),
      " in 'bif_fit' are included in 'path' or 'extra'"
    )
  }
)
test_that(
  "'item_rel' outside range",
  {
    path <- "grit_p ~ grit_c + hope_p + bfi_c2_1 + bfi_c2_2\nhope_p ~ hope_a"
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit, item_rel = 1.01),
      "'item_rel' must be greater than 0 and no more than 1."
    )
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit, item_rel = 0),
      "'item_rel' must be greater than 0 and no more than 1."
    )
    expect_error(
      sem.path(
        path, BFIGritHope, cfa_fit, item_rel = c(bfi_c2_1 = 0, bfi_c2_2 = 1.01)
      ),
      "All elements of 'item_rel' must be greater than 0 and no more than 1."
    )
    expect_error(
      sem.path(
        path, BFIGritHope, cfa_fit,
        item_rel = c(bfi_c2_1 = .7, bfi_c2_2 = .6, .6)
      ),
      "all 'item_rel' elements must be named."
    )
    expect_warning(
      sem.path(
        path, BFIGritHope, cfa_fit, item_rel = c(bfi_c2_1 = .8)
      ),
      "items were.*in 'path' or 'extra' but were not.*in 'item_rel'."
    )
    expect_warning(
      sem.path(
        path, BFIGritHope, cfa_fit,
        item_rel = c(bfi_c2_1 = .7, bfi_c2_2 = .7, hello = .6)
      ),
      "items were.*in 'item_rel' but were not.*in 'path' or 'extra'."
    )
  }
)
test_that(
  "Path includes correlations, constraints, or factor specifications",
  {
    path <- c("grit_p ~ grit_c + hope_p\nhope_p ~ hope_a", "hope_a ~~ grit_c")
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit),
      "Correlations \\('~~'\\).*should be specified in 'extra'"
    )
    path <- c("grit_p ~ con * grit_c + hope_p\nhope_p ~ hope_a", "con > .5")
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit),
      "constraints \\('==', '>', and '<'\\) should be specified in 'extra'"
    )
    path <- c(
      "grit_p ~ con * grit_c + hope_p\nhope_p ~ hope_a", "grit_c =~ grit_p_1"
    )
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit),
      "Factor specifications.*should be.*in measurement models.*not 'path'"
    )
  }
)
test_that(
  "Unused factors or items",
  {
    path <- "grit_p ~ grit_c + hello"
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit[1:2]),
      "'hello' is in 'path' but.*not.*a latent variable name, nor.*in 'data'"
    )
    path <- "grit_p ~ grit_c + bfi_c2_2"
    expect_warning(
      sem.path(path, BFIGritHope, cfa_fit[1:2], bif_fit["hope"]),
      "None of the factors.*in 'bif_fit' are included in 'path' or 'extra'"
    )
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit[1:2], extra = "grit_c_1 ~~ hello"),
      "'hello' is in 'extra' but.*not.*a latent variable name, or.*in 'data'"
    )
    expect_warning(
      sem.path(path, BFIGritHope, cfa_fit[1:2], extra = "c1 > .5"),
      "code in 'extra'.*was not.*in the final model because.*did not match"
    )
  }
)
test_that(
  "Item correlations with reliability = 1",
  {
    path <- "grit_p ~ grit_c + hope_p + bfi_c2_1 + bfi_c2_2"
    extra <- "bfi_c2_1 ~~ bfi_c2_2"
    expect_warning(
      sem.path(path, BFIGritHope, cfa_fit[c(1:2, 4)], extra = extra),
      "Single-item variables with.*reliability of 1 cannot be related"
    )
    expect_warning(
      sem.path(
        path, BFIGritHope, cfa_fit[c(1:2, 4)], extra = extra, item_rel = .7
      ),
      "Multiple single-item indicators cannot be included in the same equation"
    )
  }
)
test_that(
  "Factor in 'extra'",
  {
    path <- "grit_p ~ con * grit_c + hope_p\nhope_p ~ hope_a"
    extra <- "grit_c =~ grit_p_1"
    expect_error(
      sem.path(path, BFIGritHope, cfa_fit, extra = extra),
      "Factor specifications.*should be.*in measurement models.*not 'extra'"
    )
  }
)

