test_that(
  "Works with keys, keys_g, and items",
  {
    r2d <- r2.change(
      BFIGritHope, X = "grit_c", Y = "grit_p", Z = c("hope", "bfi_c2_2"),
      keys = keys, keys_g = keys_g, keys_b = keys_b, fit_save = FALSE
    )
    expect_equal(length(r2d), 4)
    expect_equal(sum(sapply(r2d$fit, function(x) class(x) != "lavaan")), 0)
    expect_equal(length(r2d$structural), 3)
    expect_all_equal(
      c(
        length(r2d$fit), length(r2d$structural$b), length(r2d$structural$r),
        length(r2d$dr2)
      ),
      2
    )
    expect_equal(
      nrow(r2d$structural$b$full), nrow(r2d$structural$b$reduced) + 1
    )
  }
)
test_that(
  "Works with keys, keys_g, items, and 'fit_save = TRUE'",
  {
    r2d <- r2.change(
      BFIGritHope, X = "hope_a", Y = "hope_p", Z = c("grit", "bfi_c2_2"),
      keys = keys, keys_g = keys_g, keys_b = keys_b, fit_save = TRUE,
      est = "ML"
    )
    expect_equal(length(r2d), 5)
    expect_equal(nrow(r2d$fit_measures), 2)
  }
)
test_that(
  "Bootstrap CIs work with check = TRUE, save_out = TRUE",
  {
    cache_dir <- cache.setup("tests/testthat/cache", interactive = FALSE)
    name <- "dr2"
    check_save1 <- suppressWarnings(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "hope",
        keys = keys, keys_g = keys_g, keys_b = keys_b, miss = "default",
        boot = 20, boot_ci = .5, seed = 1, fit_save = FALSE,
        name = name, check = FALSE, save_out = TRUE
      )
    )
    expect_equal(length(check_save1), 4)
    expect_equal(length(check_save1$dr2), 5)
    expect_all_true(
      c(
        dir.exists(file.path(cache_dir, name)),
        # dir.exists(file.path(cache_dir, paste0(name, "_c"))),
        # dir.exists(file.path(cache_dir, paste0(name, "_b"))),
        file.exists(
          file.path(
            cache_dir, paste0(name, "_ci"), paste0(name, "_ci_params.rds")
          )
        ),
        file.exists(
          file.path(cache_dir, paste0(name, "_ci"), paste0(name, "_ci_dr2.rds"))
        )
      )
    )
    check_save2 <- expect_no_message(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "hope",
        keys = keys, keys_g = keys_g, keys_b = keys_b, miss = "default",
        boot = 20, boot_ci = .5, seed = 1, fit_save = FALSE,
        name = name, check = TRUE, save_out = TRUE
      ),
      message = "\\d / \\d"
    )
    expect_identical(check_save1, check_save2)
    cache.clean(0, interactive = FALSE)
  }
)
test_that(
  "Works with an item as X",
  {
    r2d <- r2.change(
      BFIGritHope, Z = "grit_c", Y = "grit_p", X = "bfi_c2_2",
      keys = keys, fit_save = FALSE
    )
    expect_equal(length(r2d), 4)
    expect_equal(length(r2d$dr2), 2)
  }
)
test_that(
  "Works with an item as Y",
  {
    r2d <- r2.change(
      BFIGritHope, X = "grit_c", Z = "grit_p", Y = "bfi_c2_2",
      keys = keys, fit_save = FALSE
    )
    expect_equal(length(r2d), 4)
    expect_equal(length(r2d$dr2), 2)
  }
)
test_that(
  "Works with extra (of length > 1)",
  {
    r2d <- r2.change(
      BFIGritHope, X = "grit_c", Y = "grit_p", Z = "hope",
      extra = c(
        "grit_c_2 ~~ grit_c_3\ngrit_p_2 ~~ grit_p_3",
        "hope_a_1 ~~ hope_p_1"
      ),
      keys = keys, keys_g = keys_g, keys_b = keys_b, fit_save = TRUE
    )
    expect_equal(length(r2d), 5)
    expect_equal(nrow(r2d$fit_measures), 2)
  }
)
test_that(
  "Works with ordered, default est, and bootstraps",
  {
    # Does not find a solution if just using bfi_c2_2 as is
    data <- BFIGritHope
    data$bfi_c2_21 <- ifelse(data$bfi_c2_2 >= 4, 1, 0)
    r2d <- suppressWarnings(
      r2.change(
        data, X = "grit_c", Z = "grit_p", Y = "bfi_c2_21",
        keys = keys, fit_save = FALSE, ordered = "bfi_c2_21", boot = 20
      )
    )
    expect_equal(length(r2d), 4)
    expect_equal(length(r2d$dr2), 5)
  }
)
test_that(
  "Works with ordered, non-default est",
  {
    # Does not find a solution if just using bfi_c2_2 as is
    data <- BFIGritHope
    data$bfi_c2_21 <- ifelse(data$bfi_c2_2 >= 4, 1, 0)
    r2d <- r2.change(
      data, X = "grit_c", Z = "grit_p", Y = "bfi_c2_21",
      keys = keys, fit_save = FALSE, ordered = "bfi_c2_21",
      est = c(ordered = "DWLS", contin = "ML")
    )
    expect_equal(length(r2d), 4)
    expect_equal(length(r2d$dr2), 2)
  }
)
test_that(
  "Errors for ordinal single-item indicators for X and Z",
  {
    data <- BFIGritHope
    data$bfi_c2_21 <- ifelse(data$bfi_c2_2 >= 4, 1, 0)
    expect_error(
      r2.change(
        data, Z = "grit_c", Y = "grit_p", X = "bfi_c2_21",
        keys = keys, fit_save = FALSE, ordered = "bfi_c2_21"
      ),
      "Ordinal single-item indicator variables are currently only supported"
    )
    expect_error(
      r2.change(
        data, X = "grit_c", Y = "grit_p", Z = "bfi_c2_21",
        keys = keys, fit_save = FALSE, ordered = "bfi_c2_21"
      ),
      "Ordinal single-item indicator variables are currently only supported"
    )
  }
)
test_that(
  "X, Y, Z not in keys, data",
  {
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c0", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, fit_save = FALSE
      ),
      "'X' is not included in 'keys', 'keys_g', or 'data'."
    )
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p0", Z = "bfi_c2_2",
        keys = keys, fit_save = FALSE
      ),
      "'Y' is not included in 'keys', 'keys_g', or 'data'."
    )
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_20",
        keys = keys, fit_save = FALSE
      ),
      "'Z' are not included in 'keys', 'keys_g', or 'data'."
    )
  }
)
test_that(
  "keys_g or keys_b not specified",
  {
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "hope",
        keys = keys, keys_g = keys_g, fit_save = FALSE
      ),
      "'keys_g' is specified and 'keys_b' is not"
    )
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, keys_b = keys_b, fit_save = FALSE
      ),
      "'keys_b' is specified and 'keys_g' is not"
    )
  }
)
test_that(
  "Same name for keys, keys_g",
  {
    keys2 <- keys
    names(keys2)[3] <- "hope"
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "hope",
        keys = keys2, keys_g = keys_g, keys_b = keys_b, fit_save = FALSE
      ),
      "'keys' has the same name as an element of 'keys_g'"
    )
  }
)
test_that(
  "Same diffent for keys_b, keys_g",
  {
    keys_b2 <- keys_b
    names(keys_b2)[1] <- "Hello"
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "hope",
        keys = keys, keys_g = keys_g, keys_b = keys_b2, fit_save = FALSE
      ),
      "Names of 'keys_g' do not match names of 'keys_b'."
    )
  }
)
test_that(
  "Invalid 'boot_ci' values",
  {
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, fit_save = FALSE, boot = 1000, boot_ci = 1
      ),
      "'boot_ci' must be greater than 0 and less than 1."
    )
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, fit_save = FALSE, boot = 1000, boot_ci = 0
      ),
      "'boot_ci' must be greater than 0 and less than 1."
    )
  }
)
test_that(
  "Warnings for boot",
  {
    expect_warning(
      r2.change(
        BFIGritHope[1:199,], X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, fit_save = FALSE, boot = 20
      ),
      "'data' has < 200 rows."
    )
    expect_warning(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, fit_save = FALSE, boot = 20
      ),
      "extreme order statistics used as endpoints"
    )
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, fit_save = FALSE, boot = 1
      ),
      "The number of bootstraps is extremely small"
    )
  }
)
test_that(
  "Items in keys",
  {
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "grit_c_1",
        keys = keys, fit_save = FALSE
      ),
      "Single-item indicators must not be an indicator of a latent variable."
    )
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "hope_a_1", Z = "hope",
        keys = keys, keys_g = keys_g, keys_b = keys_b, fit_save = FALSE
      ),
      "Single-item indicators must not be an indicator of a latent variable."
    )
  }
)
test_that(
  "Items in extra but not keys",
  {
    expect_warning(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, fit_save = FALSE, extra = "grit_p_1 ~~ bfi_c2_1"
      ),
      "items were found in 'extra' but do not match"
    )
    expect_warning(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, fit_save = FALSE, extra = "bfi_c2_3 ~~ bfi_c2_1"
      ),
      "items were found in 'extra' but do not match"
    )
  }
)
# test_that(
#   "Base fails to converge",
#   {
#     expect_warning(
#       r2.change(
#         BFIGritHope[1:5, ], X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
#         keys = keys, fit_save = FALSE
#       ),
#       "A sensible solution to the baseline model was not found."
#     )
#   }
# )
test_that(
  "conf_level out of bounds",
  {
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = c("hope", "bfi_c2_2"),
        keys = keys, keys_g = keys_g, keys_b = keys_b, fit_save = FALSE,
        conf_level = 1
      ),
      "'conf_level' must be numeric between 0 and 1."
    )
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = c("hope", "bfi_c2_2"),
        keys = keys, keys_g = keys_g, keys_b = keys_b, fit_save = FALSE,
        conf_level = 0
      ),
      "'conf_level' must be numeric between 0 and 1."
    )
  }
)
test_that(
  "More or fewer items in 'item_rel' than necessary",
  {
    expect_warning(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = c("bfi_c2_1", "bfi_c2_2"),
        keys = keys, fit_save = FALSE,
        item_rel =
          stats::setNames(6:8 * .1, c("bfi_c2_1", "bfi_c2_2", "bfi_c2_3"))
      ),
      "items were included in 'item_rel' but were not included in X, Y, or Z"
    )
    expect_warning(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p",
        Z = c("bfi_c2_1", "bfi_c2_2", "bfi_c2_3"),
        keys = keys, fit_save = FALSE,
        item_rel = stats::setNames(6:7 * .1, c("bfi_c2_1", "bfi_c2_2"))
      ),
      "items were included in X, Y, or Z, but were not included in 'item_rel'"
    )
  }
)
test_that(
  "Extra includes single item variables with unspecified reliability",
  {
    expect_warning(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        extra = "grit_c_1 ~~ bfi_c2_2", keys = keys
      ),
      "Single-item variables with unspecified reliability.*cannot be correlated"
    )
  }
)
test_that(
  "Correlated single-item residuals in 'extra'",
  {
    expect_warning(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = c("bfi_c2_1", "bfi_c2_2"),
        keys = keys, fit_save = FALSE, extra = "bfi_c2_1 ~~ bfi_c2_2",
        item_rel = .7
      ),
      "Multiple single-item indicators cannot be included in the same equation"
    )
  }
)
test_that(
  "Latent variable in 'extra'",
  {
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = c("bfi_c2_1", "bfi_c2_2"),
        keys = keys, fit_save = FALSE, extra = "grit_c ~~ grit_p_2"
      ),
      "Including latent variables in 'extra' is rarely useful in 'r2.change"
    )
  }
)
test_that(
  "Unnamed non-default est",
  {
    data <- BFIGritHope
    data$bfi_c2_21 <- ifelse(data$bfi_c2_2 >= 4, 1, 0)
    expect_error(
      r2.change(
        data, X = "grit_c", Z = "grit_p", Y = "bfi_c2_21",
        keys = keys, fit_save = FALSE, ordered = "bfi_c2_21",
        est = c("DWLS", "ML")
      ),
      "When 'est' is specified as a length 2 vector, it must be named"
    )
  }
)
test_that(
  "'item_rel' issues",
  {
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, item_rel = 1.01
      ),
      "'item_rel' must be greater than 0 and no more than 1"
    )
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, item_rel = 0
      ),
      "'item_rel' must be greater than 0 and no more than 1"
    )
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = c("bfi_c2_2", "bfi_c2_2"),
        keys = keys, item_rel = c(bfi_c2_2 = 1.01, bfi_c2_2 = 0)
      ),
      "elements of 'item_rel' must be greater than 0 and no more than 1"
    )
  }
)
test_that(
  "Unnamed item_rel",
  {
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = c("bfi_c2_2", "bfi_c2_2"),
        keys = keys, item_rel = c(.7, .8)
      ),
      "all 'item_rel' elements must be named."
    )
  }
)
test_that(
  "'extra' including '=~'",
  {
    expect_error(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, extra = "grit_c =~ grit_p_1"
      ),
      "'extra' code included '=~', which is currently not supported."
    )
  }
)
test_that(
  "Constraints in 'extra'",
  {
    dr2 <- r2.change(
      BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2", keys = keys,
      extra = c(
        "grit_p_1 ~~ ineq * grit_p_2", "ineq < .5",
        "grit_c_1 ~~ eq * grit_c_2", "eq == .15"
      )
    )
    expect_all_true(c("ineq", "eq") %in% dr2$par_std$full$label)
  }
)
test_that(
  "Items from different keys in extra",
  {
    expect_warning(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2",
        keys = keys, extra = "grit_c_1 ~~ grit_p_1"
      ),
      "Items from different keys were included in the same equation in 'extra'."
    )
  }
)
test_that(
  "Unmatched constraints in 'extra'",
  {
    expect_warning(
      r2.change(
        BFIGritHope, X = "grit_c", Y = "grit_p", Z = "bfi_c2_2", keys = keys,
        extra = c(
          "grit_p_1 ~~ ineq * grit_p_2", "ine < .5",
          "grit_c_1 ~~ eq * grit_c_2", "equ == .15"
        )
      ),
      "a constraint.*was not included in the final model"
    )
  }
)
