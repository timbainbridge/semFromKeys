test_that(
  "Works with just 'fit_y', 'nagy = TRUE', and 'fit_save = TRUE'",
  {
    fit_y <- cfa_fit[1:3]
    cors <- sem.cor(
      BFIGritHope, fit_y, fit_save = TRUE, fit_measures = c("cfi", "rmsea")
    )
    expect_equal(length(cors), 6)
    expect_equal(length(cors$fit), ncol(combn(names(fit_y), 2)))
    expect_equal(nrow(cors$fit_measures), length(cors$fit))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), nrow(cors$cor_mat),
        ncol(cors$pvalues), nrow(cors$pvalues),
        ncol(cors$ci$ci_lower), nrow(cors$ci$ci_lower),
        ncol(cors$ci$ci_upper), nrow(cors$ci$ci_upper),
        ncol(cors$residual_cors$est.std), ncol(cors$residual_cors$pvalue),
        ncol(cors$residual_cors$ci.lower),
        ncol(cors$residual_cors$ci.upper)
      ),
      length(fit_y)
    )
  }
)
test_that(
  "Works with just 'fit_y', 'nagy = FALSE', 'fit_save = TRUE'",
  {
    cors <- sem.cor(
      BFIGritHope, cfa_fit, nagy = FALSE,
      fit_save = TRUE, fit_measures = c("cfi", "rmsea")
    )
    expect_equal(length(cors), 5)
    expect_equal(length(cors$fit), ncol(combn(names(cfa_fit), 2)))
    expect_equal(nrow(cors$fit_measures), length(cors$fit))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), nrow(cors$cor_mat),
        ncol(cors$pvalues), nrow(cors$pvalues),
        ncol(cors$ci$ci_lower), nrow(cors$ci$ci_lower),
        ncol(cors$ci$ci_upper), nrow(cors$ci$ci_upper)
      ),
      length(cfa_fit)
    )
  }
)
test_that(
  "Works with 'fit_y' and 'items', 'nagy = TRUE'",
  {
    fit_y <- cfa_fit[1:2]
    items <- names(BFIGritHope)[grep("bfi.c\\d_1", names(BFIGritHope))]
    cors <- sem.cor(BFIGritHope, fit_y, items = items)
    expect_equal(length(cors), 5)
    expect_equal(length(cors$fit), length(fit_y) * length(items))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci_lower), nrow(cors$ci_upper),
        ncol(cors$residual_cors$est.std), ncol(cors$residual_cors$pvalue),
        ncol(cors$residual_cors$ci.lower), ncol(cors$residual_cors$ci.upper)
      ),
      length(items)
    )
  }
)
test_that(
  "Works with 'fit_y' and 'items', 'nagy = FALSE'",
  {
    fit_y <- cfa_fit[1:2]
    items <- names(BFIGritHope)[grep("bfi.*1_1", names(BFIGritHope))]
    cors <- sem.cor(BFIGritHope, fit_y, items = items, nagy = FALSE)
    expect_equal(length(cors), 4)
    expect_equal(length(cors$fit), length(fit_y) * length(items))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci$ci_lower), nrow(cors$ci$ci_upper)
      ),
      length(items)
    )
  }
)
test_that(
  "Works with 'fit_y' and 'fit_x', 'nagy = TRUE', and 'fit_save = TRUE'",
  {
    fit_y <- cfa_fit[1:2]
    fit_x <- cfa_fit[3:4]
    cors <- sem.cor(
      BFIGritHope, fit_y, fit_x,
      fit_save = TRUE, fit_measures = c("cfi", "rmsea")
    )
    expect_equal(length(cors), 7)
    expect_equal(length(cors$fit), length(fit_y) * length(fit_x))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper),
        ncol(cors$residual_cors_x$est.std), ncol(cors$residual_cors_x$pvalues),
        ncol(cors$residual_cors_x$ci.lower), ncol(cors$residual_cors_x$ci.upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci$ci_lower), nrow(cors$ci$ci_upper),
        ncol(cors$residual_cors_y$est.std), ncol(cors$residual_cors_y$pvalues),
        ncol(cors$residual_cors_y$ci.lower), ncol(cors$residual_cors_y$ci.upper)
      ),
      length(fit_x)
    )
  }
)
test_that(
  "Works with 'fit_y' and 'fit_x', 'nagy = FALSE'",
  {
    fit_y <- cfa_fit[1:2]
    fit_x <- cfa_fit[3:4]
    cors <- sem.cor(BFIGritHope, fit_y, fit_x, nagy = FALSE)
    expect_equal(length(cors), 4)
    expect_equal(length(cors$fit), length(fit_y) * length(fit_x))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci$ci_lower), nrow(cors$ci$ci_upper)
      ),
      length(fit_x)
    )
  }
)
test_that(
  "Works with 'fit_y', 'fit_x', 'items', and 'nagy = TRUE'",
  {
    fit_y <- cfa_fit[1:2]
    fit_x <- cfa_fit[3:4]
    items <- names(BFIGritHope)[grep("bfi.c\\d_1", names(BFIGritHope))]
    cors <- sem.cor(BFIGritHope, fit_y, fit_x, items = items)
    expect_equal(length(cors), 6)
    expect_equal(
      length(cors$fit), length(fit_y) * (length(fit_x) + length(items))
    )
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper),
        ncol(cors$residual_cors_x$est.std), ncol(cors$residual_cors_x$pvalues),
        ncol(cors$residual_cors_x$ci.lower), ncol(cors$residual_cors_x$ci.upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci$ci_lower), nrow(cors$ci$ci_upper),
        ncol(cors$residual_cors_y$est.std), ncol(cors$residual_cors_y$pvalues),
        ncol(cors$residual_cors_y$ci.lower), ncol(cors$residual_cors_y$ci.upper)
      ),
      length(fit_x) + length(items)
    )
  }
)
test_that(
  "Works with 'fit_y', 'fit_x', and 'items', 'nagy = FALSE'",
  {
    fit_y <- cfa_fit[1:2]
    fit_x <- cfa_fit[3:4]
    items <- names(BFIGritHope)[grep("bfi.c\\d_1", names(BFIGritHope))]
    cors <- sem.cor(BFIGritHope, fit_y, fit_x, items = items, nagy = FALSE)
    expect_equal(length(cors), 4)
    expect_equal(
      length(cors$fit), length(fit_y) * (length(fit_x) + length(items))
    )
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci_lower), nrow(cors$ci_upper)
      ),
      length(fit_x) + length(items)
    )
  }
)
test_that(
  "Works with length 1 'fit_y' and 'items', 'nagy = TRUE'",
  {
    items <- "bfi_e1_1"
    fit_y <- cfa_fit[1]
    cors <- sem.cor(BFIGritHope, fit_y, items = items)
    expect_equal(length(cors), 5)
    expect_equal(length(cors$fit), length(fit_y) * length(items))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci_lower), nrow(cors$ci_upper),
        ncol(cors$residual_cors),  ncol(cors$residual_cors_pvalues),
        ncol(cors$residual_cors_ci$ci_lower),
        ncol(cors$residual_cors_ci$ci_upper)
      ),
      length(items)
    )
  }
)
test_that(
  "Works with length 1 'fit_y' and length 1 'items', 'nagy = FALSE'",
  {
    items <- "bfi_e1_1"
    fit_y <- cfa_fit[1]
    cors <- sem.cor(BFIGritHope, fit_y, items = items, nagy = FALSE)
    expect_equal(length(cors), 4)
    expect_equal(length(cors$fit), length(fit_y) * length(items))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci_lower), nrow(cors$ci_upper)
      ),
      length(items)
    )
  }
)
test_that(
  "Works with length 1 'fit_y' and length > 1 'items', 'nagy = FALSE'",
  {
    items <- names(BFIGritHope)[grep("bfi_e\\d_1", names(BFIGritHope))]
    fit_y <- cfa_fit[1]
    cors <- sem.cor(BFIGritHope, fit_y, items = items, nagy = FALSE)
    expect_equal(length(cors), 4)
    expect_equal(length(cors$fit), length(fit_y) * length(items))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci_lower), nrow(cors$ci_upper)
      ),
      length(items)
    )
  }
)
test_that(
  "Works with length > 1 'fit_y' and length 1 'items', 'nagy = FALSE'",
  {
    items <- "bfi_e1_1"
    fit_y <- cfa_fit[1:2]
    cors <- sem.cor(BFIGritHope, fit_y, items = items, nagy = FALSE)
    expect_equal(length(cors), 4)
    expect_equal(length(cors$fit), length(fit_y) * length(items))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci_lower), nrow(cors$ci_upper)
      ),
      length(items)
    )
  }
)
test_that(
  "Works with length 1 'fit_y' and 'fit_x', 'nagy = TRUE'",
  {
    fit_y <- cfa_fit[1]
    fit_x <- cfa_fit[3]
    cors <- sem.cor(BFIGritHope, fit_y, fit_x)
    expect_equal(length(cors), 6)
    expect_equal(length(cors$fit), length(fit_y) * length(fit_x))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper),
        ncol(cors$residual_cors_x$est.std), ncol(cors$residual_cors_x$pvalues),
        ncol(cors$residual_cors_x$ci.lower),
        ncol(cors$residual_cors_x$ci.upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci$ci_lower), nrow(cors$ci$ci_upper),
        ncol(cors$residual_cors_y$est.std), ncol(cors$residual_cors_y$pvalues),
        ncol(cors$residual_cors_y$ci.lower),
        ncol(cors$residual_cors_y$ci.upper)
      ),
      length(fit_x)
    )
  }
)
test_that(
  "Works with length 1 'fit_y' and 'fit_x', 'nagy = FALSE'",
  {
    fit_y <- cfa_fit[1]
    fit_x <- cfa_fit[3]
    cors <- sem.cor(BFIGritHope, fit_y, fit_x, nagy = FALSE)
    expect_equal(length(cors), 4)
    expect_equal(length(cors$fit), length(fit_y) * length(fit_x))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci_lower), nrow(cors$ci_upper)
      ),
      length(fit_x)
    )
  }
)
test_that(
  "Works with length 1 'fit_y' and length > 1 'fit_x', 'nagy = FALSE'",
  {
    fit_y <- cfa_fit[1]
    fit_x <- cfa_fit[3:4]
    cors <- sem.cor(BFIGritHope, fit_y, fit_x, nagy = FALSE)
    expect_equal(length(cors), 4)
    expect_equal(length(cors$fit), length(fit_y) * length(fit_x))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci_lower), nrow(cors$ci_upper)
      ),
      length(fit_x)
    )
  }
)
test_that(
  "Works with length > 1 'fit_y' and length 1 'fit_x', 'nagy = FALSE'",
  {
    fit_y <- cfa_fit[1:2]
    fit_x <- cfa_fit[3]
    cors <- sem.cor(BFIGritHope, fit_y, fit_x, nagy = FALSE)
    expect_equal(length(cors), 4)
    expect_equal(length(cors$fit), length(fit_y) * length(fit_x))
    expect_all_equal(
      c(
        ncol(cors$cor_mat), ncol(cors$pvalues),
        ncol(cors$ci$ci_lower), ncol(cors$ci$ci_upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        nrow(cors$cor_mat), nrow(cors$pvalues),
        nrow(cors$ci_lower), nrow(cors$ci_upper)
      ),
      length(fit_x)
    )
  }
)
test_that(
  "Element of 'fit_y' not a lavaan object",
  {
    expect_error(
      sem.cor(BFIGritHope, c(cfa_fit, "Hello")),
      "'fit_y' is not an object of class lavaan"
    )
  }
)
test_that(
  "Items cannot match a 'fit_y' name",
  {
    items <- "bfi_e1_1"
    fit_y <- cfa_fit
    names(fit_y)[1] <- items
    expect_error(
      sem.cor(BFIGritHope, fit_y, items = "bfi_e1_1"),
      "'items' are included as a name of a fitted model in 'fit_y'"
    )
  }
)
test_that(
  "Element of 'fit_x' not a lavaan object",
  {
    expect_error(
      sem.cor(BFIGritHope, cfa_fit[1:2], c(cfa_fit[3:4], "bfi_e1_1")),
      "'fit_x' is not an object of class lavaan"
    )
  }
)
test_that(
  "Items cannot match a 'fit_x' name",
  {
    items <- "bfi_e1_1"
    fit_x <- cfa_fit[3:4]
    names(fit_x)[1] <- items
    expect_error(
      sem.cor(BFIGritHope, cfa_fit[1:2], fit_x, items = "bfi_e1_1"),
      "'items' are included as a name of a fitted model in 'fit_x'"
    )
  }
)
test_that(
  "Item not in data",
  {
    expect_error(
      sem.cor(BFIGritHope, cfa_fit, items = "HelloWorld"),
      "'items' are not in 'data'"
    )
  }
)
test_that(
  "Length 1 'fit_y' with no 'fit_x' or items",
  {
    expect_error(
      sem.cor(BFIGritHope, cfa_fit[1]),
      "one measurement model and one item or two measurement models"
    )
  }
)
test_that(
  "Models with 2 factors with only 'fit_y' with 'nagy = TRUE'",
  {
    mod <- paste(
      "grit_c =~",
      paste(
        names(BFIGritHope)[grep("grit_c", names(BFIGritHope))], collapse = " + "
      ),
      "\ngrit_p =~",
      paste(
        names(BFIGritHope)[grep("grit_p", names(BFIGritHope))], collapse = " + "
      )
    )
    cfa_new <- sem(mod, BFIGritHope, std.lv = TRUE, missing = "ML")
    fit_y <- c(cfa_fit[3:4], list(new = cfa_new))
    expect_warning(
      cors <- sem.cor(BFIGritHope, fit_y), "more than one latent variable"
    )
    expect_equal(length(cors), 5)
    expect_equal(length(cors$fit), ncol(combn(names(fit_y), 2)))
    expect_all_equal(
      c(
        ncol(cors$residual_cors$est.std), ncol(cors$residual_cors$pvalue),
        ncol(cors$residual_cors$ci.lower),
        ncol(cors$residual_cors$ci.upper)
      ),
      length(fit_y) - 1
    )
  }
)
test_that(
  "Models with 2 factors with 'fit_x' with 'nagy = TRUE'",
  {
    mod <- paste(
      "grit_c =~",
      paste(
        names(BFIGritHope)[grep("grit_c", names(BFIGritHope))], collapse = " + "
      ),
      "\ngrit_p =~",
      paste(
        names(BFIGritHope)[grep("grit_p", names(BFIGritHope))], collapse = " + "
      )
    )
    cfa_new <- sem(mod, BFIGritHope, std.lv = TRUE, missing = "ML")
    fit_y <- cfa_fit[3]
    fit_x <- c(new = cfa_new, cfa_fit[4])
    expect_warning(
      cors <- sem.cor(BFIGritHope, fit_y, fit_x),
      "more than one latent variable"
    )
    expect_equal(length(cors), 6)
    expect_equal(length(cors$fit), length(fit_y) * length(fit_x))
    expect_all_equal(
      c(
        ncol(cors$residual_cors_x$est.std), ncol(cors$residual_cors_x$pvalues),
        ncol(cors$residual_cors_x$ci.lower), ncol(cors$residual_cors_x$ci.upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        ncol(cors$residual_cors_y$est.std), ncol(cors$residual_cors_y$pvalues),
        ncol(cors$residual_cors_y$ci.lower), ncol(cors$residual_cors_y$ci.upper)
      ),
      length(fit_x) - 1
    )
  }
)
test_that(
  "Bi-factor model in 'sem.cor' with only 'fit_y'",
  {
    fit_y <- c(bif_fit["hope"], cfa_fit[1:2])
    expect_warning(
      cors <- sem.cor(BFIGritHope, fit_y), "more than one latent variable"
    )
    expect_equal(length(cors), 5)
    expect_equal(length(cors$fit), ncol(combn(names(fit_y), 2)))
    expect_all_equal(
      c(
        ncol(cors$residual_cors$est.std), ncol(cors$residual_cors$pvalue),
        ncol(cors$residual_cors$ci.lower),
        ncol(cors$residual_cors$ci.upper)
      ),
      length(fit_y) - 1
    )
  }
)
test_that(
  "Bi-factor model in 'sem.cor' with 'fit_x'",
  {
    fit_y <- cfa_fit[1]
    fit_x <- c(bif_fit["hope"], cfa_fit[2])
    expect_warning(
      cors <- sem.cor(BFIGritHope, fit_y, fit_x),
      "more than one latent variable"
    )
    expect_equal(length(cors), 6)
    expect_equal(length(cors$fit), length(fit_y) * length(fit_x))
    expect_all_equal(
      c(
        ncol(cors$residual_cors_x$est.std), ncol(cors$residual_cors_x$pvalues),
        ncol(cors$residual_cors_x$ci.lower), ncol(cors$residual_cors_x$ci.upper)
      ),
      length(fit_y)
    )
    expect_all_equal(
      c(
        ncol(cors$residual_cors_y$est.std), ncol(cors$residual_cors_y$pvalues),
        ncol(cors$residual_cors_y$ci.lower), ncol(cors$residual_cors_y$ci.upper)
      ),
      length(fit_x) - 1
    )
  }
)
test_that(
  "Bi-factor model in 'sem.cor' with items",
  {
    fit_y <- c(bif_fit["hope"], cfa_fit[2])
    items <- names(BFIGritHope)[grep("bfi.c\\d_1", names(BFIGritHope))]
    expect_warning(
      cors <- sem.cor(BFIGritHope, fit_y, items = items),
      "more than one latent variable"
    )
    expect_equal(length(cors), 5)
    expect_equal(length(cors$fit), length(fit_y) * length(items))
    expect_all_equal(
      c(
        ncol(cors$residual_cors$est.std), ncol(cors$residual_cors$pvalues),
        ncol(cors$residual_cors$ci.lower), ncol(cors$residual_cors$ci.upper)
      ),
      length(items)
    )
  }
)
test_that(
  "Hierarchical model in 'sem.cor'",
  {
    mod <- paste0(
      c(
        sapply(
          paste0("bfi_c", 1:3),
          function(x) paste(x, "=~", paste0(x, "_", 1:4, collapse = " + "))
        ),
        paste("bfi_c =~", paste0("bfi_c", 1:3, collapse = " + "))
      ),
      collapse = "\n"
    )
    cfa_new <-
      sem(mod, BFIGritHope, std.lv = TRUE, missing = "ML", orthogonal = TRUE)
    fit_y <- c(new = cfa_new, cfa_fit[4])
    expect_error(sem.cor(BFIGritHope, fit_y))
  }
)
test_that(
  "Item from 'fit_y' in 'items'",
  {
    expect_error(
      sem.cor(BFIGritHope, cfa_fit, items = "grit_c_1"),
      "in both 'items' and contributes to the measurement of the"
    )
  }
)
test_that(
  "Item from 'fit_x' in 'items' (should work)",
  {
    expect_equal(
      length(
        sem.cor(
          BFIGritHope, cfa_fit[3:4], cfa_fit[1:2], items = "grit_c_1",
          nagy = FALSE
        )
      ),
      4
    )
  }
)
test_that(
  "All items shared in a different factor",
  {
    fit_x <- cfa.from.keys(
      list(grit = names(BFIGritHope)[grep("grit", names(BFIGritHope))]),
      BFIGritHope,
      fit_save = FALSE
    )$fit
    # Specifying fit_x, nagy = FALSE
    expect_error(
      sem.cor(BFIGritHope, cfa_fit[1:2], fit_x, nagy = FALSE),
      "items in 'grit_c' are included in 'grit'"
    )
    # Only with fit_y, nagy = FALSE
    expect_error(
      sem.cor(BFIGritHope, c(cfa_fit[1:2], fit_x), nagy = FALSE),
      "items in 'grit_c' are included in 'grit'"
    )
    # Specifying fit_x, nagy = TRUE
    expect_error(
      sem.cor(BFIGritHope, cfa_fit[1:2], fit_x, nagy = TRUE),
      "are in both the 'grit_c' and 'grit' models"
    )
    # Only with fit_y, nagy = FALSE
    expect_error(
      sem.cor(BFIGritHope, c(cfa_fit[1:2], fit_x), nagy = TRUE),
      "are in both the 'grit_c' and 'grit' models"
    )
  }
)
test_that(
  "Less than all items shared in different factors",
  {
    fit_x <- cfa.from.keys(
      list(
        grit_c = c(
          names(BFIGritHope)[grep("grit_c", names(BFIGritHope))], "grit_p_1"
        )
      ),
      BFIGritHope,
      fit_save = FALSE
    )$fit
    # Specifying fit_x, nagy = FALSE
    expect_warning(
      sem.cor(BFIGritHope, cfa_fit[2], fit_x, nagy = FALSE),
      "in both the 'grit_p' and 'grit_c' models"
    )
    # Only with fit_y, nagy = FALSE
    expect_warning(
      sem.cor(BFIGritHope, c(cfa_fit[2], fit_x), nagy = FALSE),
      "in both the 'grit_p' and 'grit_c' models"
    )
    # Specifying fit_x, nagy = FALSE
    expect_error(
      sem.cor(BFIGritHope, cfa_fit[2], fit_x, nagy = TRUE),
      "are in both the 'grit_p' and 'grit_c' models"
    )
    # Only with fit_y, nagy = FALSE
    expect_error(
      sem.cor(BFIGritHope, c(cfa_fit[2], fit_x), nagy = TRUE),
      "are in both the 'grit_p' and 'grit_c' models"
    )
  }
)
test_that(
  "Non-positive definite matrix message",
  {
    b5 <- c("e", "c", "n", "o")
    b5f <- sapply(b5, function(x) paste0(x, 1:3))
    b5f_key <- sapply(
      b5f,
      function(x) names(BFIGritHope)[grep(x, names(BFIGritHope))],
      simplify = FALSE
    )
    # Reduced set to minimise run time while still producing a nonPD matrix.
    b5f_key <- b5f_key[!grepl("(e|o)(1|2)|(c|n)1", names(b5f_key))]
    b5f_cfa <- cfa.from.keys(b5f_key, BFIGritHope, fit_save = FALSE)
    expect_warning(
      sem.cor(BFIGritHope, c(b5f_cfa$fit, cfa_fit), nagy = FALSE),
      "correlation matrix between 'fit_y' constructs has been adjusted"
    )
  }
)
test_that(
  "'item_loadings' no longer works",
  {
    expect_error(
      cors <- sem.cor(
        BFIGritHope, cfa_fit[1:2], items = paste0("bfi_e1_", 1:2),
        item_loadings = .8
      ),
      "The `item_loadings` argument of `sem.cor\\(\\)` was deprecated"
    )
    # parest <- lavaan::parameterestimates(cors$fit$grit_p.bfi_e1_1)
    # expect_equal(
    #   parest$est[parest$lhs == "bfi_e1_1_l" & parest$rhs == "bfi_e1_1"], .8
    # )
    # cors <- sem.cor(
    #   BFIGritHope, cfa_fit[1:2], items = paste0("bfi_e1_", 1:2),
    #   item_loadings = c(.8, .7)
    # )
    # parest1 <- lavaan::parameterestimates(cors$fit$grit_p.bfi_e1_1)
    # expect_equal(
    #   parest$est[parest$lhs == "bfi_e1_1_l" & parest$rhs == "bfi_e1_1"], .8
    # )
    # parest <- lavaan::parameterestimates(cors$fit$grit_p.bfi_e1_2)
    # expect_equal(
    #   parest$est[parest$lhs == "bfi_e1_2_l" & parest$rhs == "bfi_e1_2"], .7
    # )
  }
)
test_that(
  "Works with 'item_rel' set",
  {
    cors <- sem.cor(
      BFIGritHope, cfa_fit[1:2], items = paste0("bfi_e1_", 1:2),
      item_rel = .7
    )
    parest <- parameterEstimates(cors$fit$grit_p.bfi_e1_1, standardized = T)
    expect_equal(round(parest$std.all[parest$label == "uv"], 5), 1 - .7)
    cors <- sem.cor(
      BFIGritHope, cfa_fit[1:2], items = paste0("bfi_e1_", 1:2),
      item_rel = c(.8, .65)
    )
    parest1 <- parameterEstimates(cors$fit$grit_p.bfi_e1_1, standardized = T)
    expect_equal(round(parest1$std.all[parest1$label == "uv"], 5), 1 - .8)
    parest2 <- parameterEstimates(cors$fit$grit_p.bfi_e1_2, standardized = T)
    expect_equal(round(parest2$std.all[parest2$label == "uv"], 5), 1 - .65)
  }
)
test_that(
  "Invalid 'item_rel' values",
  {
    expect_error(
      sem.cor(
        BFIGritHope, cfa_fit[1:2], items = paste0("bfi_e1_", 1:2),
        item_rel = 1.01
      ),
      "'item_rel' must be a single value between 0 and 1"
    )
    expect_error(
      sem.cor(
        BFIGritHope, cfa_fit[1:2], items = paste0("bfi_e1_", 1:2),
        item_rel = -.01
      ),
      "'item_rel' must be a single value between 0 and 1"
    )
  }
)
test_that(
  "'item_rel' length != items length",
  {
    expect_error(
      sem.cor(
        BFIGritHope, cfa_fit[1:2], items = paste0("bfi_e1_", 1:2),
        item_rel = c(.65, .7, .75)
      ),
      "'item_rel' must be.*length equal to the length of 'items'"
    )
  }
)
test_that(
  "Fitted objects rather than lists",
  {
    cors <- expect_no_error(
      sem.cor(BFIGritHope, cfa_fit[[1]], cfa_fit[[2]], nagy = FALSE)
    )
    expect_equal(colnames(cors$cor_mat), "grit_c")
    expect_equal(rownames(cors$cor_mat), "grit_p")
  }
)
# test_that(
#   "'item_loadings' specified and not equal to 1 or length of 'items'.",
#   {
#     expect_error(
#       sem.cor(
#         BFIGritHope, cfa_fit,
#         items = paste0("bfi_c1_", 1:4), item_loadings = 1:3 * .3
#       ),
#       "'item_loadings' must be either 'NULL', length 1, or length equal"
#     )
#   }
# )
test_that(
  "Same CFA included in 'fit_y' and 'fit_x'",
  {
    expect_error(
      sem.cor(BFIGritHope, cfa_fit[1:2], cfa_fit[2:4], nagy = FALSE),
      "Have you included the same latent variable twice"
    )
  }
)
test_that(
  "'ordered' used in input models",
  {
    cfa_fit_ord <- cfa.from.keys(
      keys[1:2], BFIGritHope, fit_save = FALSE, ordered = names(BFIGritHope)
    )$fit
    expect_error(
      sem.cor(BFIGritHope, cfa_fit_ord, nagy = FALSE),
      "The 'fit_y' model including '.*' includes ordinal variables"
    )
    expect_error(
      sem.cor(BFIGritHope, cfa_fit[3:4], cfa_fit_ord, nagy = FALSE),
      "The 'fit_x' model including '.*' includes ordinal variables"
    )
    expect_error(
      sem.cor(BFIGritHope, cfa_fit_ord),
      "The 'fit_y' model including '.*' includes ordinal variables"
    )
    expect_error(
      sem.cor(BFIGritHope, cfa_fit[3:4], cfa_fit_ord),
      "The 'fit_x' model including '.*' includes ordinal variables"
    )
  }
)
test_that(
  "Correlated residuals in input",
  {
    extra <- sapply(keys[3:4], function(x) paste(x[1], "~~", x[2]))
    fit_y <- cfa.from.keys(keys[3:4], BFIGritHope, extra)$fit
    # nagy = TRUE
    cors <- sem.cor(BFIGritHope, fit_y)
    pars <- parameterEstimates(cors$fit[[1]])
    expect_equal(
      sum(
        pars$lhs == keys[[3]][1] & pars$op == "~~" & pars$rhs == keys[[3]][2]
      ),
      1
    )
    expect_equal(
      sum(
        pars$lhs == keys[[4]][1] & pars$op == "~~" & pars$rhs == keys[[4]][2]
      ),
      1
    )
    # nagy = FALSE
    cors <- sem.cor(BFIGritHope, fit_y, nagy = FALSE)
    pars <- parameterEstimates(cors$fit[[1]], remove_step1 = FALSE)
    expect_equal(
      sum(
        pars$lhs == keys[[3]][1] & pars$op == "~~" & pars$rhs == keys[[3]][2]
      ),
      1
    )
    expect_equal(
      sum(
        pars$lhs == keys[[4]][1] & pars$op == "~~" & pars$rhs == keys[[4]][2]
      ),
      1
    )
    # With an item
    # nagy = TRUE
    cors <- sem.cor(BFIGritHope, fit_y, items = "bfi_c2_2")
    pars <- parameterEstimates(cors$fit[[1]])
    expect_equal(
      sum(
        pars$lhs == keys[[3]][1] & pars$op == "~~" & pars$rhs == keys[[3]][2]
      ),
      1
    )
    pars <- parameterEstimates(cors$fit[[2]])
    expect_equal(
      sum(
        pars$lhs == keys[[4]][1] & pars$op == "~~" & pars$rhs == keys[[4]][2]
      ),
      1
    )
    # nagy = FALSE
    cors <- sem.cor(BFIGritHope, fit_y, nagy = FALSE, items = "bfi_c2_2")
    pars <- parameterEstimates(cors$fit[[1]], remove_step1 = FALSE)
    expect_equal(
      sum(
        pars$lhs == keys[[3]][1] & pars$op == "~~" & pars$rhs == keys[[3]][2]
      ),
      1
    )
    pars <- parameterEstimates(cors$fit[[2]], remove_step1 = FALSE)
    expect_equal(
      sum(
        pars$lhs == keys[[4]][1] & pars$op == "~~" & pars$rhs == keys[[4]][2]
      ),
      1
    )
  }
)
test_that(
  "Overlapping names",
  {
    keys <- keys
    names(keys) <- c("B", "C", "AB", "CD")
    cfa_fit <- cfa.from.keys(keys, BFIGritHope, fit_save = FALSE)$fit
    cors <- expect_no_error(sem.cor(BFIGritHope, cfa_fit, nagy = FALSE))
    expect_true(
      length(cors$cor_mat[1, 2]) == 1 & is.numeric(cors$cor_mat[1, 2])
    )
    cors <- expect_no_error(
      sem.cor(BFIGritHope, cfa_fit[1:2], cfa_fit[3:4], nagy = FALSE)
    )
    expect_true(
      length(cors$cor_mat[1, 2]) == 1 & is.numeric(cors$cor_mat[1, 2])
    )
  }
)
test_that(
  "Reversed items in scale",
  {
    data <- BFIGritHope
    data[grep(paste0("grit_c_[1-3]"), names(data))] <-
      6 - data[grep(paste0("grit_c_[1-3]"), names(data))]
    cfa_fit <- cfa_fit
    mod <- paste(
      "grit_c =~ start(-.5) * grit_c_1 + start(-.5) * grit_c_2 +",
      "start(- .5) * grit_c_3 + start(.5) * grit_c_4 + start(.5) * grit_c_5 +",
      "start(.5) * grit_c_6"
    )
    cfa_fit$grit_c <- lavaan::cfa(mod, data, std.lv = TRUE)
    cors <- sem.cor(data, cfa_fit[1:2])
    expect_true(cors$cor_mat["grit_c", "grit_p"] > 0)
  }
)
test_that(
  "2 item CFA as input",
  {
    keys_short <- keys[3:4]
    keys_short[[1]] <- keys_short[[1]][1:2]
    cfa_fit <- suppressWarnings(cfa.from.keys(keys_short, BFIGritHope))
    # cors <-
    expect_error(
      sem.cor(BFIGritHope, cfa_fit$fit, nagy = FALSE),
      "fewer than 3 items, which is currently not supported"
    )
    # expect_equal(nrow(cors$cor_mat), 2)
    expect_error(
      sem.cor(BFIGritHope, cfa_fit$fit[2], cfa_fit$fit[1], nagy = FALSE),
      "fewer than 3 items, which is currently not supported"
    )
  }
)
test_that(
  "Changing conf_level works",
  {
    cors9 <- sem.cor(BFIGritHope, cfa_fit, nagy = FALSE, conf_level = .9)
    cors95 <- sem.cor(BFIGritHope, cfa_fit, nagy = FALSE)
    expect_all_true(
      cors95$ci$ci_lower[cors95$ci$ci_lower != 1] <
        cors9$ci$ci_lower[cors9$ci$ci_lower != 1]
    )
    expect_all_true(
      cors95$ci$ci_upper[cors95$ci$ci_upper != 1] >
        cors9$ci$ci_upper[cors9$ci$ci_upper != 1]
    )
  }
)
test_that(
  "conf_level outside of range",
  {
    expect_error(
      sem.cor(BFIGritHope, cfa_fit, nagy = FALSE, conf_level = 1),
      "'conf_level' must be numeric between 0 and 1."
    )
    expect_error(
      sem.cor(BFIGritHope, cfa_fit, nagy = FALSE, conf_level = 0),
      "'conf_level' must be numeric between 0 and 1."
    )
  }
)
