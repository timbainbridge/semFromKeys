test_that(
  "Test normal behaviour when fit_save = FALSE",
  {
    efa_fit <-
      efa.from.keys(keys_e, BFIGritHope, check = FALSE, fit_save = FALSE)
    expect_equal(length(efa_fit), 2)
    expect_true(inherits(efa_fit$par, "lavaan.data.frame"))
    expect_true(inherits(efa_fit$fit, "lavaan"))
  }
)
test_that(
  "Test normal behaviour when orthogonal = TRUE",
  {
    efa_fit <- efa.from.keys(
      keys_e, BFIGritHope, check = FALSE, fit_save = FALSE, orthogonal = TRUE
    )
    expect_equal(length(efa_fit), 2)
    expect_true(inherits(efa_fit$par, "lavaan.data.frame"))
    expect_true(inherits(efa_fit$fit, "lavaan"))
    # Check orthogonal
    expect_equal(
      sum(
        abs(
          efa_fit$par$est[
            grepl(
              paste0("^", names(keys_e), "$", collapse = "|"),
              efa_fit$par$lhs
            ) &
              efa_fit$par$op == "~~" &
              efa_fit$par$lhs != efa_fit$par$rhs
          ] > 10e-10
        )
      ),
      0
    )
  }
)
test_that(
  "Test normal behaviour when fit_save = TRUE",
  {
    efa_fit <- efa.from.keys(
      keys_e, BFIGritHope, check = FALSE, fit_save = TRUE
    )
    expect_equal(length(efa_fit), 3)
    expect_true(inherits(efa_fit$par, "lavaan.data.frame"))
    expect_true(inherits(efa_fit$fit, "lavaan"))
  }
)
test_that(
  "Test normal behaviour when variables are ordered",
  {
    dat <- as.data.frame(
      lapply(
        BFIGritHope[grep("bfi", names(BFIGritHope))],
        function(x) as.ordered(x)
      )
    )
    efa_fit <- efa.from.keys(keys_e, dat, ordered = names(dat), fit_save = TRUE)
    expect_equal(length(efa_fit), 3)
    expect_true(inherits(efa_fit$par, "lavaan.data.frame"))
    expect_true(inherits(efa_fit$fit, "lavaan"))
  }
)

# keys_e goes to keys_e in sem.check, not keys_s, so needs to be tested
test_that(
  "Misspecified keys",
  {
    keys_mistake <- keys_e
    keys_mistake$bfi_e[1] <- "mistake"
    expect_error(
      efa.from.keys(keys_mistake, BFIGritHope, check = FALSE, fit_save = FALSE),
      "items are in a key but they are not in 'data'"
    )
    expect_error(
      efa.from.keys(keys_e$bfi_e, BFIGritHope, check = FALSE, fit_save = FALSE),
      "'keys_e' is not a list"
    )
  }
)
test_that(
  "Keys with the same name",
  {
    keys_e_nm <- keys_e
    names(keys_e_nm)[1:2] <- "bfi_e"
    expect_error(
      efa.from.keys(keys_e_nm, BFIGritHope, check = FALSE, fit_save = FALSE),
      "two elements of 'keys_e' share the same name"
    )
  }
)
test_that(
  "Key of length 1 warning",
  {
    keys_l1 <- keys_e
    keys_l1$bfi_e <- keys_e$bfi_e[1]
    expect_warning(
      efa.from.keys(keys_l1, BFIGritHope, check = FALSE, fit_save = FALSE),
      "factors have only 1 item"
    )
  }
)
test_that(
  "Test running on 'check = TRUE' after changes to orthogonal",
  {
    cache_dir <- cache.setup("tests/testthat")
    check_fit <- efa.from.keys(
      keys_e, BFIGritHope, check = TRUE, save_out = TRUE, fit_save = TRUE
    )
    expect_message(
      efa.from.keys(
        keys, BFIGritHope, check = TRUE, save_out = FALSE, fit_save = TRUE,
        orthogonal = TRUE
      ),
      "1 / \\d"
    )
  }
)
test_that(
  "Non-logical orthogonal setting",
  {
    expect_error(
      efa.from.keys(
        keys_e, BFIGritHope, check = FALSE, fit_save = FALSE, orthogonal = 42
      )
    )
  }
)
test_that(
  "Test running on 'check = TRUE' after changes to est",
  {
    cache.setup("tests/testthat")
    check_fit <- efa.from.keys(
      keys_e, BFIGritHope, check = TRUE, save_out = TRUE, fit_save = TRUE
    )
    expect_message(
      efa.from.keys(
        keys_e, BFIGritHope, check = TRUE, save_out = FALSE, fit_save = TRUE,
        est = "MLR"
      ),
      "1 / \\d"
    )
  }
)
test_that(
  "Test ordered",
  {
    efa_fit <- efa.from.keys(
      keys_e, BFIGritHope, fit_save = FALSE, ordered = names(BFIGritHope)
    )
    expect_equal(length(efa_fit), 2)
    expect_true(inherits(efa_fit$par, "lavaan.data.frame"))
    expect_true(inherits(efa_fit$fit, "lavaan"))
  }
)
test_that(
  "Test normal behaviour with extra specified",
  {
    efa_fit <- efa.from.keys(
      keys_e, BFIGritHope, extra = "bfi_e1_1 ~~ bfi_c1_1", fit_save = FALSE
    )
    expect_equal(length(efa_fit), 2)
    expect_true(class(efa_fit$fit) == "lavaan")
    expect_true(class(efa_fit$par)[1] == "lavaan.data.frame")
  }
)
test_that(
  "Test errors with non-existant items specified in extra",
  {
    expect_error(
      efa.from.keys(
        keys_e, BFIGritHope, extra = "bfi_e1_1 ~~ helloWorld", fit_save = FALSE
      ),
      "found in 'extra' but do.* not match either a variable name"
    )
    expect_error(
      efa.from.keys(
        keys_e, BFIGritHope, extra = "foobar ~~ helloWorld", fit_save = FALSE
      ),
      "found in 'extra' but do.* not match either a variable name"
    )
  }
)
