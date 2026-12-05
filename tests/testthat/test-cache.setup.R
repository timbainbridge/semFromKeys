test_that(
  "Cache location invalid",
  {
    expect_error(
      cache.setup(c("tests/testthat/cache", "tests/testhtat/invalid")),
      "the condition has length > 1"
    )
    expect_error(
      cache.setup(42), "'location' is not a length 1 character vector"
    )
  }
)
test_that(
  "Cache projectname invalid",
  {
    expect_error(
      cache.setup(
        projectname = c("tests/testthat/cache", "tests/testhtat/invalid")
      ),
      "'projectname' is not a length 1 character vector"
    )
    expect_error(
      cache.setup(projectname = 42),
      "'projectname' is not a length 1 character vector"
    )
  }
)
test_that(
  "'cache.search' works",
  {
    cache_dir <- cache.setup("tests/testthat/cache")
    name <- "cfa"
    cfa_fit <- cfa.from.keys(
      keys, BFIGritHope, fit_save = TRUE, fit_measures = "CFI",
      name = name, check = TRUE, save_out = TRUE
    )
    expect_message(
      cache.search(), "conf.*fit.*fit.*hash.*mod.*par.rds.*params"
    )
    cache.clean(0, interactive = FALSE)
  }
)
