# semFromKeys (development version)

* Items included as single item X or Z variables in `r2.change()` are now correctly correlated with all other X and Z variables.
* `sem.cor()` now uses SAM (`lavaan::sam()`) instead of Burt's method when `nagy = FALSE`, resulting in unbiased standard errors, confidence intervals, and p-values. Users will be warned of the change once per session when running `sem.cor()` with `nagy = FALSE`.
* `r2.change()` now uses SAM instead of Burt's method. $\DeltaR^2$ results should be very similar, but structural parameter estimates will now have unbiased standard errors, confidence intervals, and p-values. Users will be warned of the change once per session when running `r2.change()`.
* `esem.from.mods()` now uses SAM instead of Burt's method for CFA models and uses a partial SAM method for bi-factor models. Users will be warned of the change once per session.
* `item_rel` has been added to `sem.cor()` and `r2.change()` to allow setting items' reliabilities for single-item indicators.
* The `lifecycle` package has been enabled for `semFromKeys`. The `efa_fit` argument in `esem.from.mods()` and the `item_loadings` argument in `sem.cor()` have been deprecated.
* Bi-factor support has been added to `sem.path()`.
* A warning has been added to `sem.cor()` when `nagy = TRUE`, letting users know that the default will change to `nagy = FALSE` not before 31-03-2027.
* Confidence interval levels can now be adjusted in structural models with the `conf_level` argument.
* Specification of `est` now allows different estimators for models with and without ordinal variables (principally for `r2.change()`).
* Cache can now be searched with the new `cache.search()` function.
* Code in 'extra' in `cfa.from.keys()` no longer occasionally causes the function to fail with an obtuse error.
* Code in 'extra' longer than 1 line is now correctly added to model code in `r2.change()`.
* Code in 'extra' in `r2.change` including variables that are not in the model is now excluded with a warning instead of causing an error.
* Constraints now work when included in `extra` in `r2.change()`.
* Many warnings have been added various potential uses of `extra` in `r2.change()`.
* Correlated residuals are now excluded from structural output for `r2.change()`.
* Legacy saved parameter estimate objects are now found by both `check.cache()` and `sem.check()`, instead of just `check.cache()`, avoiding an error.
* `cache.setup()` and `cache.clean()` are now included in the same help file.
* Suppressed the warning, "Browne's test is not available (yet) when non-linear equality constraints are involved", that occurred for all models with standard options in `sem.cor()` and that was not useful to `semFromKeys` users.
* The `sem.path()` title is now correct.

# semFromKeys 0.6.0

* Added the `r2.change` function.
* Added the `progress` argument that allows most progress messages to be suppressed.
* Updated warning and error message handling to use `withCallingHandlers` so warnings and errors can still be connected to the model that caused the issue when `progress = FALSE`.
* Updated README.
* Updated examples to make them a little easier to follow.
* Added further info to the `BFIGritHope` data description.
* Fixed a minor issue when some fit statistics could not be calculated.

# semFromKeys 0.5.6

* Fixed a bug which caused `sem.cor` to fail with multi-factor measurement models and items.
* Entering a vector of items instead of a keys list in `cfa.from.keys` or `esem.from.keys` will now work with a warning.
* Warnings generated during fit statistic calculations are now printed immediately so the model that caused them can be easily identified.
* Combined `esem.from.keys` and `esem.from.mods` documentation.
* Sections added to `sem.path` and `sem.cor` to make the documentation easier to parse.
* Added options to include correlated residuals in `cfa.from.keys`, `bifactor.from.keys`, `efa.from.keys`, and `esem.from.keys`.
* Support added for correlated residuals in `sem.cor` with `nagy = TRUE`.
* CFA inputs into `sem.cor` with 2 items will now automatically switch to Burt's method to avoid negative degrees of freedom.

# semFromKeys 0.5.5

* Added (partial) support for bi-factor and correlated factor models to `sem.cor`.
* Fixed a bug where `bifactor.from.keys` failed if all general factors had the same number of items.

# semFromKeys 0.5.4

* Removed `rstudioapi` from Suggests as it is no longer used.
* Fixed a couple of small issues in the README file.
* Fixed an issue whereby correlations could be inverted in `sem.cor` when `nagy = TRUE`.
* Fixed a bug where correlations were not correctly selected into the matrix when `fit_x` was specified in `sem.cor`.

# semFromKeys 0.5.3

* Added p-values to `sem.cor` output.
* Added `name` as an option for finding files to clean from the cache in `cache.clean`.
* Fixed a bug where correlated residuals in `sem.cor` input where causing an unexpected error.
* Fixed a bug whereby pattern matching to select correlations for cells in `sem.cor` could match more than one correlation, resulting in an error.
* Switched `cache.clean` from using `unlink` to using `remove.files` to negate a bug in `cache.clean` whereby directories were sometimes not removed.
* Cache directories should now match when running `cache.setup()` in interactive and non-interactive sessions.

# semFromKeys 0.5.2

* Added item residual correlations to `sem.cor` output.
* Simplified how `items` works in `sem.cor`.
* Changed `efa.from.keys` output to not have the unnecessary third layer (e.g., `fit$fit$efa` became `fit$fit`).

# semFromKeys 0.5.1

* Added `ordered` as an argument for measurement model functions.

# semFromKeys 0.5.0

* Added the `esem.from.keys` function, which takes EFA and CFA keys to run ESEM.

# semFromKeys 0.4.0

* Added the `sem.path` function, which takes CFA outputs and SEM path code to run an SEM model.

# semFromKeys 0.3.3

* Fixed a bug in `sem.cor()` whereby variable names were not correctly extracted when '.'s were included in the name.
* Added a missing error check, such that cryptic, "missing variables" errors would not appear in `sem.check()` due to mismatched `mods` and `keys_s` names.

# semFromKeys 0.3.2

* Fixed a bug for length 1 `cfa_fit` and `bif_fit` in `esem.from.mods`.
* Updated `esem.from.mods` documentation.

# semFromKeys 0.3.1

* Fixed minor bugs in two esem.from.mods error messages.

# semFromKeys 0.3.0

* Added the `sem.cor()` function, which takes CFA outputs and produces a correlation matrix between latent variables and, optionally, single items.

# semFromKeys 0.2.4

* Updated `cache.clean()` to only work in non-interactive sessions when `interactive = FALSE`.
* Changed `cache.setup()` and `cache.clean()` examples to `\dontrun` to prevent saved elements from remaining after CRAN checks of `\donttest`.

# semFromKeys 0.2.3

* Fixed esem.from.mods returning an empty `fit_measures` entry when `fit_save = FALSE`.

# semFromKeys 0.2.2

* Fixed the option issue that remained at the last CRAN submission (in esem.from.mods.R).
* Default cache directory now includes a subdirectory of the project name if run within an RStudio project.

# semFromKeys 0.2.1

* Fixed issues in initial CRAN submission.
* Changed setting an option for cache to using an environment variable.
* Added a reference to Description.

# semFromKeys 0.2.0

* Initial CRAN version.

# semFromKeys 0.1.1

* Added caching with `cache.setup()` and `cache.clean()` for use with
`save_out = TRUE` and `check = TRUE`.

# semFromKeys 0.1.0

* Initial github version.
