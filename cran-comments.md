## Version 0.6.1 submission

### Notes

* Version 0.6.0 was the first version that included the `r2.change()` function. There were a couple of bugs on release, including an issue where including single-item (continuous) indicators were incorrectly unrelated to other predictors in the model with no errors or warnings. The bug is not too serious because individual item inclusion will likely be rare and the function is likely not being used much yet. However, it does warrant an update regardless of the number in the last 6 months. The issue has been fixed in 0.6.1.
* Many other noteworthy changes were made including adding a new function (`cache.search()`); changing various functions to use the Structural-After-Measurement (SAM) method; better treatment of `extra` code added to various functions; fixing a couple of other comparatively minor issues (see NEWS); and adding a few minor features (see NEWS).

## Version 0.6.0 submission

### R CMD check results

0 errors | 0 warnings | 0 notes

### Notes

* Added the `r2.change` function.
* Fixed a minor issue when some fit statistics could not be calculated
* Various minor updates (see NEWS)

## Version 0.5.6 submission

### R CMD check results

0 errors | 0 warnings | 0 notes

### Notes

* Fixed a bug whereby including items and a multi-factor measurement model as inputs in `sem.cor` would not work and added a neglected test to check it.
* A couple of small quality of life changes (see NEWS).
* Various added features (see NEWS).

## Version 0.5.5 submission

### R CMD check results

0 errors | 0 warnings | 0 notes

### Notes

* The main correlation matrix output of `sem.cor` was not correctly selecting correlations when `fit_x` was specified.
* `bifactor.from.keys` failed when all general factors had the same number of items.
* Correlations could occasionally be inverted in `sem.cor` when `nagy = TRUE`.
* `rstudioapi` was inadvertently left in 'suggests' for the last update despite no longer being used.
* A few small issues in the README were fixed.
* Some multi-factor models (e.g., bi-factor models) can now be used as inputs to `sem.cor`.

## Version 0.5.3 submission

### R CMD check results

0 errors | 0 warnings | 0 notes

### Notes

* Various mostly minor bug fixes prompted a relatively quick update. Bugs included:
    * Correlated residuals in model inputs in `sem.cor` input were causing an unexpected error;
    * Certain combinations of factor name selections in `sem.cor` could result in an unexpected error due to over-inclusive pattern matching;
    * `cache.clean` would sometimes fail to correctly remove empty folders;
    * `cache.setup` would create different cache directories in interactive and non-interactive sessions.
* A user request for p-values in `sem.cor` output was also added.
* The `name` argument was added to `cache.clean` to make it possible to remove particular sets of files much more easily.

## Version 0.5.2 submission

### R CMD check results

0 errors | 0 warnings | 0 notes

### Notes

* Fixed an important bug whereby the `sem.cor` function would fail if a factor name included a '.'.
* Added two functions (i.e., `sem.path` and `esem.from.keys`).
* Various updates to other functions (see NEWS.md since v0.3.0).

## 28-7-2026 submission

### Issue in \donttest 

* From https://cran.r-project.org/web/checks/check_results_semFromKeys.html.
* Found the following files/directories:
  '\~/.cache/R/semFromKeys' '\~/.cache/R/semFromKeys/cfa'
  '\~/.cache/R/semFromKeys/cfa/cfa_fit.rds'
  '\~/.cache/R/semFromKeys/cfa/cfa_fit_m.rds'
  '\~/.cache/R/semFromKeys/cfa/cfa_hash.rds'
  '\~/.cache/R/semFromKeys/cfa/cfa_mod.rds'
  '\~/.cache/R/semFromKeys/cfa/cfa_par.rds'
  '\~/.cache/R/semFromKeys/cfa/cfa_params.rds'

### R CMD check results

0 errors | 0 warnings | 0 notes

### Note

`setup.cache()` and `cache.clean()` create and set up, and clean a cache directory. The `\donttest` examples did not aggressively clean the cache, so model outputs remained when the examples were run. I could have fixed it by including an aggressive version of `cache.clean()` in the examples but, if a user has set up the same cache directory as the example, they may delete results stored there unintentionally because `interactive = FALSE` would have to be set to work in testing. Therefore, I have chosen to wrap the examples in `\dontrun` instead of `\donttest`, so the examples remain useful to users without risking deleting their data, while also passing CRAN's automated tests.
