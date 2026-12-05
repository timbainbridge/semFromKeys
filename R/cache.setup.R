#' Sets up and clean a cache directory for storing model inputs and outputs
#'
#' Using `save_out = TRUE` or `check = TRUE` from various `semFromKeys`
#' functions requires a cache directory to save model objects to or to check
#' against.
#' `cache.setup()` sets up a cache directory for these files to be saved in;
#' `cache.clean()` cleans the cache directory of obsolete or unneeded files;
#' `cache.search()` shows files saved in the current cache directory (if set).
#'
#' `cache.setup()` needs to be run once after the environment is cleared
#' whenever a cache directory is required.
#'
#' @param location
#' The cache location to save model objects to to enable checking.
#' If `location = "user"` (default, recommended if unsure),
#' then the system's default cache location is used.
#' If any other string is used a folder will be created within either the
#' [getwd] directory or,
#' if available, within the directory identified by [here::here].
#' @param projectname
#' The project name to use or `NULL` for auto-detection.
#' Only relevant if `location = "user"`.
#' @param interactive
#' Logical.
#' For `cache.setup()`, `TRUE` indicates that confirmation will be required
#' before a cache directory is set *if* the default location is not used and
#' `FALSE` indicates that a cache directory will be set without confirmation.
#' For `cache.clean()`, `TRUE` indicates that confirmation will be required
#' before files are deleted and `FALSE` indicates that files will be deleted
#' without requiring confirmation.
#' Defaults to `TRUE`.
#' @param older_than
#' A positive number indicating number of days (fractions allowed).
#' Files with older modification times than this will be deleted
#' after confirmation if `interactive = TRUE` or without confirmation if
#' `interactive = FALSE`.
#' At least one of `older_than` and `name` must be set.
#' @param name
#' A character indicating a model name.
#' Files associated with a model of that name will be deleted after confirmation
#' if `interactive = TRUE` or without confirmation if `interactive = FALSE`.
#' At least one of `older_than` and `name` must be set.
#'
#' @return
#' `cache.setup()` returns the cache directory path (invisibly).
#' `cache.clean()` returns `NULL` (invisibly).
#'
#' @details
#' `semFromKeys` functions have options to save inputs and outputs to save time
#' running identical models more than once.
#' This feature requires some way to know where you would like to save the
#' files while avoiding writing to a location on your computer without your
#' permission.
#' Therefore, `cache.setup()` must be run prior to running any models with
#' `check = TRUE` or `save_out = TRUE` to ensure that you know *that* files are
#' being saved and *where* files are being saved.
#' The function temporarily sets a hidden environment variable '.cache_env',
#' which will be removed whenever the global environment is cleared.
#'
#' Once a cache directory has been set and files have been saved,
#' `cache.clean()` can be used to clean the directory based on options specified
#' in the function call, and `cache.search()` can be used to find files that
#' have been saved to the current cache directory.
#'
#' Files saved in a typical `semFromKeys` function when `save_out = TRUE`
#' include:
#' * the fitted lavaan objects, `[name]_fit.rds`;
#' * the models' parameter estimates, `[name]_par.rds`;
#' * the models' fit statistics, `[name]_fit_m.rds`;
#' * the models' lavaan code, `[name]_mod.rds`;
#' * hashes of the data, `[name]_hash.rds` (uniquely identifying the dataset);
#' and
#' * the confidence level, `[name]_conf_level.rds`.
#'
#' `[name]` indicates the value entered for the 'name' argument in the function
#' call that ran the models.
#'
#' @section cache.setup:
#'
#' By default, `cache.setup()` creates the cache directory in the standard cache
#' directory for the operating system being used, appended by
#' `semFromKeys/[projectname]`.
#' The system's default cache directory is determined by [tools::R_user_dir()]
#' with `which = "cache"`.
#' By default, `projectname` will be auto-detected using the last directory from
#' [here::here()], if available, or [getwd()], if not.
#' Alternatively, `projectname` can be set manually by specifying with the
#' `projectname` argument.
#'
#' To use a location within the current working directory structure, the
#' desired location should be specified with the `location` argument.
#' This will create a directory matching `location` within the current directory
#' structure with [here::here], if available, or [getwd], if not.
#' It is a relative path, so should not include directories above the current
#' working directory. If `interactive = TRUE` in an interactive session, you
#' will be asked to confirm the cache location in this case.
#'
#' To ensure that R knows what the cache directory is, a hidden environment
#' variable containing the information---`.cache_env`---is saved within the
#' working environment. Other functions from the package will look for and use
#' `.cache_env` to identify the cache directory.
#' As a result, whenever the working environment is cleared (e.g., upon closing
#' RStudio) or whenever the `.cache_env` is otherwise removed, `cache.setup()`
#' will need to be re-run before the cache functionality will work, regardless
#' of the status of any recently used cache directories.
#'
#' The function relies on code that was unavailable in versions of R prior to
#' version 4.0, so anyone using an earlier version of R will either have to
#' update R or forgo the caching functionality.
#'
#' Functions that directly or indirectly might require a cache directory are:
#' [cfa.from.keys], [bifactor.from.keys], [efa.from.keys], [esem.from.mods],
#' [esem.from.keys], [sem.cor], [sem.path], and [sem.check].
#'
#' @section cache.clean:
#'
#' `cache.clean()` cleans a cache directory set with `cache.setup()`.
#' It only deletes files saved with `semFromKeys` functions and empty
#' sub-directories within the cache directory.
#' If a cache directory is not set, then the function will abort with an error;
#' if the wrong cache directory is set then `cache.clean()` may find files in
#' the wrongly set cache directory, which could result in `semFromKeys` files
#' being accidentally deleted.
#'
#' `cache.clean()` is interactive if run in an interactive session with
#' `interactive = TRUE`, so it will ask for confirmation before deleting
#' anything.
#' It is recommended to run interactively whenever feasible.
#' An error will occur if attempting to run in a non-interactive
#' session without setting `interactive = FALSE`.
#'
#'`name` finds files using [grep()].
#' This means that model names with '.' will match anything where the '.' is in
#' the string.
#' Thus, `a.1` will match `a_1`, `a11`, `ab1`, etc.
#' This can also be used to easily match all files in the cache directory (with
#' creation dates older than `older_than` if specified) by specifying
#' `name = '.*'`, which indicates anything ('.') matched any number of times
#' ('*').
#' Recall, however, that the function only matches outputs created by
#' `semFromKeys` functions, so if files have been added to the cache directory
#' that do not match `semFromKeys` outputs, these will not be selected for
#' deletion, even if `name = '.*'`.
#'
#' If both `older_than` and `name` are specified then both have to be matched
#' for files to be selected for deletion.
#'
#' `semFromKeys` has no way to know what directories you have specified as the
#' cache in the past and cannot clean up unknown former cache directories.
#' Therefore, it is recommended that you use either the default location or
#' the same location for all models within the same project.
#' Either of these will enable easy detection, so that unneeded cached files
#' can be found and deleted.
#'
#' @section cache.search:
#'
#' `cache.search()` functions similarly to `cache.clean()` except instead of
#' deleting files it simply prints the files to the console.
#'
#' @seealso
#' All `semFromKeys` modelling functions can use cache directories, including
#' [cfa.from.keys()], [bifactor.from.keys()], [efa.from.keys()], [sem.cor()],
#' [esem.from.keys()], [esem.from.mods()], and [sem.path()].
#'
#' The default cache location for the OS is determined with [tools::R_user_dir].
#'
#' The current directory is determined with [here::here()] (if available), or
#' [getwd()] otherwise.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'   # Setup a cache directory
#'   cache.setup()
#'   # Now code with check = TRUE or save_out = TRUE will work, e.g.,
#'   # Create CFA keys
#'   keys0 <- c("grit_c", "grit_p", "hope_a", "hope_p")
#'   keys <- sapply(
#'     keys0, function(x) names(BFIGritHope)[grep(x, names(BFIGritHope))]
#'   )
#'   # Run models
#'   cfa_fit <- cfa.from.keys(
#'     keys, BFIGritHope, fit_save = TRUE, check = TRUE, save_out = TRUE
#'   )
#'   # Check that models are not run again.
#'   cfa_fit <- cfa.from.keys(
#'     keys, BFIGritHope, fit_save = TRUE, check = TRUE, save_out = TRUE
#'   )
#'
#'   # The cache.clean lines are commented out so you do not inadvertently
#'   # delete any models created with your own code in the same cache directory.
#'
#'   # cache.clean(30)  # Delete files not modified in the last 30 days.
#'   # cache.clean(60/86400)  # Delete files not modified in the last minute.
#'   # Delete all files matching those created by the package in the current
#'   # cache directory and subdirectories without confirmation.
#'   # cache.clean(0, interactive = FALSE)
#' }

cache.setup <- function(
    location = "user", projectname = NULL, interactive = TRUE
  ) {
  if (getRversion() < "4.0") {
    stop(
      paste0(
        "Setting up cache requires R >= 4.0. ",
        "Your system is currently running version ", getRversion(), ". ",
        "Please update your R version or use 'check = FALSE' and ",
        "'save_out = FALSE' for all function calls with these options."
      )
    )
  }
  if (!is.character(location)) {
    stop("'location' is not a length 1 character vector")
  }
  if (location == "user") {
    if (!is.null(projectname)) {
      if (!is.character(projectname) | length(projectname) != 1) {
        stop("'projectname' is not a length 1 character vector")
      }
      cache_dir <- tools::R_user_dir(
        paste0("semFromKeys/", projectname), which = "cache"
      )
    } else {
      if (!requireNamespace("here")) {
        projectname <- basename(here::here())
      } else {
        projectname <- basename(getwd())
      }
      cache_dir <- tools::R_user_dir(
        paste0("semFromKeys/", projectname), which = "cache"
      )
    }
  } else {
    if (interactive & interactive()) {
      if (requireNamespace("here")) {
        message(
          paste0(
            "The cache director will be set as: '",
            here::here(location), "'."
          )
        )
        response <- readline("Continue? (y/n): ")
      } else {
        message(
          paste0(
            "The cache director will be set as: ",
            file.path(getwd(), location), "."
          )
        )
        response <- readline("Continue? (y/n): ")
      }
      if (tolower(substr(response, 1, 1)) != "y") {
        message("Cancelled. Cache director not set.")
        return(invisible(NULL))
      }
    }
    if (requireNamespace("here")) {
      cache_dir <- paste0(here::here(), "/", location)
    } else {
      cache_dir <- paste0(getwd(), "/", location)
    }
  }
  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)
  if (!exists(".cache_env", mode = "environment", envir = parent.frame(1))) {
    assign(".cache_env", new.env(parent = emptyenv()), envir = parent.frame(1))
  }
  assign(
    "cache_dir", cache_dir, envir = get(".cache_env", envir = parent.frame(1))
  )
  message(paste0("The cache directory is set as: '", cache_dir, "'."))
  return(invisible(cache_dir))
}

#' @rdname cache.setup
#' @export cache.clean

cache.clean <- function(older_than = NULL, name = NULL, interactive = TRUE) {
  # Check interactive == F if not interactive
  if (!interactive() & interactive) {
    stop(
      paste(
        "Running 'cache.clean' in a non-interactive session with",
        "'interactive = TRUE' does not delete anything to prevent unexpected",
        "data loss.",
        "If you want to clean the cache in a non non-interactive session,",
        "please set 'interactive = FALSE'."
      )
    )
  }
  if (is.null(older_than) & is.null(name)) {
    stop(
      paste(
        "Please specify a value for 'older_than' or 'name'.",
        "To delete all files, set 'older_than = 0'."
      )
    )
  }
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
        "A cache directory is not configured so cannot be cleaned.",
        "Use the 'cache.setup()' function to configure a directory to clean."
      )
    )
  }
  cache_dir <- get("cache_dir", envir = get(".cache_env", envir = env))
  files0 <- file.info(
    list.files(cache_dir, full.names = TRUE, recursive = TRUE)
  )
  files <- rownames(files0)
  if (!is.null(older_than)) {
    cutoff <- Sys.time() - (older_than * 86400)  # convert days to seconds
    files_time <- files[
      files0$mtime < cutoff &
        # Don't delete files that the package doesn't save.
        grepl("_(fit(|_m)|par(|_std|ams)|mod|hash|dr2|conf_level).rds$", files)
    ]
  }
  if (!is.null(name)) {
    files_name <- files[
      grep(
        paste0(
          "/", paste0(name, "(|_(b|c))"),
          "/", name, "_(fit(|_m)|par(|_std|ams)|mod|hash|dr2|conf_level).rds$"
        ),
        files
      )
    ]
  }
  if (is.null(older_than)) {
    files_del <- files_name
  } else if (is.null(name)) {
    files_del <- files_time
  } else {
    files_del <- files[files %in% files_name & files %in% files_time]
  }
  if (length(files_del) == 0) {
    message("No files to delete.")
  } else {
    if (interactive) {
      message(
        paste0(
          "About to delete the following ", length(files_del),
          " file(s) from\n '",
          cache_dir, "':\n\n  ",
          paste0(
            sub(paste0(cache_dir, ".*/"), "", files_del), collapse = "\n  "
          )
        )
      )
      response <- readline("Continue? (y/n): ")
      if (tolower(substr(response, 1, 1)) != "y") {
        message("Cancelled.")
        return(invisible(NULL))
      }
    }
    # Delete files
    file.remove(files_del)
    message(paste("Deleted", length(files_del), "file(s)."))
  }
  dirs <- list.dirs(cache_dir, full.names = TRUE, recursive = TRUE)
  dirs_empty <- sapply(
    dirs,
    function(x) {
      tmp <- list.files(x, full.names = TRUE, recursive = TRUE)
      length(tmp) == 0
    }
  )
  dirs_del <- dirs[dirs_empty]
  dirs_del <- dirs_del[-1]  # Don't delete parent (i.e., cache_dir)
  if (length(dirs_del) > 0) {
    if (interactive) {
      message(
        paste0(
          "\nAbout to delete the following ", length(dirs_del),
          " empty directories from\n '",
          cache_dir, "':\n\n  ",
          paste0(
            sub(paste0(cache_dir, ".*/"), "", dirs_del), collapse = "\n  "
          )
        )
      )
      response <- readline("Continue? (y/n): ")
      if (tolower(substr(response, 1, 1)) != "y") {
        message("Cancelled.")
        return(invisible(NULL))
      }
    }
    # Delete empty directories
    file.remove(dirs_del)
    message(paste("Deleted", length(dirs_del), "empty directories."))
  }
  if (length(list.files(cache_dir, full.names = TRUE, recursive = TRUE)) > 0) {
    return(invisible(NULL))
  }
  if (interactive) {
    message(paste0("The top cache directory, '", cache_dir, "', is empty."))
    response <- readline(
      paste(
        "Do you want to delete it?",
        "Doing so will unset the cache directory (y/n): "
      )
    )
    if (tolower(substr(response, 1, 1)) != "y") {
      message("Cancelled.")
      return(invisible(NULL))
    }
  }
  file.remove(cache_dir)
  rm(.cache_env, envir = env)
  message(
    paste0(
      "The cache directory ('", cache_dir, "') has been deleted.\n",
      "To use 'check = TRUE' or 'save_out = TRUE',",
      "'cache.setup()' will have to be reinitiated."
    )
  )
  return(invisible(NULL))
}

#' @rdname cache.setup
#' @export cache.search

cache.search <- function(name = NULL, older_than = NULL) {
  found <- FALSE
  for (i in 1:5) {
    env <- parent.frame(i)
    if (exists(".cache_env", envir = env)) {
      found <- TRUE
      break
    }
  }
  if (!found) {
    warning(
      paste(
        "A cache directory is not configured so cannot be searched.",
        "Use the 'cache.setup()' function to configure a directory to search."
      )
    )
    return(invisible(NULL))
  }
  cache_dir <- get("cache_dir", envir = get(".cache_env", envir = env))
  files0 <- file.info(
    list.files(cache_dir, full.names = TRUE, recursive = TRUE)
  )
  files <- rownames(files0)
  if (!is.null(older_than)) {
    cutoff <- Sys.time() - (older_than * 86400)  # convert days to seconds
    files_time <- files[
      files0$mtime < cutoff &
        # Don't show files that the package doesn't save.
        grepl("_(fit(|_m)|par(|_std|ams)|mod|hash|dr2|conf_level).rds$", files)
    ]
  }
  if (!is.null(name)) {
    files_name <- files[
      grep(
        paste0(
          "/", paste0(name, "(|_(b|c))"),
          "/", name, "_(fit(|_m)|par(|_std|ams)|mod|hash|dr2|conf_level).rds$"
        ),
        files
      )
    ]
  }
  if (is.null(older_than) & is.null(name)) {
    files_show <- files
    if (length(files_show) == 0) {
      message("There are no 'semFromKeys' files in the cache directory.")
      return(invisible(NULL))
    }
  } else if (is.null(older_than)) {
    files_show <- files_name
    if (length(files_show) == 0) {
      message("No files in the cache directory match ", name, ".")
      return(invisible(NULL))
    }
  } else if (is.null(name)) {
    files_show <- files_time
    if (length(files_show) == 0) {
      message(
        "No files in the cache directory are older than ", older_than, " days."
      )
      return(invisible(NULL))
    }
  } else {
    files_show <- files[files %in% files_name & files %in% files_time]
    if (length(files_show) == 0) {
      message(
        paste(
          "No files in the cache directory match", name, "and are older than",
          older_than, "days."
        )
      )
      return(invisible(NULL))
    }
  }
  message(
    paste0(
      "The following ", length(files_show)," file(s), matching the search ",
      "criteria, were found in\n '", cache_dir, "':\n\n  ",
      paste0(
        sub(paste0(cache_dir, ".*/"), "", files_show), collapse = "\n  "
      )
    )
  )
  return(invisible(NULL))
}
