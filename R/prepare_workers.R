#' Prepare the workers of a parallel computation
#'
#' The workers use the library paths of this session. The installed package
#' has to be of the version that is running here.
#'
#' @param cl Cluster of \code{\link[parallel]{makeCluster}}.
#' @param version Version of the package that the workers must load.
#'
#' @return \code{NULL}, invisibly; an error if a worker cannot load the
#'   package or loads another version.
#' @keywords internal
#' @noRd
prepare_workers <- function(cl,
                            version = unname(getNamespaceVersion("blindssd"))) {
  # a function of this namespace would load the package before the paths are
  # set
  ready <- function(paths, version) {
    .libPaths(paths)
    requireNamespace("blindssd", quietly = TRUE) &&
      identical(unname(getNamespaceVersion("blindssd")), version)
  }
  environment(ready) <- globalenv()
  ok <- parallel::clusterCall(cl, ready, .libPaths(), version)
  if (!all(unlist(ok))) {
    stop("The workers cannot load an installed blindssd of the same ",
         "version (", version, "). Install the package, or use ",
         "n_cores = 1.", call. = FALSE)
  }
  invisible(NULL)
}
