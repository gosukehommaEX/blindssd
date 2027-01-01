test_that("prepare_workers() stops when the workers load another version", {
  cl <- parallel::makeCluster(1L)
  on.exit(parallel::stopCluster(cl))
  expect_error(prepare_workers(cl, "0.0.0.1"),
               "same version (0.0.0.1)", fixed = TRUE)
  # the version of the installed package (none is installed when the tests
  # run on the source code only)
  installed <- suppressWarnings(
    utils::packageDescription("blindssd", lib.loc = .libPaths(),
                              fields = "Version"))
  if (is.na(installed)) {
    expect_error(prepare_workers(cl), "same version")
  } else {
    expect_null(prepare_workers(cl, installed))
  }
})
