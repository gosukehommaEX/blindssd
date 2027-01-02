# Run the R code of the cheat sheet and draw its figures
# -----------------------------------------------------------------------------
#
# The cheat sheet, pkgdown/assets/cheatsheet/blindssd_cheatsheet.html, is a
# single HTML page that pkgdown copies to the site. This script checks the
# sheet against the package sources, evaluates every block of R code of the
# sheet, in order and in one environment, so that the code shown on the sheet
# is known to run, and draws the figures of the sheet from the objects that
# the code creates:
#
#   figures/posterior.png  plot(fit)
#   figures/boundary.png   plot(maxsprt)
#   figures/oc.png         plot(oc)
#   figures/compare.png    plot(comparison)
#
# The checks of the sheet stop with an error when the version on the sheet is
# not that of DESCRIPTION, when an exported function is not on the sheet, or
# when a link to a reference page, an article or a figure has no source file.
#
# Usage, from the package root, with the package and 'ggplot2' installed:
#
#   source("pkgdown/cheatsheet_figures.R")
#   res <- run_cheatsheet()
#
# The printed output of the code is discarded; the warnings are collected
# and returned with the files written. Run it before every update of the
# sheet, and after a change of the version number.
# -----------------------------------------------------------------------------

# The blocks of R code of the sheet, as text.
cheatsheet_code <- function(sheet) {
  page <- paste(readLines(sheet, warn = FALSE, encoding = "UTF-8"),
                collapse = "\n")
  m <- gregexpr('<pre><code class="language-r">[\\s\\S]*?</code></pre>',
                page, perl = TRUE)
  blocks <- regmatches(page, m)[[1]]
  blocks <- sub('^<pre><code class="language-r">', "", blocks)
  blocks <- sub("</code></pre>$", "", blocks)
  unescape <- function(x) {
    x <- gsub("&lt;", "<", x, fixed = TRUE)
    x <- gsub("&gt;", ">", x, fixed = TRUE)
    x <- gsub("&quot;", "\"", x, fixed = TRUE)
    gsub("&amp;", "&", x, fixed = TRUE)
  }
  vapply(blocks, unescape, character(1), USE.NAMES = FALSE)
}

# Problems of the sheet compared with the package sources: the version, the
# exported functions, and the links to reference pages, articles and figures.
cheatsheet_problems <- function(sheet, figures, root = ".") {
  page <- paste(readLines(sheet, warn = FALSE, encoding = "UTF-8"),
                collapse = "\n")
  found <- function(pattern) {
    m <- regmatches(page, gregexpr(pattern, page, perl = TRUE))[[1]]
    unique(sub(pattern, "\\1", m, perl = TRUE))
  }
  package <- read.dcf(file.path(root, "DESCRIPTION"))[1, "Package"]
  version <- read.dcf(file.path(root, "DESCRIPTION"))[1, "Version"]
  shown <- found(paste0(package, " ([0-9]+(?:[.][0-9]+)+)"))
  exported <- readLines(file.path(root, "NAMESPACE"), warn = FALSE)
  exported <- sub("^export[(](.*)[)]$", "\\1",
                  grep("^export[(]", exported, value = TRUE))
  named <- vapply(exported, function(f) {
    grepl(paste0("(?<![A-Za-z0-9_.])", f, "[(]"), page, perl = TRUE)
  }, logical(1))
  pages <- setdiff(found('"[.][.]/reference/([^"#]+)[.]html'), "index")
  articles <- setdiff(found('"[.][.]/articles/([^"#]+)[.]html'), "index")
  images <- found('src="figures/([^"]+)"')
  man <- file.path(root, "man", paste0(pages, ".Rd"))
  rmd <- file.path(root, "vignettes", paste0(articles, ".Rmd"))
  c(sprintf("version %s on the sheet, %s in DESCRIPTION",
            setdiff(shown, version), version),
    if (length(shown) == 0) "no version on the sheet",
    sprintf("%s() is not on the sheet", exported[!named]),
    sprintf("no reference page %s", pages[!file.exists(man)]),
    sprintf("no article %s", articles[!file.exists(rmd)]),
    sprintf("figure %s is not drawn by this script",
            setdiff(images, figures)),
    sprintf("figure %s is not on the sheet", setdiff(figures, images)))
}

# Lines of code that install packages or open a vignette are not run.
cheatsheet_skip <- function(code) {
  lines <- strsplit(code, "\n", fixed = TRUE)[[1]]
  skip <- grepl("install.packages(", lines, fixed = TRUE) |
    grepl("install_github(", lines, fixed = TRUE) |
    grepl("vignette(", lines, fixed = TRUE)
  paste(lines[!skip], collapse = "\n")
}

run_cheatsheet <- function(
    sheet = file.path("pkgdown", "assets", "cheatsheet",
                      "blindssd_cheatsheet.html"),
    fig_dir = file.path("pkgdown", "assets", "cheatsheet", "figures")) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("install the 'ggplot2' package first", call. = FALSE)
  }
  # Name of the object of the sheet and height of each figure.
  figures <- list(
    "posterior.png" = list(object = "fit", height = 3.8),
    "boundary.png" = list(object = "maxsprt", height = 3.4),
    "oc.png" = list(object = "oc", height = 3.8),
    "compare.png" = list(object = "comparison", height = 4.0)
  )
  problems <- cheatsheet_problems(sheet, names(figures))
  if (length(problems) > 0) {
    stop("the cheat sheet does not agree with the package:\n",
         paste("-", problems, collapse = "\n"), call. = FALSE)
  }
  blocks <- cheatsheet_code(sheet)
  env <- new.env(parent = globalenv())
  warnings <- character(0)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (i in seq_along(blocks)) {
    message(sprintf("block %d of %d", i, length(blocks)))
    exprs <- parse(text = cheatsheet_skip(blocks[i]))
    for (e in exprs) {
      withCallingHandlers(
        utils::capture.output({
          r <- withVisible(eval(e, envir = env))
          if (r$visible) print(r$value)
        }),
        warning = function(w) {
          warnings <<- c(warnings, sprintf("block %d: %s", i,
                                           conditionMessage(w)))
          invokeRestart("muffleWarning")
        }
      )
    }
  }
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  files <- character(0)
  for (f in names(figures)) {
    path <- file.path(fig_dir, f)
    ggplot2::ggsave(path, plot(env[[figures[[f]]$object]]), width = 7,
                    height = figures[[f]]$height, dpi = 150, bg = "white")
    files <- c(files, path)
  }
  list(blocks = length(blocks), files = files, warnings = warnings)
}
