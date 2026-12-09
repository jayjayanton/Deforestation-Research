# Run from the repository root with Rscript tests/portable_glm.R.
# Exercise the portable scripts with generated records and their default output paths.
check_country <- function(country) {
  script <- normalizePath(file.path("scripts", country, paste0(country, "_glm_analysis.R")))
  previous <- getwd()
  on.exit(setwd(previous))
  for (scenario in c("absent", "four", "five", "one_site", "three_sites", "five_folds")) {
    case_dir <- tempfile()
    dir.create(case_dir)
    setwd(case_dir)
    set.seed(42)
    n <- 120L
    sites <- switch(scenario, one_site = 1L, three_sites = 3L, 6L)
    site <- rep(seq_len(sites), length.out = n)
    y <- rep(rep(0:1, each = sites), length.out = n)
    elevation <- sample.int(3000L, n)
    retained <- switch(scenario, absent = 0L, four = 4L, five = 5L, NULL)
    if (!is.null(retained)) {
      positives <- which(y == 1L)
      elevation[positives[seq_along(positives) > retained]] <- NA_real_
    }
    records <- data.frame(y, elevation, lat = -2 + site * .1, lon = -60 + site * .15)
    names(records) <- if (country == "brazil") {
      c("DEFORESTATION", "ELEVATION_SRTM90_AMAZONIA", "CENTROID_Y", "CENTROID_X")
    } else {
      c("Deforestation", "Elevation", "Latitude", "Longitude")
    }
    write.csv(records, "input.csv", row.names = FALSE)
    env <- new.env(parent = globalenv())
    env$commandArgs <- function(trailingOnly = FALSE) c("--input", "input.csv")
    error <- tryCatch({sys.source(script, envir = env); NULL}, error = conditionMessage)
    out <- file.path("outputs", country)
    if (scenario %in% c("absent", "four")) {
      stopifnot(identical(error, "At least five complete observations per class are required"),
                !file.exists(file.path(out, "glm_coefficients.csv")))
      next
    }
    if (!is.null(error)) stop(country, "/", scenario, ": ", error)
    outputs <- c("glm_coefficients.csv", "holdout_predictions.csv", "holdout_metrics.csv")
    stopifnot(all(file.exists(file.path(out, outputs))))
    spatial <- file.path(out, "spatial_fold_metrics.csv")
    if (scenario == "one_site") stopifnot(!file.exists(spatial))
    if (scenario %in% c("three_sites", "five_folds")) {
      folds <- read.csv(spatial)
      expected_folds <- if (scenario == "three_sites") 3L else 5L
      stopifnot(nrow(folds) == expected_folds, sum(folds$n) == n)
    }
  }
}
check_country("brazil")
check_country("colombia")
