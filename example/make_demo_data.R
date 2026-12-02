# Independent artificial data. This script reads no input dataset.
make_demo_data <- function(directory) {
  set.seed(20261202)
  cities <- LETTERS[1:5]
  dates <- seq(as.Date("2017-01-01"), as.Date("2019-12-31"), by = "day")
  weather <- expand.grid(date = dates, code = cities, stringsAsFactors = FALSE)
  n <- nrow(weather)
  season <- sin(2 * pi * (as.integer(format(weather$date, "%j")) - 75) / 365.25)
  weather$rainfall <- ifelse(runif(n) < 0.30, 0, rgamma(n, shape = 1.8, scale = 13))
  weather$tmean <- 20 + 8 * season + rnorm(n, sd = 2.9)
  weather$RH <- pmin(96, pmax(20, 66 + 5 * season + rnorm(n, sd = 7)))
  weather$is_imputed <- 0L

  route <- c("Water/Food-borne", "Water-contact", "Enteric/Contact",
             "Vector-borne", "Zoonotic", "Airborne/Droplet")

  cases <- lapply(seq_along(route), function(i) {
    # Invented teaching signal. It is unrelated to the estimates in the manuscript.
    lambda <- exp(-0.1 + 0.25 * season + (i - 4) * 0.004 * pmin(weather$rainfall, 80))
    rows <- rep(seq_len(n), rpois(n, lambda))
    data.frame(
      code = weather$code[rows], date = weather$date[rows],
      mechanism = route[i],
      stringsAsFactors = FALSE
    )
  })
  cases <- do.call(rbind, cases)
  stopifnot(identical(sort(unique(weather$code)), cities),
            identical(sort(unique(cases$code)), cities))
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  marker <- file.path(directory, ".generated-example")
  climate_file <- file.path(directory, "daily_climate_exposure_GEV.rds")
  case_file <- file.path(directory, "data_mechanism.RDS")
  if (any(file.exists(climate_file, case_file)) && !file.exists(marker)) {
    stop("Refusing to replace existing inputs in a directory without an example marker.")
  }
  saveRDS(weather, climate_file)
  saveRDS(cases, case_file)
  writeLines("Synthetic inputs. Unit labels A, B, C, D and E have no geographic correspondence.", marker)
  message("Generated synthetic inputs for units A–E in ", normalizePath(directory))
  invisible(directory)
}
