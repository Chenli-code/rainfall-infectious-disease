# Airborne/Droplet | Two-stage rainfall–disease model and within-unit rate ratios.
# Run directly with Rscript analysis/airborne-droplet.R.

ROUTE <- "airborne-droplet"
TARGET <- "Airborne/Droplet"
DEFAULT_LAG <- 14L
LAG_WINDOWS <- c(7L, 14L, 21L)

pad_unit_code <- function(code) {
  code <- as.character(code)
  has_code <- !is.na(code)
  values <- code[has_code]
  padding <- pmax(6L - nchar(values, type = "width"), 0L)
  code[has_code] <- paste0(values, strrep("0", padding))
  code
}

# Source of settings: revised manuscript Methods and Supplementary Table S4.

load_daily <- function(data_dir) {
  cases <- as.data.table(readRDS(file.path(data_dir, "data_mechanism.RDS")))
  climate <- as.data.table(readRDS(file.path(data_dir, "daily_climate_exposure_GEV.rds")))
  if (!all(c("code", "date", "mechanism") %in% names(cases)) ||
      !all(c("code", "date", "rainfall", "tmean", "RH") %in% names(climate))) {
    stop("Check input columns against the README.")
  }
  if ("age" %in% names(cases)) cases <- cases[age >= 4 & age <= 24]
  cases <- cases[mechanism == TARGET]
  first <- as.Date("2008-01-01")
  last <- as.Date("2019-12-31")
  cases[, `:=`(date = as.Date(date), code = pad_unit_code(code))]
  climate[, `:=`(date = as.Date(date), code = pad_unit_code(code))]
  cases <- cases[date >= first & date <= last & !is.na(code)]
  climate <- climate[date >= first & date <= last & !is.na(code)]
  if (anyDuplicated(climate, by = c("code", "date"))) {
    stop("Weather data must have one row per administrative unit and date.")
  }
  climate[is.finite(rainfall) & rainfall < 0.1, rainfall := 0]
  counts <- cases[, .(n = .N), by = .(code, date)]
  daily <- merge(climate, counts, by = c("code", "date"), all.x = TRUE)
  daily[is.na(n), n := 0L]
  setorder(daily, code, date)
  daily
}

pool_reml <- function(y, S) {
  pooled <- tryCatch(mixmeta(y ~ 1, S = S, method = "reml"),
                     error = function(e) NULL)
  if (is.null(pooled) || !isTRUE(pooled$converged)) {
    pooled <- mixmeta(y ~ 1, S = S, method = "fixed")
  }
  pooled
}

# Route-level categorical associations. The comparator is the unit's own dry days.
categorical_irr <- function(daily) {
  x <- daily[is.finite(rainfall)]
  breaks <- c(-Inf, 0.1, 10, 25, 50, 100, Inf)
  labels <- c("<0.1", "0.1 to <10", "10 to <25", "25 to <50", "50 to <100", ">=100")
  x[, bin := cut(rainfall, breaks, labels = labels, right = FALSE)]
  eligible <- x[, .(matched = sum(n)), by = code][matched >= 20L, code]
  by_unit <- x[code %in% eligible, .(cases = sum(n), days = .N), by = .(code, bin)]
  ref <- by_unit[bin == labels[1L], .(code, ref_cases = cases, ref_days = days)]
  pairs <- merge(by_unit[bin != labels[1L]], ref, by = "code")
  pairs <- pairs[cases >= 1L & ref_cases >= 1L]
  pairs[, `:=`(log_irr = log((cases / days) / (ref_cases / ref_days)),
               variance = 1 / cases + 1 / ref_cases)]
  result <- rbindlist(lapply(labels, function(label) {
    b <- pairs[as.character(bin) == label]
    if (label == labels[1L]) {
      return(data.table(bin = label, units = nrow(ref), irr = 1,
                        lower_ci = NA_real_, upper_ci = NA_real_, method = "reference"))
    }
    if (!nrow(b)) {
      return(data.table(bin = label, units = 0L, irr = NA_real_,
                        lower_ci = NA_real_, upper_ci = NA_real_, method = NA_character_))
    }
    if (nrow(b) == 1L) {
      estimate <- b$log_irr
      se <- sqrt(b$variance)
      method <- "single unit"
    } else {
      fit <- pool_reml(b$log_irr, b$variance)
      estimate <- as.numeric(coef(fit))
      se <- sqrt(vcov(fit)[1L, 1L])
      method <- fit$method
    }
    data.table(bin = label, units = nrow(b), irr = exp(estimate),
               lower_ci = exp(estimate - qnorm(0.975) * se),
               upper_ci = exp(estimate + qnorm(0.975) * se), method = method)
  }))
  result[, target := TARGET]
  result
}

fit_route <- function(daily, LAG) {
  MIN_CASES <- 20L
  DF_TREND_PY <- 1
  DF_SEASON <- 4L
  dat <- copy(daily)
  if ("is_imputed" %in% names(dat)) dat <- dat[is_imputed == 0]
  eligible <- dat[is.finite(rainfall), .(cases = sum(n)), by = code][cases >= MIN_CASES, code]
  dat <- dat[code %in% eligible]
  codes <- sort(unique(dat$code))
  if (length(codes) < 5L) stop("At least five eligible study units are required.")

  # Holiday calendar and fixed school vacation windows from the original analysis.
  rng <- function(a, b=a) seq(as.Date(a), as.Date(b), by="day")
  holiday_list <- list(
    rng("2007-01-01","2007-01-03"), rng("2007-02-18","2007-02-24"),
    rng("2007-05-01","2007-05-07"), rng("2007-10-01","2007-10-07"),
    rng("2007-12-30","2008-01-01"), rng("2008-02-06","2008-02-12"),
    rng("2008-04-04","2008-04-06"), rng("2008-05-01","2008-05-03"),
    rng("2008-06-07","2008-06-09"), rng("2008-09-13","2008-09-15"),
    rng("2008-09-29","2008-10-05"),
    rng("2009-01-01","2009-01-03"), rng("2009-01-25","2009-01-31"),
    rng("2009-04-04","2009-04-06"), rng("2009-05-01","2009-05-03"),
    rng("2009-05-28","2009-05-30"), rng("2009-10-01","2009-10-08"),
    rng("2010-01-01","2010-01-03"), rng("2010-02-13","2010-02-19"),
    rng("2010-04-03","2010-04-05"), rng("2010-05-01","2010-05-03"),
    rng("2010-06-14","2010-06-16"), rng("2010-09-22","2010-09-24"),
    rng("2010-10-01","2010-10-07"),
    rng("2011-01-01","2011-01-03"), rng("2011-02-02","2011-02-08"),
    rng("2011-04-03","2011-04-05"), rng("2011-04-30","2011-05-02"),
    rng("2011-06-04","2011-06-06"), rng("2011-09-10","2011-09-12"),
    rng("2011-10-01","2011-10-07"),
    rng("2012-01-01","2012-01-03"), rng("2012-01-22","2012-01-28"),
    rng("2012-04-02","2012-04-04"), rng("2012-04-29","2012-05-01"),
    rng("2012-06-22","2012-06-24"), rng("2012-09-30","2012-10-07"),
    rng("2013-01-01","2013-01-03"), rng("2013-02-09","2013-02-15"),
    rng("2013-04-04","2013-04-06"), rng("2013-04-29","2013-05-01"),
    rng("2013-06-10","2013-06-12"), rng("2013-09-19","2013-09-21"),
    rng("2013-10-01","2013-10-07"),
    rng("2014-01-01"), rng("2014-01-31","2014-02-06"),
    rng("2014-04-05","2014-04-07"), rng("2014-05-01","2014-05-03"),
    rng("2014-05-31","2014-06-02"), rng("2014-09-06","2014-09-08"),
    rng("2014-10-01","2014-10-07"),
    rng("2015-01-01","2015-01-03"), rng("2015-02-18","2015-02-24"),
    rng("2015-04-04","2015-04-06"), rng("2015-05-01","2015-05-03"),
    rng("2015-06-20","2015-06-22"), rng("2015-09-03","2015-09-05"),
    rng("2015-09-26","2015-09-27"), rng("2015-10-01","2015-10-07"),
    rng("2016-01-01","2016-01-03"), rng("2016-02-07","2016-02-13"),
    rng("2016-04-02","2016-04-04"), rng("2016-04-30","2016-05-02"),
    rng("2016-06-09","2016-06-11"), rng("2016-09-15","2016-09-17"),
    rng("2016-10-01","2016-10-07"),
    rng("2017-01-01","2017-01-02"), rng("2017-01-27","2017-02-02"),
    rng("2017-04-02","2017-04-04"), rng("2017-05-01"),
    rng("2017-05-28","2017-05-30"), rng("2017-10-01","2017-10-08"),
    rng("2018-01-01"), rng("2018-02-15","2018-02-21"),
    rng("2018-04-05","2018-04-07"), rng("2018-04-29","2018-05-01"),
    rng("2018-06-16","2018-06-18"), rng("2018-09-22","2018-09-24"),
    rng("2018-10-01","2018-10-07"),
    rng("2018-12-30","2019-01-01"), rng("2019-02-04","2019-02-10"),
    rng("2019-04-05","2019-04-07"), rng("2019-05-01","2019-05-04"),
    rng("2019-06-07","2019-06-09"), rng("2019-09-13","2019-09-15"),
    rng("2019-10-01","2019-10-07"),
    rng("2020-01-01"), rng("2020-01-24","2020-01-30"),
    rng("2020-04-04","2020-04-06"), rng("2020-05-01","2020-05-05"),
    rng("2020-06-25","2020-06-27"), rng("2020-10-01","2020-10-08")
  )
  hol_days <- as.Date(unique(do.call(c, holiday_list)))
  school_break_days <- as.Date(unique(do.call(c, lapply(2007:2020, function(y) c(
    rng(sprintf("%d-01-15",y), sprintf("%d-02-25",y)),
    rng(sprintf("%d-07-01",y), sprintf("%d-08-31",y)))))))
  is_holiday <- function(x) as.integer(x %in% hol_days)
  is_school  <- function(x) as.integer(x %in% school_break_days)

  # Stage 1: a separate quasi-Poisson distributed lag model for each unit.
  rain_knots <- quantile(dat$rainfall, c(.50,.90,.99), na.rm = TRUE)
  rain_bound <- range(c(0, dat$rainfall), na.rm = TRUE)
  argvar_rain <- list(fun="ns", knots = rain_knots, Boundary.knots = rain_bound)
  arglag_rain <- list(fun="ns", knots = logknots(LAG, 3))     
  arglag_cov  <- list(fun="ns", knots = logknots(LAG, 2))     

  coef_list <- vcov_list <- list(); n_fail <- 0
  for (cc in codes) {
    d <- dat[code == cc]
    if (nrow(d) < LAG + 60L) next
    if (any(diff(as.integer(d$date)) != 1L)) {
      # A missing date contributes missing weather, preserving calendar-day lags.
      d <- merge(data.table(date = seq(min(d$date), max(d$date), by = "day")),
                 d, by = "date", all.x = TRUE)
    }
    d[, `:=`(dow = wday(date), yday = yday(date),
              holiday = is_holiday(date), school = is_school(date),
              rh_mean = frollmean(RH, LAG + 1L, align = "right"))]

    cb.rain <- crossbasis(d$rainfall, lag=LAG, argvar=argvar_rain, arglag=arglag_rain)
    cb.t    <- crossbasis(d$tmean,    lag=LAG, argvar=list(fun="ns", df=3), arglag=arglag_cov)
    # The humidity spline uses the mean over the same lag window.
    rh_ok <- sum(!is.na(d$rh_mean)) > LAG+30 && diff(range(d$rh_mean,na.rm=TRUE)) > 0

    # Split long-term trend and within-year seasonality.
    n_year <- as.numeric(diff(range(d$date)))/365.25
    df_tr  <- max(2, round(DF_TREND_PY * n_year))
    ns_trend  <- ns(as.numeric(d$date - min(d$date)), df = df_tr)
    ns_season <- ns(d$yday, df = DF_SEASON)

    rhs <- c("cb.rain","cb.t","ns_trend","ns_season","factor(dow)")
    if (!rh_ok) { n_fail <- n_fail + 1L; next }
    rhs <- c(rhs, "ns(rh_mean, 3)")
    if (length(unique(d$holiday)) > 1) rhs <- c(rhs, "factor(holiday)")
    if (length(unique(d$school))  > 1) rhs <- c(rhs, "factor(school)")
    fml <- as.formula(paste("n ~", paste(rhs, collapse=" + ")))

    m <- tryCatch(gnm(fml, family=quasipoisson(), data=d), error=function(e) NULL)
    if (is.null(m) || any(is.na(coef(m)))) { n_fail <- n_fail+1; next }
    cr <- tryCatch(crossreduce(cb.rain, m, type="overall", cen=0), error=function(e) NULL)
    if (is.null(cr)) { n_fail <- n_fail+1; next }
    v <- vcov(cr)
    ok_pd <- tryCatch({ chol(v); TRUE }, error=function(e) FALSE)
    if (!ok_pd || any(!is.finite(v)) || any(!is.finite(coef(cr)))) { n_fail <- n_fail+1; next }
    coef_list[[cc]] <- coef(cr); vcov_list[[cc]] <- v
  }
  message(sprintf("[%s] units fitted: %d; failed fits: %d", TARGET, length(coef_list), n_fail))
  if (length(coef_list) < 5) stop("Successful fits are required in at least five study units.")

  # Stage 2: multivariate random-effects pooling with a fixed-effects fallback.
  mv <- pool_reml(do.call(rbind, coef_list), vcov_list[names(coef_list)])
  upper <- quantile(dat$rainfall, 0.999, na.rm = TRUE)
  grid <- seq(0, upper, length.out = 200L)
  selected <- c(10, 25, 50, 100)
  reporting_points <- selected[selected <= rain_bound[2L]]
  rain_seq <- sort(unique(c(grid, reporting_points)))
  bvar <- onebasis(rain_seq, fun = "ns", knots = rain_knots, Boundary.knots = rain_bound)
  pred <- crosspred(bvar, coef = coef(mv), vcov = vcov(mv),
                    model.link = "log", at = rain_seq, cen = 0)
  rr <- data.table(target = TARGET, max_lag = LAG, n_units = length(coef_list),
                   method = mv$method, rainfall_mm = pred$predvar, rr = pred$allRRfit,
                   lower_ci = pred$allRRlow, upper_ci = pred$allRRhigh)
  if (any(!is.finite(rr$rr) | !is.finite(rr$lower_ci) | !is.finite(rr$upper_ci))) {
    stop("The pooled curve has non-finite relative risks or uncertainty limits.")
  }
  table_points <- merge(data.table(rainfall_mm = selected), rr, by = "rainfall_mm", all.x = TRUE)
  table_points[, `:=`(target = TARGET, max_lag = LAG, n_units = length(coef_list),
                     method = mv$method)]
  list(curve = rr[rainfall_mm %in% grid], selected = table_points)
}

run_analysis <- function(work, args = character()) {
  lag_windows <- DEFAULT_LAG
  if (identical(args, "--sensitivity")) {
    lag_windows <- LAG_WINDOWS
  } else if (length(args) == 2L && args[1L] == "--lag" &&
             grepl("^[1-9][0-9]?$", args[2L]) && as.integer(args[2L]) >= 2L) {
    lag_windows <- as.integer(args[2L])
  } else if (length(args)) {
    stop("Use --sensitivity or --lag DAYS.")
  }

  suppressPackageStartupMessages({
    library(data.table)
    library(lubridate)
    library(dlnm)
    library(splines)
    library(gnm)
    library(mixmeta)
  })
  daily <- load_daily(file.path(work, "data"))
  output <- file.path(work, "results")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  fwrite(categorical_irr(daily), file.path(output, paste0(ROUTE, "-within-unit-irr.csv")))

  for (lag in lag_windows) {
    fit <- fit_route(daily, lag)
    prefix <- file.path(output, sprintf("%s-lag%d", ROUTE, lag))
    fwrite(fit$curve, paste0(prefix, ".csv"))
    fwrite(fit$selected, paste0(prefix, "-selected.csv"))
    message("Saved ", prefix, ".csv")
  }
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  file_arg <- grep("^--file=", commandArgs(), value = TRUE)
  script <- normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)
  work <- Sys.getenv("RAINFALL_WORK_DIR", unset = file.path(dirname(dirname(script)), "work"))
  run_analysis(work, commandArgs(trailingOnly = TRUE))
}
