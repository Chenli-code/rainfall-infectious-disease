# Optional launcher. Each analysis script can also be run directly.
entry <- grep("^--file=", commandArgs(), value = TRUE)
if (length(entry) != 1L) stop("Run this entry point with Rscript.")
repo <- dirname(normalizePath(sub("^--file=", "", entry), mustWork = TRUE))
routes <- c("water-food", "water-contact", "enteric-contact", "vector-borne",
            "zoonotic", "airborne-droplet")
args <- commandArgs(trailingOnly = TRUE)
action <- if (length(args)) args[1L] else "list"

if (action == "list" && length(args) <= 1L) {
  cat(routes, sep = "\n")
} else {
  work <- Sys.getenv("RAINFALL_WORK_DIR", unset = file.path(repo, "work"))
  if (action %in% c("demo", "make-demo") && length(args) == 1L) {
    work <- file.path(work, "synthetic")
    source(file.path(repo, "example", "make_demo_data.R"), encoding = "UTF-8")
    make_demo_data(file.path(work, "data"))
    selected_routes <- if (action == "demo") routes else character()
    options <- character()
  } else if (action == "run" && length(args) >= 2L && args[2L] %in% routes) {
    selected_routes <- args[2L]
    options <- args[-c(1L, 2L)]
  } else {
    stop("Use list, make-demo, demo, or run ROUTE [--sensitivity or --lag DAYS].")
  }

  for (route in selected_routes) {
    env <- new.env()
    source(file.path(repo, "analysis", paste0(route, ".R")), local = env, encoding = "UTF-8")
    env$run_analysis(work, options)
  }
}
