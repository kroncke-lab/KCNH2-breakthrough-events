# Analysis constants for the R programs, read from config/analysis.yaml (the file the Python code reads).
#
# The constants file keeps every value under "constants:" as
#   <two spaces><name>:
#   <four spaces>value: <number>
# so a few lines of base R read it without a YAML package. Only scalar numbers are read here.

analysis_config_path <- function(script_dir) {
  # The constants file of the repository that holds this R program, unless KCNH2_ANALYSIS_CONFIG names another.
  override <- Sys.getenv("KCNH2_ANALYSIS_CONFIG", "")
  if (nzchar(override)) return(override)
  file.path(dirname(script_dir), "config", "analysis.yaml")
}

analysis_constant <- function(name, path) {
  # Value of one scalar constant; stops if the name is absent or its value is not a number.
  lines <- sub("[[:space:]]+$", "", readLines(path, warn = FALSE, encoding = "UTF-8"))
  i <- match(paste0("  ", name, ":"), lines)
  if (is.na(i)) stop("constant '", name, "' is not in ", path)
  value_line <- lines[i + 1]
  if (!grepl("^    value: ", value_line)) stop("constant '", name, "' has no value line in ", path)
  value <- suppressWarnings(as.numeric(sub("^    value: ", "", value_line)))
  if (!is.finite(value)) stop("constant '", name, "' is not a number in ", path)
  value
}

this_script_dir <- function() {
  # Folder of the R program started with Rscript <file>.
  args <- commandArgs(trailingOnly = FALSE)
  file <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(file) != 1) stop("run this program as: Rscript <file> ...")
  dirname(normalizePath(file))
}
