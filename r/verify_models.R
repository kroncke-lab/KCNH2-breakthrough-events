#!/usr/bin/env Rscript
# Independent R fit of every Cox model whose estimates reach a display item.
#
# Usage: Rscript r/verify_models.R <specifications.csv> <model_frames.csv> <output.csv>
#
# specifications.csv (written by models/display_values.py): one row per model with its terms (space-separated),
#   strata column (empty = none), whether follow-up starts after time zero (left truncation) and whether a
#   variant-cluster robust variance is reported.
# model_frames.csv: the rows of every model (column 'model'), with start, stop, event, strata, variant_id and the
#   term columns. It is a temporary private file; the program prints no row-level value.
# output.csv: one row per (model, term) with the R estimates; models/display_values.py compares them with the
#   Python (lifelines) fits and persists the comparison (r_verification.csv).
#
# Convergence settings come from config/analysis.yaml (cox_precision, r_coxph_iter_max). Ties: Efron, as lifelines.
suppressPackageStartupMessages(library(survival))
local({
  args <- commandArgs(trailingOnly = FALSE)
  here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
  source(file.path(here, "constants.R"))
})
config <- analysis_config_path(this_script_dir())
eps <- analysis_constant("cox_precision", config)
iter_max <- analysis_constant("r_coxph_iter_max", config)
ctrl <- coxph.control(eps = eps, iter.max = iter_max)
z975 <- qnorm(0.975)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: Rscript verify_models.R <specifications.csv> <model_frames.csv> <output.csv>")
specs <- read.csv(args[1], stringsAsFactors = FALSE, na.strings = "")
frames <- read.csv(args[2], stringsAsFactors = FALSE, na.strings = c("", "NA"))
rows <- list()
for (k in seq_len(nrow(specs))) {
  s <- specs[k, ]
  terms <- strsplit(s$terms, " ", fixed = TRUE)[[1]]
  d <- frames[frames$model == s$model, , drop = FALSE]
  outcome <- if (isTRUE(as.logical(s$left_truncated))) "Surv(start, stop, event)" else "Surv(stop, event)"
  rhs <- paste(c(terms, if (!is.na(s$strata) && nzchar(s$strata)) "strata(strata)"), collapse = " + ")
  f <- as.formula(paste(outcome, "~", rhs))
  fit <- coxph(f, data = d, ties = "efron", control = ctrl)
  b <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  robust <- isTRUE(as.logical(s$robust))
  if (robust) {
    fit_r <- coxph(f, data = d, ties = "efron", control = ctrl, cluster = variant_id)
    rse <- sqrt(diag(vcov(fit_r)))
  } else {
    rse <- rep(NA_real_, length(b))
  }
  conc <- if (!is.null(fit$concordance)) unname(fit$concordance["concordance"]) else NA_real_
  rows[[k]] <- data.frame(
    model = s$model, term = names(b), n = fit$n, events = fit$nevent,
    coef = unname(b), se = unname(se), hr = exp(unname(b)),
    lower = exp(unname(b) - z975 * unname(se)), upper = exp(unname(b) + z975 * unname(se)),
    p = 2 * pnorm(-abs(unname(b) / unname(se))),
    robust_lower = exp(unname(b) - z975 * unname(rse)), robust_upper = exp(unname(b) + z975 * unname(rse)),
    robust_p = 2 * pnorm(-abs(unname(b) / unname(rse))),
    log_likelihood = fit$loglik[2], concordance = conc, iterations = fit$iter,
    stringsAsFactors = FALSE)
}
out <- do.call(rbind, rows)
write.csv(out, args[3], row.names = FALSE)
cat(sprintf("R %s, survival %s: %d models, %d terms\n", getRversion(), packageVersion("survival"),
            nrow(specs), nrow(out)))
