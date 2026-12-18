#!/usr/bin/env Rscript
# Step 11 R checks of release 2.13: independent survival::coxph refits of the hazard ratios drawn in the figures,
# cox.zph, the left-truncated concordance of the attained-age model and three variant-cluster bootstraps (primary
# C-index gain with optimism correction; site-stratified interaction Wald test; refitted held-out-site C-index).
#
# Usage: Rscript r/figure_values.R <combined_analysis.csv> <r_results.json> <bootstrap_primary.csv>
# Called by models/figure_values.py, which compares the refits with lifelines and persists the results.
# Seeds, draw count, pore region and convergence settings come from config/analysis.yaml.
local({
  args <- commandArgs(trailingOnly = FALSE)
  here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
  source(file.path(here, "constants.R"))
})
config <- analysis_config_path(this_script_dir())
constant <- function(name) analysis_constant(name, config)
PORE_FIRST <- constant("pore_first_residue")
PORE_LAST <- constant("pore_last_residue")
COX_EPS <- constant("cox_precision")
ITER_MAX <- constant("r_coxph_iter_max")
DRAWS <- as.integer(constant("bootstrap_draws"))
PRIMARY_SEED <- constant("seed_discrimination_bootstrap")
INTERACTION_SEED <- constant("seed_interaction_bootstrap")
HELDOUT_SEED <- constant("seed_heldout_bootstrap")
MAX_SE <- constant("unstable_draw_max_se")   # a bootstrap draw with a larger SE is unstable

suppressPackageStartupMessages(library(survival))
args <- commandArgs(trailingOnly=TRUE)
csv_path <- args[1]; out_json <- args[2]; boot_csv <- args[3]
d <- read.csv(csv_path, stringsAsFactors=FALSE)
p <- d[d$included_primary == "True" | d$included_primary == TRUE, ]
p$residue <- as.integer(sub("^[A-Z]([0-9]+)[A-Z]$", "\\1", p$variant_id))
p$pore <- as.integer(p$residue >= PORE_FIRST & p$residue <= PORE_LAST)
p$cohort_f <- factor(p$cohort, levels=c("france", "italy", "japan", "usa"))

ctrl <- coxph.control(eps=COX_EPS, iter.max=ITER_MAX)
m_base <- coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms, data=p, ties="efron", control=ctrl)
m_prim <- coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms + peak_tail, data=p, ties="efron", control=ctrl)
m_site <- coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms + peak_tail + strata(cohort), data=p, ties="efron", control=ctrl)
m_att_base <- coxph(Surv(entry_age, entry_age + duration, event) ~ sex_numeric + qtc_per_10ms + strata(cohort), data=p, ties="efron", control=ctrl)
m_att <- coxph(Surv(entry_age, entry_age + duration, event) ~ sex_numeric + qtc_per_10ms + peak_tail + strata(cohort), data=p, ties="efron", control=ctrl)
m_bb <- coxph(Surv(treatment_clock_entry, treatment_clock_entry + duration, event) ~ sex_numeric + qtc_per_10ms + peak_tail + strata(cohort), data=p, ties="efron", control=ctrl)
m_pore <- coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms + pore + peak_tail, data=p, ties="efron", control=ctrl)
m_usa <- coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms + peak_tail, data=p[p$cohort=="usa",], ties="efron", cluster=variant_id, robust=TRUE, control=ctrl)
m_jp <- coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms + peak_tail, data=p[p$cohort=="japan",], ties="efron", control=ctrl)

p$i_italy <- as.numeric(p$cohort == "italy") * p$peak_tail
p$i_japan <- as.numeric(p$cohort == "japan") * p$peak_tail
p$i_usa   <- as.numeric(p$cohort == "usa")   * p$peak_tail
m_int <- coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms + peak_tail + i_italy + i_japan + i_usa + strata(cohort),
               data=p, ties="efron", control=ctrl)
lr_int <- 2 * (m_int$loglik[2] - m_site$loglik[2])
b_obs_int <- coef(m_int)[c("i_italy", "i_japan", "i_usa")]
zph_prim <- cox.zph(m_prim)$table
zph_site <- cox.zph(m_site)$table

score_c <- function(fit, data) {
  risk <- as.numeric(predict(fit, newdata=data, type="lp"))
  concordance(Surv(duration, event) ~ risk, data=data, reverse=TRUE)$concordance
}
c_base_app <- score_c(m_base, p)
c_full_app <- score_c(m_prim, p)
groups <- split(seq_len(nrow(p)), p$variant_id)
V <- length(groups)

# 1) Primary 1,000-draw variant-cluster bootstrap (optimism-corrected C-index, matching v2.11/v2.12)
B <- DRAWS
set.seed(PRIMARY_SEED)
prim_vals <- matrix(NA_real_, nrow=B, ncol=5)
colnames(prim_vals) <- c("gain", "optimism_base", "optimism_full", "c_base_boot", "c_full_boot")
for (b in seq_len(B)) {
  rows <- unlist(groups[sample.int(V, V, replace=TRUE)], use.names=FALSE)
  boot <- p[rows, ]
  ans <- tryCatch({
    m0 <- coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms, data=boot, ties="efron", control=ctrl)
    m1 <- coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms + peak_tail, data=boot, ties="efron", control=ctrl)
    if (any(!is.finite(c(coef(m0), coef(m1)))) || any(sqrt(diag(vcov(m1))) > MAX_SE)) stop("unstable")
    c0 <- score_c(m0, boot); c1 <- score_c(m1, boot)
    c(c1 - c0, c0 - score_c(m0, p), c1 - score_c(m1, p), c0, c1)
  }, warning=function(w) rep(NA_real_, 5), error=function(e) rep(NA_real_, 5))
  prim_vals[b, ] <- ans
}
good_p <- complete.cases(prim_vals)
write.csv(data.frame(draw=seq_len(B), ok=good_p, prim_vals), boot_csv, row.names=FALSE)
opt_base <- mean(prim_vals[good_p, "optimism_base"])
opt_full <- mean(prim_vals[good_p, "optimism_full"])
prim_ci <- unname(quantile(prim_vals[good_p, "gain"], c(0.025, 0.975)))

# 2) Site-stratified 3-df interaction variant-cluster bootstrap (1,000 draws; no sandwich bias)
set.seed(INTERACTION_SEED)
int_betas <- matrix(NA_real_, nrow=B, ncol=3)
for (b in seq_len(B)) {
  rows <- unlist(groups[sample.int(V, V, replace=TRUE)], use.names=FALSE)
  boot <- p[rows, ]
  ans <- tryCatch({
    mf <- suppressWarnings(coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms + peak_tail + i_italy + i_japan + i_usa + strata(cohort),
                                 data=boot, ties="efron", control=ctrl))
    co <- coef(mf)[c("i_italy", "i_japan", "i_usa")]
    se <- sqrt(diag(vcov(mf))[c("i_italy", "i_japan", "i_usa")])
    if (any(!is.finite(co)) || any(!is.finite(se)) || any(se > MAX_SE)) rep(NA_real_, 3) else co
  }, error=function(e) rep(NA_real_, 3))
  int_betas[b, ] <- ans
}
good_i <- complete.cases(int_betas)
cov_i <- cov(int_betas[good_i, , drop=FALSE])
wald_chi2 <- as.numeric(t(b_obs_int) %*% solve(cov_i) %*% b_obs_int)
wald_p <- pchisq(wald_chi2, df=3, lower.tail=FALSE)

# 3) Global variant-cluster refitted leave-one-site-out C-index bootstrap (1,000 draws)
set.seed(HELDOUT_SEED)
sites_u <- sort(unique(p$cohort))
refit_gains <- rep(NA_real_, B)
for (b in seq_len(B)) {
  rows <- unlist(groups[sample.int(V, V, replace=TRUE)], use.names=FALSE)
  boot <- p[rows, ]
  cc_b <- 0; cm_b <- 0; cc_f <- 0; cm_f <- 0; ok <- TRUE
  for (s in sites_u) {
    tr <- boot[boot$cohort != s, ]; te <- boot[boot$cohort == s, ]
    if (sum(tr$event) < 5 || sum(te$event) < 1) { ok <- FALSE; break }
    res <- tryCatch({
      m0 <- suppressWarnings(coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms, data=tr, ties="efron", control=ctrl))
      m1 <- suppressWarnings(coxph(Surv(duration, event) ~ sex_numeric + qtc_per_10ms + peak_tail, data=tr, ties="efron", control=ctrl))
      if (any(!is.finite(c(coef(m0), coef(m1)))) || any(sqrt(diag(vcov(m1))) > MAX_SE)) stop("unstable")
      lp0 <- as.numeric(predict(m0, newdata=te, type="lp"))
      lp1 <- as.numeric(predict(m1, newdata=te, type="lp"))
      c0 <- concordance(Surv(duration, event) ~ lp0, data=te, reverse=TRUE)$count
      c1 <- concordance(Surv(duration, event) ~ lp1, data=te, reverse=TRUE)$count
      list(c0=c0, c1=c1)
    }, error=function(e) NULL)
    if (is.null(res)) { ok <- FALSE; break }
    cc_b <- cc_b + res$c0["concordant"] + 0.5 * res$c0["tied.x"]
    cm_b <- cm_b + res$c0["concordant"] + res$c0["discordant"] + res$c0["tied.x"]
    cc_f <- cc_f + res$c1["concordant"] + 0.5 * res$c1["tied.x"]
    cm_f <- cm_f + res$c1["concordant"] + res$c1["discordant"] + res$c1["tied.x"]
  }
  if (ok && cm_b > 0 && cm_f > 0) refit_gains[b] <- (cc_f / cm_f) - (cc_b / cm_b)
}
good_h <- is.finite(refit_gains)
refit_ci <- unname(quantile(refit_gains[good_h], c(0.025, 0.975)))

# Emit clean JSON without external packages
fmt <- function(x) sprintf("%.10f", x)
json_txt <- paste0(
  "{\n",
  '  "hrs": {\n',
  '    "All sites": ', fmt(exp(coef(m_prim)["peak_tail"])), ',\n',
  '    "by_site": ', fmt(exp(coef(m_site)["peak_tail"])), ',\n',
  '    "attained_age": ', fmt(exp(coef(m_att)["peak_tail"])), ',\n',
  '    "bb_clock_delayed": ', fmt(exp(coef(m_bb)["peak_tail"])), ',\n',
  '    "pore": ', fmt(exp(coef(m_pore)["peak_tail"])), ',\n',
  '    "usa": ', fmt(exp(coef(m_usa)["peak_tail"])), ',\n',
  '    "japan": ', fmt(exp(coef(m_jp)["peak_tail"])), '\n',
  '  },\n',
  '  "usa_robust": {"lower": ', fmt(summary(m_usa)$conf.int["peak_tail", "lower .95"]),
  ', "upper": ', fmt(summary(m_usa)$conf.int["peak_tail", "upper .95"]),
  ', "p": ', fmt(summary(m_usa)$coefficients["peak_tail", "Pr(>|z|)"]), '},\n',
  '  "strat_inter": {"chi2": ', fmt(lr_int), ', "p": ', fmt(pchisq(lr_int, 3, lower.tail=FALSE)), '},\n',
  '  "attained_age_concordance": {"c_base": ', fmt(unname(m_att_base$concordance["concordance"])),
  ', "c_full": ', fmt(unname(m_att$concordance["concordance"])),
  ', "delta_c": ', fmt(unname(m_att$concordance["concordance"]) - unname(m_att_base$concordance["concordance"])), '},\n',
  '  "cox_zph_primary": {"sex_numeric_p": ', fmt(zph_prim["sex_numeric", "p"]),
  ', "qtc_per_10ms_p": ', fmt(zph_prim["qtc_per_10ms", "p"]),
  ', "peak_tail_p": ', fmt(zph_prim["peak_tail", "p"]),
  ', "global_p": ', fmt(zph_prim["GLOBAL", "p"]), '},\n',
  '  "cox_zph_by_site": {"sex_numeric_p": ', fmt(zph_site["sex_numeric", "p"]),
  ', "qtc_per_10ms_p": ', fmt(zph_site["qtc_per_10ms", "p"]),
  ', "peak_tail_p": ', fmt(zph_site["peak_tail", "p"]),
  ', "global_p": ', fmt(zph_site["GLOBAL", "p"]), '},\n',
  '  "primary_boot": {"c_base_apparent": ', fmt(c_base_app), ', "c_full_apparent": ', fmt(c_full_app),
  ', "delta_c_apparent": ', fmt(c_full_app - c_base_app),
  ', "c_base_corrected": ', fmt(c_base_app - opt_base), ', "c_full_corrected": ', fmt(c_full_app - opt_full),
  ', "optimism": ', fmt(opt_full - opt_base), ', "delta_c_corrected": ', fmt((c_full_app - opt_full) - (c_base_app - opt_base)),
  ', "apparent_gain_ci": [', fmt(prim_ci[1]), ', ', fmt(prim_ci[2]), ']',
  ', "successful": ', sum(good_p), ', "attempted": ', B, ', "seed": ', PRIMARY_SEED, '},\n',
  '  "interaction_boot": {"chi2": ', fmt(wald_chi2), ', "df": 3, "p": ', fmt(wald_p),
  ', "successful": ', sum(good_i), ', "attempted": ', B, ', "seed": ', INTERACTION_SEED, '},\n',
  '  "heldout_refit_boot": {"refit_ci": [', fmt(refit_ci[1]), ', ', fmt(refit_ci[2]), ']',
  ', "successful": ', sum(good_h), ', "attempted": ', B, ', "seed": ', HELDOUT_SEED, '}\n',
  "}\n"
)
writeLines(json_txt, out_json)
