#!/usr/bin/env Rscript
# Efron Cox inference, variant-cluster uncertainty, and internal bootstrap checks.
suppressPackageStartupMessages(library(survival))
local({
  args <- commandArgs(trailingOnly = FALSE)
  here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
  source(file.path(here, "constants.R"))
})
config <- analysis_config_path(this_script_dir())
FIT_EPS <- analysis_constant("r_supporting_fit_eps", config)          # refits of the reported models
BOOT_EPS <- analysis_constant("cox_precision", config)               # bootstrap refits
ITER_MAX <- analysis_constant("r_coxph_iter_max", config)
SEED <- analysis_constant("seed_discrimination_bootstrap", config)
MAX_SE <- analysis_constant("unstable_draw_max_se", config)          # a draw with a larger SE is unstable
MIN_OK <- analysis_constant("min_successful_draws_discrimination", config) / analysis_constant("bootstrap_draws", config)
Z975 <- 1.95996398454   # 97.5% normal quantile to 12 significant digits, as used for the released intervals
args <- commandArgs(trailingOnly=TRUE)
out <- args[1]
B <- as.integer(args[2])
release <- if (length(args) >= 3) args[3] else "2.10"
stopifnot(release %in% c("2.10", "2.12"))
read <- function(f) {
  d <- read.csv(file.path(out, f), stringsAsFactors=FALSE, na.strings=c("", "NA"))
  for (nm in intersect(c("included_strict","qtc_on_prescription"),names(d))) {
    d[[nm]] <- tolower(as.character(d[[nm]]))=="true"
  }
  d
}
p <- read("primary_age_inputs.csv")
s <- read("documented_prescription_patients.csv")
s <- s[s$included_strict, ]
i <- read("documented_prescription_intervals.csv")
coefficients <- list()
metrics <- list()
fitted <- list()

fit_model <- function(id, d, age=FALSE, stratified=FALSE, counting=FALSE) {
  required <- c("sex_numeric", "qtc_per_10ms", "peak_tail", "duration", "event", "variant_id", "entry_age")
  if (age) required <- c(required, "age_per_10y")
  good <- complete.cases(d[,required])
  omitted <- sum(!good)
  d <- d[good, ]
  outcome <- if (counting) "Surv(tstart, tstop, event)" else "Surv(duration, event)"
  terms <- c("sex_numeric", "qtc_per_10ms", if(age) "age_per_10y", if(stratified) "strata(cohort)")
  fb <- as.formula(paste(outcome, "~", paste(terms, collapse=" + ")))
  ff <- update(fb, . ~ . + peak_tail)
  ctrl <- coxph.control(eps=FIT_EPS, iter.max=ITER_MAX)
  base <- coxph(fb, d, ties="efron", x=TRUE, y=TRUE, control=ctrl)
  full <- coxph(ff, d, ties="efron", x=TRUE, y=TRUE, control=ctrl)
  clustered <- coxph(ff, d, ties="efron", cluster=d$variant_id, robust=TRUE, control=ctrl)
  stopifnot(all(is.finite(coef(full))), max(abs(coef(full)-coef(clustered))) < 1e-8)
  b <- coef(full)
  se <- sqrt(diag(vcov(full)))
  cr <- sqrt(diag(vcov(clustered)))
  tab <- data.frame(model_id=id, term=names(b), beta=b, hr=exp(b),
                    lower=exp(b-Z975*se), upper=exp(b+Z975*se),
                    p=2*pnorm(-abs(b/se)), cluster_lower=exp(b-Z975*cr),
                    cluster_upper=exp(b+Z975*cr), cluster_p=2*pnorm(-abs(b/cr)), row.names=NULL)
  coefficients[[id]] <<- tab
  tail <- tab[tab$term=="peak_tail",]
  lr <- 2*(full$loglik[2]-base$loglik[2])
  metrics[[id]] <<- data.frame(model_id=id, patients=length(unique(d$key)), intervals=nrow(d),
      events=sum(d$event), person_years=if(counting) sum(d$tstop-d$tstart) else sum(d$duration),
      variants=length(unique(d$variant_id)), omitted_missing=omitted,
      hr=tail$hr, lower=tail$lower, upper=tail$upper, p=tail$p,
      cluster_lower=tail$cluster_lower, cluster_upper=tail$cluster_upper,
      lr_chi2=lr, lr_p=pchisq(lr, 1, lower.tail=FALSE),
      c_base=unname(base$concordance["concordance"]), c_full=unname(full$concordance["concordance"]),
      c_gain=unname(full$concordance["concordance"]-base$concordance["concordance"]))
  fitted[[id]] <<- list(data=d, base=base, full=full, fb=fb, ff=ff)
  cat(id, length(unique(d$key)), sum(d$event), sprintf("HR %.6f (%.6f-%.6f)\n",tail$hr,tail$lower,tail$upper))
}

# Private golden checks (values of the real data): the calling Python step passes them from the private verification
# file as KCNH2_VERIFY_R="name=value;...". Without them (synthetic data, or no private file) each check is skipped
# with a message.
verify_values <- local({
  spec <- Sys.getenv("KCNH2_VERIFY_R", "")
  if (!nzchar(spec)) return(numeric(0))
  kv <- strsplit(strsplit(spec, ";", fixed=TRUE)[[1]], "=", fixed=TRUE)
  setNames(as.numeric(vapply(kv, `[`, "", 2)), vapply(kv, `[`, "", 1))
})
verify <- function(name) {
  if (name %in% names(verify_values)) return(verify_values[[name]])
  message("[verification] ", name, ": skipped (no private verification values)")
  NA_real_
}
fit_model("primary_reference", p)
if (release == "2.10") {
  hr <- verify("v2_10.r_primary_reference_hr")
  if (!is.na(hr)) stopifnot(abs(metrics$primary_reference$hr-hr) < 1e-6)
} else {
  n <- c(verify("v2_12.r_primary_n"), verify("v2_12.r_primary_events"), verify("v2_12.r_documented_n"),
         verify("v2_12.r_documented_events"))
  if (!anyNA(n)) stopifnot(nrow(p) == n[1], sum(p$event) == n[2], nrow(s) == n[3], sum(s$event) == n[4])
}
fit_model("primary_age", p, age=TRUE)
fit_model("primary_age_stratified", p, age=TRUE, stratified=TRUE)
fit_model("documented_prescription", s)
fit_model("documented_prescription_stratified", s, stratified=TRUE)
fit_model("documented_prescription_age", s, age=TRUE)
fit_model("documented_prescription_age_stratified", s, age=TRUE, stratified=TRUE)
fit_model("documented_prescription_mayo", s[s$cohort=="usa",])
ignore <- s
ignore$duration <- s$duration_ignore_stops
ignore$event <- s$event_ignore_stops
fit_model("documented_prescription_ignore_stops", ignore)
recent <- s[s$cohort!="usa" | (s$qtc_on_prescription & !is.na(s$qtc_lag_days) & s$qtc_lag_days<=365), ]
fit_model("documented_prescription_recent_on_qtc", recent)
fit_model("documented_prescription_all_intervals", i, counting=TRUE)
delay <- s
delay$tstart <- s$treatment_clock_entry
delay$tstop <- delay$tstart+s$duration
fit_model("documented_prescription_bb_clock", delay, stratified=TRUE, counting=TRUE)
for (label in c("primary", "documented_prescription")) {
  age_data <- if(label=="primary") p else s
  age_data$tstart <- age_data$entry_age
  age_data$tstop <- age_data$entry_age+age_data$duration
  fit_model(paste0(label,"_attained_age"), age_data, stratified=TRUE, counting=TRUE)
}
# Post-fit source-label review, explicitly exploratory: retain person-time but censor
# at an unadjudicated generic shock or isolated TdP label, without inventing later follow-up.
for (label in c("primary", "documented_prescription")) {
  ed <- if(label=="primary") p else s
  ambiguous <- ed$cohort=="usa" & ed$event==1 & trimws(ed$event_type) %in% c("ICD shock","TdP")
  n_ambiguous <- verify("r.ambiguous_event_labels")
  if (!is.na(n_ambiguous)) stopifnot(sum(ambiguous)==n_ambiguous)
  ed$event[ambiguous] <- 0
  fit_model(paste0(label,"_censor_uncertain_labels"), ed)
}
write.csv(do.call(rbind, metrics), file.path(out,"model_metrics.csv"), row.names=FALSE)
write.csv(do.call(rbind, coefficients), file.path(out,"model_coefficients.csv"), row.names=FALSE)

# Variant-cluster resampling preserves all patients sharing the sampled assay value.
# Refit both models, assess on the bootstrap sample and original sample, then subtract optimism.
bootstrap <- function(id) {
  z <- fitted[[id]]
  d <- z$data
  groups <- split(seq_len(nrow(d)), d$variant_id)
  set.seed(SEED)
  values <- matrix(NA_real_, nrow=B, ncol=5)
  colnames(values) <- c("gain","optimism_base","optimism_full","c_base_boot","c_full_boot")
  score <- function(fit, data) {
    risk <- as.numeric(predict(fit, newdata=data, type="lp"))
    concordance(Surv(duration,event)~risk, data=data, reverse=TRUE)$concordance
  }
  for (b in seq_len(B)) {
    rows <- unlist(groups[sample.int(length(groups),length(groups),replace=TRUE)], use.names=FALSE)
    boot <- d[rows,]
    ans <- tryCatch({
      m0 <- coxph(z$fb, boot, ties="efron", control=coxph.control(eps=BOOT_EPS, iter.max=ITER_MAX))
      m1 <- coxph(z$ff, boot, ties="efron", control=coxph.control(eps=BOOT_EPS, iter.max=ITER_MAX))
      if(any(!is.finite(c(coef(m0),coef(m1)))) || any(sqrt(diag(vcov(m1)))>MAX_SE)) stop("unstable draw")
      c0 <- score(m0,boot); c1 <- score(m1,boot)
      c(c1-c0,c0-score(m0,d),c1-score(m1,d),c0,c1)
    }, warning=function(w) rep(NA_real_,5), error=function(e) rep(NA_real_,5))
    values[b,] <- ans
  }
  good <- complete.cases(values)
  if(sum(good)<MIN_OK*B) stop("Too many failed bootstrap draws")
  app <- metrics[[id]]
  c0 <- app$c_base-mean(values[good,2]); c1 <- app$c_full-mean(values[good,3])
  write.csv(data.frame(draw=seq_len(B),values),file.path(out,paste0("bootstrap_",id,".csv")),row.names=FALSE)
  data.frame(model_id=id, attempted=B, successful=sum(good), failed=sum(!good),
      c_base_apparent=app$c_base,c_full_apparent=app$c_full,gain_apparent=app$c_gain,
      gain_lower=unname(quantile(values[good,1],.025)),gain_upper=unname(quantile(values[good,1],.975)),
      c_base_corrected=c0,c_full_corrected=c1,gain_corrected=c1-c0)
}
if (B>0) {
  boot_ids <- if (release == "2.12") "documented_prescription" else
    c("primary_age","documented_prescription","documented_prescription_age")
  summaries <- lapply(boot_ids, function(id) {cat("Bootstrap",id,"\n"); bootstrap(id)})
  write.csv(do.call(rbind,summaries),file.path(out,"discrimination.csv"),row.names=FALSE)
}
writeLines(c(capture.output(sessionInfo()),"Efron ties; R survival variant-cluster sandwich variance."),
           file.path(out,"runtime.txt"))
