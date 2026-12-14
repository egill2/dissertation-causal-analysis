#################################################################################
###  CARDIA -- marginal structural model (MSM) for births across five age bands ###
#################################################################################
## Age bands: b1 <20, b2 20-24, b3 25-29, b4 30-34, b5 35+.
## MSM: score = b0 + b1*X1 + ... + b5*X5 + time-fixed confounders, where Xk = any birth in
## band k (0/1). Fitted by weighted regression; weight = product of
##   sw_a : stabilized treatment weights (birth in each band; women at risk of birth)
##   sw_c : stabilized censoring weights (not lost to follow-up in each band)
##          band 1: no censoring (weight 1); band 2: Firth logistic regression (few events)
##   sw_r : stabilized weight for having the outcome measured, among women followed
##          through band 5 (women lost before band 5 are handled by sw_c and not analysed)
## then truncated at the 1st and 99th percentiles. SE: HC0 sandwich.
## Weights and MSM are fitted in each of the 20 imputed datasets, then pooled (Rubin's rules).
## Section 5 turns the coefficients into predicted scores for the 32 birth patterns and for
## groups (parity, timing of the first birth), with all confounders fixed at the cohort mean.
##
## References: Robins, Hernan & Brumback 2000; Cole & Hernan 2008 (AJE 168:656-664);
## Hernan & Robins 2020, ch 12 and 21; Seaman & White 2013 (SMMR 22:278-295);
## Heinze & Schemper 2002 (Stat Med 21:2409-2419); Petersen et al. 2012 (SMMR 21:31-54);
## Granger et al. 2019 (Stat Med 38:5120-5132); Rubin 1987; Barnard & Rubin 1999;
## van Buuren 2018, eq 2.16-2.36; von Hippel 2007 (Sociol Methodol 37:83-117);
## VanderWeele & Hernan 2013 (J Causal Inference 1:1-20).
## Code for the MSM was adapted from the hands-on materials of the Advanced Confounding
## Adjustment course (CAUSALab, 2025). The author developed the analysis code with the
## assistance of Claude (Anthropic); the author specified the analyses, reviewed all code,
## verified the results, and takes full responsibility for the code and results.
#################################################################################

setwd("/path_to_your_data")   # EDIT: folder with the imputed data
library(data.table); library(sandwich); library(logistf)

## ---- 0. Settings ------------------------------------------------------------
input_rds    <- "cardia_wide_imputed_v8.rds"
out_dir      <- "cardia_csv_results_v13"
pooled_rds   <- "cardia_msm_mi_pooled_v13.rds"
outcome_vars <- c("gcs_9", "epi_9", "exec_9", "gips_9")

bands   <- paste0("b", 1:5)
Xt_cols <- paste0("incident_birth_", bands)
## time-varying confounders: name = bands where used (weight models only)
## edcat = education (3 categories); hypertension and diabetes not used in b1
tv_spec <- list(edcat = 2:5, mragecat = 2:5, relinc = 4:5, everhtn = 2:5, everdm = 2:5,
                smknwn = 1:5, drinkn = 3:5, wrkft = 3:5, bmi = 2:5, depression = 4:5)
tv_stub          <- names(tv_spec)
fix_vars         <- c("race", "momedcat4", "dadedcat4", "yyb", "center")
categorical_stub <- c("relinc", "edcat")
categorical_fix  <- c("race", "momedcat4", "dadedcat4", "center")

## ---- Helpers ----------------------------------------------------------------
stub_for_band <- function(t) tv_stub[sapply(tv_stub, function(s) t %in% tv_spec[[s]])]
wrap <- function(v) {                      # categorical variables -> factor(v)
  base <- sub("_last$", "", sub("_b[0-9]+$", "", v))
  ifelse(v %in% categorical_fix | base %in% categorical_stub, paste0("factor(", v, ")"), v)
}
form <- function(y, x) as.formula(paste(y, "~", paste(wrap(x), collapse = " + ")))
last_obs <- function(mat) apply(mat, 1, function(r) { r <- r[!is.na(r)]; if (length(r)) tail(r, 1) else NA_real_ })
logit <- function(f, d) suppressWarnings(glm(f, data = d, family = binomial()))
firth <- function(f, d) logistf::logistf(f, data = d, control = logistf::logistf.control(maxit = 100))

## ---- 1. Weights + MSM in one imputed dataset --------------------------------
fit_one_imputation <- function(wk, m) {
  wk <- as.data.table(wk)
  for (t in 1:5) {
    b      <- bands[t]
    Lt     <- intersect(paste0(stub_for_band(t), "_", b), names(wk))
    priorX <- if (t == 1) character(0) else Xt_cols[1:(t - 1)]

    ## (a) treatment weight: women followed and at risk of birth at band t
    rA <- wk[[paste0("atrisk_", b)]] == 1 & wk[[paste0("ltfu_", b)]] == 0
    rA[is.na(rA)] <- FALSE
    p_den <- p_num <- rep(NA_real_, nrow(wk))
    p_den[rA] <- predict(logit(form(Xt_cols[t], c(priorX, Lt, fix_vars)), wk[rA]), type = "response")
    p_num[rA] <- predict(logit(form(Xt_cols[t], c(priorX, fix_vars)),     wk[rA]), type = "response")
    sw <- ifelse(wk[[Xt_cols[t]]] == 1, p_num / p_den, (1 - p_num) / (1 - p_den))
    sw[!rA] <- 1
    set(wk, j = paste0("sw_a_", b), value = sw)

    ## (b) censoring weight: women followed through band t-1
    if (b == "b1") {
      set(wk, j = "sw_c_b1", value = 1)                   # no one is lost before band 1
    } else {
      rC <- wk[[paste0("ltfu_", bands[t - 1])]] == 0
      rC[is.na(rC)] <- FALSE
      cd <- wk[rC]
      cd$uncensored_outcome <- 1L - cd[[paste0("ltfu_", b)]]
      fit <- if (b == "b2") firth else logit   # band 2: few censored women -> Firth
      c_den <- c_num <- rep(NA_real_, nrow(wk))
      c_den[rC] <- predict(fit(form("uncensored_outcome", c(priorX, Lt, fix_vars)), cd), type = "response")
      c_num[rC] <- predict(fit(form("uncensored_outcome", c(priorX, fix_vars)),     cd), type = "response")
      sw <- c_num / c_den
      sw[!rC] <- 1
      set(wk, j = paste0("sw_c_", b), value = sw)
    }
  }
  wk[, sw_ac := Reduce(`*`, .SD), .SDcols = paste0("sw_a_", bands)]
  wk[, sw_ac := sw_ac * Reduce(`*`, .SD), .SDcols = paste0("sw_c_", bands)]

  ## last observed value of each time-varying confounder (for the outcome-measured model)
  for (s in tv_stub) {
    cols <- intersect(paste0(s, "_b", tv_spec[[s]]), names(wk))
    set(wk, j = paste0(s, "_last"), value = last_obs(as.matrix(wk[, ..cols])))
  }

  out <- list()
  for (oc in outcome_vars) {
    ## (c) weight for having the outcome measured, fitted among women followed through band 5
    wk[, reached_final := as.integer(!is.na(get(oc)) & ltfu_b5 == 0)]
    f5 <- which(wk$ltfu_b5 == 0)
    r_den <- predict(logit(form("reached_final", c(Xt_cols, paste0(tv_stub, "_last"), fix_vars)), wk[f5]), type = "response")
    r_num <- predict(logit(form("reached_final", c(Xt_cols, fix_vars)), wk[f5]), type = "response")
    wk[, sw_r := NA_real_]
    set(wk, i = f5, j = "sw_r", value = r_num / r_den)

    ## (d) final weight, truncated at the 1st/99th percentiles of the analysis sample
    wk[, sw := sw_ac * sw_r]
    tr <- quantile(wk$sw[wk$reached_final == 1], c(0.01, 0.99), na.rm = TRUE)
    wk[, sw_trunc := pmin(pmax(sw, tr[1]), tr[2])]

    ## (e) MSM
    ana <- wk[reached_final == 1]
    fit <- glm(as.formula(paste(oc, "~", paste(c(Xt_cols, wrap(fix_vars)), collapse = " + "))),
               data = ana, weights = sw_trunc)
    V <- vcovHC(fit, type = "HC0")
    dimnames(V) <- list(names(coef(fit)), names(coef(fit)))
    out[[oc]] <- list(coef = coef(fit), vcov = V, n_ana = nrow(ana),
                      wdiag = weight_diag(ana$sw, ana$sw_trunc, oc, m, tr))
  }
  out
}

## weight summary: distribution, effective sample size, share truncated
weight_diag <- function(w, w_tr, oc, m, tr) {
  ess <- function(x) { x <- x[is.finite(x)]; sum(x)^2 / sum(x^2) }
  f <- w[is.finite(w)]
  q <- quantile(f, c(0.01, 0.5, 0.99), names = FALSE)
  data.frame(outcome = oc, m = m, weight = "sw_msm", n = length(w), n_nonfinite = sum(!is.finite(w)),
             min = min(f), q01 = q[1], median = q[2], mean = mean(f), q99 = q[3], max = max(f),
             ess = ess(w), ess_trunc = ess(w_tr),
             n_trunc_low = sum(w < tr[1], na.rm = TRUE), n_trunc_high = sum(w > tr[2], na.rm = TRUE),
             pct_trunc = 100 * mean(w < tr[1] | w > tr[2], na.rm = TRUE), row.names = NULL)
}

## ---- 2. Rubin's rules (Barnard-Rubin df) ------------------------------------
br_df <- function(B, U, M, dfcom) {        # df from between (B) and within (U) variance
  r      <- (1 + 1 / M) * B / U
  df_old <- (M - 1) * (1 + 1 / r)^2                          # eq 2.30
  lambda <- (1 + 1 / M) * B / (U + (1 + 1 / M) * B)          # eq 2.24
  df_obs <- ((dfcom + 1) / (dfcom + 3)) * dfcom * (1 - lambda)  # eq 2.31
  list(df = 1 / (1 / df_old + 1 / df_obs), r = r, lambda = lambda)  # eq 2.32
}
pool_rubin <- function(Q, U, dfcom) {
  M <- length(Q); nm <- names(Q[[1]])
  Qbar <- Reduce(`+`, Q) / M
  Ubar <- Reduce(`+`, U) / M
  Bmat <- Reduce(`+`, lapply(Q, function(q) tcrossprod(q - Qbar))) / (M - 1)
  Tmat <- Ubar + (1 + 1 / M) * Bmat
  se <- sqrt(diag(Tmat))
  d  <- br_df(diag(Bmat), diag(Ubar), M, dfcom)
  tc <- qt(0.975, d$df)
  out <- data.frame(term = nm, estimate = Qbar, se = se, t = Qbar / se, df = d$df,
                    p.value = 2 * pt(-abs(Qbar / se), d$df), lcl = Qbar - tc * se, ucl = Qbar + tc * se,
                    lambda = d$lambda, fmi = (d$r + 2 / (d$df + 3)) / (d$r + 1))
  dimnames(Tmat) <- dimnames(Bmat) <- dimnames(Ubar) <- list(nm, nm)
  attr(out, "Tmat") <- Tmat; attr(out, "Bmat") <- Bmat; attr(out, "Ubar") <- Ubar
  attr(out, "M") <- M; attr(out, "dfcom") <- dfcom
  out
}

## ---- 3. Run in each imputed dataset, then pool ------------------------------
completed_list <- lapply(readRDS(input_rds)$completed_list, function(d) {
  d <- as.data.frame(d)                  # ordered factors -> plain factors
  for (v in names(d)) if (is.ordered(d[[v]])) d[[v]] <- factor(as.character(d[[v]]), levels = levels(d[[v]]))
  d
})
M <- length(completed_list)
fits <- lapply(seq_len(M), function(m) fit_one_imputation(completed_list[[m]], m))

pooled_list <- wdiag_list <- list()
for (oc in outcome_vars) {
  f_oc  <- lapply(fits, `[[`, oc)
  dfcom <- f_oc[[1]]$n_ana - length(f_oc[[1]]$coef)
  pooled_list[[oc]] <- pool_rubin(lapply(f_oc, `[[`, "coef"), lapply(f_oc, `[[`, "vcov"), dfcom)
  wdiag_list[[oc]] <- do.call(rbind, lapply(f_oc, `[[`, "wdiag"))
}

## ---- 5. Predicted scores for patterns and groups, and contrasts -------------
patterns <- as.matrix(expand.grid(rep(list(0:1), 5)))
colnames(patterns) <- Xt_cols
patterns  <- patterns[order(rowSums(patterns), apply(patterns, 1, paste, collapse = "")), ]
rownames(patterns) <- NULL
pat_codes <- apply(patterns, 1, paste, collapse = "")
pat_names <- paste0("pattern_", pat_codes)

run_section5 <- function(oc, pooled, f_oc) {
  coef_terms <- names(f_oc[[1]]$coef)
  fix_terms  <- setdiff(coef_terms, c("(Intercept)", Xt_cols))

  band_tab <- pooled[pooled$term %in% Xt_cols, c("term", "estimate", "se", "lcl", "ucl", "p.value")]
  band_tab$term <- paste("Incident birth at band", sub("incident_birth_b", "", band_tab$term))

  ## observed birth histories (not imputed) of women followed through band 5 with the outcome measured
  d1  <- completed_list[[1]]
  sub <- d1[!is.na(d1[[oc]]) & d1$ltfu_b5 == 0, , drop = FALSE]
  X   <- as.matrix(sub[, Xt_cols])
  par <- rowSums(X)
  fb  <- apply(X, 1, function(r) if (any(r == 1)) min(which(r == 1)) else NA)   # band of first birth
  groups <- list(
    never = par == 0, ever = par >= 1, parity0 = par == 0, parity1 = par == 1, parity2 = par == 2,
    parity3 = par == 3, parity4plus = par >= 4,
    early_1birth = par == 1 & fb %in% 1:2, late_1birth = par == 1 & fb %in% 4:5,
    teen = par >= 1 & fb == 1, nonteen = par >= 1 & fb >= 2,
    lt25 = par >= 1 & fb <= 2, ge25 = par >= 1 & fb >= 3,
    lt30 = par >= 1 & fb <= 3, ge30 = par >= 1 & fb >= 4,
    lt35 = par >= 1 & fb <= 4, ge35 = par >= 1 & fb == 5,
    band1only = par == 1 & fb == 1, band2only = par == 1 & fb == 2, band3only = par == 1 & fb == 3,
    band4only = par == 1 & fb == 4, band5only = par == 1 & fb == 5)
  groups <- lapply(groups, function(g) which(g))

  ## birth part of each estimate: a pattern, or a group's average birth history
  x_part <- lapply(seq_len(nrow(patterns)), function(i) c(`(Intercept)` = 1, patterns[i, ]))
  names(x_part) <- pat_names
  for (g in names(groups)) if (length(groups[[g]]) > 0)
    x_part[[g]] <- colMeans(cbind(`(Intercept)` = 1, X)[groups[[g]], , drop = FALSE])
  est_names <- names(x_part)

  ## confounders fixed at the whole-cohort mean of each imputed dataset
  rhs <- as.formula(paste("~", paste(c(Xt_cols, wrap(fix_vars)), collapse = " + ")))
  Q <- U <- vector("list", M)
  for (m in seq_len(M)) {
    fix_mean <- colMeans(model.matrix(rhs, data = completed_list[[m]])[, fix_terms, drop = FALSE])
    L <- matrix(0, length(est_names), length(coef_terms), dimnames = list(est_names, coef_terms))
    for (e in est_names) { L[e, names(x_part[[e]])] <- x_part[[e]]; L[e, fix_terms] <- fix_mean }
    Q[[m]] <- setNames(as.numeric(L %*% f_oc[[m]]$coef), est_names)
    U[[m]] <- L %*% f_oc[[m]]$vcov %*% t(L)
    dimnames(U[[m]]) <- list(est_names, est_names)
  }
  est <- pool_rubin(Q, U, dfcom = f_oc[[1]]$n_ana - length(coef_terms))
  Qbar <- setNames(est$estimate, est$term); Tm <- attr(est, "Tmat")

  ## A - B with SE from the pooled covariance and contrast-specific df
  contrast <- function(a, b, label) {
    if (!(a %in% est_names) || !(b %in% est_names))
      return(data.frame(contrast = label, estimate = NA_real_, se = NA_real_, df = NA_real_,
                        lcl = NA_real_, ucl = NA_real_, p.value = NA_real_))
    w  <- (est_names == a) - (est_names == b)
    e  <- sum(w * Qbar)
    se <- sqrt(c(t(w) %*% Tm %*% w))
    df <- br_df(c(t(w) %*% attr(est, "Bmat") %*% w), c(t(w) %*% attr(est, "Ubar") %*% w), M,
                attr(est, "dfcom"))$df
    tc <- qt(0.975, df)
    data.frame(contrast = label, estimate = e, se = se, df = df, lcl = e - tc * se, ucl = e + tc * se,
               p.value = 2 * pt(-abs(e / se), df))
  }
  pairwise <- function(nms) do.call(rbind, lapply(combn(nms, 2, simplify = FALSE), function(p)
    contrast(p[2], p[1], paste0(p[2], "_vs_", p[1]))))

  group_pred <- do.call(rbind, lapply(names(groups), function(g) data.frame(
    group = g, n = length(groups[[g]]),
    estimate = if (g %in% est_names) Qbar[[g]] else NA_real_,
    se       = if (g %in% est_names) sqrt(Tm[g, g]) else NA_real_)))

  cmp <- rbind(
    c("ever", "never", "Ever vs Never"),
    c("parity1", "parity0", "Parity 1 vs 0"), c("parity2", "parity0", "Parity 2 vs 0"),
    c("parity3", "parity0", "Parity 3 vs 0"), c("parity4plus", "parity0", "Parity 4+ vs 0"),
    c("parity2", "parity1", "Parity 2 vs 1"), c("parity3", "parity2", "Parity 3 vs 2"),
    c("parity4plus", "parity3", "Parity 4+ vs 3"),
    c("teen", "nonteen", "Teen (<20) vs non-teen, first birth, any parity"),
    c("lt25", "ge25", "<25 vs >=25, first birth, any parity"),
    c("lt30", "ge30", "<30 vs >=30, first birth, any parity"),
    c("lt35", "ge35", "<35 vs >=35, first birth, any parity"),
    c("lt25", "ge30", "<25 vs >=30 (25-30 excluded), first birth, any parity"),
    c("early_1birth", "late_1birth", "Early (b1-2) vs Late (b4-5), parity=1 only"))
  contrasts <- do.call(rbind, lapply(seq_len(nrow(cmp)), function(i) contrast(cmp[i, 1], cmp[i, 2], cmp[i, 3])))

  ## 32 patterns with the number of women who actually had each pattern
  n_final <- sapply(pat_codes, function(pc) sum(apply(X, 1, paste, collapse = "") == pc))
  n_base  <- sapply(pat_codes, function(pc) sum(apply(as.matrix(d1[, Xt_cols]), 1, paste, collapse = "") == pc))
  pattern_pred <- data.frame(patterns, estimate = Qbar[pat_names], se = sqrt(diag(Tm)[pat_names]),
                             n_obs_final = unname(n_final), n_obs_baseline = unname(n_base), row.names = NULL)
  pattern_vs_never <- do.call(rbind, lapply(2:length(pat_names), function(i)
    contrast(pat_names[i], pat_names[1], paste0(pat_names[i], "_vs_never"))))
  pattern_vs_never$n_obs_final    <- unname(n_final[-1])
  pattern_vs_never$n_obs_baseline <- unname(n_base[-1])

  list(raw_band_table = band_tab, group_pred = group_pred, contrasts = contrasts,
       parity_pairwise = pairwise(c("parity0", "parity1", "parity2", "parity3", "parity4plus")),
       band_pairwise   = pairwise(c("never", paste0("band", 1:5, "only"))),
       pattern_pred = pattern_pred, pattern_vs_never = pattern_vs_never, est_pooled = est)
}
section5_list <- lapply(setNames(outcome_vars, outcome_vars), function(oc)
  run_section5(oc, pooled_list[[oc]], lapply(fits, `[[`, oc)))

## ---- Save -------------------------------------------------------------------
dir.create(out_dir, showWarnings = FALSE)
for (oc in outcome_vars) {
  s5 <- section5_list[[oc]]
  tabs <- list("01_pooled_coef" = pooled_list[[oc]], "02_raw_band_table" = s5$raw_band_table,
               "03_group_pred" = s5$group_pred, "04_core_contrasts" = s5$contrasts,
               "05_parity_pairwise" = s5$parity_pairwise, "06_band_pairwise" = s5$band_pairwise,
               "07_pattern_pred_32" = s5$pattern_pred, "08_pattern_vs_never" = s5$pattern_vs_never,
               "00_weight_diagnostics" = wdiag_list[[oc]])
  for (k in names(tabs))
    write.csv(tabs[[k]], file.path(out_dir, paste0("CARDIA_", oc, "_", k, ".csv")), row.names = FALSE)
}
saveRDS(list(fits = fits, pooled = pooled_list, section5 = section5_list, weight_diag = wdiag_list), pooled_rds)
