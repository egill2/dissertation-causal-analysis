#################################################################################
###  CARDIA -- first and second birth: sequential nested trials, IPW          ###
#################################################################################
## A trial starts at each study wave t. Eligible: no child at Year 0, in the study at wave t,
## able to give birth, and no child (first birth) or one child (second birth) at wave t.
## A = birth k between wave t and wave t+1 (known only for women who came to wave t+1).
## Final weight = IPTW x IPCW_follow x IPCW_outcome (stabilized; numerators = A, T, V):
##   IPTW         = P(A | T, V) / P(A | L_t, V); denominator fitted in each trial
##   IPCW_follow  = product over waves of
##                  P(C_w = 0 | C_(w-1) = 0, A, T, V) / P(C_w = 0 | C_(w-1) = 0, A, T, L_(w-1), N_(w-1), V)
##                  (first wave after the trial start: no A, because A is unknown for women who did not come)
##   IPCW_outcome = P(R = 1 | A, T, V) / P(R = 1 | A, T, L, N, V), among women in the study at Year 30
##   T = trial indicators; V = time-fixed confounders; L = time-varying confounders;
##   N = number of children (denominators only). Second birth: V also includes the age at the first birth.
## Final weights truncated at the 1st and 99th percentiles of all records.
## Outcome model: Y ~ A + T + V + L_t on all trials together (pooled); Y ~ A + V + L_t in each trial,
##   L_t = time-varying confounders at the start of the trial.
## Logistic models; Firth when the smaller outcome class has < 10 records or glm does not converge.
## SE: robust sandwich clustered by woman (HC0). Rubin's rules over 20 imputed datasets
## (Barnard-Rubin df).
##
## References: Hernan et al. 2008 (Epidemiology 19:766-779); Danaei et al. 2013 (SMMR 22:70-96);
## Cole & Hernan 2008 (AJE 168:656-664); Heinze & Schemper 2002 (Stat Med 21:2409-2419);
## Rubin 1987; Barnard & Rubin 1999; van Buuren 2018, eq 2.16-2.36.
## Code for the MSM was adapted from the hands-on materials of the Advanced Confounding
## Adjustment course (CAUSALab, 2025). The author developed the analysis code with the
## assistance of Claude (Anthropic); the author specified the analyses, reviewed all code,
## verified the results, and takes full responsibility for the code and results.
#################################################################################

setwd("/path_to_your_data")   # EDIT: folder with the imputed data
library(data.table); library(logistf); library(sandwich)

## ---- 0. Settings ------------------------------------------------------------
input_rds     <- "cardia_1stbirth_wide_imputed_v2.rds"
out_csv       <- "CARDIA_1stbirth_seqtrial_pooled.csv"
trial_waves_k <- list(`1` = 1:6, `2` = 2:6)   # waves 1-6 = Year 0, 2, 5, 7, 10, 15
last_wave     <- 9                            # outcome wave (Year 30)
outcome_vars  <- c("gcs_9", "epi_9", "exec_9", "gips_9")
min_class_n   <- 10

## time-varying confounders: name = waves where measured
tv_spec <- list(edcat = 1:8, mragecat = 1:8, everhtn = 1:8, everdm = 1:8, smknwn = 1:8,
                drinkn = 1:8, wrkft = 1:8, bmi = 1:8, relinc = 3:8, depression = c(3, 5:8))
fix_vars <- c("momedcat4", "dadedcat4", "yyb", "center", "race")
cat_stub <- c("relinc", "edcat")
cat_vars <- c("race", "momedcat4", "dadedcat4", "center", "trial_wave", paste0("start_", cat_stub))
START    <- paste0("start_", names(tv_spec))

## ---- 1. Helpers -------------------------------------------------------------
L_cols  <- function(w) paste0(names(tv_spec)[sapply(tv_spec, function(x) w %in% x)], "_", w)
wrap    <- function(v) ifelse(v %in% cat_vars | sub("_[0-9]+$", "", v) %in% cat_stub, paste0("factor(", v, ")"), v)
varying <- function(d, vars) vars[vapply(vars, function(v) length(unique(na.omit(d[[v]]))) > 1, logical(1))]
form    <- function(y, vars) as.formula(paste(y, "~", if (length(vars)) paste(wrap(vars), collapse = " + ") else "1"))

## predicted P(y = 1): glm, or Firth for few events / no convergence; one value -> that value
get_prob <- function(d, y, vars) {
  yy <- d[[y]]; n1 <- sum(yy == 1)
  if (length(unique(yy)) < 2) return(rep(yy[1], nrow(d)))
  f <- form(y, varying(d, vars))
  firth <- function() logistf::logistf(f, data = d, pl = FALSE, control = logistf::logistf.control(maxit = 1000))
  if (min(n1, length(yy) - n1) < min_class_n) {
    fit <- tryCatch(firth(), error = function(e) suppressWarnings(glm(f, data = d, family = binomial())))
  } else {
    fit <- suppressWarnings(glm(f, data = d, family = binomial()))
    if (!fit$converged) fit <- firth()
  }
  as.numeric(predict(fit, newdata = d, type = "response"))
}

## weighted outcome model; returns the coefficient of A and its clustered SE
fit_effect <- function(d, oc, w, extra) {
  d <- copy(d); d[, .w := w]
  fit <- lm(form(oc, c("A", varying(d, c(fix_vars, extra)))), data = d, weights = .w)
  V   <- sandwich::vcovCL(fit, cluster = d$pid, type = "HC0", cadjust = FALSE)
  c(est = unname(coef(fit)["A"]), se = sqrt(V["A", "A"]), n_coef = length(coef(fit)))
}

## Rubin's rules with Barnard-Rubin df
pool_rubin <- function(est, se, dfcom) {
  M <- length(est); qbar <- mean(est); ubar <- mean(se^2); b <- var(est)
  tv <- ubar + (1 + 1 / M) * b; s <- sqrt(tv)
  lambda <- (1 + 1 / M) * b / tv; r <- (1 + 1 / M) * b / ubar
  df_old <- (M - 1) * (1 + 1 / r)^2
  df_obs <- ((dfcom + 1) / (dfcom + 3)) * dfcom * (1 - lambda)
  df <- 1 / (1 / df_old + 1 / df_obs); tc <- qt(0.975, df)
  data.frame(estimate = qbar, se = s, df = df, p.value = 2 * pt(-abs(qbar / s), df),
             lcl = qbar - tc * s, ucl = qbar + tc * s, fmi = (r + 2 / (df + 3)) / (r + 1))
}

## ---- 2. One row per woman: follow-up, number of children ---------------------
prepare <- function(d) {
  d <- as.data.table(d); d[, pid := .I]
  fol <- rep(1, nrow(d)); d[, fol_1 := 1]
  for (w in 2:last_wave) {                     # fol_w = 1 if in the study through wave w
    x <- d[[paste0("ltfu_", w)]]; fol <- ifelse(is.na(x) | x == 1, 0, fol)
    set(d, j = paste0("fol_", w), value = fol)
  }
  max_j <- max(as.integer(sub("^birth([0-9]+)_.*", "\\1", grep("^birth[0-9]+_event_[0-9]+$", names(d), value = TRUE))))
  for (j in 1:max_j) {                         # hasj_w = 1 if the j-th child was born by wave w
    had <- as.integer(d$baseline_parity_before_wave1 %in% j:99)
    for (w in 1:last_wave) {
      ev <- d[[paste0("birth", j, "_event_", w)]]
      if (!is.null(ev)) had <- pmax(had, ifelse(is.na(ev), 0, ev))
      set(d, j = paste0("has", j, "_", w), value = had)
    }
  }
  for (w in 1:last_wave)
    set(d, j = paste0("parity_", w), value = Reduce(`+`, lapply(1:max_j, function(j) d[[paste0("has", j, "_", w)]])))
  d[, fb_age := as.numeric(age_birth1)]
  d
}

## ---- 3. Stack the trials ------------------------------------------------------
make_trials <- function(d, k) {
  st <- rbindlist(lapply(trial_waves_k[[as.character(k)]], function(t) {
    ok <- d$baseline_parity_before_wave1 %in% 0 & d[[paste0("fol_", t)]] == 1 & d[[paste0("atrisk_", t + 1)]] %in% 1
    ok <- ok & if (k == 1) d[[paste0("has1_", t)]] == 0 else d[[paste0("has1_", t)]] == 1 & d[[paste0("has2_", t)]] == 0
    r <- copy(d[ok]); r[, trial_wave := t]
    r[, A_known := get(paste0("fol_", t + 1))]
    r[, A := ifelse(A_known == 1, get(paste0("birth", k, "_event_", t + 1)), NA)]
    r
  }), fill = TRUE)
  ## L_t: value at the trial-start wave; not measured at that wave -> one constant (absorbed by T)
  for (s in names(tv_spec)) {
    is_cat <- s %in% cat_stub
    x <- if (is_cat) rep(NA_character_, nrow(st)) else rep(NA_real_, nrow(st))
    meas <- rep(FALSE, nrow(st))
    for (t in unique(st$trial_wave)) {
      v <- paste0(s, "_", t); if (!(v %in% L_cols(t))) next
      r <- which(st$trial_wave == t)
      x[r] <- if (is_cat) as.character(st[[v]][r]) else as.numeric(as.character(st[[v]][r])); meas[r] <- TRUE
    }
    if (!any(meas)) next
    x[!meas] <- sort(unique(x[meas & !is.na(x)]))[1]
    set(st, j = paste0("start_", s), value = x)
  }
  st
}

## ---- 4. Weights and estimates in one imputed dataset --------------------------
run_one <- function(d, k, m) {
  st <- make_trials(prepare(d), k)
  fb <- if (k == 2) "fb_age" else character(0)
  num_vars <- c(fix_vars, fb, "trial_wave")
  tw <- trial_waves_k[[as.character(k)]]

  ## IPCW_follow, first wave after the trial start (no A)
  st[, `:=`(att_next = NA_integer_, p_den = NA_real_)]
  for (t in tw) {
    r <- which(st$trial_wave == t)
    st$att_next[r] <- st[[paste0("fol_", t + 1)]][r]
    st$p_den[r] <- get_prob(st[r], paste0("fol_", t + 1), c(L_cols(t), fix_vars, fb))
  }
  st[, w_follow := ifelse(att_next == 1, get_prob(st, "att_next", num_vars) / p_den, NA_real_)]

  ## IPTW (women whose birth status is known)
  st[, p_den := NA_real_]
  for (t in tw) {
    r <- which(st$trial_wave == t & st$A_known == 1)
    st$p_den[r] <- get_prob(st[r], "A", c(L_cols(t), fix_vars, fb))
  }
  r <- which(st$A_known == 1); p_num <- get_prob(st[r], "A", num_vars)
  st[, w_iptw := NA_real_]
  st$w_iptw[r] <- ifelse(st$A[r] == 1, p_num / st$p_den[r], (1 - p_num) / (1 - st$p_den[r]))

  ## IPCW_follow, later waves (with A)
  for (w in 3:last_wave) {
    r <- which(st$trial_wave <= w - 2 & st[[paste0("fol_", w - 1)]] == 1)
    if (!length(r)) next
    y <- paste0("fol_", w)
    p_d <- get_prob(st[r], y, c("A", L_cols(w - 1), paste0("parity_", w - 1), fix_vars, fb, "trial_wave"))
    p_n <- get_prob(st[r], y, c("A", num_vars))
    stay <- st[[y]][r] == 1
    st$w_follow[r[stay]] <- st$w_follow[r[stay]] * p_n[stay] / p_d[stay]
  }

  ## IPCW_outcome, final weight, outcome models (pooled and each trial)
  fin <- st[get(paste0("fol_", last_wave)) %in% 1]
  out <- list()
  for (oc in outcome_vars) {
    fin[, R := as.integer(!is.na(get(oc)))]
    p_d <- get_prob(fin, "R", c("A", L_cols(last_wave - 1), paste0("parity_", last_wave - 1), fix_vars, fb, "trial_wave"))
    p_n <- get_prob(fin, "R", c("A", num_vars))
    fin[, w_outcome := p_n / p_d]
    ana <- fin[R == 1]
    w <- ana$w_iptw * ana$w_follow * ana$w_outcome
    q <- quantile(w, c(0.01, 0.99)); w <- pmin(pmax(w, q[1]), q[2])
    sets <- c(list(pooled = rep(TRUE, nrow(ana))), setNames(lapply(tw, function(t) ana$trial_wave == t), paste0("trial_", tw)))
    for (an in names(sets)) {
      s <- sets[[an]]
      e <- fit_effect(ana[s], oc, w[s], c(fb, "trial_wave", START))
      out[[length(out) + 1]] <- data.frame(m = m, birth = k, outcome = oc, analysis = an, est = e[["est"]], se = e[["se"]],
                                           n_coef = e[["n_coef"]], n_women = length(unique(ana$pid[s])),
                                           n_A1 = sum(ana$A[s] == 1))
    }
  }
  do.call(rbind, out)
}

## ---- 5. Run, then pool ------------------------------------------------------
data_list <- lapply(readRDS(input_rds)$completed_list, as.data.frame)
data_list <- lapply(data_list, function(d) d[!(d$spec_ed_obs %in% 1), , drop = FALSE])   # childhood special education excluded
M <- length(data_list)
res <- do.call(rbind, lapply(seq_len(M), function(m) do.call(rbind, lapply(1:2, function(k) run_one(data_list[[m]], k, m)))))

pooled <- do.call(rbind, lapply(split(res, list(res$birth, res$outcome, res$analysis), drop = TRUE), function(r)
  cbind(r[1, c("birth", "outcome", "analysis", "n_women", "n_A1")],
        pool_rubin(r$est, r$se, dfcom = min(r$n_women) - max(r$n_coef)))))
pooled <- pooled[order(pooled$birth, pooled$outcome, pooled$analysis != "pooled", pooled$analysis), ]
write.csv(pooled, out_csv, row.names = FALSE)
