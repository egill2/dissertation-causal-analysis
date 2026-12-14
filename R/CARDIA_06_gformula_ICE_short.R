#################################################################################
###  CARDIA -- ICE g-formula for birth histories across five age bands       ###
#################################################################################
## Age bands: b1 <20, b2 20-24, b3 25-29, b4 30-34, b5 35+.
## Birth pattern = any birth (1) or none (0) in each band, e.g. (1,0,0,0,0); 2^5 = 32 patterns.
## For each pattern: mean midlife cognitive score if every woman had followed that pattern.
## Estimate 33 = natural course (births as observed).
##
## ICE (Bang & Robins 2005): regressions fitted backward from band 5 to band 1.
##   band 5   : score ~ band-5 confounders + births b1-b5 + fixed confounders
##              (women followed to band 5 with the score measured)
##   band 4..1: outcome = predictions from the next band
##   Before each prediction the band's birth is set to the pattern value, only for women
##   still able to give birth (atrisk = 1). Estimate = mean of the band-1 predictions.
## SE: 50 bootstrap resamples within each imputed dataset, then Rubin's rules over 20 datasets.
## Comparisons (Tier 1): pattern vs pattern.
##
## References: Robins 1986; Bang & Robins 2005 (Biometrics 61:962-973); Wen et al. 2021
## (Biometrics 77:740-753); Westreich & Cole 2010 (AJE 171:674-677); van der Laan & Petersen
## 2007 (Int J Biostat 3:3); Schomaker & Heumann 2018 (Stat Med 37:2252-2266);
## Rubin 1987; van Buuren 2018, eq 2.16-2.30.
## Code for the MSM was adapted from the hands-on materials of the Advanced Confounding
## Adjustment course (CAUSALab, 2025). The author developed the analysis code with the
## assistance of Claude (Anthropic); the author specified the analyses, reviewed all code,
## verified the results, and takes full responsibility for the code and results.
#################################################################################

setwd("/path_to_your_data")   # EDIT: folder with the imputed data

## ---- 1. Settings -------------------------------------------------------------
input_rds    <- "cardia_wide_imputed_v8.rds"
out_dir      <- "cardia_ice_results_v12"
result_rds   <- "cardia_gformula_ice_v12.rds"
outcome_vars <- c("gcs_9", "epi_9", "exec_9", "gips_9")
n_boot       <- 50

bands   <- paste0("b", 1:5)
Xt_cols <- paste0("incident_birth_", bands)      # exposure: any birth in the band (0/1)

## time-varying confounders: name = bands where used (relinc = 4:5 -> relinc_b4, relinc_b5)
## edcat = education (3 categories); hypertension and diabetes not used in b1
tv_spec <- list(edcat = 2:5, mragecat = 2:5, relinc = 4:5, everhtn = 2:5, everdm = 2:5,
                smknwn = 1:5, drinkn = 3:5, wrkft = 3:5, bmi = 2:5, depression = 4:5)
fix_vars         <- c("race", "momedcat4", "dadedcat4", "yyb", "center")
categorical_stub <- c("relinc", "edcat")
categorical_fix  <- c("race", "momedcat4", "dadedcat4", "center")

## ---- 2. Patterns and Tier 1 comparisons ---------------------------------------
patterns <- as.matrix(expand.grid(rep(list(0:1), 5)))
colnames(patterns) <- Xt_cols
patterns <- patterns[order(rowSums(patterns), apply(patterns, 1, paste, collapse = "")), ]
lab_for  <- function(v) paste0("(", paste(v, collapse = ","), ")")
rownames(patterns) <- apply(patterns, 1, lab_for)
n_pat      <- nrow(patterns)                       # 32
est_labels <- c(rownames(patterns), "natural")     # 33 estimates
n_est      <- n_pat + 1L

never <- lab_for(c(0, 0, 0, 0, 0))
one_k <- sapply(1:5, function(k) lab_for(replace(rep(0, 5), k, 1)))
pats  <- c(one_k, lab_for(c(1, 1, 0, 0, 0)), lab_for(c(0, 0, 0, 1, 1)))
what  <- c(paste0("One birth in band ", 1:5, " only"), "Births in bands 1 and 2", "Births in bands 4 and 5")
tier1_list <- data.frame(
  contrast  = c(paste(what, "vs never"), "Never vs natural course", paste(what, "vs natural course")),
  pattern_a = c(pats, never, pats),
  pattern_b = rep(c(never, "natural"), c(7, 8)))

## ---- 3. Helpers ---------------------------------------------------------------
base_of <- function(v) sub("_b[0-9]+$", "", v)                # "relinc_b4" -> "relinc"
is_cat  <- function(v, x) is.factor(x) || is.character(x) ||
  v %in% categorical_fix || base_of(v) %in% categorical_stub
wrap    <- function(v) ifelse(v %in% categorical_fix | base_of(v) %in% categorical_stub,
                              paste0("factor(", v, ")"), v)

## alive_bK = 1 if not lost to follow-up through band K
add_alive <- function(d) {
  alive <- 1L
  for (b in bands) {
    alive <- alive * ifelse(d[[paste0("ltfu_", b)]] == 1, 0L, 1L)
    d[[paste0("alive_", b)]] <- alive
  }
  d
}

## ---- 4. ICE: one dataset -> 33 estimates ------------------------------------
ice <- function(d, oc) {
  est <- setNames(numeric(n_est), est_labels)
  for (p in seq_len(n_est)) {
    pseudo <- rep(NA_real_, nrow(d))
    for (t in 5:1) {
      b <- bands[t]
      ## fitting sample and outcome
      if (t == 5) {
        fit_idx <- which(d[["alive_b5"]] == 1 & !is.na(d[[oc]])); y <- d[[oc]]
      } else {
        fit_idx <- which(d[[paste0("alive_", bands[t + 1])]] == 1); y <- pseudo
      }
      fit_df <- d[fit_idx, , drop = FALSE]
      fit_df$.y <- y[fit_idx]

      ## predictors; drop a categorical one with a single value (can happen in a bootstrap sample)
      Lt <- intersect(paste0(names(tv_spec)[sapply(tv_spec, function(s) t %in% s)], "_", b), names(d))
      covars <- c(Lt, Xt_cols[1:t], fix_vars)
      repeat {
        ok   <- complete.cases(fit_df[, c(".y", covars), drop = FALSE])
        keep <- covars[sapply(covars, function(v) !is_cat(v, fit_df[[v]]) ||
                                length(unique(na.omit(fit_df[[v]][ok]))) >= 2)]
        if (identical(keep, covars)) break
        covars <- keep
      }
      m <- lm(as.formula(paste(".y ~", paste(wrap(covars), collapse = " + "))), data = fit_df)

      ## predict for women followed at band t, with the band-t birth set to the pattern
      pred_idx <- which(d[[paste0("alive_", b)]] == 1)
      pred_df  <- d[pred_idx, , drop = FALSE]
      if (p <= n_pat) {
        r <- pred_df[[paste0("atrisk_", b)]]
        set_rows <- !is.na(r) & r == 1               # atrisk = 0: observed value kept
        pred_df[[Xt_cols[t]]][set_rows] <- patterns[p, t]
      }
      pseudo[pred_idx] <- as.numeric(predict(m, newdata = pred_df))
    }
    est[p] <- mean(pseudo[which(d[["alive_b1"]] == 1)])
  }
  stopifnot(!anyNA(est))
  est
}

## estimates (Qhat) + bootstrap covariance (Uhat) in one imputed dataset
ice_boot <- function(d, oc, B) {
  Qhat <- ice(d, oc)
  boot <- t(sapply(seq_len(B), function(i) ice(d[sample.int(nrow(d), nrow(d), replace = TRUE), , drop = FALSE], oc)))
  Uhat <- cov(boot)
  dimnames(Uhat) <- list(est_labels, est_labels)
  list(Qhat = Qhat, Uhat = Uhat)
}

## ---- 5. Rubin's rules -------------------------------------------------------
pool_rubin <- function(Q, U) {
  M <- length(Q); nm <- names(Q[[1]])
  Qbar <- Reduce(`+`, Q) / M                                                  # eq 2.16
  Ubar <- Reduce(`+`, U) / M                                                  # eq 2.18
  Bmat <- Reduce(`+`, lapply(Q, function(q) tcrossprod(q - Qbar))) / (M - 1)  # eq 2.19
  Tmat <- Ubar + (1 + 1 / M) * Bmat                                           # eq 2.20
  se <- sqrt(diag(Tmat))
  r  <- (1 + 1 / M) * diag(Bmat) / diag(Ubar)
  df <- (M - 1) * (1 + 1 / r)^2                                               # eq 2.30
  tc <- qt(0.975, df)
  out <- data.frame(term = nm, estimate = Qbar, se = se, t = Qbar / se, df = df,
                    p.value = 2 * pt(-abs(Qbar / se), df),
                    lcl = Qbar - tc * se, ucl = Qbar + tc * se,
                    fmi = (1 + 1 / M) * diag(Bmat) / diag(Tmat))
  dimnames(Tmat) <- dimnames(Bmat) <- dimnames(Ubar) <- list(nm, nm)
  attr(out, "Tmat") <- Tmat; attr(out, "Bmat") <- Bmat; attr(out, "Ubar") <- Ubar; attr(out, "M") <- M
  out
}

## weighted combination of the 33 pooled estimates: sum(w * estimate), SE, Rubin df, CI, P
lincomb <- function(w, pooled) {
  if (is.null(w)) return(data.frame(estimate = NA_real_, se = NA_real_, df = NA_real_,
                                    lcl = NA_real_, ucl = NA_real_, p.value = NA_real_))
  M  <- attr(pooled, "M")
  est <- sum(w * pooled$estimate)
  se  <- sqrt(c(t(w) %*% attr(pooled, "Tmat") %*% w))
  r   <- (1 + 1 / M) * c(t(w) %*% attr(pooled, "Bmat") %*% w) / c(t(w) %*% attr(pooled, "Ubar") %*% w)
  df  <- (M - 1) * (1 + 1 / r)^2
  tc  <- qt(0.975, df)
  data.frame(estimate = est, se = se, df = df, lcl = est - tc * se, ucl = est + tc * se,
             p.value = 2 * pt(-abs(est / se), df))
}

## ---- 6. Result tables -------------------------------------------------------
## Tier 1: pattern A - pattern B
tier1 <- function(pooled) {
  do.call(rbind, lapply(seq_len(nrow(tier1_list)), function(i) {
    w <- (est_labels == tier1_list$pattern_a[i]) - (est_labels == tier1_list$pattern_b[i])
    cbind(tier1_list[i, ], lincomb(w, pooled))
  }))
}

## ---- 7. Run -----------------------------------------------------------------
completed_list <- readRDS(input_rds)$completed_list
completed_list <- lapply(completed_list, function(d) {   # ordered factors -> plain factors
  d <- as.data.frame(d)
  for (v in names(d)) if (is.ordered(d[[v]])) d[[v]] <- factor(as.character(d[[v]]), levels = levels(d[[v]]))
  d
})
M <- length(completed_list)
dir.create(out_dir, showWarnings = FALSE)

pooled_all <- t1_all <- list()
for (oc in outcome_vars) {
  fits <- lapply(seq_len(M), function(m) {
    set.seed(20260831L + 1000L * match(oc, outcome_vars) + m)
    cat(oc, ": imputation", m, "of", M, "\n")
    ice_boot(add_alive(completed_list[[m]]), oc, n_boot)
  })
  pooled <- pool_rubin(lapply(fits, `[[`, "Qhat"), lapply(fits, `[[`, "Uhat"))
  t1 <- tier1(pooled)

  f <- function(x) file.path(out_dir, paste0("CARDIA_", oc, x))
  write.csv(pooled,        f("_17_ice_pooled_patterns_32.csv"),      row.names = FALSE)
  write.csv(t1,            f("_18_ice_tier1_default_contrasts.csv"), row.names = FALSE)
  pooled_all[[oc]] <- pooled; t1_all[[oc]] <- t1
}

saveRDS(list(patterns = patterns, pooled_patterns = pooled_all, tier1_contrasts = t1_all,
             n_boot = n_boot, natural_label = "natural", M = M), result_rds)
