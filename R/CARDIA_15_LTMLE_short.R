#################################################################################
###  CARDIA -- longitudinal TMLE (ltmle) for static birth patterns            ###
#################################################################################
## Age bands: b1 <20, b2 20-24, b3 25-29, b4 30-34, b5 35+. Same confounders as the MSM and ICE.
## Arms: target (default: birth before age 20 only, (1,0,0,0,0)), never (0,0,0,0,0) and the
## natural course (births as observed; only loss to follow-up is handled).
## Data in ltmle's time order: W, [L_b1, uncensored_b1, A_b1], ..., [L_b5, uncensored_b5, A_b5],
## uncensored_final, Y. Values after loss to follow-up are NA. A woman without a measured
## score is censored at the last node (imputed outcomes reset to missing).
## Women unable to give birth (atrisk = 0: hysterectomy, natural menopause, bilateral
## oophorectomy) keep "no birth" in every arm: the regime is 0 for them and P(birth) = 0 is
## given to ltmle as known (deterministic.g.function). atrisk is not a model covariate.
## Models: SuperLearner. SE: influence curve; contrast SE = sd(IC_a - IC_b) / sqrt(n).
## Repeated in each imputed dataset, then pooled (Rubin's rules, Rubin df).
##
## References: van der Laan & Gruber 2012 (Int J Biostat 8:9); Lendle et al. 2017
## (J Stat Softw 81:1-21); van der Laan, Polley & Hubbard 2007 (Stat Appl Genet Mol Biol 6:25);
## van der Laan & Petersen 2007 (Int J Biostat 3:3); Westreich & Cole 2010 (AJE 171:674-677);
## Petersen et al. 2012 (SMMR 21:31-54); Rubin 1987; van Buuren 2018; von Hippel 2007.
## Schomaker et al. 2019 (Stat Med 38:4888-4911).
## Code for the MSM was adapted from the hands-on materials of the Advanced Confounding
## Adjustment course (CAUSALab, 2025). The author developed the analysis code with the
## assistance of Claude (Anthropic); the author specified the analyses, reviewed all code,
## verified the results, and takes full responsibility for the code and results.
#################################################################################

setwd("/path_to_your_data")   # EDIT: folder with the imputed data
library(ltmle); library(SuperLearner)   # learners also need glmnet, earth, ranger

## ---- 0. Settings ------------------------------------------------------------
in_path        <- "cardia_wide_imputed_v8.rds"
prefix         <- "cardia"
outcome_vars   <- c("gcs_9")             # other domains: run separately, e.g. c("epi_9", "exec_9", "gips_9")
TARGET_PATTERN <- c(1, 0, 0, 0, 0)
REF_ARMS       <- list(never = c(0, 0, 0, 0, 0), natural = "natural")
SL_LIBRARY_GCS   <- c("SL.glm", "SL.mean", "SL.glmnet", "SL.earth", "SL.ranger.small")
SL_LIBRARY_OTHER <- c("SL.glm", "SL.mean", "SL.glmnet")      # faster set for the other domains
SL_CV_FOLDS <- 5L
seed_base   <- 20260902
G_BOUNDS    <- c(0.01, 1)                # cumulative probabilities below 0.01 set to 0.01

bands   <- paste0("b", 1:5)
Xt_cols <- paste0("incident_birth_", bands)
## edcat = education (3 categories); hypertension and diabetes not used in b1
tv_spec <- list(edcat = 2:5, mragecat = 2:5, relinc = 4:5, everhtn = 2:5, everdm = 2:5,
                smknwn = 1:5, drinkn = 3:5, wrkft = 3:5, bmi = 2:5, depression = 4:5)
fix_vars         <- c("race", "momedcat4", "dadedcat4", "yyb", "center")
categorical_fix  <- c("race", "momedcat4", "dadedcat4", "center")
categorical_stub <- c("relinc", "edcat")
atrisk_cols      <- paste0("atrisk_", bands)

## learners and output file names
is_gcs     <- all(outcome_vars == "gcs_9")
SL_LIBRARY <- if (is_gcs) SL_LIBRARY_GCS else SL_LIBRARY_OTHER
pat_str    <- function(p) if (identical(p, "natural")) "natural" else paste0("p", paste(as.integer(p), collapse = ""))
tag <- paste0("ltmle_SL_", pat_str(TARGET_PATTERN), "_ref-", paste(names(REF_ARMS), collapse = "-"), "_full",
              if (!is_gcs) paste0("_oc-", paste(outcome_vars, collapse = "-"), "_SLlight") else "")
out_rds <- sprintf("%s_tmle_regime_%s_v5.rds", prefix, tag)

## smaller random forest (100 trees) to limit memory
SL.ranger.small <- function(Y, X, newX, family, obsWeights, num.trees = 100,
                            mtry = floor(sqrt(ncol(X))),
                            min.node.size = if (family$family == "gaussian") 20 else 10, ...) {
  SL.ranger(Y = Y, X = X, newX = newX, family = family, obsWeights = obsWeights,
            num.trees = num.trees, mtry = mtry, min.node.size = min.node.size, ...)
}

## ---- 1. Helpers -------------------------------------------------------------
to01 <- function(x) as.integer(as.numeric(as.character(x)))
regime <- function(p, atrisk_mat) {      # woman x band regime; 0 where a birth is impossible
  m <- matrix(as.integer(p), nrow = nrow(atrisk_mat), ncol = 5, byrow = TRUE)
  m[atrisk_mat == 0] <- 0L
  m
}
## categorical -> 0/1 dummies (first category = reference); numeric kept
to_numeric_cols <- function(d, cols) {
  map <- list()
  for (v in cols) {
    x <- d[[v]]
    if (is.factor(x) || is.character(x)) {
      x <- factor(x); lv <- levels(x)
      if (length(lv) <= 2) {
        num <- suppressWarnings(as.numeric(as.character(x)))
        if (any(is.na(num) & !is.na(x))) num <- as.numeric(x == lv[length(lv)])
        d[[v]] <- num; map[[v]] <- v
      } else {
        map[[v]] <- paste0(v, "_L", lv[-1])
        for (l in lv[-1]) d[[paste0(v, "_L", l)]] <- as.numeric(x == l)
      }
    } else { d[[v]] <- as.numeric(x); map[[v]] <- v }
  }
  list(df = d, map = map)
}
not_constant <- function(d, cols, rows) cols[sapply(cols, function(v) {
  x <- d[[v]][rows]; x <- x[!is.na(x)]; length(x) >= 2 && length(unique(x)) >= 2 })]

## model formulas: all earlier variables except atrisk, censoring and outcome nodes
build_forms <- function(w, Anodes, Cnodes, Lnodes, Ynodes) {
  nm  <- names(w)
  bt  <- function(v) ifelse(make.names(v) == v, v, paste0("`", v, "`"))
  rhs <- function(node) {
    parents <- setdiff(nm[seq_len(match(node, nm) - 1L)], c(atrisk_cols, Cnodes, Ynodes))
    if (length(parents) == 0) "1" else paste(bt(parents), collapse = " + ")
  }
  LY <- nm[nm %in% c(Lnodes, Ynodes)]; AC <- nm[nm %in% c(Anodes, Cnodes)]
  list(Qform = setNames(paste("Q.kplus1 ~", vapply(LY, rhs, "")), LY),
       gform = setNames(paste(bt(AC), "~", vapply(AC, rhs, "")), AC))
}
## P(birth) = 0 is known for women with atrisk = 0 at that band
det_g_atrisk <- function(data, current.node, nodes) {
  nm <- names(data)[current.node]
  if (!(nm %in% Xt_cols)) return(NULL)
  ar_col <- paste0("atrisk_", bands[match(nm, Xt_cols)])
  if (!(ar_col %in% names(data))) return(NULL)
  det <- !is.na(data[[ar_col]]) & data[[ar_col]] == 0
  if (!any(det)) return(NULL)
  list(is.deterministic = det, prob1 = 0)
}

## ---- 2. Wide data in ltmle's node order -------------------------------------
prep_ltmle <- function(d, oc) {
  d <- as.data.frame(d); n <- nrow(d)
  alive <- matrix(1L, n, 5)                                  # 1 = not lost through band t
  for (t in 1:5) alive[, t] <- (if (t == 1) 1L else alive[, t - 1]) * ifelse(to01(d[[paste0("ltfu_", bands[t])]]) == 1L, 0L, 1L)
  first_cens <- apply(alive, 1, function(a) if (any(a == 0)) min(which(a == 0)) else 6L)
  reached <- as.integer(!is.na(d[[oc]]))

  L_raw <- lapply(1:5, function(t) {
    s <- names(tv_spec)[sapply(tv_spec, function(r) t %in% r)]
    intersect(paste0(s, "_", bands[t]), names(d))
  })
  fix_use <- intersect(fix_vars, names(d))
  for (v in unique(c(fix_use, unlist(L_raw))))
    if ((v %in% categorical_fix || sub("_b[0-9]+$", "", v) %in% categorical_stub) && !is.factor(d[[v]])) d[[v]] <- factor(d[[v]])
  conv <- to_numeric_cols(d, unique(c(fix_use, unlist(L_raw)))); d <- conv$df
  expand <- function(cols) unlist(lapply(cols, function(v) conv$map[[v]]), use.names = FALSE)
  W_cols <- expand(fix_use)
  L_cols <- lapply(L_raw, expand)

  atrisk_mat <- sapply(atrisk_cols, function(v) to01(d[[v]])); colnames(atrisk_mat) <- bands
  for (t in 1:5) { d[[atrisk_cols[t]]] <- atrisk_mat[, t]; L_cols[[t]] <- c(L_cols[[t]], atrisk_cols[t]) }

  ## drop constant columns (W: everyone; L of band t: women followed at band t)
  dropped <- setdiff(W_cols, W_cols <- not_constant(d, W_cols, rep(TRUE, n)))
  for (t in 1:5) {
    keep <- not_constant(d, L_cols[[t]], first_cens > t - 1)
    dropped <- c(dropped, setdiff(L_cols[[t]], keep)); L_cols[[t]] <- keep
  }

  out <- data.frame(row.names = seq_len(n))
  for (v in W_cols) out[[v]] <- d[[v]]
  Lnodes <- character(0)
  for (t in 1:5) {
    for (v in L_cols[[t]]) { x <- d[[v]]; x[first_cens < t] <- NA; out[[v]] <- x; Lnodes <- c(Lnodes, v) }
    unc <- ifelse(alive[, t] == 1, "uncensored", "censored"); unc[first_cens < t] <- NA
    out[[paste0("uncensored_", bands[t])]] <- factor(unc, levels = c("censored", "uncensored"))
    a <- to01(d[[Xt_cols[t]]]); a[first_cens <= t] <- NA
    out[[Xt_cols[t]]] <- a
  }
  lost <- first_cens <= 5
  unc <- ifelse(reached == 1, "uncensored", "censored"); unc[lost] <- NA
  out$uncensored_final <- factor(unc, levels = c("censored", "uncensored"))
  y <- d[[oc]]; y[lost | reached == 0] <- NA
  out$Y <- y

  ## diagnostics: women whose observed pattern equals the arm, and who followed it to the end
  obs <- sapply(Xt_cols, function(v) to01(d[[v]]))
  obs_str  <- apply(obs, 1, paste, collapse = "")
  eligible <- !lost & reached == 1
  arms <- c(list(target = TARGET_PATTERN), REF_ARMS)
  n_support <- sapply(arms, function(p) if (identical(p, "natural")) sum(eligible) else
    sum(rowSums(obs == regime(p, atrisk_mat)) == 5L & eligible))
  pattern_n <- sapply(arms, function(p) if (identical(p, "natural")) n else
    sum(obs_str == paste(as.integer(p), collapse = "")))
  n_node <- c(n_start = n, setNames(sapply(1:5, function(t) sum(first_cens > t)), paste0("n_alive_", bands)),
              n_final = sum(eligible))

  list(wide = out, Anodes = Xt_cols, Cnodes = c(paste0("uncensored_", bands), "uncensored_final"),
       Lnodes = Lnodes, Ynodes = "Y", dropped = dropped, n_node = n_node,
       pattern_n = pattern_n, n_support = n_support, atrisk_mat = atrisk_mat)
}

## ---- 3. Fit one arm ---------------------------------------------------------
fit_arm <- function(prep, arm, seed) {
  set.seed(seed)
  w <- prep$wide; n_warn <- 0L; t0 <- Sys.time()
  old <- options(show.error.messages = FALSE); on.exit(options(old), add = TRUE)
  p <- if (arm == "target") TARGET_PATTERN else REF_ARMS[[arm]]
  if (identical(p, "natural")) {         # natural course: no birth intervention; births are L nodes
    Anodes <- NULL; Lnodes <- intersect(names(w), c(prep$Lnodes, prep$Anodes)); abar <- NULL
  } else {
    Anodes <- prep$Anodes; Lnodes <- prep$Lnodes; abar <- regime(p, prep$atrisk_mat)
  }
  fm <- build_forms(w, Anodes, prep$Cnodes, Lnodes, prep$Ynodes)
  res <- withCallingHandlers(
    suppressMessages(ltmle(data = w, Anodes = Anodes, Cnodes = prep$Cnodes, Lnodes = Lnodes, Ynodes = prep$Ynodes,
                           abar = abar, Qform = fm$Qform, gform = fm$gform,
                           deterministic.g.function = det_g_atrisk,
                           SL.library = SL_LIBRARY, SL.cvControl = list(V = SL_CV_FOLDS),
                           gbounds = G_BOUNDS, variance.method = "ic", estimate.time = FALSE)),
    warning = function(cnd) { n_warn <<- n_warn + 1L; invokeRestart("muffleWarning") })
  ss <- summary(res)$treatment
  ## positivity: share of used cumulative probabilities that hit the bound, smallest unbounded one
  g_diag <- tryCatch({
    cg <- as.matrix(res$cum.g); cgu <- as.matrix(res$cum.g.unbounded)
    ok <- as.matrix(res$cum.g.used) & !is.na(cg) & !is.na(cgu)
    c(prop_trunc = if (any(ok)) mean((abs(cg - cgu) > 1e-12)[ok]) else 0,
      min_cumg_unb = if (any(ok)) min(cgu[ok]) else NA_real_)
  }, error = function(e) c(prop_trunc = NA, min_cumg_unb = NA))
  list(est = c(estimate = unname(ss$estimate), se = unname(ss$std.dev)), IC = as.numeric(res$IC$tmle),
       g_diag = g_diag, n_warn = n_warn, elapsed = as.numeric(Sys.time() - t0, units = "secs"))
}
contrast_from_ic <- function(a, b)
  c(estimate = unname(a$est["estimate"] - b$est["estimate"]), se = sd(a$IC - b$IC) / sqrt(length(a$IC)))

## ---- 4. Run: outcome x imputed dataset x arm --------------------------------
completed_list <- readRDS(in_path)$completed_list
M <- length(completed_list)
arm_names <- c("target", names(REF_ARMS))
pat_label <- function(p) paste0("(", paste(as.integer(p), collapse = ","), ")")
arm_labels <- list(target = paste0("target ", pat_label(TARGET_PATTERN), " subject to atrisk structural zeros"))
for (nm in names(REF_ARMS)) arm_labels[[nm]] <- if (identical(REF_ARMS[[nm]], "natural"))
  "natural course (censoring-adjusted, no birth intervention)" else
  paste0(nm, " ", pat_label(REF_ARMS[[nm]]), " subject to atrisk structural zeros")
contrast_defs <- lapply(setNames(names(REF_ARMS), paste0("target_vs_", names(REF_ARMS))), function(nm)
  list(a = "target", b = nm, label = paste0("E[Y^", pat_str(TARGET_PATTERN), "] - E[Y^", pat_str(REF_ARMS[[nm]]), "]")))

raw <- list()
for (oc in outcome_vars) {
  for (m in seq_len(M)) {
    cat(oc, ": imputation", m, "of", M, "\n")
    prep <- prep_ltmle(completed_list[[m]], oc)
    arms <- lapply(setNames(arm_names, arm_names), function(an)
      fit_arm(prep, an, seed = seed_base + 1000L * m + match(an, arm_names)))
    raw[[oc]][[paste0("m", m)]] <- list(
      m = m, contrasts = lapply(contrast_defs, function(cd) contrast_from_ic(arms[[cd$a]], arms[[cd$b]])),
      arms = lapply(arms, `[[`, "est"), g_diag = lapply(arms, `[[`, "g_diag"),
      n_warn = sapply(arms, `[[`, "n_warn"), elapsed = sapply(arms, `[[`, "elapsed"),
      n_node = prep$n_node, pattern_n = prep$pattern_n, n_support = prep$n_support, dropped = prep$dropped)
  }
}

## ---- 5. Rubin's rules across imputed datasets -------------------------------
pool1 <- function(est, se) {             # one estimate: M values and their SEs
  M <- length(est); Qbar <- mean(est); Ubar <- mean(se^2); B <- var(est)
  Tv <- Ubar + (1 + 1 / M) * B; s <- sqrt(Tv)
  r  <- (1 + 1 / M) * B / Ubar
  df <- (M - 1) * (1 + 1 / r)^2           # Rubin (1987) df
  tc <- qt(0.975, df)
  c(estimate = Qbar, se = s, lcl = Qbar - tc * s, ucl = Qbar + tc * s,
    p.value = 2 * pt(-abs(Qbar / s), df), fmi = (1 + 1 / M) * B / Tv)
}
summarise_terms <- function(what, labels) do.call(rbind, lapply(names(raw), function(oc) {
  e <- raw[[oc]]
  do.call(rbind, lapply(names(e[[1]][[what]]), function(tm) {
    p <- pool1(sapply(e, function(x) x[[what]][[tm]]["estimate"]), sapply(e, function(x) x[[what]][[tm]]["se"]))
    data.frame(outcome = oc, term = tm, label = labels[[tm]], t(p), n_imputations = length(e), provisional = FALSE)
  }))
}))
contrast_tab <- summarise_terms("contrasts", lapply(contrast_defs, `[[`, "label"))
arm_tab      <- summarise_terms("arms", arm_labels)
diag_tab <- do.call(rbind, lapply(names(raw), function(oc) do.call(rbind, lapply(raw[[oc]], function(e)
  do.call(rbind, lapply(names(e$arms), function(an) data.frame(
    outcome = oc, m = e$m, arm = an, label = arm_labels[[an]],
    n_pattern_obs = unname(e$pattern_n[an]), n_support = unname(e$n_support[an]), n_final = unname(e$n_node["n_final"]),
    prop_trunc = unname(e$g_diag[[an]]["prop_trunc"]), min_cumg_unb = unname(e$g_diag[[an]]["min_cumg_unb"]),
    n_warn = unname(e$n_warn[an]))))))))

## ---- 6. Save ----------------------------------------------------------------
saveRDS(list(contrasts = contrast_tab, arms = arm_tab, diagnostics = diag_tab, raw = raw,
             settings = list(TARGET_PATTERN = TARGET_PATTERN, REF_ARMS = REF_ARMS, SL = SL_LIBRARY,
                             SL_V = SL_CV_FOLDS, gbounds = G_BOUNDS, M_all = M)), out_rds)
write.csv(contrast_tab, sprintf("%s_tmle_regime_%s_contrasts_v5.csv", prefix, tag),   row.names = FALSE, na = "")
write.csv(arm_tab,      sprintf("%s_tmle_regime_%s_arms_v5.csv", prefix, tag),        row.names = FALSE, na = "")
write.csv(diag_tab,     sprintf("%s_tmle_regime_%s_diagnostics_v5.csv", prefix, tag), row.names = FALSE, na = "")
