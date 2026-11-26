# =============================================================================
# Nested leave-one-out cross-validation (LOOCV) for the exploratory
# hippocampal subregion models (Supplementary Table S9)
#
# For each held-out participant, candidate regions are tested on the remaining
# 29 participants (covariates + one region per model). The region whose
# predictor has the smallest p-value below .05 is selected; if none passes,
# the covariates-only model is used. The selected model predicts the held-out
# participant. The whole procedure, selection included, is repeated in each of
# 5,000 permutations of MaxLevel.
#
# Input : Hipp_integrity_predicts_Ind_dif.xlsx
# Output: nested_LOOCV_results.csv, out/nested_LOOCV_selection.csv
# =============================================================================

library(readxl)

SEED         <- 2026
N_PERM       <- 5000
ALPHA_SELECT <- 0.05

dat <- as.data.frame(read_excel("Hipp_integrity_predicts_Ind_dif.xlsx"))
y   <- dat$Max_level
n   <- length(y)
dir.create("out", showWarnings = FALSE)

# ---- Candidate families (left hemisphere) ------------------------------------
# SANDI values are taken from the ROIs without grey-matter probability
# threshold (suffix _gm0).
families <- list(
  Volume_subregions = list(
    covariates = c("ses_pre_TBV", "Education"),
    candidates = c(CA1          = "ses_pre_lh_CA1",
                   CA2_3        = "ses_pre_lh_CA23",
                   CA4_DG       = "ses_pre_lh_CA4_DG",
                   Subiculum    = "ses_pre_lh_subiculum",
                   Presubiculum = "ses_pre_lh_presubiculum",
                   Fimbria      = "ses_pre_lh_fimbria",
                   Head         = "ses_pre_lh_Hippocampal_head",
                   Body         = "ses_pre_lh_Hippocampal_body",
                   Tail         = "ses_pre_lh_Hippocampal_tail")
  ),
  fneurite_axis = list(
    covariates = c("Education"),
    candidates = c(fneurite_anterior  = "fneurite_LH_HC_ant_gm0",
                   fneurite_posterior = "fneurite_LH_HC_post_gm0")
  )
)

needed <- unique(unlist(lapply(families, function(f) c(f$covariates, f$candidates))))
stopifnot(all(needed %in% names(dat)), !anyNA(dat[, c("Max_level", needed)]))

# ---- Functions ---------------------------------------------------------------


fit_ols <- function(X, y) {
  qrX <- qr(X)
  b   <- qr.coef(qrX, y)
  df  <- nrow(X) - ncol(X)
  s2  <- sum((y - X %*% b)^2) / df
  se  <- sqrt(diag(chol2inv(qr.R(qrX))) * s2)
  k   <- ncol(X)
  list(b = b, p = 2 * pt(-abs(b[k] / se[k]), df))
}

# Nested LOOCV. C = covariates (with intercept); R = candidate regions
nested_loocv <- function(y, C, R, alpha) {
  n      <- length(y)
  pred   <- numeric(n)
  chosen <- rep("none", n)
  for (i in seq_len(n)) {
    best_p <- alpha
    best_b <- NULL
    best_j <- NA
    for (j in seq_len(ncol(R))) {                  
      f <- fit_ols(cbind(C[-i, , drop = FALSE], R[-i, j]), y[-i])
      if (f$p < best_p) { best_p <- f$p; best_b <- f$b; best_j <- j }
    }
    if (is.na(best_j)) {                           
      b       <- qr.coef(qr(C[-i, , drop = FALSE]), y[-i])
      pred[i] <- sum(C[i, ] * b)
    } else {
      pred[i]   <- sum(c(C[i, ], R[i, best_j]) * best_b)
      chosen[i] <- colnames(R)[best_j]
    }
  }
  list(pred = pred, chosen = chosen)
}

cv_metrics <- function(y, pred) {
  c(R2_CV = 1 - sum((y - pred)^2) / sum((y - mean(y))^2),
    RMSE  = sqrt(mean((y - pred)^2)),
    MAE   = mean(abs(y - pred)),
    r     = suppressWarnings(cor(y, pred)))
}

# ---- Analysis ----------------------------------------------------------------
results   <- list()
selection <- list()

for (fam in names(families)) {

  C <- cbind(1, as.matrix(dat[, families[[fam]]$covariates, drop = FALSE]))
  R <- as.matrix(dat[, families[[fam]]$candidates])
  colnames(R) <- names(families[[fam]]$candidates)

  obs     <- nested_loocv(y, C, R, ALPHA_SELECT)
  obs_met <- cv_metrics(y, obs$pred)

  # Permutation test (one-sided): full pipeline on shuffled MaxLevel
  set.seed(SEED)
  null_R2 <- numeric(N_PERM)
  for (b in seq_len(N_PERM)) {
    y_perm     <- sample(y)
    null_R2[b] <- cv_metrics(y_perm, nested_loocv(y_perm, C, R, ALPHA_SELECT)$pred)["R2_CV"]
  }
  p_perm <- (sum(null_R2 >= obs_met["R2_CV"]) + 1) / (N_PERM + 1)

  sel_tab <- table(obs$chosen[obs$chosen != "none"])
  top_sel <- if (length(sel_tab) > 0) names(which.max(sel_tab)) else "none"
  n_top   <- if (length(sel_tab) > 0) max(sel_tab) else 0

  results[[fam]]   <- data.frame(Family = fam, Most_selected = top_sel,
                                 Folds_selected = paste0(n_top, "/", n),
                                 t(round(obs_met, 3)),
                                 p_perm = signif(p_perm, 3))
  selection[[fam]] <- data.frame(Family = fam, SubjectID = dat$SubjectID,
                                 Selected = obs$chosen)
}

# ---- Output ------------------------------------------------------------------
results_table   <- do.call(rbind, results)
selection_table <- do.call(rbind, selection)

print(results_table, row.names = FALSE)
print(table(selection_table$Family, selection_table$Selected))   

write.csv(results_table,   "nested_LOOCV_results.csv",   row.names = FALSE)
write.csv(selection_table, "nested_LOOCV_selection.csv", row.names = FALSE)
