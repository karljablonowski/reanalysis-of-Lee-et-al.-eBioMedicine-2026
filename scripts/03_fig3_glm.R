# Fig 3B-F: GBM (CPM) -> z-scored outcome, Gaussian GLM (glmmTMB), as in mmc3,
# then with social disadvantage and/or race added. Writes all coefficient rows.
source("scripts/common.R")
d <- load_samples()
base <- "Breastfeeding_status + Maternal_age_at_birth + Maternal_BMI_at_delivery + Gestational_age + Recent_antibiotics"
specs <- list(published = base,
              plus_SD   = paste(base, "+ Social_disadvantage"),
              plus_race = paste(base, "+ Race3"),
              plus_SD_race = paste(base, "+ Social_disadvantage + Race3"),
              # sensitivity: log1p(CPM) instead of raw CPM (raw CPM is zero-inflated and skewed)
              plus_SD_race_log = paste(base, "+ Social_disadvantage + Race3"))
# glmmTMB(family = gaussian()) gives the OLS coefficients with an ML residual variance (RSS/n)
# and Wald z tests. Reproduce that exactly with lm() (much faster); checked against glmmTMB below.
glm_ml <- function(f, m) {
  fit <- lm(f, data = m); s <- summary(fit)$coefficients
  n <- length(fit$residuals); k <- fit$rank
  se <- s[, 2] * sqrt((n - k) / n); z <- s[, 1] / se
  list(ct = cbind(Estimate = s[, 1], SE = se, z = z, P = 2 * pnorm(-abs(z))), n = n)
}
chk <- prep_glm(d, "8 MOL"); chk$meta$Bayley_z <- as.numeric(scale(chk$meta$Bayley_lang_comp_36MOL))
chk$meta$GBM_feature <- chk$X[, "MGB036"]
ff <- as.formula(paste("Bayley_z ~ GBM_feature +", base))
cat("check lm-ML vs glmmTMB p:", glm_ml(ff, chk$meta)$ct["GBM_feature", 4],
    summary(glmmTMB(ff, data = chk$meta, family = gaussian()))$coefficients$cond["GBM_feature", 4], "\n")
res <- list()
for (tp in names(tp_months)) {
  p <- prep_glm(d, tp)
  for (v in dev_vars) {
    if (outcome_age(v) < tp_months[[tp]]) next
    m <- p$meta; m$Bayley_z <- as.numeric(scale(m[[v]]))
    for (s in names(specs)) {
      f <- as.formula(paste("Bayley_z ~ GBM_feature +", specs[[s]]))
      rows <- list()
      for (g in colnames(p$X)) {
        m$GBM_feature <- if (s == "plus_SD_race_log") log1p(p$X[, g]) else p$X[, g]
        fit <- tryCatch(glm_ml(f, m), error = function(e) NULL)
        if (is.null(fit)) next
        ct <- fit$ct; ct <- ct[rownames(ct) != "(Intercept)", , drop = FALSE]
        rows[[g]] <- data.frame(Feature = g, Term = rownames(ct), Estimate = ct[, 1], SE = ct[, 2],
                                P = ct[, 4], n = fit$n, row.names = NULL)
      }
      r <- bind_rows(rows)
      r$FDR_pooled <- p.adjust(r$P, "fdr")           # what mmc3 code does (all terms pooled)
      gi <- r$Term == "GBM_feature"
      r$FDR_gbm <- NA; r$FDR_gbm[gi] <- p.adjust(r$P[gi], "fdr")   # what Methods describe
      r$Outcome <- v; r$GBM_timepoint <- tp; r$Model <- s
      res[[paste(tp, v, s)]] <- r
    }
  }
  cat(tp, "done\n")
}
out <- bind_rows(res)
write.csv(out, "results/fig3_glm_all_terms.csv", row.names = FALSE)
