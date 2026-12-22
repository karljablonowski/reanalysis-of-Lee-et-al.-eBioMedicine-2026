# Mediation screen over every GBM x GBM timepoint (4/8/12 MOL) x later outcome.
# Complete-case OLS product-of-coefficients (a*b) with Sobel SE: the linear-model equivalent of the
# lavaan SEM (complete cases, so close to but not identical with the FIML SEM; SAM check printed below).
source("scripts/common.R")
d <- load_samples()
cv <- c("Gestational_age_z","Maternal_BMI_at_delivery_z","Maternal_age_at_birth_z","Exclusive_breast_milk","Some_breast_milk","Recent_antibiotics")
prep <- function(tp, v) {
  m <- d[d$Timepoint == tp, ]
  m$Some_breast_milk <- ifelse(m$Breastfeeding_status == "Some breast milk", 1, 0)
  m$Exclusive_breast_milk <- ifelse(m$Breastfeeding_status == "Exclusive breast milk", 1, 0)
  m$Recent_antibiotics <- ifelse(m$Recent_antibiotics == "TRUE", 1, 0)
  m$Maternal_BMI_at_delivery_z <- as.numeric(scale(m$Maternal_BMI_at_delivery))
  m$Gestational_age_z <- as.numeric(scale(m$Gestational_age))
  m$Maternal_age_at_birth_z <- as.numeric(scale(m$Maternal_age_at_birth))
  m$Y <- as.numeric(scale(m[[v]])); m
}
med <- function(m, g, extra = NULL) {
  x <- c("Social_disadvantage", cv, extra)
  cc <- m[complete.cases(m[, c("Y", g, x)]), ]
  fa <- lm(reformulate(x, g), cc); fb <- lm(reformulate(c(g, x), "Y"), cc); fc <- lm(reformulate(x, "Y"), cc)
  a <- coef(summary(fa))["Social_disadvantage", 1:2]; b <- coef(summary(fb))[g, 1:2]
  a <- unname(a); b <- unname(b); ind <- a[1] * b[1]; se <- sqrt(a[1]^2 * b[2]^2 + b[1]^2 * a[2]^2)
  c(n = nrow(cc), a = a[[1]], a_p = coef(summary(fa))["Social_disadvantage", 4], b = b[[1]], b_p = coef(summary(fb))[g, 4],
    ind = ind[[1]], ind_p = 2 * pnorm(-abs(ind[[1]] / se)), total = coef(fc)[["Social_disadvantage"]],
    rho_ACME0 = cor(resid(fc), resid(fa)))
}
m <- prep("4 MOL", "Bayley_lang_comp_36MOL"); cat("check SAM 4 MOL -> lang36:", round(med(m, "MGB036"), 4), "\n")
out <- list()
for (tp in c("4 MOL","8 MOL","12 MOL")) for (v in dev_vars) {
  if (outcome_age(v) <= tp_months[[tp]]) next
  m <- prep(tp, v); X <- m[, gbm_cols(m)]
  gs <- names(X)[colMeans(X > 0, na.rm = TRUE) >= 0.10]
  for (g in gs) {
    r1 <- med(m, g); r2 <- med(m, g, "Black")
    out[[paste(tp, v, g)]] <- data.frame(GBM_timepoint = tp, Outcome = v, Module = g, t(r1),
                                         ind_race = r2[["ind"]], ind_p_race = r2[["ind_p"]])
  }
}
r <- bind_rows(out)
r <- r %>% group_by(GBM_timepoint, Outcome) %>% mutate(ind_fdr_cell = p.adjust(ind_p, "fdr"), ind_fdr_cell_race = p.adjust(ind_p_race, "fdr")) %>% ungroup()
r$ind_fdr_all <- p.adjust(r$ind_p, "fdr"); r$ind_fdr_all_race <- p.adjust(r$ind_p_race, "fdr")
write.csv(r, "results/mediation_grid_sobel.csv", row.names = FALSE)
cat("tests:", nrow(r), " ind p<0.05:", sum(r$ind_p < 0.05), " expected:", round(0.05 * nrow(r), 1),
    " FDR<0.10 within cell:", sum(r$ind_fdr_cell < 0.10), " FDR<0.10 all:", sum(r$ind_fdr_all < 0.10),
    " | race-adj p<0.05:", sum(r$ind_p_race < 0.05), " FDR cell:", sum(r$ind_fdr_cell_race < 0.10), " FDR all:", sum(r$ind_fdr_all_race < 0.10), "\n")
print(as.data.frame(r[order(r$ind_p), c("GBM_timepoint","Outcome","Module","n","ind","ind_p","ind_fdr_cell","ind_fdr_all","ind_race","ind_p_race","rho_ACME0")][1:12, ]), digits = 3)
cat("median |rho_ACME0| among p<0.05:", median(abs(r$rho_ACME0[r$ind_p < 0.05])), "\n")
