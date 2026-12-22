# Fig 4C SEM mediation (lavaan), mirroring mmc3, then: FDR over all modules/outcomes,
# race-adjusted models, and Imai-Keele-Yamamoto sensitivity (rho at which ACME = 0).
suppressPackageStartupMessages(library(lavaan))
source("scripts/common.R")
args <- commandArgs(TRUE); mode <- if (length(args)) args[1] else "replicate"
d <- load_samples()
prep_med <- function(tp, outcome) {          # prepare_metadata() in mmc3; no complete-case filter (FIML)
  m <- d[d$Timepoint == tp, ]
  m$Some_breast_milk <- ifelse(m$Breastfeeding_status == "Some breast milk", 1, 0)
  m$Exclusive_breast_milk <- ifelse(m$Breastfeeding_status == "Exclusive breast milk", 1, 0)
  m$Recent_antibiotics <- ifelse(m$Recent_antibiotics == "TRUE", 1, 0)
  m$Maternal_BMI_at_delivery_z <- as.numeric(scale(m$Maternal_BMI_at_delivery))
  m$Gestational_age_z <- as.numeric(scale(m$Gestational_age))
  m$Maternal_age_at_birth_z <- as.numeric(scale(m$Maternal_age_at_birth))
  m$Bayley_z <- as.numeric(scale(m[[outcome]]))
  m
}
covars <- "Gestational_age_z + Maternal_BMI_at_delivery_z + Maternal_age_at_birth_z + Exclusive_breast_milk + Some_breast_milk + Recent_antibiotics"
fit_one <- function(m, module, se = "bootstrap", B = 200, extra = "", ncpus = 4) {
  cv <- paste0(covars, extra)
  mod <- paste0(module, " ~ a*Social_disadvantage + ", cv, "\n",
                "Bayley_z ~ b*", module, " + c_prime*Social_disadvantage + ", cv, "\n",
                "ind := a*b\n total := ind + c_prime\n")
  fit <- tryCatch(suppressWarnings(sem(mod, data = m, se = se, bootstrap = B, missing = "fiml",
                  parallel = if (se == "bootstrap") "multicore" else "no", ncpus = ncpus, iseed = if (se == "bootstrap") sample.int(1e6, 1) else NULL,
                  fixed.x = FALSE, em.h1.iter.max = 1000)), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  e <- tryCatch(parameterEstimates(fit, standardized = TRUE), error = function(e) NULL)
  if (is.null(e)) return(NULL)
  g <- function(lab) e[!is.na(e$label) & e$label == lab, ][1, ]
  a <- g("a"); b <- g("b"); cp <- g("c_prime"); ind <- g("ind"); tot <- g("total")
  data.frame(Module = module, a_est = a$est, a_p = a$pvalue, b_est = b$est, b_p = b$pvalue,
             cprime_est = cp$est, cprime_p = cp$pvalue, ind_est = ind$est, ind_se = ind$se,
             ind_p = ind$pvalue, ind_std = ind$std.all, total_est = tot$est, total_p = tot$pvalue)
}
# IKY (2010) sensitivity for linear mediator/outcome models: ACME(rho)=0 at rho = corr of residuals
# of M ~ T + X and Y ~ T + X (complete cases). Small |rho| = fragile to unmeasured M-Y confounding.
rho_zero <- function(m, module) {
  f <- paste("~ Social_disadvantage +", covars)
  cc <- complete.cases(m[, c("Bayley_z", module, "Social_disadvantage", strsplit(gsub(" ", "", covars), "\\+")[[1]])])
  r1 <- resid(lm(as.formula(paste("Bayley_z", f)), m[cc, ])); r2 <- resid(lm(as.formula(paste(module, f)), m[cc, ]))
  cor(r1, r2)
}
mods_for <- function(m) { X <- m[, gbm_cols(m)]; names(X)[colSums(X != 0, na.rm = TRUE) > 0 & colSums(is.na(X)) == 0] }

if (mode == "sam") {
  # How stable is the published SAM (4 MOL) -> language 36 MOL indirect p = 0.048?
  m <- prep_med("4 MOL", "Bayley_lang_comp_36MOL")
  ps <- sapply(1:30, function(s) { set.seed(s); fit_one(m, "MGB036")$ind_p })
  mod <- paste0("MGB036 ~ a*Social_disadvantage + ", covars, "\nBayley_z ~ b*MGB036 + c_prime*Social_disadvantage + ", covars, "\nind := a*b\n")
  set.seed(2026)
  f2 <- sem(mod, data = m, se = "bootstrap", bootstrap = 2000, missing = "fiml", fixed.x = FALSE,
            em.h1.iter.max = 1000, parallel = "multicore", ncpus = 4, iseed = 2026)
  e <- parameterEstimates(f2, boot.ci.type = "perc"); ind <- e[!is.na(e$label) & e$label == "ind", ]
  eb <- parameterEstimates(f2, boot.ci.type = "bca.simple"); indb <- eb[!is.na(eb$label) & eb$label == "ind", ]
  out <- data.frame(stat = c("p over 30 seeds (B=200): min","median","max","share < 0.05",
                             "B=2000 est","B=2000 p","B=2000 perc CI lo","B=2000 perc CI hi","B=2000 BCa CI lo","B=2000 BCa CI hi"),
                    value = c(min(ps), median(ps), max(ps), mean(ps < 0.05), ind$est, ind$pvalue, ind$ci.lower, ind$ci.upper, indb$ci.lower, indb$ci.upper))
  print(out); write.csv(out, "results/mediation_SAM_stability.csv", row.names = FALSE)
} else if (mode == "replicate") {
  # Exact mmc3 setup: 4 MOL GBMs, Bayley language 36 MOL, bootstrap 200, seed 123, all modules
  m <- prep_med("4 MOL", "Bayley_lang_comp_36MOL")
  set.seed(123); out <- list()
  for (mod in mods_for(m)) { r <- fit_one(m, mod); if (!is.null(r)) out[[mod]] <- r }
  r <- bind_rows(out); r$ind_fdr <- p.adjust(r$ind_p, "fdr"); r$b_fdr <- p.adjust(r$b_p, "fdr")
  r$rho_ACME0 <- sapply(r$Module, function(mm) rho_zero(m, mm))
  # race-adjusted (bootstrap, same seed)
  set.seed(123); rr <- list()
  for (mod in r$Module) { x <- fit_one(m, mod, extra = " + Black"); if (!is.null(x)) rr[[mod]] <- x }
  rr <- bind_rows(rr); names(rr)[-1] <- paste0(names(rr)[-1], "_race")
  r <- merge(r, rr, by = "Module"); r$ind_fdr_race <- p.adjust(r$ind_p_race, "fdr")
  write.csv(r[order(r$ind_p), ], "results/mediation_4MOL_lang36_replication.csv", row.names = FALSE)
  # aggregated index of the six SD-negative GBMs (paper: 4 MOL b=-0.051 p=0.078; 8 MOL b=-0.043 p=0.045)
  agg <- c("MGB023","MGB036","MGB019","MGB009","MGB027","MGB025")  # dopamine deg, SAM syn, GABA deg, histamine syn, NO deg I, NO syn I
  ag <- list()
  for (tp in c("4 MOL","8 MOL")) {
    m <- prep_med(tp, "Bayley_lang_comp_36MOL")
    use <- agg[colSums(m[, agg] != 0, na.rm = TRUE) > 0]
    m$AggIndex <- rowMeans(m[, use])
    set.seed(123); a1 <- fit_one(m, "AggIndex"); set.seed(123); a2 <- fit_one(m, "AggIndex", extra = " + Black")
    ag[[tp]] <- data.frame(GBM_timepoint = tp, modules = paste(use, collapse = ","), ind_est = a1$ind_est, ind_p = a1$ind_p,
       cprime_p = a1$cprime_p, ind_est_race = a2$ind_est, ind_p_race = a2$ind_p, rho_ACME0 = rho_zero(m, "AggIndex"))
  }
  write.csv(bind_rows(ag), "results/mediation_aggregate_index.csv", row.names = FALSE)
} else stop("mode must be \"replicate\" or \"sam\"; the full mediation screen is scripts/08_mediation_grid_fast.R")
