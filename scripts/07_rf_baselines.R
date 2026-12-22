# Fig 2D RF (GBM relative abundance -> outcome, 10-fold CV, OOF R2) vs social-disadvantage baselines.
suppressPackageStartupMessages({library(randomForest); library(caret); library(parallel)})
source("scripts/common.R")
d <- load_samples()
R2 <- function(y, p) 1 - sum((y - p)^2) / sum((y - mean(y))^2)
one <- function(job) {
  v <- job$v; tp <- job$tp; rep <- job$rep
  m <- d[d$Timepoint == tp & !is.na(d[[v]]), ]
  if (nrow(m) < 20) return(NULL)
  X <- as.matrix(m[, gbm_cols(m)]); X[is.na(X)] <- 0
  X <- prop.table(X, 1) * 100; X <- X[, colMeans(X) > 0, drop = FALSE]
  y <- m[[v]]; set.seed(1000 * rep + 7); folds <- createFolds(y, k = 10)
  P <- matrix(NA, length(y), 5, dimnames = list(NULL, c("RF_GBM","LM_SD","LM_SD_race","RF_GBM_SD_race","RF_SD_race")))
  Z <- data.frame(SD = m$Social_disadvantage, Black = m$Black, Other = as.integer(m$Race3 == "Other"))
  for (f in folds) {
    tr <- setdiff(seq_along(y), f)
    P[f, 1] <- predict(randomForest(X[tr, ], y[tr]), X[f, ])
    P[f, 2] <- predict(lm(y ~ SD, data = cbind(y = y, Z)[tr, ]), Z[f, ])
    P[f, 3] <- predict(lm(y ~ SD + Black + Other, data = cbind(y = y, Z)[tr, ]), Z[f, ])
    XZ <- cbind(X, as.matrix(Z))
    P[f, 4] <- predict(randomForest(XZ[tr, ], y[tr]), XZ[f, ])
    P[f, 5] <- predict(randomForest(as.matrix(Z)[tr, ], y[tr]), as.matrix(Z)[f, ])
  }
  data.frame(Outcome = v, GBM_timepoint = tp, rep = rep, n = length(y),
             t(apply(P, 2, function(p) R2(y, p))) * 100,
             rho_RF_GBM = cor(P[, 1], y, method = "spearman"), rho_LM_SD = cor(P[, 2], y, method = "spearman"))
}
jobs <- list()
for (v in dev_vars) for (tp in names(tp_months)) for (rep in 1:5) jobs[[length(jobs) + 1]] <- list(v = v, tp = tp, rep = rep)
res <- do.call(rbind, mclapply(jobs, one, mc.cores = 2))
write.csv(res, "results/rf_vs_baselines_by_rep.csv", row.names = FALSE)
agg <- aggregate(cbind(RF_GBM, LM_SD, LM_SD_race, RF_GBM_SD_race, RF_SD_race, rho_RF_GBM, rho_LM_SD, n) ~ Outcome + GBM_timepoint, res, mean)
write.csv(agg, "results/rf_vs_baselines.csv", row.names = FALSE)
