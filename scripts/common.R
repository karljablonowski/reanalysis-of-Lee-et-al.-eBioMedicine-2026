# Shared data prep mirroring the authors' mmc3 code
suppressPackageStartupMessages({library(dplyr); library(glmmTMB)})
load_samples <- function(path = "data/samples.csv") {
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  names(d) <- make.names(names(d))
  d$Recent_antibiotics <- ifelse(!is.na(d$Recent_antibiotics) & d$Recent_antibiotics == "Y", "TRUE", "FALSE")
  d$Social_disadvantage <- d$SD_prenatal               # paper uses prenatal SD
  d$Race3 <- dplyr::case_when(d$Race == "Black or African American" ~ "Black",
                              d$Race == "White" ~ "White", TRUE ~ "Other")
  d$Race3 <- relevel(factor(d$Race3), ref = "White")
  d$Black <- as.integer(d$Race == "Black or African American")
  d
}
gbm_cols <- function(d) grep("^MGB", names(d), value = TRUE)
tp_months <- c("4 MOL" = 4, "8 MOL" = 8, "12 MOL" = 12, "24 MOL" = 24, "36 MOL" = 36)
dev_vars <- c("Bayley_cog_comp_12MOL","Bayley_cog_comp_24MOL","Bayley_cog_comp_36MOL",
  "Bayley_lang_comp_12MOL","Bayley_lang_comp_24MOL","Bayley_lang_comp_36MOL",
  "Bayley_mot_comp_12MOL","Bayley_mot_comp_24MOL","Bayley_mot_comp_36MOL",
  "ITSEA_ext_12MOL","ITSEA_ext_24MOL","ITSEA_int_12MOL","ITSEA_int_24MOL",
  "ITSEA_dys_12MOL","ITSEA_dys_24MOL","PAPA_in_24MOL","PAPA_en_24MOL","PAPA_in_36MOL","PAPA_en_36MOL")
outcome_age <- function(v) as.numeric(sub(".*_(\\d+)MOL$", "\\1", v))
# preprocess_microbiome_data() from mmc3 (Fig 3 / Fig 4B)
prep_glm <- function(d, tp, prev = 0.10) {
  m <- d[d$Timepoint == tp, ]
  m <- m %>% filter(!is.na(Breastfeeding_status), !is.na(Fatty_and_sugary_foods),
                    !is.na(Maternal_BMI_at_delivery), !is.na(Read_counts))
  X <- as.matrix(m[, gbm_cols(m)]); X[is.na(X)] <- 0
  keep <- colMeans(X > 0) >= prev
  m$Gestational_age <- as.numeric(scale(m$Gestational_age))
  m$Maternal_age_at_birth <- as.numeric(scale(m$Maternal_age_at_birth))
  m$Maternal_BMI_at_delivery <- as.numeric(scale(m$Maternal_BMI_at_delivery))
  m$Recent_antibiotics <- factor(m$Recent_antibiotics, levels = c("FALSE","TRUE"))
  m$Breastfeeding_status <- relevel(droplevels(factor(m$Breastfeeding_status)), ref = "No breast milk ever")
  list(meta = m, X = X[, keep, drop = FALSE])
}
