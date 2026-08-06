# ============================================================
# PHOSP-COVID | Formal longitudinal test of temporal change
# ============================================================
#
# Script:     temporal_changes_v2.R
# Paper:      Sustained immune dysregulation across long COVID sub-types one year after hospitalisation
#
# PURPOSE
# This script supports the manuscript revision addressing whether
# Recovered vs Non-recovered proteomic contrasts for the eight prioritised
# proteins change between RV1 (~6 months) and RV2 (~12 months).
#
# ANALYSIS DESIGN
# - Linear mixed-effects models with random intercept for participant
# - Fixed effects: recovery status, visit, status x visit interaction,
#   age, sex, and acute respiratory-support severity
# - Primary term of interest: status x visit
#   (tests whether the Recovered vs Non-recovered contrast changes over time)
# - Analyses:
#     1. Each of the eight proteins separately
#     2. Composite of five proteins elevated in Non-recovered
#     3. Composite of three proteins reduced in Non-recovered
#     4. Signed eight-protein composite (downregulated proteins sign-flipped)
#     5. Stacked joint model of all eight proteins in long format
# - Recovery status is time-varying (psq_recovered at each visit)
# - Restricted to participants with paired RV1 and RV2 samples
#
# INTERPRETATION
# - Significant status x visit: evidence that the group contrast changes over time
# - Non-significant status x visit with significant status main effect:
#   differences are present/sustained rather than temporally strengthened
#
# DATA ACCESS
# - Participant-level data are held in eDRIS/ODAP and cannot be shared
# - Replace eDRIS placeholder paths with approved Safe Haven file paths
#
# COVARIATES
# - Age, sex, acute COVID-19 severity (WHO progression score), Olink proteins
#
# OUTPUTS
# - Printed fixed-effect summaries (interaction + full tables)
# - FDR across the eight single-protein interaction tests
#
# SECTIONS
#  1     Packages
#  2     File paths
#  3     Protein panels
#  4–7   Data loading, coding, paired cohort
#  8–9   Long-format data and composites
# 10–14  Mixed models (single, composites, stacked joint)
# ============================================================


# ------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------

library(dplyr)
library(tidyr)
library(lme4)
library(lmerTest)
library(broom.mixed)


# ------------------------------------------------------------
# 2. File paths (replace with eDRIS paths before external sharing)
# ------------------------------------------------------------

PATH_OLINK_6M <- "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
PATH_OLINK_12M <- "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
PATH_CLUSTER <- "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"


# ------------------------------------------------------------
# 3. Protein panels (eight prioritised proteins from Figure 5)
# ------------------------------------------------------------

# Higher in Non-recovered relative to Recovered
up_proteins <- c("CXCL6", "MVK", "LAMP3", "FCAR", "LGALS9")

# Lower in Non-recovered relative to Recovered
down_proteins <- c("PRELP", "WFIKKN2", "SPINK4")

protein_names <- c(up_proteins, down_proteins)

vars_keep <- c(
  protein_names,
  "crf1a_sex.y",
  "age_admission",
  "crf1a_resp_support_4levels",
  "study_id"
)


# ------------------------------------------------------------
# 4. Load participant-level datasets
# ------------------------------------------------------------
# Original participant-level data are held within the eDRIS
# (Electronic Data Research and Innovation Service) Scottish
# National Safe Haven and cannot be distributed externally.

olink_imp_6m <- read.csv(PATH_OLINK_6M)
olink_imp_12m <- read.csv(PATH_OLINK_12M)
cluster_results <- read.csv(PATH_CLUSTER)

# Cluster merge follows the same visit-specific column selection used
# elsewhere in the repository (internal validation / severity workflows).
cluster_6m <- cluster_results[, c(2, 3, 4)]
colnames(cluster_6m)[1] <- "t2c_blood_kit_label"

cluster_12m <- cluster_results[, c(8, 9, 10)]
colnames(cluster_12m)[1] <- "t2c_blood_kit_label"

olink_imp_6m <- merge(olink_imp_6m, cluster_6m, by = "t2c_blood_kit_label")
olink_imp_12m <- merge(olink_imp_12m, cluster_12m, by = "t2c_blood_kit_label")


# ------------------------------------------------------------
# 5. Exclude rows missing all symptom-group indicators
# ------------------------------------------------------------

olink_imp_6m <- olink_imp_6m %>%
  filter(!if_all(c(Affective., Cardiopulmonary, Fatigue, GI), is.na))

olink_imp_12m <- olink_imp_12m %>%
  filter(!if_all(c(Affective., Cardiopulmonary, Fatigue, GI), is.na))


# ------------------------------------------------------------
# 6. Analysis datasets and clinical coding
# ------------------------------------------------------------
# Recovery status is taken from self-reported full recovery
# (psq_recovered) at each visit:
#   Yes -> Recovered
#   No  -> Non-recovered
# Missing recovery status is retained as NA and excluded from models.

df_6m <- olink_imp_6m %>%
  dplyr::select(psq_recovered.x, all_of(vars_keep))

df_12m <- olink_imp_12m %>%
  dplyr::select(psq_recovered.y, all_of(vars_keep))

df_6m <- df_6m %>%
  mutate(
    psq_recovered.x = case_when(
      psq_recovered.x == "Yes" ~ "Yes",
      is.na(psq_recovered.x) ~ NA_character_,
      TRUE ~ "No"
    ),
    crf1a_resp_support_4levels = ifelse(
      is.na(crf1a_resp_support_4levels),
      NA,
      ifelse(crf1a_resp_support_4levels >= 6, 1, 0)
    )
  )

df_12m <- df_12m %>%
  mutate(
    psq_recovered.y = case_when(
      psq_recovered.y == "Yes" ~ "Yes",
      is.na(psq_recovered.y) ~ NA_character_,
      TRUE ~ "No"
    ),
    crf1a_resp_support_4levels = ifelse(
      is.na(crf1a_resp_support_4levels),
      NA,
      ifelse(crf1a_resp_support_4levels >= 6, 1, 0)
    )
  )


# ------------------------------------------------------------
# 7. Restrict to participants present at both visits
# ------------------------------------------------------------

common_ids <- intersect(unique(df_6m$study_id), unique(df_12m$study_id))

df_6m_common <- df_6m %>%
  filter(study_id %in% common_ids) %>%
  arrange(study_id)

df_12m_common <- df_12m %>%
  filter(study_id %in% common_ids) %>%
  arrange(study_id)

cat("\n==================== COHORT CHECKS ====================\n")
cat("N paired participants:", length(common_ids), "\n")
cat("IDs equal across visits:", setequal(df_6m_common$study_id, df_12m_common$study_id), "\n")
cat("\nRV1 psq_recovered:\n"); print(table(df_6m_common$psq_recovered.x, useNA = "ifany"))
cat("\nRV2 psq_recovered:\n"); print(table(df_12m_common$psq_recovered.y, useNA = "ifany"))

prep_visit <- function(df, recovered_col, visit_label) {
  df %>%
    mutate(
      status = case_when(
        .data[[recovered_col]] == "Yes" ~ "Recovered",
        .data[[recovered_col]] == "No" ~ "Non-recovered",
        TRUE ~ NA_character_
      ),
      status = factor(status, levels = c("Recovered", "Non-recovered")),
      visit = factor(visit_label, levels = c("RV1_6m", "RV2_12m")),
      sex = factor(crf1a_sex.y)
    )
}

df_6m_m <- prep_visit(df_6m_common, "psq_recovered.x", "RV1_6m")
df_12m_m <- prep_visit(df_12m_common, "psq_recovered.y", "RV2_12m")

cat("\nRV1 modelling status:\n"); print(table(df_6m_m$status, useNA = "ifany"))
cat("\nRV2 modelling status:\n"); print(table(df_12m_m$status, useNA = "ifany"))


# ------------------------------------------------------------
# 8. Long-format protein data
# ------------------------------------------------------------

long_proteins <- bind_rows(df_6m_m, df_12m_m) %>%
  filter(!is.na(status)) %>%
  pivot_longer(
    cols = all_of(protein_names),
    names_to = "protein",
    values_to = "npx"
  ) %>%
  mutate(
    protein = factor(protein, levels = protein_names),
    direction = factor(
      ifelse(protein %in% up_proteins, "Up_in_NonRecovered", "Down_in_NonRecovered"),
      levels = c("Up_in_NonRecovered", "Down_in_NonRecovered")
    )
  )


# ------------------------------------------------------------
# 9. Composite scores
# ------------------------------------------------------------
# Composites are means of within-visit z-scored proteins.
# The signed composite flips downregulated proteins so that higher
# values indicate a more Non-recovered-like profile.

make_composite <- function(df_wide, protein_set, name) {
  zmat <- scale(as.matrix(df_wide[, protein_set, drop = FALSE]))
  df_wide[[name]] <- rowMeans(zmat, na.rm = TRUE)
  df_wide
}

df_comp <- bind_rows(df_6m_m, df_12m_m) %>%
  filter(!is.na(status)) %>%
  make_composite(up_proteins, "comp_up") %>%
  make_composite(down_proteins, "comp_down")

z_up <- scale(as.matrix(df_comp[, up_proteins, drop = FALSE]))
z_down <- scale(as.matrix(df_comp[, down_proteins, drop = FALSE]))
df_comp$comp_signed <- rowMeans(cbind(z_up, -z_down), na.rm = TRUE)


# ------------------------------------------------------------
# Helper: fit status x visit mixed model
# ------------------------------------------------------------
# Model:
#   outcome ~ status * visit + age + sex + resp_support + (1 | study_id)
# Focus term:
#   statusNon-recovered:visitRV2_12m

fit_interaction <- function(data, outcome, label) {
  fml <- as.formula(paste0(
    outcome,
    " ~ status * visit + age_admission + sex + crf1a_resp_support_4levels + (1 | study_id)"
  ))
  mod <- lmer(fml, data = data, REML = TRUE)
  tidy_term <- broom.mixed::tidy(mod, effects = "fixed", conf.int = TRUE)
  inter <- tidy_term %>% dplyr::filter(term == "statusNon-recovered:visitRV2_12m")
  list(model = mod, tidy = tidy_term, interaction = inter, label = label)
}

print_fit <- function(fit_obj) {
  cat("\n------------------------------------------------------------\n")
  cat(fit_obj$label, "\n")
  cat("------------------------------------------------------------\n")
  print(fit_obj$interaction)
  cat("\nAll fixed effects:\n")
  print(fit_obj$tidy[, c(
    "term", "estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high"
  )])
}


# ------------------------------------------------------------
# 10. Single-protein models
# ------------------------------------------------------------

cat("\n\n################ 1) SINGLE-PROTEIN MODELS ################\n")
cat("Focus term: statusNon-recovered:visitRV2_12m\n")
cat("Positive interaction for UP proteins => larger elevation in Non-recovered at RV2.\n")
cat("Negative interaction for DOWN proteins => larger reduction in Non-recovered at RV2.\n")

single_results <- lapply(protein_names, function(p) {
  dat <- long_proteins %>% dplyr::filter(protein == p)
  fit_interaction(
    dat, "npx",
    paste0(
      "Protein: ", p,
      ifelse(p %in% up_proteins, " [UP in Non-recovered]", " [DOWN in Non-recovered]")
    )
  )
})

invisible(lapply(single_results, print_fit))

single_summary <- bind_rows(lapply(single_results, function(x) {
  x$interaction %>%
    mutate(
      protein = sub("^Protein: ([^ ]+).*", "\\1", x$label),
      direction = ifelse(protein %in% up_proteins, "Up", "Down")
    )
})) %>%
  dplyr::select(protein, direction, estimate, std.error, statistic, p.value, conf.low, conf.high)

single_summary$fdr <- p.adjust(single_summary$p.value, method = "BH")

cat("\n===== SINGLE-PROTEIN INTERACTION SUMMARY =====\n")
print(single_summary)
cat("\nFDR (BH) across eight protein interactions:\n")
print(single_summary[, c("protein", "direction", "estimate", "p.value", "fdr")])


# ------------------------------------------------------------
# 11. Composite: five upregulated proteins
# ------------------------------------------------------------

cat("\n\n################ 2) COMPOSITE: 5 UP PROTEINS ################\n")
fit_up <- fit_interaction(
  df_comp, "comp_up",
  "Composite mean z-score of five UP proteins"
)
print_fit(fit_up)


# ------------------------------------------------------------
# 12. Composite: three downregulated proteins
# ------------------------------------------------------------

cat("\n\n################ 3) COMPOSITE: 3 DOWN PROTEINS ################\n")
fit_down <- fit_interaction(
  df_comp, "comp_down",
  "Composite mean z-score of three DOWN proteins"
)
print_fit(fit_down)


# ------------------------------------------------------------
# 13. Signed eight-protein composite
# ------------------------------------------------------------

cat("\n\n################ 4A) SIGNED COMPOSITE ALL 8 ################\n")
fit_signed <- fit_interaction(
  df_comp, "comp_signed",
  "Signed composite (mean z UP + mean -z DOWN); higher = more Non-recovered-like"
)
print_fit(fit_signed)


# ------------------------------------------------------------
# 14. Stacked joint model (all eight proteins together)
# ------------------------------------------------------------
# Protein values are z-scored within protein and oriented so that
# higher values indicate a more Non-recovered-like profile.
# The stacked model analyses all proteins in long format with protein
# as a fixed effect, providing an overall status x visit test.

cat("\n\n################ 4B) STACKED JOINT MODEL (all 8 proteins) ################\n")

long_z <- long_proteins %>%
  group_by(protein) %>%
  mutate(npx_z = as.numeric(scale(npx))) %>%
  ungroup() %>%
  mutate(
    npx_oriented = ifelse(direction == "Down_in_NonRecovered", -npx_z, npx_z)
  )

fit_joint_overall <- lmer(
  npx_oriented ~ status * visit + protein + age_admission + sex +
    crf1a_resp_support_4levels + (1 | study_id),
  data = long_z,
  REML = TRUE
)

cat("\nJoint model (oriented zNPX): overall status x visit interaction\n")
print(
  broom.mixed::tidy(fit_joint_overall, effects = "fixed", conf.int = TRUE) %>%
    dplyr::filter(term == "statusNon-recovered:visitRV2_12m")
)

cat("\nAll fixed effects (joint oriented model):\n")
print(
  broom.mixed::tidy(fit_joint_overall, effects = "fixed", conf.int = TRUE)[,
    c("term", "estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high")]
)

# Optional: protein-specific interactions in one stacked model
fit_joint_by_protein <- lmer(
  npx_oriented ~ status * visit * protein + age_admission + sex +
    crf1a_resp_support_4levels + (1 | study_id),
  data = long_z,
  REML = TRUE
)

cat("\nJoint model with protein-specific status x visit interactions (oriented zNPX):\n")
print(
  broom.mixed::tidy(fit_joint_by_protein, effects = "fixed", conf.int = TRUE) %>%
    dplyr::filter(grepl("statusNon-recovered:visitRV2_12m", term))
)

