# ============================================================
# PHOSP-COVID | Internal validation of the shared protein panel
# ============================================================
#
# Script:     internal_validation_analysis_v2.R
# Paper:      Sustained immune dysregulation across long COVID sub-types one year after hospitalisation
#
# PURPOSE
# This script supports the internal validation analyses reported in the
# manuscript (Figure 5 and related severity results):
#
#   A. Recovery validation — RV2 only (Figure 5 panel)
#      - 25-protein panel shared across LC subtype PLR models
#      - XGBoost fitted on the full RV2 cohort (CV for hyperparameter tuning only)
#      - SHAP values for concordance with univariate Wilcoxon ranking
#      - Wilcoxon/FDR: Recovered vs Not recovered at RV2 only
#      - Split violins for the eight RV2 FDR-significant proteins
#
#   B. Severity validation — RV1 and RV2 (separate analysis on eight proteins)
#      - Eight prioritised proteins from Section A
#      - Wilcoxon/FDR: Severe vs Non-severe acute clusters at BOTH visits
#      - Hodges–Lehmann forest plot with RV1 and RV2 panels
#      - Note: this is not the same Wilcoxon as the 25-protein recovery screen
#
# ANALYSIS DESIGN (aligned with reframed manuscript)
# - Primary outputs: SHAP ranking, Wilcoxon/FDR results, group comparisons
# - Cross-validation is used for XGBoost tuning only
# - Classification metrics (AUC, accuracy, confusion matrix) are NOT reported
#   in the manuscript; optional diagnostic code is commented in Section 6
#
# DATA ACCESS
# - Participant-level data are held in eDRIS/ODAP and cannot be shared
# - File paths below are local paths for verification before submission
# - Replace each path with the approved Safe Haven path before sharing code
#
# SECTIONS
#  1–4   Packages, paths, protein panels, data loading
#  5–9   Recovery validation (XGBoost, SHAP, Wilcoxon, violins)
# 10–12 Severity validation (Wilcoxon, forest plot)
# ============================================================


# ------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------

library(dplyr);library(tidyr);library(rstatix)
library(caret);library(xgboost);library(SHAPforxgboost);
library(ggplot2);library(ggrepel);library(introdataviz);library(patchwork)


# ------------------------------------------------------------
# 2. File paths (replace with eDRIS paths before external sharing)
# ------------------------------------------------------------

PATH_OLINK_6M <- "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
PATH_OLINK_12M <- "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
PATH_CLUSTER <- "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
PATH_DEMO_CLUSTERS <- "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"



# ------------------------------------------------------------
# 3. Protein panels
# ------------------------------------------------------------

# 25 proteins shared across LC subtype penalised logistic regression models
shared_proteome_25 <- c(
  "CCL20", "CCL26", "CCL7", "CKMT1A_CKMT1B", "CXCL6", "FCAR", "HLA_DRA",
  "LAMP3", "LGALS9", "MVK", "PNPT1", "RGS8", "TANK", "TPSAB1", "TPT1",
  "ADAM23", "CCL28", "CTRC", "CXCL9", "IL10RA", "ITGB6", "PRELP",
  "SPINK4", "TNFAIP8", "WFIKKN2"
)

# Eight proteins taken forward after RV2 Wilcoxon/FDR filtering (Figure 5)
proteins_8 <- c(
  "CXCL6", "MVK", "LAMP3", "FCAR", "LGALS9", "PRELP", "WFIKKN2", "SPINK4"
)


# ------------------------------------------------------------
# 4. Load participant-level datasets
# ------------------------------------------------------------
# Recovery and severity analyses use different cluster merges (see Sections 5
# and 10). Merging extra cluster columns before the recovery subset shifts
# column positions and breaks recovery-status filtering.

olink_raw_6m <- read.csv(PATH_OLINK_6M)
olink_raw_12m <- read.csv(PATH_OLINK_12M)
cluster_results <- read.csv(PATH_CLUSTER)

demo_clusters <- read.csv(PATH_DEMO_CLUSTERS)[, -c(1, 3)]
demo_clusters <- demo_clusters %>%
  mutate(no_comorbid = case_when(
    no_comorbid == 0 ~ 0,
    no_comorbid == 1 ~ 1,
    no_comorbid >= 2 ~ 2
  ))

# Recovery validation (RV2 only): minimal cluster merge for top5_contributors.r workflow
cluster_recovery_12m <- cluster_results[, c(8, 10)]
colnames(cluster_recovery_12m)[1] <- "t2c_blood_kit_label"

olink_recovery_12m <- merge(olink_raw_12m, cluster_recovery_12m, by = "t2c_blood_kit_label")
olink_recovery_12m$crf1a_resp_support_4levels <- ifelse(
  olink_recovery_12m$crf1a_resp_support_4levels >= 6, 1, 0
)
olink_recovery_12m$crf1a_sex.x <- ifelse(olink_recovery_12m$crf1a_sex.x == "Female", 1, 0)

# Severity validation (RV1 + RV2): full cluster merge (cluster severity.R workflow)
cluster_severity_6m <- cluster_results[, c(2, 3, 4)]
colnames(cluster_severity_6m)[1] <- "t2c_blood_kit_label"

cluster_severity_12m <- cluster_results[, c(8, 9, 10)]
colnames(cluster_severity_12m)[1] <- "t2c_blood_kit_label"

olink_imp_6m <- merge(olink_raw_6m, cluster_severity_6m, by = "t2c_blood_kit_label")
olink_imp_12m <- merge(olink_raw_12m, cluster_severity_12m, by = "t2c_blood_kit_label")
olink_imp_6m <- merge(olink_imp_6m, demo_clusters, by = "t2c_blood_kit_label")
olink_imp_12m <- merge(olink_imp_12m, demo_clusters, by = "t2c_blood_kit_label")
olink_imp_6m$no_comorbid <- factor(olink_imp_6m$no_comorbid, levels = c(0, 1, 2))
olink_imp_12m$no_comorbid <- factor(olink_imp_12m$no_comorbid, levels = c(0, 1, 2))


# ------------------------------------------------------------
# 5. Recovery validation cohort (25-protein panel, RV2)
# ------------------------------------------------------------
# Outcome: self-reported recovery (psq_recovered: Yes = recovered, No = not recovered)
# Restrict to participants with non-missing recovery status at RV2.

prepare_recovery_cohort <- function(olink_df, proteins) {
  first_cols <- names(olink_df)[c(1:31, 395)]
  existing_proteins <- proteins[proteins %in% names(olink_df)]
  missing_proteins <- setdiff(proteins, existing_proteins)

  if (length(missing_proteins) > 0) {
    warning(
      "The following proteins are missing from the dataframe: ",
      paste(missing_proteins, collapse = ", ")
    )
  }

  out <- olink_df[, c(first_cols, existing_proteins)]
  # Fixed column block from the original top5_contributors.r workflow
  out <- out[, c(1, 32:57)]
  colnames(out)[2] <- "psq_recovered"

  out <- out %>%
    filter(!is.na(psq_recovered)) %>%
    filter(psq_recovered %in% c("Yes", "No")) %>%
    mutate(psq_recovered = ifelse(psq_recovered == "No", 1, 0))

  out
}

olink_12m <- prepare_recovery_cohort(olink_recovery_12m, shared_proteome_25)


# ------------------------------------------------------------
# 6. XGBoost on RV2 full cohort + SHAP interpretation
# ------------------------------------------------------------
# The manuscript reports XGBoost at RV2 only. Five-fold cross-validation
# selects hyperparameters. The final model is refit on all RV2 participants
# before SHAP values are calculated.

X_12m <- olink_12m[, shared_proteome_25] %>%
  mutate(across(everything(), as.numeric))

y_12m <- factor(
  olink_12m$psq_recovered,
  levels = c(0, 1),
  labels = c("Yes", "No")
)

xgb_grid <- expand.grid(
  nrounds = c(50, 100, 200),
  max_depth = c(3, 4, 6),
  eta = c(0.01, 0.1, 0.3),
  gamma = 0,
  colsample_bytree = 1,
  min_child_weight = c(1, 5),
  subsample = 1
)

set.seed(2706)
xgb_train_control <- trainControl(
  method = "cv",
  number = 5,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final"
)

xgb_tuned_12m <- train(
  x = X_12m,
  y = y_12m,
  method = "xgbTree",
  trControl = xgb_train_control,
  tuneGrid = xgb_grid,
  metric = "ROC"  # used only as the CV tuning metric; not reported as model performance
)

print(xgb_tuned_12m$bestTune)


# SHAP values from the final RV2 model (full cohort)
xgb_final_12m <- xgb_tuned_12m$finalModel

shap_values_12m <- shap.values(
  xgb_model = xgb_final_12m,
  X_train = as.matrix(X_12m)
)

shap_importance_12m <- shap_values_12m$mean_shap_score
print(sort(shap_importance_12m, decreasing = TRUE))

shap_long_12m <- shap.prep(
  xgb_model = xgb_final_12m,
  X_train = as.matrix(X_12m)
)

shap_plot_12m <- shap.plot.summary(shap_long_12m)
print(shap_plot_12m)


# ------------------------------------------------------------
# 7. Recovery Wilcoxon: 25 proteins × recovery status (RV2 only)
# ------------------------------------------------------------
# Two-sided Wilcoxon rank-sum tests with Benjamini–Hochberg FDR correction
# across the 25-protein panel. This selects the eight proteins for Figure 5.
# Not repeated at RV1 in the manuscript.

run_recovery_wilcoxon <- function(df, proteins) {
  df %>%
    select(psq_recovered, all_of(proteins)) %>%
    pivot_longer(-psq_recovered, names_to = "protein", values_to = "value") %>%
    group_by(protein) %>%
    wilcox_test(value ~ psq_recovered) %>%
    adjust_pvalue(method = "BH") %>%
    add_significance("p.adj")
}

wilcox_recovery_12m <- run_recovery_wilcoxon(olink_12m, shared_proteome_25)
print(wilcox_recovery_12m)

pvals_12m <- wilcox_recovery_12m %>%
  select(protein, p.adj, p.adj.signif) %>%
  mutate(p.adj = round(p.adj, 3))

print(pvals_12m)


# ------------------------------------------------------------
# 8. Volcano plot: RV2 recovery validation
# ------------------------------------------------------------

long_12m <- olink_12m %>%
  select(psq_recovered, all_of(shared_proteome_25)) %>%
  pivot_longer(-psq_recovered, names_to = "protein", values_to = "value") %>%
  mutate(psq_recovered = as.character(psq_recovered))

med_12m <- long_12m %>%
  group_by(protein, psq_recovered) %>%
  summarise(med = median(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(group = case_when(
    grepl("^recov|^Recov|^Yes|^0$", psq_recovered) ~ "Recovered",
    grepl("^pers|^Pers|^No|^1$", psq_recovered) ~ "Persistent",
    TRUE ~ psq_recovered
  )) %>%
  select(protein, group, med) %>%
  pivot_wider(names_from = group, values_from = med)

stopifnot(all(c("Persistent", "Recovered") %in% names(med_12m)))

med_12m <- med_12m %>%
  mutate(effect = Persistent - Recovered)

volc_12m <- wilcox_recovery_12m %>%
  select(protein, p.adj) %>%
  left_join(med_12m, by = "protein") %>%
  mutate(
    neglog10_q = -log10(p.adj),
    sig = ifelse(p.adj < 0.05, "FDR<0.05", "NS"),
    direction = case_when(
      p.adj < 0.05 & effect > 0 ~ "Upregulated in Recovered",
      p.adj < 0.05 & effect < 0 ~ "Upregulated in Not Recovered",
      TRUE ~ "Not significant"
    )
  )

volcano_plot_12m <- ggplot(volc_12m, aes(x = effect, y = neglog10_q, color = direction)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
  ggrepel::geom_text_repel(
    data = subset(volc_12m, p.adj < 0.05),
    aes(label = protein),
    size = 3,
    max.overlaps = 15
  ) +
  scale_color_manual(
    values = c(
      "Upregulated in Recovered" = "#B1BCA0",
      "Upregulated in Not Recovered" = "#4E435F",
      "Not significant" = "grey72"
    )
  ) +
  labs(
    title = "Volcano plot: RV2 recovery validation (25-protein panel)",
    x = "Effect size (NPX difference: Persistent − Recovered)",
    y = expression(-log[10]("FDR q-value")),
    color = "Direction"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

print(volcano_plot_12m)


# ------------------------------------------------------------
# 9. Split violins: eight RV2 FDR-significant proteins
# ------------------------------------------------------------

olink_12m_plot <- olink_12m
olink_12m_plot$psq_recovered <- factor(
  olink_12m_plot$psq_recovered,
  labels = c("Recovered", "Not recovered")
)

recovery_violin_theme <- theme_minimal() +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

make_recovery_violin <- function(df, protein_name) {
  ggplot(df, aes(x = protein_name, y = .data[[protein_name]], fill = psq_recovered)) +
    introdataviz::geom_split_violin(alpha = 0.4, trim = FALSE) +
    geom_boxplot(width = 0.2, alpha = 0.6, fatten = 2, show.legend = FALSE) +
    stat_summary(
      fun = median,
      geom = "point",
      shape = 21,
      size = 0,
      color = "black",
      position = position_dodge(0)
    ) +
    scale_x_discrete(name = "", labels = protein_name) +
    scale_y_continuous(name = paste0(protein_name, " expression")) +
    scale_fill_manual(
      values = c("Not recovered" = "#4E435F", "Recovered" = "#a5b557"),
      name = "Recovery status"
    ) +
    recovery_violin_theme
}

violin_plots_8 <- lapply(proteins_8, function(p) make_recovery_violin(olink_12m_plot, p))
names(violin_plots_8) <- proteins_8

for (p in proteins_8) {
  print(violin_plots_8[[p]])
  print(
    olink_12m_plot %>%
      group_by(psq_recovered) %>%
      summarise(median_value = median(.data[[p]], na.rm = TRUE), .groups = "drop")
  )
}

violin_plots_8_no_legend <- lapply(violin_plots_8, function(p) p + theme(legend.position = "none"))
violin_plots_8_no_legend[[length(violin_plots_8_no_legend)]] <-
  violin_plots_8[[length(violin_plots_8)]] + theme(legend.position = "top")

combined_violins_8 <- (
  (violin_plots_8_no_legend[[1]] | violin_plots_8_no_legend[[2]] |
     violin_plots_8_no_legend[[3]] | violin_plots_8_no_legend[[4]]) /
    (violin_plots_8_no_legend[[5]] | violin_plots_8_no_legend[[6]] |
       violin_plots_8_no_legend[[7]] | violin_plots_8_no_legend[[8]])
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

print(combined_violins_8)


# ------------------------------------------------------------
# 10. Severity validation cohorts (eight proteins, RV1 and RV2)
# ------------------------------------------------------------
# Acute severity clusters (1–2 = Severe, 3–4 = Non-severe) with participants
# excluded when cluster assignment is inconsistent with recovery status.
# Reported at both research visits in the manuscript.

prepare_severity_cohort <- function(olink_df, cluster_col, psq_col) {
  out <- olink_df %>%
    filter(!if_all(c(Affective., Cardiopulmonary, Fatigue, GI), is.na)) %>%
    select(all_of(c(cluster_col, psq_col)), all_of(proteins_8)) %>%
    rename(response = all_of(cluster_col), psq_recovered = all_of(psq_col))

  out$psq_recovered <- ifelse(out$psq_recovered == "Yes", "Yes", "No")

  out %>%
    filter(
      !(
        (response %in% c(1, 2) & psq_recovered == "Yes") |
          (response %in% c(3, 4) & psq_recovered == "No")
      )
    ) %>%
    mutate(response = ifelse(response >= 3, "Non_Severe", "Severe"))
}

df_sev_6m <- prepare_severity_cohort(
  olink_imp_6m,
  cluster_col = "cluster_numeric.x",
  psq_col = "psq_recovered.x"
)

df_sev_12m <- prepare_severity_cohort(
  olink_imp_12m,
  cluster_col = "cluster_numeric.y",
  psq_col = "psq_recovered.y"
)


# ------------------------------------------------------------
# 11. Wilcoxon tests: eight proteins × severity (RV1 and RV2)
# ------------------------------------------------------------
# Separate from the RV2 recovery Wilcoxon in Section 7 (different contrast).

run_severity_wilcox_fdr <- function(df, proteins, response_var = "response") {
  res <- lapply(proteins, function(p) {
    tmp <- df %>%
      select(all_of(response_var), all_of(p)) %>%
      filter(!is.na(.data[[p]]), !is.na(.data[[response_var]]))

    if (length(unique(tmp[[response_var]])) < 2) {
      return(NULL)
    }

    w <- wilcox.test(tmp[[p]] ~ tmp[[response_var]])

    medians <- tmp %>%
      group_by(.data[[response_var]]) %>%
      summarise(median = median(.data[[p]], na.rm = TRUE), .groups = "drop")

    data.frame(
      protein = p,
      n = nrow(tmp),
      median_non_severe = medians$median[medians[[response_var]] == "Non_Severe"],
      median_severe = medians$median[medians[[response_var]] == "Severe"],
      p_value = w$p.value
    )
  })

  res <- bind_rows(res)
  res$fdr <- p.adjust(res$p_value, method = "BH")
  res %>% arrange(fdr)
}

wilcox_severity_6m <- run_severity_wilcox_fdr(df_sev_6m, proteins_8)
wilcox_severity_12m <- run_severity_wilcox_fdr(df_sev_12m, proteins_8)

print(wilcox_severity_6m)
print(wilcox_severity_12m)


# ------------------------------------------------------------
# 12. Forest plot: Hodges–Lehmann shift by severity (RV1 and RV2)
# ------------------------------------------------------------

run_severity_wilcox_forest <- function(
    df,
    proteins,
    response_var = "response",
    ref_level = "Non_Severe",
    case_level = "Severe") {
  res <- lapply(proteins, function(p) {
    tmp <- df %>%
      select(all_of(response_var), all_of(p)) %>%
      filter(!is.na(.data[[response_var]]), !is.na(.data[[p]])) %>%
      mutate(grp = factor(.data[[response_var]], levels = c(ref_level, case_level)))

    if (n_distinct(tmp$grp) < 2) {
      return(NULL)
    }

    w <- wilcox.test(
      tmp[[p]] ~ tmp$grp,
      conf.int = TRUE,
      exact = FALSE
    )

    med <- tmp %>%
      group_by(grp) %>%
      summarise(median = median(.data[[p]], na.rm = TRUE), .groups = "drop")

    med_ref <- med$median[med$grp == ref_level]
    med_case <- med$median[med$grp == case_level]

    data.frame(
      protein = p,
      n = nrow(tmp),
      median_non_severe = med_ref,
      median_severe = med_case,
      median_diff = med_case - med_ref,
      hl_estimate = unname(w$estimate),
      ci_low = unname(w$conf.int[1]),
      ci_high = unname(w$conf.int[2]),
      p_value = w$p.value
    )
  })

  bind_rows(res) %>%
    mutate(
      fdr = p.adjust(p_value, method = "BH"),
      sig_class = case_when(
        fdr < 0.05 ~ "FDR < 0.05",
        p_value < 0.05 ~ "p < 0.05",
        TRUE ~ "NS"
      )
    )
}

forest_6m <- run_severity_wilcox_forest(df_sev_6m, proteins_8)
forest_12m <- run_severity_wilcox_forest(df_sev_12m, proteins_8)

forest_plot_df <- bind_rows(
  forest_6m %>% mutate(visit = "RV1 (6 months)"),
  forest_12m %>% mutate(visit = "RV2 (12 months)")
)

forest_plot_df$visit <- factor(
  forest_plot_df$visit,
  levels = c("RV1 (6 months)", "RV2 (12 months)")
)

protein_order <- forest_plot_df %>%
  group_by(protein) %>%
  summarise(mean_abs = mean(abs(hl_estimate), na.rm = TRUE), .groups = "drop") %>%
  arrange(mean_abs) %>%
  pull(protein)

forest_plot_df <- forest_plot_df %>%
  mutate(
    protein = factor(protein, levels = protein_order),
    sig_class = factor(sig_class, levels = c("FDR < 0.05", "p < 0.05", "NS")),
    label_txt = sprintf("%.2f (%.2f, %.2f)", hl_estimate, ci_low, ci_high)
  )

p_forest_severity <- ggplot(
  forest_plot_df,
  aes(
    x = hl_estimate,
    y = protein,
    xmin = ci_low,
    xmax = ci_high,
    colour = sig_class,
    shape = sig_class
  )
) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, colour = "grey45") +
  geom_errorbarh(height = 0, linewidth = 0.9) +
  geom_point(size = 3.2, stroke = 0.4) +
  geom_text(
    aes(label = label_txt),
    hjust = ifelse(forest_plot_df$hl_estimate >= 0, -0.08, 1.08),
    nudge_y = 0.15,
    size = 4.2,
    colour = "black"
  ) +
  facet_wrap(~visit, ncol = 2) +
  scale_colour_manual(
    values = c(
      "FDR < 0.05" = "#b2182b",
      "p < 0.05" = "#ef8a62",
      "NS" = "#4d4d4d"
    )
  ) +
  scale_shape_manual(
    values = c(
      "FDR < 0.05" = 16,
      "p < 0.05" = 17,
      "NS" = 16
    )
  ) +
  labs(
    x = "Wilcoxon Hodges-Lehmann shift (Severe - Non-severe, 95% CI)",
    y = NULL,
    colour = NULL,
    shape = NULL,
    title = "Severity-associated differences across the eight prioritised proteins"
  ) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 14) +
  theme(
    strip.text = element_text(face = "bold", size = 14),
    axis.text.y = element_text(face = "bold", size = 12),
    axis.text.x = element_text(size = 11),
    plot.title = element_text(face = "bold", size = 16),
    legend.text = element_text(size = 11)
  )

print(p_forest_severity)
