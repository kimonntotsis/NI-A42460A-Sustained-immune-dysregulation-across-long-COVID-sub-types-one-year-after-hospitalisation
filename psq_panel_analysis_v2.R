# ============================================================
# PHOSP-COVID | Exploratory dimensionality reduction (PSQ panel)
# ============================================================
#
# Script:     psq_panel_analysis_v2.R
# Paper:      Sustained immune dysregulation across long COVID sub-types one year after hospitalisation
#
# PURPOSE
# Exploratory unsupervised and supervised projection analyses comparing
# Recovered versus Not Recovered participants using the full Olink protein
# panel at RV1 and RV2. These analyses are reported as hypothesis-generating
# and motivated subsequent penalised logistic regression (PLR).
#
# METHODS (aligned with manuscript)
# - Outcome: self-reported recovery (psq_recovered: Yes = Recovered, No = Not recovered)
# - Predictors: Olink NPX values only (age, sex, WHO severity excluded here)
# - Standard PCA (FactoMineR / factoextra)
# - Sparse PCA (elasticnet::spca; 10 variables per component)
# - PLS-DA and sparse PLS-DA (mixOmics; keepX = 20 per component)
# - Analyses are exploratory; no hold-out classification metrics reported
#
# DATA ACCESS
# - Participant-level data are held in eDRIS/ODAP and cannot be shared
# - File paths below are local paths for verification before submission
# - Replace each path with the approved Safe Haven path before sharing code
#
# OUTPUTS (Supplementary Figures)
# - PCA biplots with variable contribution panels (RV1 and RV2)
# - Sparse PCA score plots with loading panels (RV1 and RV2)
# - PLS-DA and sPLS-DA score plots with loading panels (RV1 and RV2)
#
# SECTIONS
#  1–3   Packages, paths, data loading
#  4     Cohort preparation helper
#  5–6   Standard PCA (RV1, RV2)
#  7–8   Sparse PCA (RV1, RV2)
#  9–10  PLS-DA (RV1, RV2)
# 11–12  Sparse PLS-DA (RV1, RV2)
# ============================================================


# ------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------

library(caret);library(ggplot2);library(mixOmics)
library(dplyr);library(tibble);library(FactoMineR)
library(factoextra);library(patchwork);library(elasticnet)


# ------------------------------------------------------------
# 2. File paths (replace with eDRIS paths before external sharing)
# ------------------------------------------------------------

PATH_OLINK_6M <- "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
PATH_OLINK_12M <-"Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
PATH_CLUSTER <- "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"


# ------------------------------------------------------------
# 3. Load participant-level datasets
# ------------------------------------------------------------

olink_imp_6m <- read.csv(PATH_OLINK_6M)
olink_imp_12m <- read.csv(PATH_OLINK_12M)
cluster_results <- read.csv(PATH_CLUSTER)

cluster_results_6m <- cluster_results[, c(2, 4)]
colnames(cluster_results_6m)[1] <- "t2c_blood_kit_label"

cluster_results_12m <- cluster_results[, c(8, 10)]
colnames(cluster_results_12m)[1] <- "t2c_blood_kit_label"

olink_imp_6m <- merge(olink_imp_6m, cluster_results_6m, by = "t2c_blood_kit_label")
olink_imp_12m <- merge(olink_imp_12m, cluster_results_12m, by = "t2c_blood_kit_label")

olink_imp_6m$crf1a_resp_support_4levels <- ifelse(
  olink_imp_6m$crf1a_resp_support_4levels >= 6, 1, 0
)


# ------------------------------------------------------------
# 4. Prepare Recovered vs Not Recovered analysis cohort
# ------------------------------------------------------------
# Uses psq_recovered and the Olink protein matrix only.

prepare_psq_cohort <- function(olink_df) {
  out <- olink_df[, c(395, 28, 29, 30, 32:394)]
  colnames(out)[1] <- "response"

  out <- out %>%
    filter(response %in% c("Yes", "No")) %>%
    mutate(response = factor(response, levels = c("Yes", "No")))

  # Drop age, sex, and acute severity; retain proteins only
  out[, -c(2, 3, 4)]
}

df_6m <- prepare_psq_cohort(olink_imp_6m)
df_12m <- prepare_psq_cohort(olink_imp_12m)

recovery_colors <- c("Yes" = "#B1BCA0", "No" = "#4E435F")
bar_color <- "#9CADBF"
line_color <- "#D62728"

score_plot_theme <- theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black"),
    axis.text = element_text(color = "black"),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    legend.spacing.y = unit(0.1, "cm"),
    legend.margin = margin(t = 0, b = 0)
  )


# ------------------------------------------------------------
# 5. Standard PCA: RV1
# ------------------------------------------------------------

run_standard_pca_panel <- function(df, visit_label) {
  response <- df$response
  df_numeric <- df[, sapply(df, is.numeric)]

  pca_result <- PCA(df_numeric, graph = FALSE)

  pc1_contrib_df <- as.data.frame(pca_result$var$contrib) %>%
    rownames_to_column("name") %>%
    arrange(desc(Dim.1)) %>%
    dplyr::slice(1:10)

  pc2_contrib_df <- as.data.frame(pca_result$var$contrib) %>%
    rownames_to_column("name") %>%
    arrange(desc(Dim.2)) %>%
    dplyr::slice(1:10)

  avg_contrib <- 100 / nrow(pca_result$var$contrib)

  pc1_contrib <- ggplot(pc1_contrib_df, aes(x = reorder(name, Dim.1), y = Dim.1)) +
    geom_bar(stat = "identity", fill = bar_color) +
    geom_hline(yintercept = avg_contrib, linetype = "dashed", color = line_color, linewidth = 0.8) +
    coord_flip() +
    labs(title = "Contribution of variables to PC1", x = NULL, y = "Contributions (%)") +
    theme_minimal(base_size = 10)

  pc2_contrib <- ggplot(pc2_contrib_df, aes(x = reorder(name, Dim.2), y = Dim.2)) +
    geom_bar(stat = "identity", fill = bar_color) +
    geom_hline(yintercept = avg_contrib, linetype = "dashed", color = line_color, linewidth = 0.8) +
    coord_flip() +
    labs(title = "Contribution of variables to PC2", x = NULL, y = "Contributions (%)") +
    theme_minimal(base_size = 10)

  p_biplot <- fviz_pca_ind(
    pca_result,
    geom.ind = "point",
    col.ind = response,
    palette = unname(recovery_colors[c("Yes", "No")]),
    addEllipses = TRUE,
    legend.title = "Do you feel fully recovered?"
  ) +
    labs(
      title = paste0("PCA of Recovery Status during ", visit_label),
      x = paste0("PC1 (", round(pca_result$eig[1, 2], 1), "%)"),
      y = paste0("PC2 (", round(pca_result$eig[2, 2], 1), "%)")
    ) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      panel.background = element_blank(),
      plot.background = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(color = "black"),
      legend.position = "top",
      legend.title = element_text(face = "bold"),
      legend.spacing.y = unit(0.1, "cm"),
      legend.margin = margin(t = 0, b = 0),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )

  side_contribs <- (pc1_contrib / pc2_contrib) +
    plot_layout(heights = c(1, 1), guides = "collect")

  (p_biplot | side_contribs) + plot_layout(widths = c(7, 3))
}

pca_panel_6m <- run_standard_pca_panel(df_6m, "1st RV")
print(pca_panel_6m)


# ------------------------------------------------------------
# 6. Standard PCA: RV2
# ------------------------------------------------------------

pca_panel_12m <- run_standard_pca_panel(df_12m, "2nd RV")
print(pca_panel_12m)


# ------------------------------------------------------------
# 7. Sparse PCA: RV1
# ------------------------------------------------------------

run_sparse_pca_panel <- function(df, visit_label) {
  df_numeric <- df[, sapply(df, is.numeric)]
  X_scaled <- as.matrix(scale(df_numeric))
  gram_matrix <- t(X_scaled) %*% X_scaled

  spca_result <- elasticnet::spca(
    gram_matrix, K = 2, type = "Gram", sparse = "varnum", para = c(10, 10)
  )

  scores <- X_scaled %*% spca_result$loadings
  var_explained <- apply(scores, 2, var)
  total_var <- sum(apply(X_scaled, 2, var))
  percent_explained <- round(100 * var_explained / total_var, 1)

  scores_df <- as.data.frame(scores)
  colnames(scores_df) <- c("PC1", "PC2")
  scores_df$response <- df$response

  p_spca <- ggplot(scores_df, aes(x = PC1, y = PC2, shape = response, color = response)) +
    geom_point(size = 2.5, alpha = 0.9) +
    stat_ellipse(
      aes(group = response, color = response),
      linetype = "solid", linewidth = 0.7, alpha = 0.4
    ) +
    scale_color_manual(values = recovery_colors) +
    scale_shape_manual(values = c("Yes" = 16, "No" = 17)) +
    score_plot_theme +
    labs(
      title = paste0("Sparse PCA (Elastic Net) of Recovery Status during ", visit_label),
      x = paste0("Sparse PC1 (", percent_explained[1], "%)"),
      y = paste0("Sparse PC2 (", percent_explained[2], "%)"),
      shape = "Do you feel fully recovered?",
      color = "Do you feel fully recovered?"
    )

  loading_df <- as.data.frame(spca_result$loadings)
  loading_df$protein <- rownames(loading_df)

  top_pc1 <- loading_df %>%
    filter(PC1 != 0) %>%
    arrange(desc(abs(PC1))) %>%
    mutate(protein = factor(protein, levels = protein[order(abs(PC1))]))

  top_pc2 <- loading_df %>%
    filter(PC2 != 0) %>%
    arrange(desc(abs(PC2))) %>%
    mutate(protein = factor(protein, levels = protein[order(abs(PC2))]))

  pc1_plot <- ggplot(top_pc1, aes(x = protein, y = PC1)) +
    geom_bar(stat = "identity", fill = bar_color) +
    coord_flip() +
    labs(title = "Top 10 Loadings in Sparse PC1", x = NULL, y = "Loading") +
    theme_minimal(base_size = 12)

  pc2_plot <- ggplot(top_pc2, aes(x = protein, y = PC2)) +
    geom_bar(stat = "identity", fill = bar_color) +
    coord_flip() +
    labs(title = "Top 10 Loadings in Sparse PC2", x = NULL, y = "Loading") +
    theme_minimal(base_size = 12)

  contribs <- (pc1_plot / pc2_plot) + plot_layout(heights = c(1, 1), guides = "collect")
  (p_spca | contribs) + plot_layout(widths = c(7, 3))
}

spca_panel_6m <- run_sparse_pca_panel(df_6m, "1st RV")
print(spca_panel_6m)


# ------------------------------------------------------------
# 8. Sparse PCA: RV2
# ------------------------------------------------------------

spca_panel_12m <- run_sparse_pca_panel(df_12m, "2nd RV")
print(spca_panel_12m)


# ------------------------------------------------------------
# 9. PLS-DA: RV1
# ------------------------------------------------------------

run_plsda_panel <- function(df, visit_label) {
  df_numeric <- df[, sapply(df, is.numeric)]
  X <- as.matrix(scale(df_numeric))
  Y <- as.factor(df$response)

  plsda_result <- plsda(X, Y, ncomp = 2)

  scores <- as.data.frame(plsda_result$variates$X)
  scores$response <- df$response
  expl_var <- round(100 * plsda_result$prop_expl_var$X[1:2], 1)

  pls_da <- ggplot(scores, aes(x = comp1, y = comp2, color = response, shape = response)) +
    geom_point(size = 3, alpha = 0.9) +
    stat_ellipse(
      type = "norm", linetype = "solid", linewidth = 0.8, alpha = 0.3,
      aes(group = response)
    ) +
    scale_color_manual(values = recovery_colors) +
    scale_shape_manual(values = c("Yes" = 16, "No" = 17)) +
    score_plot_theme +
    labs(
      title = paste0("PLS-DA of Recovery Status during ", visit_label),
      x = paste0("PLS Component 1 (", expl_var[1], "%)"),
      y = paste0("PLS Component 2 (", expl_var[2], "%)"),
      color = "Do you feel fully recovered?",
      shape = "Do you feel fully recovered?"
    )

  load_df <- as.data.frame(plsda_result$loadings$X)
  load_df$protein <- rownames(load_df)

  top1 <- load_df %>%
    arrange(desc(abs(comp1))) %>%
    dplyr::slice(1:10) %>%
    mutate(protein = factor(protein, levels = rev(protein)))

  top2 <- load_df %>%
    arrange(desc(abs(comp2))) %>%
    dplyr::slice(1:10) %>%
    mutate(protein = factor(protein, levels = rev(protein)))

  plot_comp1 <- ggplot(top1, aes(x = protein, y = abs(comp1))) +
    geom_bar(stat = "identity", fill = bar_color) +
    coord_flip() +
    labs(title = "Top 10 variables in Component 1", y = "Abs Loading", x = NULL) +
    theme_minimal(base_size = 10)

  plot_comp2 <- ggplot(top2, aes(x = protein, y = abs(comp2))) +
    geom_bar(stat = "identity", fill = bar_color) +
    coord_flip() +
    labs(title = "Top 10 variables in Component 2", y = "Abs Loading", x = NULL) +
    theme_minimal(base_size = 10)

  contribs <- (plot_comp1 / plot_comp2) + plot_layout(heights = c(1, 1), guides = "collect")
  (pls_da | contribs) + plot_layout(widths = c(7, 3))
}

plsda_panel_6m <- run_plsda_panel(df_6m, "1st RV")
print(plsda_panel_6m)


# ------------------------------------------------------------
# 10. PLS-DA: RV2
# ------------------------------------------------------------

plsda_panel_12m <- run_plsda_panel(df_12m, "2nd RV")
print(plsda_panel_12m)


# ------------------------------------------------------------
# 11. Sparse PLS-DA: RV1
# ------------------------------------------------------------

run_splsda_panel <- function(df, visit_label) {
  df_numeric <- df[, sapply(df, is.numeric)]
  X <- scale(df_numeric)
  Y <- as.factor(df$response)

  splsda_result <- splsda(X, Y, ncomp = 2, keepX = c(20, 20))
  expl_var <- round(100 * splsda_result$prop_expl_var$X[1:2], 1)

  scores <- as.data.frame(splsda_result$variates$X)
  scores$response <- df$response

  p_splsda <- ggplot(scores, aes(x = comp1, y = comp2, color = response, shape = response)) +
    geom_point(size = 3, alpha = 0.9) +
    stat_ellipse(
      type = "norm", linetype = "solid", linewidth = 0.8, alpha = 0.3,
      aes(group = response)
    ) +
    scale_color_manual(values = recovery_colors) +
    scale_shape_manual(values = c("Yes" = 16, "No" = 17)) +
    score_plot_theme +
    labs(
      title = paste0("Sparse PLS-DA of Recovery Status during ", visit_label),
      x = paste0("sPLS Component 1 (", expl_var[1], "%)"),
      y = paste0("sPLS Component 2 (", expl_var[2], "%)"),
      color = "Do you feel fully recovered?",
      shape = "Do you feel fully recovered?"
    )

  load_df <- as.data.frame(splsda_result$loadings$X)
  load_df$protein <- rownames(load_df)

  top1 <- load_df %>%
    arrange(desc(abs(comp1))) %>%
    dplyr::slice(1:10) %>%
    mutate(protein = factor(protein, levels = rev(protein)))

  top2 <- load_df %>%
    arrange(desc(abs(comp2))) %>%
    dplyr::slice(1:10) %>%
    mutate(protein = factor(protein, levels = rev(protein)))

  plot_comp1 <- ggplot(top1, aes(x = protein, y = abs(comp1))) +
    geom_bar(stat = "identity", fill = bar_color) +
    coord_flip() +
    labs(title = "Top 10 variables in sPLS Comp 1", y = "Abs Loading", x = NULL) +
    theme_minimal(base_size = 10)

  plot_comp2 <- ggplot(top2, aes(x = protein, y = abs(comp2))) +
    geom_bar(stat = "identity", fill = bar_color) +
    coord_flip() +
    labs(title = "Top 10 variables in sPLS Comp 2", y = "Abs Loading", x = NULL) +
    theme_minimal(base_size = 10)

  side_contribs <- (plot_comp1 / plot_comp2) + plot_layout(heights = c(1, 1), guides = "collect")
  (p_splsda | side_contribs) + plot_layout(widths = c(7, 3))
}

splsda_panel_6m <- run_splsda_panel(df_6m, "1st RV")
print(splsda_panel_6m)


# ------------------------------------------------------------
# 12. Sparse PLS-DA: RV2
# ------------------------------------------------------------

splsda_panel_12m <- run_splsda_panel(df_12m, "2nd RV")
print(splsda_panel_12m)
