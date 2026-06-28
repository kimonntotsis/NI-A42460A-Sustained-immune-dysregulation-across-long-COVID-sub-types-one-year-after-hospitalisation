# ============================================================
# PHOSP-COVID | Gastrointestinal vs Recovered 
# ============================================================
#
# Script:     gastrointestinal_analysis_v2.R
# Paper:      Sustained immune dysregulation across long COVID sub-types one year after hospitalisation
# Phenotype:  Gastrointestinal versus Recovered controls
# Visits:     RV1 (6 months) and RV2 (12 months)
#
# ANALYSIS DESIGN
# - Penalised logistic regression (elastic net; glmnet via caret)
# - Models fitted on the cohort at each visit
# - 10-fold cross-validation used ONLY to select alpha and lambda
# - Primary outputs: adjusted odds ratios and non-zero protein features
#
# DATA ACCESS
# - Participant-level data are held in eDRIS/ODAP and cannot be shared
# - Replace eDRIS placeholder paths with approved Safe Haven file paths
# - Correlation and enrichment sections require additional derived datasets
#   generated inside the Safe Haven from the same cohort
#
# COVARIATES (columns selected in Section 2/8)
# - Age, sex, acute COVID-19 severity (WHO progression score), Olink proteins
#
# OUTPUTS
# - Fig 2 panels: OR plots (RV1/RV2), persistence, correlation heatmaps, networks
# - GSEA tree plot (Gastrointestinal vs Recovered)
#
# SECTIONS
#  1–11  PLR, OR plots, persistence
# 14–15  Correlation heatmaps and networks (requires correlation input matrices)
# 16–23  GO enrichment analysis
# ============================================================

# ------------------------------------------------------------
# Packages
# ------------------------------------------------------------
library(mice);library(MASS);library(dplyr)
library(caret);library(themis);library(ggplot2)
library(circlize);library(ComplexHeatmap);library(corrr)
library(igraph);library(ggraph);library(ggrepel)
library(tidyr);library(OlinkAnalyze);library(clusterProfiler)
library(org.Hs.eg.db);library(enrichplot)

# ------------------------------------------------------------
# 1. Load 1st research visit data and prepare clinical coding
# ------------------------------------------------------------

# Original participant-level data are held within the eDRIS
# (Electronic Data Research and Innovation Service) Scottish
# National Safe Haven and cannot be distributed externally.

olink_6m <- read.csv(
  "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
)

# Respiratory support coded as a binary variable:
# 0 = WHO classes <6
# 1 = WHO classes >=6
olink_6m$crf1a_resp_support_4levels <- ifelse(
  olink_6m$crf1a_resp_support_4levels >= 6,
  1,
  0
)


# ------------------------------------------------------------
# 2. Gastrointestinal model dataset: 1st research visit
# ------------------------------------------------------------
# Keep the response, selected clinical variables and Olink protein features.
# The comparison is restricted to Gastrointestinal versus Recovered participants.
# Recovered is set as the reference level, so positive coefficients indicate
# higher odds of Gastrointestinal relative to Recovered.

dfr_6m <- olink_6m[,c(26,28,29,30,32:394)]
colnames(dfr_6m)[1] <- "response"

dfr_6m <- dfr_6m %>%
  filter(response %in% c("Gastrointestinal","Recovered"))

dfr_6m$response <- as.factor(dfr_6m$response)
dfr_6m$response <- factor(
  dfr_6m$response,
  levels = c("Recovered", "Gastrointestinal")
)

levels(dfr_6m$response)

# ------------------------------------------------------------
# 3. Fit penalised logistic regression (full analysis cohort): 1st research visit
# ------------------------------------------------------------
# Penalised logistic regression was fitted using elastic-net
# regularisation. Hyperparameters were tuned across a grid of
# alpha and lambda values using 10-fold cross-validation.
set.seed(2706)
train_control <- trainControl(
  method = "cv", number = 10,
  classProbs = TRUE, summaryFunction = twoClassSummary
)

tune_grid <- expand.grid(
  alpha = seq(0, 1, by = 0.05), lambda = 10^seq(3, -3, length = 100)
)

final_model <- caret::train(
  response ~ ., method = "glmnet", data = dfr_6m, trControl = train_control,
  tuneGrid = tune_grid, family = "binomial",
  # AUC is used only as the cross-validation tuning metric for alpha/lambda selection;
  metric = "AUC"
)

print(final_model$bestTune)

# ------------------------------------------------------------
# 4. Extract selected PLR coefficients
# ------------------------------------------------------------
# Coefficients are extracted at the lambda selected by cross-validation.
# Non-zero coefficients are the retained model features.

best_lambda <- final_model$bestTune$lambda
glmnet_model <- final_model$finalModel
final_coefficients <- coef(glmnet_model, s = best_lambda)

# Filter non-zero coefficients
non_zero_coef <- final_coefficients[final_coefficients != 0]
print(non_zero_coef)

# Extract the final coefficients from the model
final_coefficients <- coef(glmnet_model, s = best_lambda)

coef_dfr_6m <- as.data.frame(as.matrix(final_coefficients))
coef_dfr_6m$feature <- rownames(coef_dfr_6m)
coef_dfr_6m$feature[2] <- "Female"
coef_dfr_6m$feature[3] <- "Age"
coef_dfr_6m$feature[4] <- "WHO"
coef_dfr_6m$feature[71] <- "CKMT1A"
coef_dfr_6m$feature[243] <- "MICB"
colnames(coef_dfr_6m)[1] <- "s1"

# Filter non-zero coefficients and exclude the intercept
coef_dfr_6m <- coef_dfr_6m %>%
  filter(s1 != 0 & feature != "(Intercept)") %>%
  mutate(odds_ratio = exp(s1),  
         abs_value = abs(s1))  
coef_dfr_6m$odds_ratio <- ceiling(coef_dfr_6m$odds_ratio*100)/100

# ------------------------------------------------------------
# 5. Select strongest features for plotting: 1st research visit
# ------------------------------------------------------------
# Empirical OR cut-offs are used only to keep the plot readable.
# The full coefficient table is retained separately.
#identify top quartiles to threshold number of mediators shown on plots
coef_dfr_6m_up = coef_dfr_6m %>%
  filter(odds_ratio> 1)%>%
  arrange(desc(s1))
quantile(coef_dfr_6m_up$odds_ratio, probs = seq(0.05,1, by = 0.05))
coef_dfr_6m_down = coef_dfr_6m %>%
  filter(odds_ratio < 1)%>%
  arrange(desc(s1))
quantile(coef_dfr_6m_down$odds_ratio, probs = seq(0.05,1, by = 0.05))


coef_dfr_6m_FINAL <- coef_dfr_6m %>% 
  filter(odds_ratio >= 1.040 | odds_ratio < 0.950)

coef_dfr_6m_FINAL$color_group <- ifelse(coef_dfr_6m_FINAL$odds_ratio >= 1, "#d1ac00", "#a5b557")

# ------------------------------------------------------------
# 6. Odds ratio plot: 1st research visit
# ------------------------------------------------------------
Gastrointestinal_6m <- ggplot(coef_dfr_6m_FINAL, aes(x = reorder(feature, odds_ratio), y = odds_ratio, color = color_group)) +  
  geom_segment(aes(xend = feature, y = 1, yend = odds_ratio), color = "gray80", linewidth = 1.5) +
  geom_point(size = 6) +  
  scale_color_identity() +  
  coord_flip() +
  labs(
    title = "Odds Ratio of Gastrointestinal Top Features",
    subtitle = "1st Research Visit",
    y = "Odds Ratio",
    x = "Feature"
  ) +
  theme_minimal(base_size = 14) +  
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.x = element_text(size = 16, face = "bold", color = "black"),
    axis.title.y = element_text(size = 16, face = "bold", color = "black"),
    axis.text.x = element_text(size = 16, color = "black", hjust = 1),
    axis.text.y = element_text(size = 16, color = "black", hjust = 1),
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    plot.subtitle = element_text(size = 18, color = "darkgrey", hjust = 0.5)
  ) +
  guides(color = "none")  

Gastrointestinal_6m

# -------------------------------------------------------------------------
# Reproducibility note
# -------------------------------------------------------------------------
# Sections 9–12 document the original model development workflow.
# Users without access to the underlying eDRIS data can proceed directly
# to Section 13.
# -------------------------------------------------------------------------

# ------------------------------------------------------------
# 7. Load 2nd research visit data and prepare clinical coding
# ------------------------------------------------------------

# Original participant-level data for the 2nd research visit are held
# within the eDRIS (Electronic Data Research and Innovation Service)
# Scottish National Safe Haven and cannot be distributed externally.

# -------------------------------------------------------------------------
# Reproducibility note
# -------------------------------------------------------------------------
# Sections 9–12 document the original model development workflow.
# Users without access to the underlying eDRIS data can proceed directly
# to Section 13.
# -------------------------------------------------------------------------
olink_imp_12m <- read.csv(
  "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
)

# Respiratory support coded as a binary variable:
# 0 = WHO classes <6
# 1 = WHO classes >=6
olink_imp_12m$crf1a_resp_support_4levels <- ifelse(
  olink_imp_12m$crf1a_resp_support_4levels >= 6,
  1,
  0
)


# ------------------------------------------------------------
# 8. Gastrointestinal model dataset: 2nd research visit
# ------------------------------------------------------------
# Keep the response, selected clinical variables and Olink protein features.
# The comparison is restricted to Gastrointestinal versus Recovered participants.
# Recovered is set as the reference level, so positive coefficients indicate
# higher odds of Gastrointestinal relative to Recovered.

dfr_12m <- olink_imp_12m[,c(26,28,29,30,32:394)]
colnames(dfr_12m)[1] <- "response"

dfr_12m <- dfr_12m %>%
  filter(response %in% c("Gastrointestinal","Recovered"))

dfr_12m$response <- as.factor(dfr_12m$response)
dfr_12m$response <- factor(
  dfr_12m$response,
  levels = c("Recovered", "Gastrointestinal")
)

levels(dfr_12m$response)

# ------------------------------------------------------------
# 9. Fit penalised logistic regression (full analysis cohort): 2nd research visit
# ------------------------------------------------------------
# Penalised logistic regression was fitted using elastic-net
# regularisation. Hyperparameters were tuned across a grid of
# alpha and lambda values using 10-fold cross-validation.
set.seed(2706)
train_control <- trainControl(
  method = "cv", number = 10,
  classProbs = TRUE, summaryFunction = twoClassSummary
)

tune_grid <- expand.grid(
  alpha = seq(0, 1, by = 0.05), lambda = 10^seq(3, -3, length = 100)
)

final_model <- caret::train(
  response ~ ., method = "glmnet", data = dfr_12m, trControl = train_control,
  tuneGrid = tune_grid, family = "binomial",
  # AUC is used only as the cross-validation tuning metric for alpha/lambda selection;
  metric = "AUC"
)

print(final_model$bestTune)

best_lambda <- final_model$bestTune$lambda
glmnet_model <- final_model$finalModel
final_coefficients <- coef(glmnet_model, s = best_lambda)

non_zero_coef <- final_coefficients[final_coefficients != 0]
print(non_zero_coef)
final_coefficients <- coef(glmnet_model, s = best_lambda)

coef_dfr_12m <- as.data.frame(as.matrix(final_coefficients))
coef_dfr_12m$feature <- rownames(coef_dfr_12m)
coef_dfr_12m$feature[2] <- "Female"
coef_dfr_12m$feature[3] <- "Age"
coef_dfr_12m$feature[4] <- "WHO"
coef_dfr_12m$feature[71] <- "CKMT1A"
coef_dfr_12m$feature[243] <- "MICB"
colnames(coef_dfr_12m)[1] <- "s1"

coef_dfr_12m <- coef_dfr_12m %>%
  filter(s1 != 0 & feature != "(Intercept)") %>%
  mutate(odds_ratio = exp(s1),  
         abs_value = abs(s1))  

coef_dfr_12m$odds_ratio <- ceiling(coef_dfr_12m$odds_ratio*100)/100

# ------------------------------------------------------------
# 10. Select strongest features for plotting: 2nd research visit
# ------------------------------------------------------------
# Empirical OR cut-offs are used only to keep the plot readable.
# identify top quartiles to threshold number of mediators shown on plots
coef_dfr_12m_up = coef_dfr_12m %>%
  filter(odds_ratio> 1)%>%
  arrange(desc(s1))
quantile(coef_dfr_12m_up$odds_ratio, probs = seq(0.05,1, by = 0.05))
coef_dfr_12m_down = coef_dfr_12m %>%
  filter(odds_ratio < 1)%>%
  arrange(desc(s1))
quantile(coef_dfr_12m_down$odds_ratio, probs = seq(0.05,1, by = 0.05))

coef_dfr_12m_FINAL <- coef_dfr_12m %>% 
  filter(odds_ratio >= 1.4525 | odds_ratio <= 0.544)

coef_dfr_12m_FINAL$color_group <- ifelse(coef_dfr_12m_FINAL$odds_ratio >= 1, "#d1ac00", "#a5b557")

# ------------------------------------------------------------
# 11. Odds ratio plot: 2nd research visit
# ------------------------------------------------------------
Gastrointestinal_12m <- ggplot(coef_dfr_12m_FINAL, aes(x = reorder(feature, odds_ratio), y = odds_ratio, color = color_group)) +  
  geom_segment(aes(xend = feature, y = 1, yend = odds_ratio), color = "gray80", linewidth = 1.5) +
  geom_point(size = 6) +  
  scale_color_identity() +  
  coord_flip() +
  labs(
    title = "Odds Ratio of Gastrointestinal Top Features",
    subtitle = "2nd Research Visit",
    y = "Odds Ratio",
    x = "Feature"
  ) +
  theme_minimal(base_size = 14) +  
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.x = element_text(size = 16, face = "bold", color = "black"),
    axis.title.y = element_text(size = 16, face = "bold", color = "black"),
    axis.text.x = element_text(size = 16, color = "black", hjust = 1),
    axis.text.y = element_text(size = 14, color = "black", hjust = 1),
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    plot.subtitle = element_text(size = 18, color = "darkgrey", hjust = 0.5)
  ) +
  guides(color = "none")  

Gastrointestinal_12m

# ------------------------------------------------------------
# 12. Persistent PLR features across both visits
# ------------------------------------------------------------
# Keep proteins selected at both visits and showing the same direction of association.
# Age and sex are removed from the persistence protein plot.
# find the overalapping proteins 
coef_dfr_6m$gi_or_rec_6m <- ifelse(coef_dfr_6m$odds_ratio >1, "gi", "rec")
colnames(coef_dfr_6m)[3] <- "odds_ratio_6m"

coef_dfr_12m$gi_or_rec_12m <- ifelse(coef_dfr_12m$odds_ratio >1, "gi", "rec")
colnames(coef_dfr_12m)[3] <- "odds_ratio_12m"

coef_overlap_gi <- merge(coef_dfr_6m[, c(2, 3, 5)], coef_dfr_12m[, c(2, 3, 5)], by = "feature")

# Retain full overlap table for correlation sections 14–15
coef_overlap_all <- coef_overlap_gi

coef_overlap_gi <- coef_overlap_gi[coef_overlap_gi$gi_or_rec_6m == coef_overlap_gi$gi_or_rec_12m, ]

coef_overlap_gi <- coef_overlap_gi[,c(1,2,4)]
coef_overlap_gi <- coef_overlap_gi[!coef_overlap_gi$feature %in% c("Age", "Female"), ]

common_df <- coef_overlap_gi %>%
  mutate(
    OR_persist = ifelse(odds_ratio_6m >= 1 & odds_ratio_12m >= 1, 1, 0)  
  )

# ------------------------------------------------------------
# 13. Persistence plot
# ------------------------------------------------------------
# Values above 1 indicate association with Gastrointestinal; values below 1 indicate
# association with Recovered. The dashed lines mark the null OR.
gi_persistence <- ggplot(common_df, aes(x = odds_ratio_6m, y = odds_ratio_12m)) +
  
  geom_point(aes(color = odds_ratio_6m >= 1 & odds_ratio_12m >= 1), size = 4, alpha = 0.8) +
  
  geom_text_repel(aes(label = feature), 
                  color = ifelse(common_df$odds_ratio_6m >= 1 & common_df$odds_ratio_12m >= 1, "black", "darkgray"),
                  size = 5, fontface = "italic", show.legend = FALSE, max.overlaps = Inf) +
  
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray") +
  
  labs(
    title = "Gastrointestinal Persistence",
    x = "1st Research Visit",
    y = "2nd Research Visit",
    color = "Threshold Met"
  ) +
  
  scale_color_manual(
    values = c("FALSE" = "#B1BCA0", "TRUE" = "#d1ac00")  
  ) +
  
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", size = 20, hjust = 0.5, color = "#333333"),
    plot.subtitle = element_text(size = 16, hjust = 0.5, color = "#938BA1"),
    axis.title = element_text(face = "bold", size = 16, color = "#333333"),
    axis.text = element_text(size = 14, color = "#333333"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12),
    panel.grid.major = element_line(color = "grey100"),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

gi_persistence

# ------------------------------------------------------------
# 14. Correlation heatmap and networks: 1st research visit
# ------------------------------------------------------------
# Correlations are calculated among persistent PLR features only.
# --------
# Gastrointestinal correlation 6m 
# --------

# Read correlation input file (participant-level matrix generated in eDRIS)
Gastrointestinal_cor_6m <- read.csv(
  "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
)

Gastrointestinal_cor_6m <- Gastrointestinal_cor_6m[, -1]

# Define feature groups from the coefficient overlap file
gi_vars <- coef_overlap_all$feature[coef_overlap_all$gi_or_rec_6m == "gi"]
rec_vars <- coef_overlap_all$feature[coef_overlap_all$gi_or_rec_6m == "rec"]

# Remove variables not present in the correlation file
gi_vars <- gi_vars[gi_vars %in% colnames(Gastrointestinal_cor_6m)]
rec_vars <- rec_vars[rec_vars %in% colnames(Gastrointestinal_cor_6m)]

# Reorder columns exactly as used in the original analysis
Gastrointestinal_cor_6m <- Gastrointestinal_cor_6m[, c(gi_vars, rec_vars), drop = FALSE]

# Correlation matrix
corr_mat <- cor(
  Gastrointestinal_cor_6m,
  use = "pairwise.complete.obs"
)

corr_upper <- corr_mat
corr_upper[lower.tri(corr_upper, diag = TRUE)] <- NA

# Dynamic group annotation
col_groups <- c(
  rep("Gastrointestinal", length(gi_vars)),
  rep("Recovered", length(rec_vars))
)

col_groups <- factor(col_groups, levels = c("Gastrointestinal", "Recovered"))

Heatmap(
  corr_upper,
  name = "Correlation",
  
  col = colorRamp2(
    c(-1, 0, 1),
    c("#4575B4", "#FFFFBF", "#D73027")
  ),
  
  na_col = "white",
  rect_gp = gpar(col = NA),
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_heatmap_legend = FALSE,
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    
    if (!is.na(corr_upper[i, j]) &&
        abs(corr_upper[i, j]) >= 0.50) {
      
      grid.points(
        x = x,
        y = y,
        pch = 8,
        size = unit(2.2, "mm"),
        gp = gpar(col = "black", lwd = 1.1)
      )
    }
  }
)

# Remove demographic variables before network construction
vars_to_remove <- c("Age", "Female")
keep_vars <- setdiff(colnames(Gastrointestinal_cor_6m), vars_to_remove)

Gastrointestinal_cor_6m_corr <- cor(
  Gastrointestinal_cor_6m[, keep_vars, drop = FALSE],
  use = "pairwise.complete.obs"
)

Gastrointestinal_cor_6m_corr_tbl <- as_cordf(Gastrointestinal_cor_6m_corr)

# Dynamic node labels
node_status <- ifelse(
  colnames(Gastrointestinal_cor_6m_corr) %in% gi_vars,
  "Gastrointestinal",
  "Recovered"
)

names(node_status) <- colnames(Gastrointestinal_cor_6m_corr)

# Keep moderate-to-strong within-group correlations
cor_mat_filtered <- Gastrointestinal_cor_6m_corr_tbl %>%
  stretch() %>%
  filter(abs(r) >= 0.5) %>%
  filter(x != y) %>%
  filter(node_status[x] == node_status[y])

# Remove duplicated mirrored pairs
cor_mat_filtered$pair <- apply(cor_mat_filtered[, c("x", "y")], 1, function(row) {
  paste(sort(row), collapse = "_")
})

cor_mat_filtered <- cor_mat_filtered[!duplicated(cor_mat_filtered$pair), ]
cor_mat_filtered$pair <- NULL

Gastrointestinal_edges <- cor_mat_filtered %>%
  filter(node_status[x] == "Gastrointestinal")

recovered_edges <- cor_mat_filtered %>%
  filter(node_status[x] == "Recovered")


# Build networks
graph_Gastrointestinal <- graph_from_data_frame(Gastrointestinal_edges, directed = FALSE)
graph_recovered <- graph_from_data_frame(recovered_edges, directed = FALSE)

V(graph_Gastrointestinal)$status <- "Gastrointestinal"
V(graph_recovered)$status <- "Recovered"

status_colours <- c(
  "Gastrointestinal" = "#d1ac00",
  "Recovered" = "#a5b557"
)

# Gastrointestinal-associated network
gi_trans_6m <- ggraph(graph_Gastrointestinal, layout = "fr") +
  geom_edge_arc(aes(edge_alpha = abs(r), edge_width = abs(r)),
                edge_colour = "grey60", strength = 0.2, show.legend = FALSE) +
  geom_node_point(aes(colour = status, size = degree(graph_Gastrointestinal)),
                  alpha = 0.9, show.legend = TRUE) +
  geom_node_text(aes(label = name), repel = TRUE, size = 6, family = "sans") +
  scale_edge_width(range = c(0.7, 1)) +
  scale_edge_alpha(range = c(0.3, 0.8)) +
  scale_colour_manual(values = status_colours) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16),
    legend.key.size = unit(1.2, "lines"),
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA)
  ) +
  labs(
    colour = "Recovery Status",
    size = "Node Degree"
  )

gi_trans_6m

# Recovered-associated network
gi_rec_trans_6m <- ggraph(graph_recovered, layout = "fr") +
  geom_edge_arc(aes(edge_alpha = abs(r), edge_width = abs(r)),
                edge_colour = "grey60", strength = 0.2, show.legend = FALSE) +
  geom_node_point(aes(colour = status, size = degree(graph_recovered)),
                  alpha = 0.9, show.legend = TRUE) +
  geom_node_text(aes(label = name), repel = TRUE, size = 6, family = "sans") +
  scale_edge_width(range = c(0.7, 1)) +
  scale_edge_alpha(range = c(0.3, 0.8)) +
  scale_colour_manual(values = status_colours) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16),
    legend.key.size = unit(1.2, "lines"),
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA)
  ) +
  labs(
    colour = "Recovery Status",
    size = "Node Degree"
  )

gi_rec_trans_6m




# ------------------------------------------------------------
# 15. Correlation heatmap and networks: 2nd research visit
# ------------------------------------------------------------
# The same correlation and network workflow is repeated for RV2.
# --------
# Gastrointestinal correlation 12m 
# --------


# Read correlation input file
Gastrointestinal_cor_12m <- read.csv(
  "Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven"
)

Gastrointestinal_cor_12m <- Gastrointestinal_cor_12m[, -1]

# Define feature groups from the coefficient overlap file
gi_vars <- coef_overlap_all$feature[coef_overlap_all$gi_or_rec_12m == "gi"]
rec_vars <- coef_overlap_all$feature[coef_overlap_all$gi_or_rec_12m == "rec"]

# Remove variables not present in the correlation file
gi_vars <- gi_vars[gi_vars %in% colnames(Gastrointestinal_cor_12m)]
rec_vars <- rec_vars[rec_vars %in% colnames(Gastrointestinal_cor_12m)]

# Reorder columns exactly as used in the original analysis
Gastrointestinal_cor_12m <- Gastrointestinal_cor_12m[, c(gi_vars, rec_vars), drop = FALSE]

# Correlation matrix
corr_mat <- cor(
  Gastrointestinal_cor_12m,
  use = "pairwise.complete.obs"
)

corr_upper <- corr_mat
corr_upper[lower.tri(corr_upper, diag = TRUE)] <- NA

# Dynamic group annotation
col_groups <- c(
  rep("Gastrointestinal", length(gi_vars)),
  rep("Recovered", length(rec_vars))
)

col_groups <- factor(col_groups, levels = c("Gastrointestinal", "Recovered"))

Heatmap(
  corr_upper,
  name = "Correlation",
  
  col = colorRamp2(
    c(-1, 0, 1),
    c("#4575B4", "#FFFFBF", "#D73027")
  ),
  
  na_col = "white",
  rect_gp = gpar(col = NA),
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_heatmap_legend = FALSE,
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    
    if (!is.na(corr_upper[i, j]) &&
        abs(corr_upper[i, j]) >= 0.50) {
      
      grid.points(
        x = x,
        y = y,
        pch = 8,
        size = unit(2.2, "mm"),
        gp = gpar(col = "black", lwd = 1.1)
      )
    }
  }
)

# Remove demographic variables before network construction
vars_to_remove <- c("Age", "Female")
keep_vars <- setdiff(colnames(Gastrointestinal_cor_12m), vars_to_remove)

Gastrointestinal_cor_12m_corr <- cor(
  Gastrointestinal_cor_12m[, keep_vars, drop = FALSE],
  use = "pairwise.complete.obs"
)

Gastrointestinal_cor_12m_corr_tbl <- as_cordf(Gastrointestinal_cor_12m_corr)

# Dynamic node labels
node_status <- ifelse(
  colnames(Gastrointestinal_cor_12m_corr) %in% gi_vars,
  "Gastrointestinal",
  "Recovered"
)

names(node_status) <- colnames(Gastrointestinal_cor_12m_corr)

# Keep moderate-to-strong within-group correlations
cor_mat_filtered <- Gastrointestinal_cor_12m_corr_tbl %>%
  stretch() %>%
  filter(abs(r) >= 0.5) %>%
  filter(x != y) %>%
  filter(node_status[x] == node_status[y])

# Remove duplicated mirrored pairs
cor_mat_filtered$pair <- apply(cor_mat_filtered[, c("x", "y")], 1, function(row) {
  paste(sort(row), collapse = "_")
})

cor_mat_filtered <- cor_mat_filtered[!duplicated(cor_mat_filtered$pair), ]
cor_mat_filtered$pair <- NULL

Gastrointestinal_edges <- cor_mat_filtered %>%
  filter(node_status[x] == "Gastrointestinal")

recovered_edges <- cor_mat_filtered %>%
  filter(node_status[x] == "Recovered")


# Build networks
graph_Gastrointestinal <- graph_from_data_frame(Gastrointestinal_edges, directed = FALSE)
graph_recovered <- graph_from_data_frame(recovered_edges, directed = FALSE)

V(graph_Gastrointestinal)$status <- "Gastrointestinal"
V(graph_recovered)$status <- "Recovered"

status_colours <- c(
  "Gastrointestinal" = "#d1ac00",
  "Recovered" = "#a5b557"
)

# Gastrointestinal-associated network
gi_trans_12m <- ggraph(graph_Gastrointestinal, layout = "fr") +
  geom_edge_arc(aes(edge_alpha = abs(r), edge_width = abs(r)),
                edge_colour = "grey60", strength = 0.2, show.legend = FALSE) +
  geom_node_point(aes(colour = status, size = degree(graph_Gastrointestinal)),
                  alpha = 0.9, show.legend = TRUE) +
  geom_node_text(aes(label = name), repel = TRUE, size = 6, family = "sans") +
  scale_edge_width(range = c(0.7, 1)) +
  scale_edge_alpha(range = c(0.3, 0.8)) +
  scale_colour_manual(values = status_colours) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16),
    legend.key.size = unit(1.2, "lines"),
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA)
  ) +
  labs(
    colour = "Recovery Status",
    size = "Node Degree"
  )

gi_trans_12m

# Recovered-associated network
gi_rec_trans_12m <- ggraph(graph_recovered, layout = "fr") +
  geom_edge_arc(aes(edge_alpha = abs(r), edge_width = abs(r)),
                edge_colour = "grey60", strength = 0.2, show.legend = FALSE) +
  geom_node_point(aes(colour = status, size = degree(graph_recovered)),
                  alpha = 0.9, show.legend = TRUE) +
  geom_node_text(aes(label = name), repel = TRUE, size = 6, family = "sans") +
  scale_edge_width(range = c(0.7, 1)) +
  scale_edge_alpha(range = c(0.3, 0.8)) +
  scale_colour_manual(values = status_colours) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16),
    legend.key.size = unit(1.2, "lines"),
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA)
  ) +
  labs(
    colour = "Recovery Status",
    size = "Node Degree"
  )

gi_rec_trans_12m


# ------------------------------------------------------------
# 16. Enrichment analysis input
# ------------------------------------------------------------
# Dataset used for the ranked enrichment analysis comparing Gastrointestinal and Recovered.
dfr_subset <- read.csv("Data only exist inside the eDRIS (Electronic Data Research and Innovation Service) Scottish National Safe Haven")
dfr_subset <- dfr_subset[,-1]

# ------------------------------------------------------------
# 17. Convert Olink data to long format
# ------------------------------------------------------------
# OlinkAnalyze functions expect one row per sample-assay pair.
# 2. Pivot to long
npx_long <- dfr_subset %>%
  pivot_longer(
    cols = -c(response, OlinkID, SampleID, UniProt, Panel,QC_Warning),
    names_to = "Assay",
    values_to = "NPX"
  ) %>%
  filter(!is.na(NPX))  # <-- CRITICAL: remove NA values

# ------------------------------------------------------------
# 18. Protein-wise Gastrointestinal versus Recovered comparison
# ------------------------------------------------------------
# The t-statistic is used to rank proteins for GSEA.
# 3. T-test
ttest_results <- olink_ttest(
  df = npx_long,
  variable = "response",
  alternative = "two.sided"
)

# ------------------------------------------------------------
# 19. Map Olink assay symbols to Entrez IDs
# ------------------------------------------------------------
# Required for clusterProfiler GO enrichment.
# Map gene SYMBOL to ENTREZID
gene_mapping <- bitr(
  ttest_results$Assay,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Merge ENTREZID into t-test results
ttest_results <- left_join(ttest_results, gene_mapping, by = c("Assay" = "SYMBOL"))


# ------------------------------------------------------------
# 20. Ranked gene list for GSEA
# ------------------------------------------------------------
# Higher positive statistics are ranked toward one phenotype and negative
# statistics toward the other, depending on the Olink t-test contrast.
# Create a named vector: names = ENTREZ IDs, values = t-statistics
gene_list <- ttest_results %>%
  filter(!is.na(ENTREZID), !is.na(statistic)) %>%
  arrange(desc(statistic)) %>%
  distinct(ENTREZID, .keep_all = TRUE) %>%
  dplyr::select(ENTREZID, statistic) %>%
  deframe()

# ------------------------------------------------------------
# 21. GO Biological Process GSEA
# ------------------------------------------------------------
# pvalueCutoff = 1 retains all ranked terms; interpretation uses adjusted p-values.
gsea_go <- gseGO(
  geneList     = gene_list,
  OrgDb        = org.Hs.eg.db,
  ont          = "BP",  # or "MF" / "CC"
  keyType      = "ENTREZID",
  minGSSize    = 5,
  maxGSSize    = 500,
  pvalueCutoff = 1,
  verbose      = FALSE
)

# ------------------------------------------------------------
# 22. Add enrichment direction for plotting/interpretation
# ------------------------------------------------------------
# Positive and negative NES values are labelled by the phenotype enriched at
# the corresponding end of the ranked list.
# Add enrichment direction (Gastrointestinal vs Recovered)
gsea_go@result$direction <- ifelse(gsea_go@result$NES > 0, "Recovered", "Gastrointestinal")

# Convert to factor to keep color ordering
gsea_go@result$direction <- factor(gsea_go@result$direction, levels = c("Gastrointestinal", "Recovered"))

# ------------------------------------------------------------
# 23. Term similarity and tree plot
# ------------------------------------------------------------
# pairwise_termsim adds semantic similarity between GO terms for the treeplot.
gsea_go_pairwise <- pairwise_termsim(gsea_go)


# treeplot(gsea_go_pairwise, size = "geneRatio", color = "p.adjust") +
#   scale_color_gradient(low = "#d1ac00", high = "grey", name = "Adjusted p-value") +
#   theme(
#     legend.position = "right",
#     legend.title = element_text(face = "bold"),
#     legend.text = element_text(size = 10)
#   )
# Note: geneRatio in treeplot() is no longer supported in the latest R version, 
#  thus an updated version NOT 100% identical as the published is provided below

gi <- treeplot(
  gsea_go_pairwise,
  showCategory = 15,
  color = "p.adjust"
) +
  scale_color_gradient(
    low = "#d1ac00",
    high = "grey",
    name = "Adjusted p-value"
  ) +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 10)
  )

gi