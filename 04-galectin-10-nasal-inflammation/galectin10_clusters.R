# Galectin-10 (Gal-10) in nasal lavage of children with seasonal allergic rhinitis:
# patient subgroups by Gal-10 and IL-5, and the markers that separate them.
#
# 1. One-class support vector clustering on standardised Gal-10 and IL-5 (linear kernel):
#    children inside the support boundary form cluster 1, the others cluster 2.
# 2. Missing values imputed with missForest; correlations of Gal-10 with IgE, IFN-gamma,
#    eosinophils, nasal FeNO and IL-5.
# 3. Boxplots of Gal-10, IL-5 and MUC5AC by cluster (article figure).
# 4. Fisher's discriminant ratio of every numeric variable between the two clusters.
#
# Input : data/Dati_completi_ok.csv (one row per child; not distributed)
# Output: printed tables and the figures
# Run from this folder: Rscript galectin10_clusters.R
library(e1071); library(dplyr); library(ggplot2); library(gridExtra); library(missForest)

data <- read.csv2("data/Dati_completi_ok.csv", comment.char = "#")

# Columns that are fully numeric become numeric, the others factors
data[] <- lapply(data, function(col) {
  num <- suppressWarnings(as.numeric(col))
  if (any(is.na(num) & !is.na(col))) as.factor(col) else num
})

# ---- 1. Support vector clustering ----
X <- data.frame(GAL10 = scale(data$GAL10), il5.jenny = scale(data$il5.jenny))
# nu bounds the share of points left outside the boundary; 0.085 is the value used in the article
svc_model <- svm(x = X, y = NULL, type = "one-classification", nu = 0.085, scale = TRUE, kernel = "linear")
data$Cluster <- ifelse(predict(svc_model, X), 1, 2)
print(table(data$Cluster) / nrow(data))

ggplot(data, aes(x = il5.jenny, y = GAL10, color = as.factor(Cluster))) +
  geom_point(size = 6, alpha = 0.8) +
  labs(title = "Cluster Plot of GAL10 vs IL5", x = "IL5", y = "GAL10", color = "Cluster") +
  scale_color_brewer(palette = "Set1") +
  theme_light()

# ---- 2. Imputation and correlations ----
set.seed(2025)   # missForest is random; the seed makes the imputation repeatable
data <- missForest(data)$ximp
with(data, print(c(GAL10_IgE = cor(GAL10, IgEtotali), GAL10_IFNg = cor(GAL10, INFgpgml),
                   Eos_IgE = cor(Eosinofili_perc, IgEtotali), GAL10_nFeNO = cor(GAL10, FeNOnasale),
                   Eos_GAL10 = cor(Eosinofili_perc, GAL10), IL5_GAL10 = cor(il5.jenny, GAL10))))

# ---- 3. Boxplots by cluster (figure in the article) ----
custom_theme <- theme_minimal() +
  theme(text = element_text(family = "serif"),
        plot.title = element_text(hjust = 0.5, size = 20), axis.title = element_text(size = 18),
        axis.text = element_text(size = 18), legend.position = "none",
        panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "grey90"))

cluster_box <- function(var, ylab, panel, xlab = "") {
  ggplot(data, aes(x = as.factor(Cluster), y = .data[[var]], fill = as.factor(Cluster))) +
    geom_boxplot(outlier.colour = "red", outlier.shape = 16, outlier.size = 2) +
    stat_summary(fun = median, geom = "text", aes(label = round(after_stat(y), 2)),
                 vjust = -0.5, color = "black", size = 5, family = "serif") +
    labs(title = paste("Boxplot of", ylab, "by Cluster"), x = xlab, y = ylab) +
    scale_fill_manual(values = c("white", "grey80")) +
    custom_theme +
    annotate("text", x = 1.5, y = 0, label = panel, size = 8, family = "serif")
}
grid.arrange(cluster_box("GAL10", "Gal-10", "A"),
             cluster_box("il5.jenny", "IL5", "B", xlab = "Cluster"),
             cluster_box("Muc5ac", "Muc5AC", "C"), ncol = 3)

# ---- 4. Fisher's discriminant ratio: between-cluster / within-cluster variance ----
calculate_fdr <- function(variable, clusters) {
  d <- data.frame(variable = variable, cluster = clusters)
  overall_mean <- mean(d$variable, na.rm = TRUE)
  g <- d |> group_by(cluster) |>
    summarize(n = n(), mean = mean(variable, na.rm = TRUE), variance = var(variable, na.rm = TRUE))
  sum(g$n * (g$mean - overall_mean)^2) / sum(g$n * g$variance, na.rm = TRUE)
}
fdr_results <- sapply(select_if(data, is.numeric), calculate_fdr, clusters = data$Cluster)
fdr_results <- sort(fdr_results, decreasing = TRUE)
print(round(fdr_results, 3))

fdr_subset <- data.frame(variable = c("GAL10", "IL-5", "MUC5AC"),
                         FDR = fdr_results[c("GAL10", "il5.jenny", "Muc5ac")])
ggplot(fdr_subset, aes(x = reorder(variable, FDR), y = FDR)) +
  geom_bar(stat = "identity", fill = "grey60", color = "black") +
  coord_flip() +
  labs(title = "Fisher's Discriminant Ratio (FDR)", x = "Variables", y = "FDR Value") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
        axis.title.y = element_text(size = 18, face = "bold", margin = margin(r = 25)),
        axis.title.x = element_text(size = 18, face = "bold"), axis.text = element_text(size = 18),
        panel.grid.major.x = element_line(color = "grey50"), panel.grid.major.y = element_line(color = "grey80"))
