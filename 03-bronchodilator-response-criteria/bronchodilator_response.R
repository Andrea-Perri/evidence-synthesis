# Bronchodilator response in asthmatic children: ATS/ERS 2005 vs ERS/ATS 2022 criteria.
#
#   ATS/ERS 2005: FEV1 increase >= 12% of the baseline value
#   ERS/ATS 2022: FEV1 increase >  10% of the predicted value
#
# Steps: rebuild missing asthma diagnoses from the controller dose, select asthmatic children
# aged 1-17 with pre/post spirometry, classify each child under both criteria, then
# agreement (Cohen's kappa), FEV1 z-score by category, logistic models for age and sex,
# and response by baseline obstruction (FEV1 < 80% predicted).
#
# Input : data/tutto_o_quasi.csv (outpatient asthma cohort, one row per child; not distributed)
# Output: printed tables and models, one boxplot
# Run from this folder: Rscript bronchodilator_response.R
library(dplyr); library(ggplot2); library(reshape2); library(psych)

data <- read.csv2("data/tutto_o_quasi.csv")
names(data) <- gsub("\\.", "", tolower(iconv(names(data), to = "ASCII//TRANSLIT")))

# ---- Asthma diagnosis: fill missing severity from the inhaled corticosteroid dose ----
# Dose bands (ug/day) for intermittent / mild persistent / severe, different under and over 12 years
under12 <- data$eta_num < 12
miss <- is.na(data$diagnosit0asmatipo) & !is.na(data$dose1)
i <- which(miss & under12)    # which() drops children with missing age
data$diagnosit0asmatipo[i] <- as.character(cut(data$dose1[i], c(0, 101, 201, 1001),
  labels = c("Asma Intermittente", "Asma Persistente lieve", "Asma severo")))
i <- which(miss & !under12)
data$diagnosit0asmatipo[i] <- as.character(cut(data$dose1[i], c(0, 251, 501, 1001),
  labels = c("Asma Intermittente", "Asma Persistente lieve", "Asma severo")))
data$diagnosit0asmatipo[is.na(data$diagnosit0asmatipo)] <- "No"

data$diagnosit0asma <- ifelse(data$diagnosit0asmatipo %in% c("Asma Persistente Moderato", "Asma Intermittente",
  "Asma Persistente lieve", "Asma severo", "Asma da sforzo"), "Si", "No")
data$diagnosit0asma[1854] <- "No"   # single record corrected during data checking

# ---- Study sample: asthmatic children, 1-17 years, with FEV1 pre, post and predicted ----
data <- data |> filter(diagnosit0asma == "Si")
data$eta_num <- round(as.numeric(data$eta_num))
data <- data |> filter(eta_num > 0 & eta_num < 18, !is.na(fev1pred), !is.na(fev1post))

# ---- Bronchodilator response under the two definitions ----
data <- data |> mutate(
  test_bd_old_fev = round((fev1post / fev1base - 1) * 100, 2),            # % of baseline (2005)
  test_bd_new_fev = round((fev1post - fev1base) * 100 / fev1pred, 2))     # % of predicted (2022)
data <- data |> filter(test_bd_old_fev >= 0, test_bd_new_fev >= 0)       # negative changes = invalid tests

data$cutOFF_bd_old_fev <- factor(ifelse(data$test_bd_old_fev < 12, "< 12", ">= 12"), levels = c("< 12", ">= 12"))
data$cutOFF_bd_new_fev <- factor(ifelse(data$test_bd_new_fev <= 10, "<= 10", "> 10"), levels = c("<= 10", "> 10"))
data$merged_fev <- factor(paste(data$cutOFF_bd_old_fev, data$cutOFF_bd_new_fev, sep = ", "),
                          levels = c("< 12, <= 10", ">= 12, <= 10", ">= 12, > 10", "< 12, > 10"))

# ---- Agreement between the two criteria ----
table_agreement <- table(data$cutOFF_bd_old_fev, data$cutOFF_bd_new_fev)
print(table_agreement)
print(psych::cohen.kappa(table_agreement))

# ---- FEV1 z-score in each concordance category ----
melted_data <- na.omit(melt(data, id.vars = "fev1z", measure.vars = "merged_fev"))
p <- ggplot(melted_data, aes(x = value, y = fev1z)) +
  geom_boxplot(outlier.shape = NA) +
  coord_cartesian(ylim = c(-5.5, 2.5)) +
  theme_minimal() +
  labs(title = "Comparison of Bronchodilation Thresholds and Z-Scores",
       x = "Bronchodilation Threshold (2005, 2022)", y = "FEV1 Z-score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p)

# ---- Do age and sex predict a positive test under each definition? ----
model_ATSERS <- glm(cutOFF_bd_old_fev ~ eta_num + sesso, data = data, family = binomial)
model_GLI    <- glm(cutOFF_bd_new_fev ~ eta_num + sesso, data = data, family = binomial)
summary(model_ATSERS); summary(model_GLI)
exp(cbind(OR = coef(model_ATSERS), confint(model_ATSERS)))
exp(cbind(OR = coef(model_GLI),    confint(model_GLI)))
cat("AIC ATS/ERS 2005:", AIC(model_ATSERS), " | AIC ERS/ATS 2022:", AIC(model_GLI), "\n")

# ---- Response by baseline obstruction (FEV1 < 80% predicted) ----
data <- data |> mutate(
  fev1base_percent = fev1base / fev1pred * 100,
  baseline_obstruction = factor(ifelse(fev1base_percent < 80, "Obstructed", "Non-Obstructed"),
                                levels = c("Obstructed", "Non-Obstructed")))
for (crit in c("cutOFF_bd_old_fev", "cutOFF_bd_new_fev")) {
  tab <- table(data$baseline_obstruction, data[[crit]])
  cat("\n==", crit, "==\n"); print(tab); print(prop.table(tab, margin = 1)); print(chisq.test(tab))
}
