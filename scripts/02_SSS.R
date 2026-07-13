library(tidyverse)
library(ggplot2)
library(pROC)
library(balancer)
library(emmeans)
library(splines)
library(doParallel)
library(foreach)
library(doRNG)
library(car)
library(scales)
library(patchwork)
library(CalibrationCurves)
library(broom)
library(clipr)


# 02_SSS.R
# This file contains the code for the single-split-sample (SSS) method
# The primary analysis is followed by bootstrapping to estimate 95% CI

# 1. Load data (output from 01_data_prep.R) and prep for analysis ----
# Set WD and load data
data <- readRDS("./data/ibu-aki-analysis-data.rds")

# Define covariate lists
covs <- c(
  # Demographics
  "age","sex","bmi","race.white","race.black","race.other",
  
  # Hospital admission
  "admType","center.hup","center.presb","center.pa", 
  "presentation.ed","presentation.icu","presentation.or", "presentation.floor","presentation.other",
  "logPriorLos","icuCurrent", "periOp.no","periOp.0","periOp.1","periOp.2","periOp.3", 
  "baseVentCurrent","baseVentEver",
  
  # Comorbidities
  "chf","mif","arry","afib","valve","cva","pvd","pCirc","cpd","liver","htn", 
  "dm.no","dm.noncomp","dm.comp", "ckd","wtLoss","fluid",
  "cancer.no","cancer.noncomp","cancer.metastatic", "hiv","osa",
  
  # Kidney function
  "indexGFR","preAkiStatus",
  
  # Labs
  "wbcBase","hgbBase","platBase","labclBase","labkBase",
  
  # Medications
  "rasBase","metopBase","abBlocker","hctzBase","hydralazineBase", "loopBase","htnOther",
  "sup.no","sup.h2ra","sup.ppi",
  "gramNegBroad","gramNegNarrow","vancoBase","bactrimBase","abxNTX","ntxOther","pressBase") 

# Include splines  
covs_sp <- c(
  # Demographics
  "age1", "age2", "age3","sex","bmi","race.white","race.black","race.other",
  
  # Hospital admission
  "admType","center.hup","center.presb","center.pa", 
  "presentation.ed","presentation.icu","presentation.or", "presentation.floor","presentation.other",
  "logPriorLos","icuCurrent", "periOp.no","periOp.0","periOp.1","periOp.2","periOp.3", 
  "baseVentCurrent","baseVentEver",
  
  # Comorbidities
  "chf","mif","arry","afib","valve","cva","pvd","pCirc","cpd","liver","htn",
  "dm.no","dm.noncomp","dm.comp", "ckd","wtLoss","fluid",
  "cancer.no","cancer.noncomp","cancer.metastatic", "hiv","osa",
  
  # Kidney function
  "indexGFR1", "indexGFR2", "indexGFR3", "indexGFR4","preAkiStatus",
  
  # Labs
  "wbcBase","hgbBase","platBase","labclBase","labkBase",
  
  # Medications
  "rasBase","metopBase","abBlocker","hctzBase","hydralazineBase", "loopBase","htnOther",
  "sup.no","sup.h2ra","sup.ppi",
  "gramNegBroad","gramNegNarrow","vancoBase","bactrimBase","abxNTX","ntxOther","pressBase")


# 2. Fit DRS Model, Estimate DRS, and Stratify----
# Split data in derivation (train_df) and analytic (pred_idx) datasetds 
set.seed(123)
ctrl_idx <- which(data$pain == 0) # list of control patient indices
train_idx <- sample(ctrl_idx, floor(length(ctrl_idx) / 2)) # randomly select 1/2 of control indices
pred_idx  <- setdiff(seq_len(nrow(data)), train_idx) # everyone else is prediction set
train_df <- data[train_idx, , drop = FALSE] # make dataset of only training patients

# characteristics for patients in train_df (supplemental table)
covs_tab1 <- covs
covs_tab1[covs_tab1 == "logPriorLos"] <- "priorLos"
source("./functions/table1.R")
tab.mod1_data <- tab.drs.data(train_df, covs_tab1)
write_clip(tab.mod1_data)

drs_formula <- as.formula(paste("kEver ~", paste(covs_sp, collapse = " + ")))

pred_ctrl_idx <- pred_idx[data$pain[pred_idx] == 0] # Identify which prediction patients are controls (for reference/validation)

mod1 <- glm(drs_formula, data = train_df, family = binomial())
data$DRS_M1 <- NA_real_
data$DRS_M1[pred_idx] <- predict(mod1, newdata = data[pred_idx, ], type = "response") # Predict DRS scores for all prediction patients (both pain==0 and pain==1)
data$DRS_M1_Q <- NA_character_
data$DRS_M1_Q[pred_idx] <- paste0("Q", ntile(data$DRS_M1[pred_idx], 4)) # Assign quartiles based on DRS scores in prediction set
data$DRS_M1_Q <- factor(data$DRS_M1_Q, levels = paste0("Q", 1:4)) # Convert quartiles to ordered factor

roc <- pROC::roc(data$kEver[pred_ctrl_idx], data$DRS_M1[pred_ctrl_idx], quiet = TRUE)
auc <- pROC::auc(roc)
brier <- mean((data$kEver[pred_ctrl_idx] - data$DRS_M1[pred_ctrl_idx])^2, na.rm = TRUE)
cat("DRS Model (held-out controls): AUC =", round(auc, 4),"| Brier =", round(brier, 4), "\n")

# Calibration Curve (Fig S2)
calibration_data <- data.frame(
  observed = data$kEver[pred_ctrl_idx],
  predicted = data$DRS_M1[pred_ctrl_idx])
cal_plot <- val.prob.ci.2(calibration_data$predicted, calibration_data$observed)

# Make a table of model coefficients, use Wald CI
coef_df <- coef_table <- tidy(mod1) %>%
  mutate(
    conf.low = estimate - 1.96 * std.error,
    conf.high = estimate + 1.96 * std.error) %>%
  transmute(
    Predictor = term,
    Beta = round(estimate, 6),
    `95% CI Lower` = round(conf.low, 6),
    `95% CI Upper` = round(conf.high, 6))
coef_df

# store cutpoints for future analyses (bootstrapping, RSS, and CF will all use the same cutpoints)
drs_cutpoints <-quantile(data$DRS_M1[pred_idx], probs = c(0.25, 0.5, 0.75))

# Summary DRS mean median and range in prediction set by pain include overall summary
grouped_summary <- data %>%
  filter(row_number() %in% pred_idx) %>%
  mutate(pain = as.character(pain)) %>%
  group_by(pain) %>%
  summarise(
    mean_DRS   = mean(DRS_M1, na.rm = TRUE),
    median_DRS = median(DRS_M1, na.rm = TRUE),
    min_DRS    = min(DRS_M1, na.rm = TRUE),
    max_DRS    = max(DRS_M1, na.rm = TRUE),
    .groups = "drop"
  ) 

overall_summary <- data %>%
  filter(row_number() %in% pred_idx) %>%
 
  summarise(
    pain       = "Overall",
    mean_DRS   = mean(DRS_M1, na.rm = TRUE),
    median_DRS = median(DRS_M1, na.rm = TRUE),
    min_DRS    = min(DRS_M1, na.rm = TRUE),
    max_DRS    = max(DRS_M1, na.rm = TRUE)
  )

bind_rows(grouped_summary, overall_summary)
# Make prediction set
pred_data<- data[pred_idx, ]

# Counts for Figure 1
data %>% group_by(pain) %>% summarise(count = n())
pred_data %>% group_by(pain) %>% summarise(count = n())
train_df %>% group_by(pain) %>% summarise(count = n())

pred_data %>%
  group_by(pain, DRS_M1_Q) %>%
  summarise(count = n()) %>%
  group_by(pain) %>%
  mutate(percent = count / sum(count) * 100)

pred_data %>%
  group_by(pain, DRS_M1_Q) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(DRS_M1_Q) %>%
  mutate(percent = count / sum(count) * 100)

pred_data %>%
  group_by(DRS_M1_Q) %>%
  summarise(count = n())

# Table 1:  DRS Quartile breakdown 
drs_strata_summary_table <- data %>%
              filter(!is.na(DRS_M1_Q)) %>%
              mutate(pain = factor(pain, levels = c(0, 1), 
                                   labels = c("Oxycodone", "Ibuprofen"))) %>%
              group_by(DRS_M1_Q, pain) %>%
              summarise(
                N = n(),
                events = sum(kEver == 1, na.rm = TRUE),
                med_pTime = median(pTime, na.rm = TRUE),
                q1_pTime = quantile(pTime, 0.25, na.rm = TRUE),
                q3_pTime = quantile(pTime, 0.75, na.rm = TRUE),
                .groups = "drop"
              ) %>%
              mutate(pTime_iqr = paste0(round(med_pTime,1), " (", round(q1_pTime,1), ", ", round(q3_pTime,1), ")")) %>%
              group_by(DRS_M1_Q) %>%
              mutate(pct = round(N / sum(N) * 100, 1)) %>%
              mutate(N_pct = paste0(N, " (", pct, ")")) %>%
              ungroup() %>%
              select(DRS_M1_Q, pain, N_pct, events, pTime_iqr)

# 3. Evaluate Balance within Strata ----
source("./functions/balance-plots.R")

detach(package:CalibrationCurves, unload=TRUE)
detach(package:rms, unload=TRUE)
detach(package:Hmisc, unload=TRUE)
subset_bal_plots <- bal.plot.clean(data = pred_data, weights = "ATTwts",  strata = "DRS_M1_Q",
                                   treatment = "pain", covs = covs, subset = TRUE,
                                   main.title = "Balance of Baseline Covariates") 

# Balancing weights
# remove intercept from covs_sp
covs_sp_no_int <- c(covs_sp, "-1")

basis <- reformulate(covs_sp_no_int) # prepare a formula object                       
X <- scale(model.matrix(as.formula(basis), pred_data)) # prepare a scaled matrix 
trt <- pred_data$pain
# use lambda = 0.05 from 01_data_prep.R

# Identify Effect Modifier
table(pred_data$DRS_M1_Q)
Z <- pred_data$DRS_M1_Q # a factor

# Balance Weights targeting ATT
# Calculate
out.pain <- multilevel_qp(X, trt, Z, lambda = 0.05, 
                          lowlim = 0, uplim = 1,  verbose= TRUE, 
                          exact_global = TRUE, scale_sample_size = FALSE)

# Process 
pred_data$ATTwts_in_DRS_M1_Q <- pmax(out.pain$weights, 0) 
summary(pred_data$ATTwts_in_DRS_M1_Q)
pred_data$ATTwts_in_DRS_M1_Q[pred_data$pain == 1] <- 1
summary(pred_data$ATTwts_in_DRS_M1_Q)
sd(pred_data$ATTwts_in_DRS_M1_Q) 

subset_bal_plots2 <- bal.plot.clean(data = pred_data, weights = "ATTwts_in_DRS_M1_Q",  strata = "DRS_M1_Q",
                                    treatment = "pain", covs = covs, subset = TRUE,
                                    main.title = "Balance of Baseline Covariates") 


# Figure S2 Balance within Quintile
figS2 <- composite.bal.plot(subset_bal_plots2$plots, "Balance plot by DRS Quartile")

# Table 2: Balance Before and After Weighting 
covs_tab1 <- covs
covs_tab1[covs_tab1 == "logPriorLos"] <- "priorLos"
source("./functions/table1.R")
tab.1.ATT <- table.1(pred_data, "ATTwts_in_DRS_M1_Q", covs_tab1) # one equal probability warning is expected
write_clip(tab.1.ATT)


# 4. Fit poisson model and estimate stratum specific effects ----

pred_data <- pred_data %>%
  mutate(pain = factor(pain, levels = c(0, 1), labels = c("Oxycodone", "Ibuprofen")))

# Fit overall poisson model to get main effects 

main_effects_mod <- glm(
  kEver ~ pain + offset(log(pTime1000)),
  family = poisson,
  weights = ATTwts_in_DRS_M1_Q,# could use overall ATT wts here instead
  data = pred_data
)
summary(main_effects_mod)
exp(coef(main_effects_mod)) # IRR for pain main effect

# Overall incidence rate in treatment groups
emm_main <- emmeans(main_effects_mod, ~ pain, type = "response", offset = log(1))
emm_main
emm_main_df <- as.data.frame(emm_main)
ibu_ir_overall <- emm_main_df$rate[emm_main_df$pain == "Ibuprofen"]
oxy_ir_overall <- emm_main_df$rate[emm_main_df$pain == "Oxycodone"]

#Overall IRR (Ibuprofen vs Oxycodone)
irr_main <- contrast(emm_main, method = "revpairwise", infer = TRUE)
irr_main
irr_main_df <- as.data.frame(irr_main)
irr_overall <- irr_main_df$ratio[1]

# overall IRD (Ibuprofen vs Oxycodone)
emm_main_rate <- regrid(emm_main) # for getting IRDs on rate scale
rd_main <- contrast(emm_main_rate, method = "revpairwise", infer = TRUE)
rd_main
rd_main_df <- as.data.frame(rd_main)
rd_overall <- rd_main_df$estimate[1]

# Fit poisson model with pain*DRS_M1_Q interaction to get stratum specific effects and interaction estimates
outcome_mod <- glm(
  kEver ~ pain * DRS_M1_Q + offset(log(pTime1000)),
  family = poisson,
  weights = ATTwts_in_DRS_M1_Q,
  data = pred_data
)
summary(outcome_mod)

# Test significance of interaction between DRS_M1 quartile and treatment
coef_names <- names(coef(outcome_mod))
ix_terms <- grep("pain.*:DRS_M1_Q|DRS_M1_Q.*:pain", 
                 coef_names, value = TRUE)

# Joint Wald test for multiplicative interaction
wald_result_q <- linearHypothesis(
  outcome_mod,
  ix_terms,          
  test = "Chisq")
wald_result_q # 0.5614

# alternatively, use emmeans joint test for multiplicative interaction
joint_tests(emm)

# Make reference grids and contrasts for IRs, IRRs, and IRDs
emm <- emmeans(outcome_mod, ~ pain * DRS_M1_Q, type = "response", offset = log(1))
emm_rate <- regrid(emm) # for getting IRDs on rate scale 
plot(emm) + theme_minimal()
plot(emm_rate) + theme_minimal()

# Table A: Incidence Rate per 1,000 person-days, by treatment x stratum
emm  
ir_table <- as.data.frame(emm) %>%
  rename(IR = rate, CI_low = asymp.LCL, CI_high = asymp.UCL) %>%
  select(DRS_M1_Q, pain, IR, SE, CI_low, CI_high)
ir_table
ir_table <- as.data.frame(emm) 
ibu_ir_q1 <- ir_table$rate[ir_table$pain == "Ibuprofen" & ir_table$DRS_M1_Q == "Q1"]
oxy_ir_q1 <- ir_table$rate[ir_table$pain == "Oxycodone" & ir_table$DRS_M1_Q == "Q1"]
ibu_ir_q2 <- ir_table$rate[ir_table$pain == "Ibuprofen" & ir_table$DRS_M1_Q == "Q2"]
oxy_ir_q2 <- ir_table$rate[ir_table$pain == "Oxycodone" & ir_table$DRS_M1_Q == "Q2"]
ibu_ir_q3 <- ir_table$rate[ir_table$pain == "Ibuprofen" & ir_table$DRS_M1_Q == "Q3"]
oxy_ir_q3 <- ir_table$rate[ir_table$pain == "Oxycodone" & ir_table$DRS_M1_Q == "Q3"]
ibu_ir_q4 <- ir_table$rate[ir_table$pain == "Ibuprofen" & ir_table$DRS_M1_Q == "Q4"]
oxy_ir_q4 <- ir_table$rate[ir_table$pain == "Oxycodone" & ir_table$DRS_M1_Q == "Q4"]

# Table B: Rate Differences within each stratum
rd_by_strata <- contrast(emm_rate, method = "revpairwise", 
                         by = "DRS_M1_Q", infer = TRUE)
rd_table <- as.data.frame(rd_by_strata) %>%
  rename(RD = estimate, CI_low = asymp.LCL, CI_high = asymp.UCL) %>%
  select(DRS_M1_Q, contrast, RD, SE, CI_low, CI_high)
rd_table
rd_table <- as.data.frame(rd_by_strata) 
rd_q1 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q1"]
rd_q2 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q2"]
rd_q3 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q3"]
rd_q4 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q4"]

# Additive interaction test for IRRs
joint_tests(emm_rate)
wald_result_q <- joint_tests(emm_rate)$p.value[3]

# Table C: Incidence Rate Ratios within each stratum
# IRRs (ratio of rates, pain 1 vs 0 within each DRS_M1_Q level)
irr_by_strata <- contrast(emm, method = "revpairwise", 
                          by = "DRS_M1_Q", infer = TRUE)
irr_table <- as.data.frame(irr_by_strata) %>%
  rename(IRR = ratio, CI_low = asymp.LCL, CI_high = asymp.UCL) %>%
  select(DRS_M1_Q, contrast, IRR, SE, CI_low, CI_high)
irr_table
irr_table <- as.data.frame(irr_by_strata) 
irr_q1 <- irr_table$ratio[irr_table$DRS_M1_Q == "Q1"]
irr_q2 <- irr_table$ratio[irr_table$DRS_M1_Q == "Q2"]
irr_q3 <- irr_table$ratio[irr_table$DRS_M1_Q == "Q3"]
irr_q4 <- irr_table$ratio[irr_table$DRS_M1_Q == "Q4"]

# Table D: Difference in Differences (RD in Q2/Q3/Q4 vs Q1)
# Difference in IRDs (difference in differences on rate scale)
did_full <- summary(contrast(emm_rate, interaction = "revpairwise"),  infer = TRUE) 
did_table <- as.data.frame(did_full) %>%
  rename(contrast = pain_revpairwise, DID = estimate, CI_low = asymp.LCL, CI_high = asymp.UCL) %>%
  select(contrast, DRS_M1_Q_revpairwise, DID, SE, CI_low, CI_high) %>%
  filter(grepl("Q1", DRS_M1_Q_revpairwise))
did_table
did_table <- as.data.frame(did_full)
did_q2_vs_q1 <- did_table$estimate[did_table$DRS_M1_Q_revpairwise == "Q2 - Q1"]
did_q3_vs_q1 <- did_table$estimate[did_table$DRS_M1_Q_revpairwise == "Q3 - Q1"]
did_q4_vs_q1 <- did_table$estimate[did_table$DRS_M1_Q_revpairwise == "Q4 - Q1"]


# Table E: Ratio of IRRs (IRR in Q2/Q3/Q4 vs Q1)
# Ratio of IRRs (difference in differences on log scale)
rorirr_full <- contrast(emm, interaction = "revpairwise", infer = TRUE)
rorirr_table <- as.data.frame(rorirr_full) %>%
  rename(contrast = pain_revpairwise, ROR_IRR = ratio, CI_low = asymp.LCL, CI_high = asymp.UCL) %>%
  select(contrast, DRS_M1_Q_revpairwise, ROR_IRR, SE, CI_low, CI_high) %>%
  filter(grepl("Q1", DRS_M1_Q_revpairwise))
rorirr_table
rorirr_table <- as.data.frame(rorirr_full)
rorirr_q2_vs_q1 <- rorirr_table$ratio[rorirr_table$DRS_M1_Q_revpairwise == "Q2 / Q1"]
rorirr_q3_vs_q1 <- rorirr_table$ratio[rorirr_table$DRS_M1_Q_revpairwise == "Q3 / Q1"]
rorirr_q4_vs_q1 <- rorirr_table$ratio[rorirr_table$DRS_M1_Q_revpairwise == "Q4 / Q1"]

# 5. Fit poisson model and estimate interaction with continuous DRS ----
outcome_mod_cont <- glm(
  kEver ~ pain * ns(DRS_M1, knots = quantile(DRS_M1, c(.1,.5,.9))) + offset(log(pTime1000)),  # Spline with Harrell's Percentiles
  family = poisson,
  weights = ATTwts_in_DRS_M1_Q,
  data = pred_data
)
summary(outcome_mod_cont)

ref_grid(outcome_mod_cont)

# Table F: Predicted IR over continuous DRS range 
emm_cont <- emmeans(
  outcome_mod_cont,
  ~ pain * DRS_M1,
  type = "response",
  offset = log(1),
  at = list(DRS_M1 = seq(0.01, 0.2, by = 0.01))
)
emm_cont

emm_cont_plot_data <- as.data.frame(emm_cont)
emm_cont_df<- as.data.frame(emm_cont)
emm_vec <- setNames(
  emm_cont_df$rate,
  paste0(emm_cont_df$pain, "_drs", sprintf("%02g", emm_cont_df$DRS_M1*100))
)

# Table G: Predicted IR Difference over the continuous range 
emm_cont_rate <- regrid(emm_cont)
ird_cont <- contrast(emm_cont_rate, method = "revpairwise", by = "DRS_M1", infer = TRUE)
ird_cont_table <- as.data.frame(ird_cont) %>%
  rename(RD = estimate, CI_low = asymp.LCL, CI_high = asymp.UCL) %>%
  select(DRS_M1, contrast, RD, SE, CI_low, CI_high)
ird_cont_table

ird_cont_plot_data <- as.data.frame(ird_cont_table)
ird_cont_df<- as.data.frame(ird_cont_table)
ird_vec <- setNames(
  ird_cont_df$RD,
  paste0("ird_drs", sprintf("%02g", ird_cont_df$DRS_M1*100))
)

# Table H: predicted IR Ratio over the continuous range
irr_cont <- contrast(emm_cont, method = "revpairwise", by = "DRS_M1", infer = TRUE)
irr_cont_table <- as.data.frame(irr_cont) %>%
  rename(IRR = ratio, CI_low = asymp.LCL, CI_high = asymp.UCL) %>%
  select(DRS_M1, contrast, IRR, SE, CI_low, CI_high)
irr_cont_table$DRS_M1 <- as.numeric(irr_cont_table$DRS_M1)
irr_cont_table

irr_cont_plot_data <- as.data.frame(irr_cont_table)
irr_cont_df<- as.data.frame(irr_cont_table)
irr_vec <- setNames(
  irr_cont_df$IRR,
  paste0("irr_drs", irr_cont_df$DRS_M1)
)

# store all point estimates in a dataframe for easy reference and for bootstrapping
point_estimates <- data.frame(
  ibu_ir_overall = ibu_ir_overall,
  oxy_ir_overall = oxy_ir_overall,
  irr_overall = irr_overall,
  rd_overall = rd_overall,
  
  ibu_ir_q1 = ibu_ir_q1,
  oxy_ir_q1 = oxy_ir_q1,
  ibu_ir_q2 = ibu_ir_q2,
  oxy_ir_q2 = oxy_ir_q2,
  ibu_ir_q3 = ibu_ir_q3,
  oxy_ir_q3 = oxy_ir_q3,
  ibu_ir_q4 = ibu_ir_q4,
  oxy_ir_q4 = oxy_ir_q4,
  
  rd_q1 = rd_q1,
  rd_q2 = rd_q2,
  rd_q3 = rd_q3,
  rd_q4 = rd_q4,
  
  irr_q1 = irr_q1,
  irr_q2 = irr_q2,
  irr_q3 = irr_q3,
  irr_q4 = irr_q4,
  
  did_q2_vs_q1 = did_q2_vs_q1,
  did_q3_vs_q1 = did_q3_vs_q1,
  did_q4_vs_q1 = did_q4_vs_q1,
  
  rorirr_q2_vs_q1 = rorirr_q2_vs_q1,
  rorirr_q3_vs_q1 = rorirr_q3_vs_q1,
  rorirr_q4_vs_q1 = rorirr_q4_vs_q1,
  t(emm_vec),
  t(ird_vec),
  t(irr_vec)
)

# 6. Bootstrapping ----
# define bootstrap function 
# don't need to include balance checks (PS plots and SMD tables, should be fast)
# do need to capture all emmeans point estimates. 

# Define DRS formula once
drs_formula <- as.formula(paste("kEver ~", paste(covs_sp, collapse = " + ")))


SSS_function <- function(data, drs_formula, covs_sp, basis) {
  # 1. Fit DRS model on training set and predict DRS scores in prediction set &  Stratify prediction set into quartiles based on DRS scores
  # 2. Calculate PS within each stratum and calculate ATT weights
  # 3. Fit weighted poisson model with pain*DRS_M1_Q interaction
  # 4. Use emmeans to extract IRs, IRRs, IRDs, and ROR_IRRs
 
  # 1. Fit DRS Model, Estimate DRS, and Stratify
 
  ctrl_idx <- which(data$pain == 0) # list of control patient indices
  train_idx <- sample(ctrl_idx, floor(length(ctrl_idx) / 2)) # randomly select 1/2 of control indices
  pred_idx  <- setdiff(seq_len(nrow(data)), train_idx) # everyone else is prediction set
  train_df <- data[train_idx, , drop = FALSE] # make dataset of only training patients
  
  pred_ctrl_idx <- pred_idx[data$pain[pred_idx] == 0] # Identify which prediction patients are controls (for reference/validation)
  
  mod1 <- glm(drs_formula, data = train_df, family = binomial())
  data$DRS_M1 <- NA_real_
  data$DRS_M1[pred_idx] <- predict(mod1, newdata = data[pred_idx, ], type = "response") # Predict DRS scores for all prediction patients (both pain==0 and pain==1)
  data$DRS_M1_Q <- NA_character_
  # stratify DRS scores into quartiles based on cutpoints from SSS
  data$DRS_M1_Q[pred_idx] <- as.character(cut(data$DRS_M1[pred_idx],breaks = c(-Inf, drs_cutpoints, Inf), labels = paste0("Q", 1:4)))
  data$DRS_M1_Q <- factor(data$DRS_M1_Q, levels = paste0("Q", 1:4)) # Convert quartiles to ordered factor
  
  # Make prediction set
  pred_data<- data[pred_idx, ]
  
  # 2. Calculate weights within each stratum
  #: use balancing weights
  X <- scale(model.matrix(as.formula(basis), pred_data)) # prepare a scaled matrix 
  trt <- pred_data$pain
  # use lambda = 0.05 from 01_data_prep.R
  
  # Identify Effect Modifier
  Z <- pred_data$DRS_M1_Q # a factor
  
  # Balance Weights targeting ATT
  # Calculate
  out.pain <- multilevel_qp(X, trt, Z, lambda = 0.05, 
                            lowlim = 0, uplim = 1,  verbose= TRUE, 
                            exact_global = TRUE, scale_sample_size = FALSE)
  
  # Process 
  pred_data$ATTwts_in_DRS_M1_Q <- pmax(out.pain$weights, 0) 
  summary(pred_data$ATTwts_in_DRS_M1_Q)
  pred_data$ATTwts_in_DRS_M1_Q[pred_data$pain == 1] <- 1
  summary(pred_data$ATTwts_in_DRS_M1_Q)
  sd(pred_data$ATTwts_in_DRS_M1_Q) 
  
  # 3. Fit poisson model and estimate stratum specific effects
  
  pred_data <- pred_data %>%
    mutate(pain = factor(pain, levels = c(0, 1), labels = c("Oxycodone", "Ibuprofen")))
  
  # Fit overall poisson model to get main effects 
  
  main_effects_mod <- glm(
    kEver ~ pain + offset(log(pTime1000)),
    family = poisson,
    weights = ATTwts_in_DRS_M1_Q,# could use overall ATT wts here instead
    data = pred_data
  )
  
  # Overall incidence rate in treatment groups
  emm_main <- emmeans(main_effects_mod, ~ pain, type = "response", offset = log(1))
  emm_main_df <- as.data.frame(emm_main)
  ibu_ir_overall <- emm_main_df$rate[emm_main_df$pain == "Ibuprofen"]
  oxy_ir_overall <- emm_main_df$rate[emm_main_df$pain == "Oxycodone"]
  
  #Overall IRR (Ibuprofen vs Oxycodone)
  irr_main <- contrast(emm_main, method = "revpairwise", infer = TRUE)
  irr_main_df <- as.data.frame(irr_main)
  irr_overall <- irr_main_df$ratio[1]
  
  # overall IRD (Ibuprofen vs Oxycodone)
  emm_main_rate <- regrid(emm_main) # for getting IRDs on rate scale
  rd_main <- contrast(emm_main_rate, method = "revpairwise", infer = TRUE)
  rd_main_df <- as.data.frame(rd_main)
  rd_overall <- rd_main_df$estimate[1]

  # Stratum specific effects
  # Fit poisson model with pain*DRS_M1_Q interaction to get stratum specific effects and interaction estimates
  outcome_mod <- glm(
    kEver ~ pain * DRS_M1_Q + offset(log(pTime1000)),
    family = poisson,
    weights = ATTwts_in_DRS_M1_Q,
    data = pred_data
  )
  
  # Make reference grids and contrasts for IRs, IRRs, and IRDs
  emm <- emmeans(outcome_mod, ~ pain * DRS_M1_Q, type = "response", offset = log(1))
  emm_rate <- regrid(emm) # for getting IRDs on rate scale 
  
  # Incidence Rate per 1,000 person-days, by treatment x stratum
  ir_table <- as.data.frame(emm) 
  ibu_ir_q1 <- ir_table$rate[ir_table$pain == "Ibuprofen" & ir_table$DRS_M1_Q == "Q1"]
  oxy_ir_q1 <- ir_table$rate[ir_table$pain == "Oxycodone" & ir_table$DRS_M1_Q == "Q1"]
  ibu_ir_q2 <- ir_table$rate[ir_table$pain == "Ibuprofen" & ir_table$DRS_M1_Q == "Q2"]
  oxy_ir_q2 <- ir_table$rate[ir_table$pain == "Oxycodone" & ir_table$DRS_M1_Q == "Q2"]
  ibu_ir_q3 <- ir_table$rate[ir_table$pain == "Ibuprofen" & ir_table$DRS_M1_Q == "Q3"]
  oxy_ir_q3 <- ir_table$rate[ir_table$pain == "Oxycodone" & ir_table$DRS_M1_Q == "Q3"]
  ibu_ir_q4 <- ir_table$rate[ir_table$pain == "Ibuprofen" & ir_table$DRS_M1_Q == "Q4"]
  oxy_ir_q4 <- ir_table$rate[ir_table$pain == "Oxycodone" & ir_table$DRS_M1_Q == "Q4"]
  
  # Rate Differences within each stratum
  rd_by_strata <- contrast(emm_rate, method = "revpairwise", by = "DRS_M1_Q")
  rd_table <- as.data.frame(rd_by_strata) 
  rd_q1 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q1"]
  rd_q2 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q2"]
  rd_q3 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q3"]
  rd_q4 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q4"]
  
  # Incidence Rate Ratios within each stratum
  irr_by_strata <- contrast(emm, method = "revpairwise", by = "DRS_M1_Q")
  irr_table <- as.data.frame(irr_by_strata) 
  irr_q1 <- irr_table$ratio[irr_table$DRS_M1_Q == "Q1"]
  irr_q2 <- irr_table$ratio[irr_table$DRS_M1_Q == "Q2"]
  irr_q3 <- irr_table$ratio[irr_table$DRS_M1_Q == "Q3"]
  irr_q4 <- irr_table$ratio[irr_table$DRS_M1_Q == "Q4"]
  
  # Difference in Differences (RD in Q2/Q3/Q4 vs Q1)
  did_full <- summary(contrast(emm_rate, interaction = "revpairwise")) 
  did_table <- as.data.frame(did_full)
  did_q2_vs_q1 <- did_table$estimate[did_table$DRS_M1_Q_revpairwise == "Q2 - Q1"]
  did_q3_vs_q1 <- did_table$estimate[did_table$DRS_M1_Q_revpairwise == "Q3 - Q1"]
  did_q4_vs_q1 <- did_table$estimate[did_table$DRS_M1_Q_revpairwise == "Q4 - Q1"]
  
  # Ratio of IRRs (IRR in Q2/Q3/Q4 vs Q1)
  rorirr_full <- contrast(emm, interaction = "revpairwise")
  rorirr_table <- as.data.frame(rorirr_full)
  rorirr_q2_vs_q1 <- rorirr_table$ratio[rorirr_table$DRS_M1_Q_revpairwise == "Q2 / Q1"]
  rorirr_q3_vs_q1 <- rorirr_table$ratio[rorirr_table$DRS_M1_Q_revpairwise == "Q3 / Q1"]
  rorirr_q4_vs_q1 <- rorirr_table$ratio[rorirr_table$DRS_M1_Q_revpairwise == "Q4 / Q1"]

  # Fit poisson model and estimate interaction with continuous DRS
  
  # Make a spline variable for DRS_M1
  outcome_mod_cont <- glm(
    #kEver ~ pain * DRS_M1 + offset(log(pTime1000)), # No spline
    kEver ~ pain * ns(DRS_M1, knots = quantile(DRS_M1, c(.1,.5,.9))) + offset(log(pTime1000)),  # Spline with Harrell's Percentiles
    #kEver ~ pain * ns(DRS_M1, df = 4) + offset(log(pTime1000)), # Spline on DRS
    family = poisson,
    weights = ATTwts_in_DRS_M1_Q,
    data = pred_data
  )
  ref_grid(outcome_mod_cont)
  
  # Predicted IR over continuous DRS range 
  emm_cont <- emmeans(
    outcome_mod_cont,
    ~ pain * DRS_M1,
    type = "response",
    offset = log(1),
    at = list(DRS_M1 = seq(0.01, 0.2, by = 0.01))
  )
  
  emm_cont_df<- as.data.frame(emm_cont)
  emm_vec <- setNames(
    emm_cont_df$rate,
    paste0(emm_cont_df$pain, "_drs", sprintf("%02g", emm_cont_df$DRS_M1*100)))
  
  # Predicted IRD over continuous DRS range
  emm_cont_rate <- regrid(emm_cont)
  ird_cont <- contrast(emm_cont_rate, method = "revpairwise", by = "DRS_M1")
  ird_cont_df <- as.data.frame(ird_cont)
  ird_vec <- setNames(
    ird_cont_df$estimate,
    paste0("ird_drs", sprintf("%02g", ird_cont_df$DRS_M1 * 100)))
  
  # Predicted IRR over continuous DRS range
  irr_cont <- contrast(emm_cont, method = "revpairwise", by = "DRS_M1")
  irr_cont_df <- as.data.frame(irr_cont)
  irr_cont_df$DRS_M1 <- as.numeric(irr_cont_df$DRS_M1)
  irr_vec <- setNames(
    irr_cont_df$ratio,
    paste0("irr_drs", irr_cont_df$DRS_M1)
  )
  
  # build row of results
  results_row <- data.frame(
    # main effects
    ibu_ir_overall = ibu_ir_overall,
    oxy_ir_overall = oxy_ir_overall,
    irr_overall = irr_overall,
    rd_overall = rd_overall,
    
    # stratum specific effects
    ibu_ir_q1 = ibu_ir_q1,
    oxy_ir_q1 = oxy_ir_q1,
    ibu_ir_q2 = ibu_ir_q2,
    oxy_ir_q2 = oxy_ir_q2,
    ibu_ir_q3 = ibu_ir_q3,
    oxy_ir_q3 = oxy_ir_q3,
    ibu_ir_q4 = ibu_ir_q4,
    oxy_ir_q4 = oxy_ir_q4,
    rd_q1 = rd_q1,
    rd_q2 = rd_q2,
    rd_q3 = rd_q3,
    rd_q4 = rd_q4,
    irr_q1 = irr_q1,
    irr_q2 = irr_q2,
    irr_q3 = irr_q3,
    irr_q4 = irr_q4,
    did_q2_vs_q1 = did_q2_vs_q1,
    did_q3_vs_q1 = did_q3_vs_q1,
    did_q4_vs_q1 = did_q4_vs_q1,
    rorirr_q2_vs_q1 = rorirr_q2_vs_q1,
    rorirr_q3_vs_q1 = rorirr_q3_vs_q1,
    rorirr_q4_vs_q1 = rorirr_q4_vs_q1,
    
    # continous DRS effects
    t(emm_vec),
    t(ird_vec),
    t(irr_vec)    
  )
  return(results_row)
}

# test one run of SSS function
set.seed(123)
system.time(test <- SSS_function(data, drs_formula, covs_sp, basis))

# apply bootstrap function 
boot_parallel <- function(data, n_boot, drs_formula, covs_sp, basis) {
  
  registerDoParallel(parallel::detectCores() - 1)
  set.seed(123) 
  results <- foreach(i = 1:n_boot,
                     .combine = rbind,
                     .packages = c("dplyr", "emmeans")) %dorng% {
                       
                       # bootstrap sample
                       boot_ids <- sample(seq_len(nrow(data)), replace = TRUE)
                       boot_data <- data[boot_ids, ]
                       
                       # run analysis
                       SSS_function(boot_data, drs_formula, covs_sp, basis)
                     }
  results
}

 #system.time(boot_results <- boot_parallel(data, n_boot = 500, drs_formula, covs_sp, basis))
 # user   system  elapsed 
 # 7649.663  633.025 1082.034 = 18 minutes


# store bootstrap results 
# single-split sample with 500 bootstraps, using balacing weights 
#saveRDS(boot_results, file = "/Users/haedi/Library/CloudStorage/Box-Box/Data/Ibuprofen-AKI-DRS-HTE/SSS_nb_500_balwts.rds")

# load bootstrap results (if needed)
boot_results <- readRDS("/Users/haedi/Library/CloudStorage/Box-Box/Data/Ibuprofen-AKI-DRS-HTE/SSS_nb_500_balwts.rds")

# Calculate bootstrap confidence intervals for main effects and stratum specific effects

# Wald 95% CI
boot_se <- apply(boot_results, 2, sd, na.rm = TRUE)

# Get point estimates aligned to boot_results columns
pe <- as.numeric(point_estimates[1, colnames(boot_results)])

boot_ci_wald <- data.frame(
  ci_lower = pe - 1.96 * boot_se,
  ci_upper = pe + 1.96 * boot_se
)
boot_ci_wald <- t(boot_ci_wald)

pe_ci <- data.frame(
  estimate = pe,
  ci_lower = as.numeric(boot_ci_wald["ci_lower", ]),
  ci_upper = as.numeric(boot_ci_wald["ci_upper", ])
)
rownames(pe_ci) <- colnames(boot_ci_wald)
pe_ci

# 7. Figures ----
library(patchwork)

# 7a. Strata Plot (for presentations) ----
pe_ci2 <- pe_ci %>%
  rownames_to_column(var = "term")
rd_data <- pe_ci2 %>%
  filter(grepl("^rd_", term))

rd_data <- rd_data %>%
  mutate(
    strata = case_when(
      term == "rd_overall" ~ "Overall",
      term == "rd_q1" ~ "Quartile 1",
      term == "rd_q2" ~ "Quartile 2",
      term == "rd_q3" ~ "Quartile 3",
      term == "rd_q4" ~ "Quartile 4"),
    strata_numeric = case_when(
      term == "rd_overall" ~ 1,
      term == "rd_q1" ~ 2,
      term == "rd_q2" ~ 3,
      term == "rd_q3" ~ 4,
      term == "rd_q4" ~ 5),
    `Rate Difference` = estimate,
    LB = ci_lower,
    UB = ci_upper)
x_labels <- c("Overall", "Q1", "Q2", "Q3", "Q4")

pe_ci2 <- pe_ci %>%
  rownames_to_column(var = "term")
irr_data <- pe_ci2 %>%
  filter(grepl("^irr_", term))

irr_data <- irr_data %>%
  mutate(
    strata = case_when(
      term == "irr_overall" ~ "Overall",
      term == "irr_q1" ~ "Quartile 1",
      term == "irr_q2" ~ "Quartile 2",
      term == "irr_q3" ~ "Quartile 3",
      term == "irr_q4" ~ "Quartile 4"),
    strata_numeric = case_when(
      term == "irr_overall" ~ 1,
      term == "irr_q1" ~ 2,
      term == "irr_q2" ~ 3,
      term == "irr_q3" ~ 4,
      term == "irr_q4" ~ 5),
    `Rate Ratio` = estimate,
    LB = ci_lower,
    UB = ci_upper) %>%
  filter(!is.na(`strata`))

x_labels <- c("Overall", "Q1", "Q2", "Q3", "Q4")

# Palette & Theme 
col_ibu <- "#D55E00"   # vermillion – Ibuprofen
col_oxy <- "#0072B2"   # blue       – Oxycodone

my_theme <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      axis.title        = element_text(size = base_size),
      axis.text         = element_text(size = base_size - 1, color = "black"),
      axis.line         = element_line(color = "black", linewidth = 0.4),
      axis.ticks        = element_line(color = "black", linewidth = 0.4),
      legend.position   = "bottom",
      legend.title      = element_text(size = base_size - 1),
      legend.text       = element_text(size = base_size - 1),
      legend.key.size   = unit(0.4, "cm"),
      legend.background = element_blank(),
      plot.tag          = element_text(size = base_size + 1, face = "bold"),
      panel.grid.major  = element_line(color = "grey92", linewidth = 0.3),
      panel.grid.minor  = element_blank()
    )
}

#  7b. Fig 2: DRS distribution in analytic dataset ----
## Panel A: Histogram of DRS by treatment group
fig2a_data <- data[pred_idx, ] %>%
  mutate(Treatment = factor(pain,levels = c(0, 1),labels = c("Oxycodone-Exposed", "Ibuprofen-Exposed")))
y_max <- 12445

# Fig 2a
main_plot <- ggplot(fig2a_data, aes(x = DRS_M1, y = after_stat(count / sum(count) * 100),
                                    fill = Treatment, color = Treatment)) +
  geom_histogram(alpha = 0.4, position = "identity", bins = 50, linewidth = 0.2) +
  geom_vline(xintercept = drs_cutpoints, linetype = "dashed",
             color = "gray40", linewidth = 0.5) +
  scale_fill_manual(values  = c("Oxycodone-Exposed" = col_oxy,
                                "Ibuprofen-Exposed" = col_ibu)) +
  scale_color_manual(values = c("Oxycodone-Exposed" = col_oxy,
                                "Ibuprofen-Exposed" = col_ibu)) +
  scale_x_continuous(name   = "Disease Risk Score",
                     expand = expansion(mult = c(0, 0.02)),
                     labels = number_format(accuracy = 0.01)) +
  scale_y_continuous(name   = "Analytic Dataset",
                     expand = expansion(mult = c(0, 0)),
                     labels = label_percent(scale = 1, accuracy = 1)) +
  guides(fill  = guide_legend(title = NULL),
         color = guide_legend(title = NULL)) +
  coord_cartesian(ylim = c(0, 40)) +
  my_theme() +
  theme(
    legend.position   = c(0.70, 0.10),   # float bottom-right
    legend.background = element_rect(fill = "white", color = "black")) 

# Fig2a inset/zoom in
x_zoom_lo <- 0
x_zoom_hi <- 0.13
y_zoom_hi  <- 3000
q_bounds    <- c(min(fig2a_data$DRS_M1,
                     na.rm = TRUE), drs_cutpoints, x_zoom_hi)
q_midpoints <- (q_bounds[-1] + q_bounds[-length(q_bounds)]) / 2
q_labels    <- paste0("Q", seq_along(q_midpoints))

inset_plot <- ggplot(fig2a_data, aes(x = DRS_M1, y = after_stat(count / sum(count) * 100),
                                     fill = Treatment, color = Treatment)) +
  geom_histogram(alpha = 0.4, position = "identity", bins = 50, linewidth = 0.2) +
  geom_vline(xintercept = drs_cutpoints, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  annotate("text",
           x     = q_midpoints,
           y     =  c(rep(0.4,4)),
           label = q_labels,
           size  = 3.4, color = "gray30") +
  scale_fill_manual(values = c("Oxycodone-Exposed" = col_oxy,
                               "Ibuprofen-Exposed" = col_ibu)) +
  scale_color_manual(values = c("Oxycodone-Exposed" = col_oxy,
                                "Ibuprofen-Exposed" = col_ibu)) +
  scale_x_continuous(name = NULL, labels = number_format(accuracy = 0.001)) +
  scale_y_continuous(name = NULL, expand = expansion(mult = c(0, 0)), 
                     labels = label_percent(scale = 1, accuracy = 1)) +
  coord_cartesian(xlim = c(x_zoom_lo, x_zoom_hi), ylim = c(0, 8)) +
  my_theme() +
  theme(legend.position = "none",
        axis.text       = element_text(size = 9),
        plot.background = element_rect(color = "black", linewidth = 0.8)
  )  # border box

# combine 2a with inset
fig2a <- main_plot +
  inset_element(inset_plot,
                left   = 0.35,   # position as fraction of main plot area
                bottom = 0.30,
                right  = 0.95,
                top    = 0.95)
fig2a 

# Fig2b: Observed AKI risk by DRS percentile — in oxycodone only
plot_data_ctrl <- data[pred_ctrl_idx, ] %>%
  select(kEver, "DRS_M1")

plot_data_ctrl$percentile <- round(ecdf(plot_data_ctrl$DRS_M1)(plot_data_ctrl$DRS_M1) * 100)

plot_data2_ctrl <- plot_data_ctrl %>%
  group_by(percentile) %>%
  summarise(aki_risk = mean(kEver) * 100, .groups = "drop")

avg_risk_ctrl <- mean(data$kEver[pred_ctrl_idx]) * 100

fig2b <- ggplot(plot_data2_ctrl, aes(x = percentile, y = aki_risk)) +
  geom_point(shape = 16, size = 1.2, alpha = 0.5, color = col_oxy) +
  geom_smooth(method  = "loess", se = FALSE,
              color   = col_oxy, linewidth = 0.9, linetype = "solid") +
  geom_hline(yintercept = avg_risk_ctrl,
             linetype = "solid", color = "gray40", linewidth = 0.5) +
  annotate("text",
           x = 3, y = avg_risk_ctrl + 1.2,
           label = paste0("Average AKI : ", round(avg_risk_ctrl, 1), "%"),
           hjust = 0, size = 3.5, color = "gray30") +
  scale_x_continuous(name   = "Percentile of Disease Risk Score",
                     limits = c(0, 100),
                     breaks = seq(0, 100, 20),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous(name   = "Observed AKI Incidence",
                     limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.08)),
                     labels = label_percent(scale = 1, accuracy = 1)) + 
  my_theme()

# Combine 2a and 2b
fig2 <- (fig2a | fig2b) +
  plot_annotation(
    tag_levels  = list(c("A)"," " ,"B)")),  # force no label on inset
    tag_suffix  = ""
  ) &
  theme(plot.tag = element_text(size = 11, face = "bold"))
fig2

# 7c. Fig 3: Forest plot — IRD by DRS quartile ----
# Helper: pull point estimate + CI vector from pe_ci by rowname
get_est <- function(nm) {
  row <- pe_ci[rownames(pe_ci) == nm, ]
  if (nrow(row) == 0) stop(paste("Not found in pe_ci:", nm))
  as.numeric(row[1, ])}

fp_data <- tibble(
  label      = c("Overall", "Q1", "Q2", "Q3", "Q4"),
  row_y      = 5:1,
  is_overall = c(TRUE, FALSE, FALSE, FALSE, FALSE),
  
  ibu_ir  = c(get_est("ibu_ir_overall")[1], get_est("ibu_ir_q1")[1],
              get_est("ibu_ir_q2")[1],       get_est("ibu_ir_q3")[1],
              get_est("ibu_ir_q4")[1]),
  ibu_lo  = c(get_est("ibu_ir_overall")[2], get_est("ibu_ir_q1")[2],
              get_est("ibu_ir_q2")[2],       get_est("ibu_ir_q3")[2],
              get_est("ibu_ir_q4")[2]),
  ibu_hi  = c(get_est("ibu_ir_overall")[3], get_est("ibu_ir_q1")[3],
              get_est("ibu_ir_q2")[3],       get_est("ibu_ir_q3")[3],
              get_est("ibu_ir_q4")[3]),
  
  oxy_ir  = c(get_est("oxy_ir_overall")[1], get_est("oxy_ir_q1")[1],
              get_est("oxy_ir_q2")[1],       get_est("oxy_ir_q3")[1],
              get_est("oxy_ir_q4")[1]),
  oxy_lo  = c(get_est("oxy_ir_overall")[2], get_est("oxy_ir_q1")[2],
              get_est("oxy_ir_q2")[2],       get_est("oxy_ir_q3")[2],
              get_est("oxy_ir_q4")[2]),
  oxy_hi  = c(get_est("oxy_ir_overall")[3], get_est("oxy_ir_q1")[3],
              get_est("oxy_ir_q2")[3],       get_est("oxy_ir_q3")[3],
              get_est("oxy_ir_q4")[3]),
  
  ird     = c(get_est("rd_overall")[1], get_est("rd_q1")[1],
              get_est("rd_q2")[1],       get_est("rd_q3")[1],
              get_est("rd_q4")[1]),
  ird_lo  = c(get_est("rd_overall")[2], get_est("rd_q1")[2],
              get_est("rd_q2")[2],       get_est("rd_q3")[2],
              get_est("rd_q4")[2]),
  ird_hi  = c(get_est("rd_overall")[3], get_est("rd_q1")[3],
              get_est("rd_q2")[3],       get_est("rd_q3")[3],
              get_est("rd_q4")[3])
) %>%
  mutate(
    ibu_fmt = sprintf("%.1f\n(%.1f, %.1f)", ibu_ir, ibu_lo, ibu_hi),
    oxy_fmt = sprintf("%.1f\n(%.1f, %.1f)", oxy_ir, oxy_lo, oxy_hi),
    ird_fmt = sprintf("%.1f\n(%.1f, %.1f)", ird,    ird_lo, ird_hi),
    nnh_fmt = case_when(ird < 0 ~ "-\n",
                        TRUE ~ sprintf("%.0f\n", 1/(ird/1000*3)) # calculate NNH per 3 day course of treatment
  ))

y_range  <- c(0.3, max(fp_data$row_y) + 1.8)
header_y <- max(fp_data$row_y) + 1.2
shade_y  <- fp_data$row_y[fp_data$is_overall]

# Left panel: Stratum labels + IR columns
p_left <- ggplot(fp_data, aes(y = row_y)) +
  annotate("segment",
           x = 0.71, xend = 2.7,
           y = header_y - 0.4, yend = header_y - 0.4,
           linewidth = 0.4)+
  # Column headers
  annotate("text", x = 1, y = header_y,
           label = "Quartile\n",          hjust = 0.5, size = 3.5,   fontface = "bold") +
  annotate("text", x = 1.6, y = header_y,
           label = "Ibuprofen\n IR (95% CI)*", hjust = 0.5, size = 3.5, fontface = "bold") +
  annotate("text", x = 2.35, y = header_y,
           label = "Oxycodone\n IR (95% CI)", hjust = 0.5, size = 3.5, fontface = "bold") +
  # Row values
  geom_text(aes(x = 1, label = label),
            hjust = 0.5, size = 3.6, lineheight = 0.9, fontface = "bold") +
  geom_text(aes(x = 1.6, label = ibu_fmt),
            hjust = 0.5, size = 3.4, lineheight = 0.85) +
  geom_text(aes(x = 2.35, label = oxy_fmt),
            hjust = 0.5, size = 3.4, lineheight = 0.85) +
  scale_x_continuous(limits = c(0.7, 2.7), expand = c(0, 0)) +
  scale_y_continuous(limits = y_range, expand = c(0, 0)) +
  theme_void()
p_left
# Middle panel: forest plot
x_lo <- min(fp_data$ird_lo) * 1.0
  x_hi <- max(fp_data$ird_hi) * 1.0

p_forest <- ggplot(fp_data, aes(y = row_y)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "black", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = ird_lo, xmax = ird_hi),
                 height = 0.25, linewidth = 0.6, color = "black") +
  geom_point(aes(x = ird,
                 size  = 4,
                 shape = 18),
             color = "black") +
  scale_size_identity() +
  scale_shape_identity() +
  annotate("text",
           x = -0.3, y = header_y,
           label = "← Favors  \nIbuprofen  ",
           hjust = 1, size = 3.4, fontface = "italic", lineheight = 0.9) +
  annotate("text",
           x = 0.3, y = header_y,
           label = "  Favors\n  Oxycodone →",
           hjust = 0, size = 3.4, fontface = "italic", lineheight = 0.9) +
  scale_x_continuous(
    name   = "Incidence Rate Difference (per 1,000 Person-Days)",
    limits = c(-5, 20),
    breaks = pretty_breaks(n = 5)) +
  scale_y_continuous(limits = y_range, expand = c(0, 0)) +
  my_theme() +
  theme(
    axis.text.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.title.y       = element_blank(),
    axis.line.y        = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.x        = element_text(size = 10),
    axis.title.x       = element_text(size = 10))
p_forest
# Right panel: IRD estimate column
p_right <- ggplot(fp_data, aes(y = row_y)) +
  annotate("segment",
           x = 0.45, xend = 2.45,
           y = header_y - 0.4, yend = header_y - 0.4,
           linewidth = 0.4)+
  annotate("text", x = 1, y = header_y,
           label = "IRD\n(95% CI)", hjust = 0.5, size = 3.5, fontface = "bold") +
  annotate("text", x = 2, y = header_y,
           label = "NNH", hjust = 0.5, size = 3.5, fontface = "bold") +
  geom_text(aes(x = 1, label = ird_fmt),
            hjust = 0.5, size = 3.4, lineheight = 0.85) +
  geom_text(aes(x = 2, label = nnh_fmt),
            hjust = 0.5, size = 3.4, lineheight = 0.85) +
  scale_x_continuous(limits = c(0.4, 2.5), expand = c(0, 0)) +
  scale_y_continuous(limits = y_range,expand = c(0, 0)) +
  theme_void()
p_right

fig3 <- (p_left | p_forest | p_right ) +
  plot_layout(widths = c(1.3, 2.0, 0.6)) & 
  theme(plot.margin = margin(0, 0, 4, 0))
fig3
ggsave("./results/Figure3_SSS_IRD_ForestPlot.png", plot = fig3, width = 7, height = 3.5, units = "in", dpi = 350)

# IRR forest plot: 
# 7e. Fig S4: Forest plot — IRR by DRS quartile ----
fp_data_irr <- tibble(
  label      = c("Overall", "Q1\n(Lowest Risk)", "Q2", "Q3", "Q4\n(Highest Risk)"),
  row_y      = 5:1,
  is_overall = c(TRUE, FALSE, FALSE, FALSE, FALSE),
  
  ibu_ir  = c(get_est("ibu_ir_overall")[1], get_est("ibu_ir_q1")[1],
              get_est("ibu_ir_q2")[1],       get_est("ibu_ir_q3")[1],
              get_est("ibu_ir_q4")[1]),
  ibu_lo  = c(get_est("ibu_ir_overall")[2], get_est("ibu_ir_q1")[2],
              get_est("ibu_ir_q2")[2],       get_est("ibu_ir_q3")[2],
              get_est("ibu_ir_q4")[2]),
  ibu_hi  = c(get_est("ibu_ir_overall")[3], get_est("ibu_ir_q1")[3],
              get_est("ibu_ir_q2")[3],       get_est("ibu_ir_q3")[3],
              get_est("ibu_ir_q4")[3]),
  
  oxy_ir  = c(get_est("oxy_ir_overall")[1], get_est("oxy_ir_q1")[1],
              get_est("oxy_ir_q2")[1],       get_est("oxy_ir_q3")[1],
              get_est("oxy_ir_q4")[1]),
  oxy_lo  = c(get_est("oxy_ir_overall")[2], get_est("oxy_ir_q1")[2],
              get_est("oxy_ir_q2")[2],       get_est("oxy_ir_q3")[2],
              get_est("oxy_ir_q4")[2]),
  oxy_hi  = c(get_est("oxy_ir_overall")[3], get_est("oxy_ir_q1")[3],
              get_est("oxy_ir_q2")[3],       get_est("oxy_ir_q3")[3],
              get_est("oxy_ir_q4")[3]),
  
  irr     = c(get_est("irr_overall")[1], get_est("irr_q1")[1],
              get_est("irr_q2")[1],       get_est("irr_q3")[1],
              get_est("irr_q4")[1]),
  irr_lo  = c(get_est("irr_overall")[2], get_est("irr_q1")[2],
              get_est("irr_q2")[2],       get_est("irr_q3")[2],
              get_est("irr_q4")[2]),
  irr_hi  = c(get_est("irr_overall")[3], get_est("irr_q1")[3],
              get_est("irr_q2")[3],       get_est("irr_q3")[3],
              get_est("irr_q4")[3])
) %>%
  mutate(
    ibu_fmt = sprintf("%.1f\n(%.1f, %.1f)", ibu_ir, ibu_lo, ibu_hi),
    oxy_fmt = sprintf("%.1f\n(%.1f, %.1f)", oxy_ir, oxy_lo, oxy_hi),
    irr_fmt = sprintf("%.1f\n(%.1f, %.1f)", irr,    irr_lo, irr_hi)
  )

y_range  <- c(0.3, max(fp_data_irr$row_y) + 1.8)
header_y <- max(fp_data_irr$row_y) + 1.2
shade_y  <- fp_data_irr$row_y[fp_data_irr$is_overall]

# Left panel: Stratum labels + IR columns
p_left_irr <- ggplot(fp_data_irr, aes(y = row_y)) +
  annotate("segment",
           x = 0.6, xend = 3.5,
           y = header_y - 0.4, yend = header_y - 0.4,
           linewidth = 0.4)+
  # Column headers
  annotate("text", x = 1, y = header_y,
           label = "Quartile\n",          hjust = 0.5, size = 3.8,   fontface = "bold") +
  annotate("text", x = 2, y = header_y,
           label = "Ibuprofen IR*\n(95% CI)", hjust = 0.5, size = 3.8, fontface = "bold") +
  annotate("text", x = 3, y = header_y,
           label = "Oxycodone IR\n(95% CI)", hjust = 0.5, size = 3.8, fontface = "bold") +
  # Row values
  geom_text(aes(x = 1, label = label),
            hjust = 0.5, size = 3.8, lineheight = 0.9, fontface = "bold") +
  geom_text(aes(x = 2, label = ibu_fmt),
            hjust = 0.5, size = 3.5, lineheight = 0.85) +
  geom_text(aes(x = 3, label = oxy_fmt),
            hjust = 0.5, size = 3.5, lineheight = 0.85) +
  scale_x_continuous(limits = c(0.4, 3.6)) +
  scale_y_continuous(limits = y_range) +
  theme_void()

# Middle panel: forest plot
x_lo <- min(fp_data_irr$irr_lo) * 1/1.3
x_hi <- max(fp_data_irr$irr_hi) * 1.3

p_forest_irr <- ggplot(fp_data_irr, aes(y = row_y)) +
  geom_vline(xintercept = 1, linetype = "dashed",
             color = "black", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = irr_lo, xmax = irr_hi),
                 height = 0.25, linewidth = 0.6, color = "black") +
  geom_point(aes(x = irr,
                 size  = 4,
                 shape = 18),
             color = "black") +
  scale_size_identity() +
  scale_shape_identity() +
  annotate("text",
           x = 0.9, y = header_y,
           label = "← Favors  \nIbuprofen  ",
           hjust = 1, size = 3.5, fontface = "italic", lineheight = 0.9) +
  annotate("text",
           x = 1.1, y = header_y,
           label = "  Favors\n  Oxycodone →",
           hjust = 0, size = 3.5, fontface = "italic", lineheight = 0.9) +
  scale_x_continuous(
    name   = "Incidence Rate Ratio (per 1,000 Person-Days)",
    limits = c(x_lo, x_hi),
    breaks = pretty_breaks(n = 5)) +
  scale_y_continuous(limits = y_range) +
  my_theme() +
  theme(
    axis.text.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.title.y       = element_blank(),
    axis.line.y        = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.x        = element_text(size = 11),
    axis.title.x       = element_text(size = 11))

# Right panel: IRR estimate column
p_right_irr <- ggplot(fp_data_irr, aes(y = row_y)) +
  annotate("segment",
           x = 0.55, xend = 1.45,
           y = header_y - 0.4, yend = header_y - 0.4,
           linewidth = 0.4)+
  annotate("text", x = 1, y = header_y,
           label = "IRR\n(95% CI)", hjust = 0.5, size = 3.8, fontface = "bold") +
  geom_text(aes(x = 1, label = irr_fmt),
            hjust = 0.5, size = 3.5, lineheight = 0.85) +
  scale_x_continuous(limits = c(0.5, 1.5)) +
  scale_y_continuous(limits = y_range) +
  theme_void()

fig_irr_fp <- (p_left_irr | p_forest_irr | p_right_irr) +
  plot_layout(widths = c(2.0, 2.5, 0.6)) & 
  theme(plot.margin = margin(4, 0, 4, 0))
fig_irr_fp
ggsave("./results/Figure3_SSS_IRR_ForestPlot.png", plot = fig_irr_fp, width = 10, height = 4.5, units = "in", dpi = 350)

# 7f. Fig 4: IRD by continuous DRS ----
# Trim data to DRS ≤ 0.20
fig4_data <- pe_ci2 %>%
  filter(grepl("^ird_drs", term)) %>%
  mutate(DRS = as.numeric(str_extract(term, "(?<=ird_drs)\\d+")) / 100) 

q_bounds    <- c(min(fig4_data$DRS, na.rm = TRUE), drs_cutpoints, 0.20)
q_midpoints <- (q_bounds[-1] + q_bounds[-length(q_bounds)]) / 2
q_labels    <- paste0("Q", seq_along(q_midpoints))

ird_ymax <- max(fig4_data$ci_upper, na.rm = TRUE)
interaction_p_c <- round(wald_result_c[2, "Pr(>Chisq)"], 3)

fig4 <- ggplot(fig4_data, aes(x = DRS, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "solid",
             color = "black", linewidth = 0.4) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
              fill = col_ibu, alpha = 0.15) +
  geom_line(linewidth = 0.9, color = col_ibu) +
  geom_vline(xintercept = drs_cutpoints, linetype = "dashed",
             color = "grey30", linewidth = 0.4) +
  annotate("text",
           x     = q_midpoints,
           y     = ird_ymax * 1.05,
           label = q_labels,
           size  = 3.5, color = "gray30") +
  scale_x_continuous(
    name   = "Disease Risk Score",
    limits = c(NA, 0.20),
    expand = expansion(mult = c(0, 0.02)),
    breaks = seq(0.00, 0.20, by = 0.05),
    labels = number_format(accuracy = 0.01)) +
  scale_y_continuous(
    name   = "Incidence Rate Difference\n(per 1,000 Person-Days)",
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = c(0.05, 0.1))) +  
  coord_cartesian(clip = "off") +
  my_theme()
fig4
ggsave("./results/Figure4_IRD_Continuous_DRS.png", plot = fig4,
        width = 4, height = 3.5, units = "in", dpi = 350)

# 7g. Fig S3: IRR by continuous DRS ----
irr_ymax <- max(pe_ci2$ci_upper[grepl("^irr_drs", pe_ci2$term)], na.rm = TRUE)
figs3_data <- pe_ci2 %>%
  filter(grepl("^irr_drs", term)) %>%
  mutate(DRS = as.numeric(str_extract(term, "\\d+")) / 100)

figs3 <- ggplot(figs3_data, aes(x = DRS, y = estimate)) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
              fill = col_oxy, alpha = 0.15) +
  geom_line(linewidth = 0.9, color = col_oxy) +
  geom_hline(yintercept = 1, linetype = "solid",
             color = "black", linewidth = 0.4) +
  geom_vline(xintercept = drs_cutpoints, linetype = "dashed",
             color = "grey30", linewidth = 0.4) +
  annotate("text",
           x     = q_midpoints,
           y     = irr_ymax * 1.05,
           label = c("Q1", "Q2", "Q3", "Q4"),
           size  = 3, color = "gray30") +
  scale_x_continuous(
    name   = "Disease Risk Score",
    breaks = seq(0.00, 0.20, by = 0.04),
    expand = expansion(mult = c(0, 0.02)),
    labels = number_format(accuracy = 0.01)) +
  scale_y_continuous(
    name   = "Incidence Rate Ratio\n(Ibuprofen vs Oxycodone)",
    breaks = pretty_breaks(n = 5)) +
  my_theme()
figs3
#ggsave(".results/FigureS3_IRR_Continuous_DRS.png", plot = figs3,
#       width = 3.5, height = 3.5, units = "in", dpi = 350)

# 7g: IR rates for Presentation
# plot data
plot_dat <- pe_ci %>%
  tibble::rownames_to_column("term") %>%
  filter(grepl("^ibu_ir_(overall|q)|^oxy_ir_(overall|q)", term)) %>%
  mutate(
    treatment = ifelse(grepl("^ibu", term), "Ibuprofen", "Oxycodone"),
    strata = case_when(
      grepl("overall$", term) ~ "Overall",
      grepl("q1$", term) ~ "Q1",
      grepl("q2$", term) ~ "Q2",
      grepl("q3$", term) ~ "Q3",
      grepl("q4$", term) ~ "Q4"),
    strata_numeric = c(1,2,3,4,5)[match(strata,c("Overall","Q1","Q2","Q3","Q4"))])
# labels
rd_labels <- pe_ci %>%
  tibble::rownames_to_column("term") %>%
  filter(grepl("^rd_(overall|q)", term)) %>%
  mutate(
    strata = c("Overall","Q1","Q2","Q3","Q4"),
    strata_numeric = 1:5,
    label = sprintf("\u0394 = %.1f\n(%.1f, %.1f)", estimate, ci_lower, ci_upper))
# specify label positions
label_positions <- tibble::tibble(
  strata = c("Overall","Q1", "Q2", "Q3", "Q4"),
  y = c(22, 12, 15, 27, 52))

rd_labels <- left_join(rd_labels,label_positions,by="strata")

x_labels <- c("Overall","Q1","Q2","Q3","Q4")
interaction_p_q <- round(wald_result_q, 3)

p <- ggplot(plot_dat,aes(x=strata_numeric,y=estimate,color=treatment)) +
  annotate("rect",xmin=-Inf,xmax=1.5,ymin=-Inf,ymax=Inf,fill="gray90",alpha=.3) +
  geom_vline(xintercept=1.5,color="gray80") +
  geom_point(position=position_dodge(.35),size=3) +
  geom_errorbar(aes(ymin=ci_lower,ymax=ci_upper),
                position=position_dodge(.35),width=.15,linewidth=.7) +
  # geom_text(data=rd_labels,
  #           aes(x=strata_numeric,y=y,label=label),
  #           inherit.aes=FALSE,size=3.2,lineheight=.9) +
  scale_color_manual(values=c("Ibuprofen"=col_ibu,"Oxycodone"=col_oxy)) +
  scale_x_continuous(breaks=1:5,labels=x_labels) +
  labs(x="Disease Risk Score Quartile",
       y="AKI Incidence Rate\n(per 1,000 person-days)",
       color=NULL,
       title="Incidence Rates by DRS Quartile") +
  coord_cartesian(ylim=c(min(plot_dat$ci_lower),
                         max(rd_labels$y)*1.05)) +
  theme_bw() +
  theme(axis.title=element_text(size=12),
        axis.text=element_text(size=11),
        plot.title=element_text(size=14),
        # legend.position="bottom",
        legend.position=c(0.17, 0.87),  # coordinates directly
        legend.background=element_rect(fill="white", color="Black"),
        #panel.grid.minor=element_blank()
        panel.grid.major = element_line(color = "grey95"),
        panel.grid.minor = element_blank())
p

ggsave("./results/IRRs_SSS.png", plot = p, width = 6.0, height = 6.0, units = "in", dpi = 350)

