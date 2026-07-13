library(tidyverse)
library(ggplot2)
library(pROC)
library(balancer)
library(emmeans)
library(splines)
library(doParallel)
library(foreach)
library(doRNG)

source("./functions/PS-in-subsets.R") # for model based weights

# 04_CF.R
# This file contains the code for the cross fitting method
# The analysis is followed by bootstrapping to estimate 95% CI


#1. Load data (output from 01_data_prep.R) and prep for analysis ----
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

# remove intercept from covs_sp for BalanceR
covs_sp_no_int <- c(covs_sp, "-1")

drs_formula <- as.formula(paste("kEver ~", paste(covs_sp, collapse = " + ")))
drs_cutpoints <- c(0.02058635, 0.03610200, 0.06900919 ) # from 02_SSS.R, cutpoints defined in step 2
basis <- reformulate(covs_sp_no_int) # prepare a formula object                       

# 2. Split Data into 10 folds ----
set.seed(123) # for reproducibility
data <- data %>%
  mutate(fold = sample(1:10, size = n(), replace = TRUE))

# 3. Cross-Fitting Procedure ----
brier_scores <- numeric(10)
auc_scores   <- numeric(10)
data$DRS_M1 <- NA_real_

for (f in 1:10) {
  held_out_idx      <- which(data$fold == f)
  train_ctrl_idx    <- which(data$fold != f & data$pain == 0)
  held_out_ctrl_idx <- which(data$fold == f & data$pain == 0)
  
  # Fit DRS model on controls in 9 training folds
  drs_mod <- glm(drs_formula, data = data[train_ctrl_idx, ], family = binomial())
  
  # Predict DRS on full held-out fold (treated + controls)
  data$DRS_M1[held_out_idx] <- predict(
    drs_mod, newdata = data[held_out_idx, ], type = "response"
  )
  
  # Evaluate on held-out controls only
  auc_scores[f] <- as.numeric(pROC::auc(
    pROC::roc(data$kEver[held_out_ctrl_idx], data$DRS_M1[held_out_ctrl_idx], quiet = TRUE)
  ))
  
  brier_scores[f] <- mean(
    (data$kEver[held_out_ctrl_idx] - data$DRS_M1[held_out_ctrl_idx])^2, na.rm = TRUE
  )
}

# DRS performance across folds
drs_metrics <- data.frame(
  fold  = 1:10,
  AUC   = round(auc_scores, 4),
  Brier = round(brier_scores, 4))

# 4. Stratify by DRS ----
data$DRS_M1_Q <- NA_character_
# stratify DRS scores into quartiles based on cutpoints from SSS
data$DRS_M1_Q <- as.character(cut(data$DRS_M1,breaks = c(-Inf, drs_cutpoints, Inf), labels = paste0("Q", 1:4)))
data$DRS_M1_Q <- factor(data$DRS_M1_Q, levels = paste0("Q", 1:4)) # make sure it's a factor with correct level order

## Calculate percentiles of predicted risk
plot_data <- data %>%
  select(kEver, DRS_M1)
plot_data$percentile <- round(ecdf(data$DRS_M1)(data$DRS_M1) * 100)

plot_data2 <- plot_data %>%
  group_by(percentile) %>%
  summarise(aki_risk = mean(kEver) * 100)

avg_risk <- sum(plot_data$kEver)/nrow(plot_data)*100
avg_risk

# 5. Evaluate Balance within Strata ----
source("./functions/balance-plots.R")
detach(package:CalibrationCurves, unload=TRUE)
detach(package:rms, unload=TRUE)
detach(package:Hmisc, unload=TRUE)

subset_bal_plots <- bal.plot.clean(data = data, weights = "ATTwts",  strata = "DRS_M1_Q",
                                   treatment = "pain", covs = covs, subset = TRUE,
                                   main.title = "Balance of Baseline Covariates") 

# Balance is unacceptable in DRS strata, need to re-estimate weights within DRS strata:
# Balancing weights
X <- scale(model.matrix(as.formula(basis), data)) # prepare a scaled matrix 
trt <- data$pain
# use lambda = 0.05 from 01_data_prep.R

# Identify Effect Modifier
table(data$DRS_M1_Q)
Z <- data$DRS_M1_Q # a factor

# Balance Weights targeting ATT
# Calculate
out.pain <- multilevel_qp(X, trt, Z, lambda = 0.05, 
                          lowlim = 0, uplim = 1,  verbose= TRUE, 
                          exact_global = TRUE, scale_sample_size = FALSE)

# Process 
data$ATTwts_in_DRS_M1_Q <- pmax(out.pain$weights, 0) 
summary(data$ATTwts_in_DRS_M1_Q)
data$ATTwts_in_DRS_M1_Q[data$pain == 1] <- 1
summary(data$ATTwts_in_DRS_M1_Q)
sd(data$ATTwts_in_DRS_M1_Q) 


subset_bal_plots2 <- bal.plot.clean(data = data, weights = "ATTwts_in_DRS_M1_Q",  strata = "DRS_M1_Q",
                                    treatment = "pain", covs = covs, subset = TRUE,
                                    main.title = "Balance of Baseline Covariates") 


data <- data %>%
  mutate(pain = factor(pain, levels = c(0, 1), labels = c("Oxycodone", "Ibuprofen")))

# Fit overall poisson model to get main effects 

main_effects_mod <- glm(
  kEver ~ pain + offset(log(pTime1000)),
  family = poisson,
  weights = ATTwts_in_DRS_M1_Q,# could use overall ATT wts here instead
  data = data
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
  data = data
)

# Make reference grids and contrasts for IRs, IRRs, and IRDs
emm <- emmeans(outcome_mod, ~ pain * DRS_M1_Q, type = "response", offset = log(1))
emm_rate <- regrid(emm) # for getting IRDs on rate scale 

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
rd_by_strata <- contrast(emm_rate, method = "revpairwise", by = "DRS_M1_Q", infer = TRUE)
rd_table <- as.data.frame(rd_by_strata) %>%
  rename(RD = estimate, CI_low = asymp.LCL, CI_high = asymp.UCL) %>%
  select(DRS_M1_Q, contrast, RD, SE, CI_low, CI_high)
rd_table
rd_table <- as.data.frame(rd_by_strata) 
rd_q1 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q1"]
rd_q2 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q2"]
rd_q3 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q3"]
rd_q4 <- rd_table$estimate[rd_table$DRS_M1_Q == "Q4"]

# Table C: Incidence Rate Ratios within each stratum
# IRRs (ratio of rates, pain 1 vs 0 within each DRS_M1_Q level)
irr_by_strata <- contrast(emm, method = "revpairwise", by = "DRS_M1_Q", infer = TRUE)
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


# 6. Fit poisson model and estimate interaction with continuous DRS ----

# Make a spline variable for DRS_M1

outcome_mod_cont <- glm(
  kEver ~ pain * ns(DRS_M1, knots = quantile(DRS_M1, c(.1,.5,.9))) + offset(log(pTime1000)),  # Spline with Harrell's Percentiles
  family = poisson,
  weights = ATTwts_in_DRS_M1_Q,
  data = data
)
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

# 7. Bootstrap to get 95% CIs for point estimates ----
#  Load data (output from 01_data_prep.R)
data <- readRDS("./data/ibu-aki-analysis-data.rds")

CF_once <- function (data, drs_formula, covs_sp, basis){
  data <- data %>%
    mutate(fold = sample(1:10, size = n(), replace = TRUE))
  
  # Cross-Fitting 
  data$DRS_M1 <- NA_real_
  
  for (f in 1:10) {
    print(paste("Fold", f))
    held_out_idx      <- which(data$fold == f)
    train_ctrl_idx    <- which(data$fold != f & data$pain == 0)
    held_out_ctrl_idx <- which(data$fold == f & data$pain == 0)
    
    # Fit DRS model on controls in 9 training folds
    drs_mod <- glm(drs_formula, data = data[train_ctrl_idx, ], family = binomial())
    
    # Predict DRS on full held-out fold (treated + controls)
    data$DRS_M1[held_out_idx] <- predict(
      drs_mod, newdata = data[held_out_idx, ], type = "response"
    )
  }
  
  # Stratify by DRS
  data$DRS_M1_Q <- NA_character_
  # stratify DRS scores into quartiles based on cutpoints from SSS
  data$DRS_M1_Q <- as.character(cut(data$DRS_M1,breaks = c(-Inf, drs_cutpoints, Inf), labels = paste0("Q", 1:4)))
  data$DRS_M1_Q <- factor(data$DRS_M1_Q, levels = paste0("Q", 1:4)) # make sure it's a factor with correct level order

  
  # 2. Calculate Weights within each stratum
  # use balancing weights
  X <- scale(model.matrix(as.formula(basis), data)) # prepare a scaled matrix 
  trt <- data$pain
  # use lambda = 0.05 from 01_data_prep.R
  
  # Identify Effect Modifier
  Z <- data$DRS_M1_Q # a factor
  
  # Balance Weights targeting ATT
  # Calculate
  out.pain <- multilevel_qp(X, trt, Z, lambda = 0.05, 
                            lowlim = 0, uplim = 1,  verbose= FALSE, 
                            exact_global = TRUE, scale_sample_size = FALSE)
  
  # Process 
  data$ATTwts_in_DRS_M1_Q <- pmax(out.pain$weights, 0) 
  data$ATTwts_in_DRS_M1_Q[data$pain == 1] <- 1
  
  data <- data %>%
    mutate(pain = factor(pain, levels = c(0, 1), labels = c("Oxycodone", "Ibuprofen")))
  
  # Fit overall poisson model to get main effects 
  
  main_effects_mod <- glm(
    kEver ~ pain + offset(log(pTime1000)),
    family = poisson,
    weights = ATTwts_in_DRS_M1_Q,# could use overall ATT wts here instead
    data = data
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
    data = data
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
    kEver ~ pain * ns(DRS_M1, knots = quantile(DRS_M1, c(.1,.5,.9))) + offset(log(pTime1000)),  # Spline with Harrell's Percentiles
    family = poisson,
    weights = ATTwts_in_DRS_M1_Q,
    data = data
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
    paste0(emm_cont_df$pain, "_drs", sprintf("%02g", emm_cont_df$DRS_M1*100))
  )
  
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

# test CF_once function on one bootstrap sample
system.time(test_results <- CF_once(data, drs_formula, covs_sp, basis))

CF_boot_parallel <- function(data, n_boot, drs_formula, covs_sp, basis) {
  
  registerDoParallel(parallel::detectCores() - 1)
  #set.seed(123)
  
  results <- foreach(i = 1:n_boot,
                     .combine = rbind,
                     .packages = c("dplyr", "emmeans", "splines")
                     ,.options.RNG = 123
                     ) %dorng% {
                       
                       # bootstrap sample
                       boot_ids <- sample(seq_len(nrow(data)), replace = TRUE)
                       boot_data <- data[boot_ids, ]
                       
                       # run analysis
                       CF_once(boot_data, drs_formula, covs_sp, basis)
                     }
  results
}


# test boot
 #system.time(boot_results <- CF_boot_parallel(data, n_boot = 20, drs_formula, covs_sp, basis))
 # >  system.time(boot_results <- CF_boot_parallel(data, n_boot = 20, drs_formula, covs_sp, basis))
 # user  system elapsed 
 # 773.762  46.352 149.023 

system.time(boot_results <- CF_boot_parallel(data, n_boot = 500, drs_formula, covs_sp, basis))

 
 # save results
#saveRDS(boot_results, "./data/CF_balwts_nb500_results.rds")

# load results 
boot_results <- readRDS("./data/CF_balwts_nb500_results.rds")

# 8. Calculate 95% CIs from bootstrap results ----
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

# 9. Figures ----
# 9a. Presentation of CF quartile results ----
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
      term == "rd_q4" ~ "Quartile 4"
    ),
    strata_numeric = case_when(
      term == "rd_overall" ~ 1,
      term == "rd_q1" ~ 2,
      term == "rd_q2" ~ 3,
      term == "rd_q3" ~ 4,
      term == "rd_q4" ~ 5
    ),
    `Rate Difference` = estimate,
    LB = ci_lower,
    UB = ci_upper
  )
x_labels <- c("Overall", "Q1", "Q2", "Q3", "Q4")

# Palette & theme
col_ibu <- "#D55E00"
col_oxy <- "#0072B2"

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

# 9b. Fig S7: Forest plot — IRD by DRS quartile (CF) ----

get_est <- function(nm) {
  row <- pe_ci[rownames(pe_ci) == nm, ]
  if (nrow(row) == 0) stop(paste("Not found in pe_ci:", nm))
  as.numeric(row[1, ])
}

fp_data <- tibble(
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
    ibu_fmt = sprintf("%.2f\n(%.2f, %.2f)", ibu_ir, ibu_lo, ibu_hi),
    oxy_fmt = sprintf("%.2f\n(%.2f, %.2f)", oxy_ir, oxy_lo, oxy_hi),
    ird_fmt = sprintf("%.2f\n(%.2f, %.2f)", ird,    ird_lo, ird_hi)
  )

y_range  <- c(0.3, max(fp_data$row_y) + 1.8)
header_y <- max(fp_data$row_y) + 1.2
shade_y  <- fp_data$row_y[fp_data$is_overall]

# Left panel: Stratum labels + IR columns
p_left <- ggplot(fp_data, aes(y = row_y)) +
  annotate("segment",
           x = 0.6, xend = 3.5,
           y = header_y - 0.4, yend = header_y - 0.4,
           linewidth = 0.4)+
  # Column headers
  annotate("text", x = 1, y = header_y,
           label = "Quartile\n",          hjust = 0.5, size = 3.8,   fontface = "bold") +
  annotate("text", x = 2, y = header_y,
           label = "Ibuprofen IR\n(95% CI)", hjust = 0.5, size = 3.8, fontface = "bold") +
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
x_lo <- min(fp_data$ird_lo) * 1.3
x_hi <- max(fp_data$ird_hi) * 1.3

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
           hjust = 1, size = 3.5, fontface = "italic", lineheight = 0.9) +
  annotate("text",
           x = 0.3, y = header_y,
           label = "  Favors\n  Oxycodone →",
           hjust = 0, size = 3.5, fontface = "italic", lineheight = 0.9) +
  scale_x_continuous(
    name   = "Incidence Rate Difference (per 1,000 Person-Days)",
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

# Right panel: IRD estimate column
p_right <- ggplot(fp_data, aes(y = row_y)) +
  annotate("segment",
           x = 0.55, xend = 1.45,
           y = header_y - 0.4, yend = header_y - 0.4,
           linewidth = 0.4)+
  annotate("text", x = 1, y = header_y,
           label = "IRD\n(95% CI)", hjust = 0.5, size = 3.8, fontface = "bold") +
  geom_text(aes(x = 1, label = ird_fmt),
            hjust = 0.5, size = 3.5, lineheight = 0.85) +
  scale_x_continuous(limits = c(0.5, 1.5)) +
  scale_y_continuous(limits = y_range) +
  theme_void()


figS7 <- (p_left | p_forest | p_right) +
  plot_layout(widths = c(2.0, 2.5, 0.6)) & 
  theme(plot.margin = margin(4, 0, 4, 0))
figS7

ggsave("./results/FigureS7_CF_IRD_ForestPlot.png", plot = figS7,
         width = 10.0, height = 4.5, units = "in", dpi = 350)

# 9c. Fig S8: IRD and IRR by continuous DRS (CF) ----

pe_ci2 <- pe_ci %>% rownames_to_column(var = "term")

q_bounds    <- c(0.01, drs_cutpoints, 0.20)
q_midpoints <- (q_bounds[-1] + q_bounds[-length(q_bounds)]) / 2

# Fig S8a: IRD
figS8a_data <- pe_ci2 %>%
  filter(grepl("^ird_drs", term)) %>%
  mutate(DRS = as.numeric(str_extract(term, "(?<=ird_drs)\\d+")) / 100) 

ird_ymax <- max(figS8a_data$ci_upper, na.rm = TRUE)

figS8a <-  ggplot(figS8a_data, aes(x = DRS, y = estimate)) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
              fill = col_ibu, alpha = 0.15) +
  geom_line(linewidth = 0.9, color = col_ibu) +
  geom_hline(yintercept = 0, linetype = "solid",
             color = "black", linewidth = 0.4) +
  geom_vline(xintercept = drs_cutpoints, linetype = "dashed",
             color = "grey50", linewidth = 0.4) +
  annotate("text",
           x     = q_midpoints,
           y     = ird_ymax * 1.05,
           label = c("Q1", "Q2", "Q3", "Q4"),
           size  = 3, color = "gray30") +
  scale_x_continuous(
    name   = "Disease Risk Score",
    limits = c(NA, 0.20),
    breaks = seq(0.00, 0.20, by = 0.05),
    expand = expansion(mult = c(0, 0.02)),
    labels = number_format(accuracy = 0.01)) +
  scale_y_continuous(
    name   = "Incidence Rate Difference\n(per 1,000 Person-Days)",
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = c(0.05, 0.1))) +
  coord_cartesian(clip = "off") +
  my_theme()
figS8a

ggsave("./results/FigureS8a_CF_Continuous_DRS.png", plot = figS8a,
       width = 4.0, height = 3.5, units = "in", dpi = 350)


# Fig S8b: IRR
figS8b_data <- pe_ci2 %>%
  filter(grepl("^irr_drs", term)) %>%
  mutate(DRS = as.numeric(str_extract(term, "\\d+")) / 100) 

irr_ymax <- max(figS7b_data$ci_upper, na.rm = TRUE)

figS8b <- ggplot(figS7b_data, aes(x = DRS, y = estimate)) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
              fill = col_oxy, alpha = 0.15) +
  geom_line(linewidth = 0.9, color = col_oxy) +
  geom_hline(yintercept = 1, linetype = "solid",
             color = "black", linewidth = 0.4) +
  geom_vline(xintercept = drs_cutpoints, linetype = "dashed",
             color = "grey50", linewidth = 0.4) +3
  annotate("text",
           x     = q_midpoints,
           y     = irr_ymax * 1.05,
           label = c("Q1", "Q2", "Q3", "Q4"),
           size  = 3, color = "gray30") +
  scale_x_continuous(
    name   = "Disease Risk Score",
    breaks = seq(0.00, 0.20, by = 0.05),
    expand = expansion(mult = c(0, 0.02)),
    labels = number_format(accuracy = 0.01)) +
  scale_y_continuous(
    name   = "Incidence Rate Ratio",
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = c(0.05, 0.1))) +
  coord_cartesian(clip = "off") +
  my_theme()

figS8 <- (figS8a + figS8b) +
  plot_annotation(
    tag_levels = "A",
    tag_suffix = ")"
  )&
  my_theme() 

figS8

# ggsave("FigureS8_CF_Continuous_DRS.png", plot = figS8,
#        width = 7.0, height = 3.5, units = "in", dpi = 350)