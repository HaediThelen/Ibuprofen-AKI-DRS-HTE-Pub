library(tidyverse)
library(ggplot2)
library(pROC)
library(balancer)
library(emmeans)
library(splines)
library(doParallel)
library(foreach)
library(doRNG)
library(patchwork)
library(scales)

source("./functions/PS-in-subsets.R") # for model based weights

# 03_RSS.R
# This file contains the code for the repeated-split-sample (RSS) method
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

# 2. Define RSS_main function ----
RSS_main <- function(data){
  # Split data into training and prediction sets
  set.seed(123)
  ctrl_idx <- which(data$pain == 0) # list of control patient indices
  train_idx <- sample(ctrl_idx, floor(length(ctrl_idx) / 2)) # randomly select 1/2 of control indices
  pred_idx  <- setdiff(seq_len(nrow(data)), train_idx) # everyone else is prediction set
  train_df <- data[train_idx, , drop = FALSE] # make dataset of only training patients

  #drs_formula <- as.formula(paste("kEver ~", paste(covs_sp, collapse = " + ")))
  
  pred_ctrl_idx <- pred_idx[data$pain[pred_idx] == 0] # Identify which prediction patients are controls (for reference/validation)
  
  # Fit DRS model
  mod1 <- glm(drs_formula, data = train_df, family = binomial())
  data$DRS_M1 <- NA_real_
  data$DRS_M1[pred_idx] <- predict(mod1, newdata = data[pred_idx, ], type = "response") # Predict DRS scores for all prediction patients (both pain==0 and pain==1)
  data$DRS_M1_Q <- NA_character_
  # stratify DRS scores into quartiles based on cutpoints from SSS
   data$DRS_M1_Q[pred_idx] <- as.character(cut(data$DRS_M1[pred_idx],breaks = c(-Inf, drs_cutpoints, Inf), labels = paste0("Q", 1:4)))
   data$DRS_M1_Q <- factor(data$DRS_M1_Q, levels = paste0("Q", 1:4)) # make sure it's a factor with correct level order
  
  roc <- pROC::roc(data$kEver[pred_ctrl_idx], data$DRS_M1[pred_ctrl_idx], quiet = TRUE)
  auc <-as.numeric(pROC::auc(roc))
  brier <- mean((data$kEver[pred_ctrl_idx] - data$DRS_M1[pred_ctrl_idx])^2, na.rm = TRUE)
  
  # Make prediction set
  pred_data<- data[pred_idx, ]
  
  # Balancing weights to estimte IPTW
  X <- scale(model.matrix(as.formula(basis), pred_data)) # prepare a scaled matrix 
  trt <- pred_data$pain
  # use lambda = 0.05 from 01_data_prep.R
  
  # Identify Effect Modifier
  Z <- pred_data$DRS_M1_Q # a factor
  
  # Balance Weights targeting ATT
  out.pain <- multilevel_qp(X, trt, Z, lambda = 0.05, 
                            lowlim = 0, uplim = 1,  verbose= TRUE, 
                            exact_global = TRUE, scale_sample_size = FALSE)
  
  # Process 
  pred_data$ATTwts_in_DRS_M1_Q <- pmax(out.pain$weights, 0) 
  summary(pred_data$ATTwts_in_DRS_M1_Q)
  pred_data$ATTwts_in_DRS_M1_Q[pred_data$pain == 1] <- 1
  summary(pred_data$ATTwts_in_DRS_M1_Q)
  sd(pred_data$ATTwts_in_DRS_M1_Q) 
  
  # evaluate balance after weighting use cobalt

  # Compute SMD table for one stratum
  smd_tables <- list()
  for (q in levels(pred_data$DRS_M1_Q)) {
    df_q <- pred_data %>% dplyr::filter(DRS_M1_Q == q)
    bt <- cobalt::bal.tab(
      x = df_q[, covs],
      treat = df_q$pain,
      weights = df_q$ATTwts_in_DRS_M1_Q,
      s.d.denom = "pooled",
      binary = "std",
      continuous = "std",
      disp = c("means", "sds"),
      un = TRUE)
    smd_tab <- bt$Balance
    smd_tab$covariate <- rownames(bt$Balance)
    smd_tab <- smd_tab %>%
      dplyr::select(
        covariate,
        Control_Mean = M.0.Adj,
        Treated_Mean = M.1.Adj,
        SMD = Diff.Adj,
        SMD_unadj = Diff.Un)
    smd_tables[[q]] <- smd_tab}
  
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
    #kEver ~ pain * ns(DRS_M1, df = 4) + offset(log(pTime1000)), # Spline on DRS
    kEver ~ pain * ns(DRS_M1, knots = quantile(DRS_M1, c(.1,.5,.9))) + offset(log(pTime1000)),  # Spline with Harrell's Percentiles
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
  
  # return results
  drs_metrics <- data.frame(
    AUC = auc,
    Brier = brier)
  
  point_estimates <- data.frame(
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
    
    return(list(
      drs_metrics = drs_metrics,
      smd_Q1 = smd_tables[["Q1"]],
      smd_Q2 = smd_tables[["Q2"]],
      smd_Q3 = smd_tables[["Q3"]],
      smd_Q4 = smd_tables[["Q4"]],
      point_estimates = point_estimates
  ))
  }
# Run RSS_main once 
#RSS_results <- RSS_main(data)

# 3. Run RSS_main m=50 times and save results ----
n_runs <- 50
all_runs <- vector("list", n_runs)

system.time(for (i in seq_len(n_runs)) {
  cat("Running iteration", i, "of", n_runs)

  all_runs[[i]] <- RSS_main(data)
}
)

# user  system elapsed # 50 runs:
# 604.436  10.104 614.274 

# # Stack treatment effect tables across all runs (helper function)
# stack_table <- function(run_list, element_name) {
#   dplyr::bind_rows(lapply(run_list, `[[`, element_name))}
# 
# results_drs <- stack_table(all_runs, "drs_metrics")
# results_point_estimates <- stack_table(all_runs, "point_estimates")

# save results
#saveRDS(results_drs, "./data/RSS_drs_metrics_m50_balwts.rds")
#saveRDS(results_point_estimates, "./data/RSS_point_estimates_m50_balwts.rds")

# Load results
results_drs <- readRDS("./data/RSS_drs_metrics_m50_balwts.rds")
results_point_estimates <- readRDS("./data/RSS_point_estimates_m50_balwts.rds")

# Take averages across results_point_estimates 
point_estimates <- results_point_estimates %>%
  summarize(across(everything(), mean))

# Point estimates plot data
pe_continuous_plot_data <- point_estimates %>%
  select(starts_with(c("Oxycodone_drs", "Ibuprofen_drs"))) %>%
  pivot_longer(
    cols = everything(),
    names_to = "term",
    values_to = "value") %>%
  mutate(pain = ifelse(grepl("^Oxycodone", term), "Oxycodone", "Ibuprofen"),
    DRS_M1 = rep(seq(0.01, 0.2, by = 0.01), times = 2))

# 4. Bootstrap ----
# Define single iteration 

 RSS_once <- function(data, drs_formula, covs_sp, basis ){
   # Split data into training and prediction sets
   ctrl_idx <- which(data$pain == 0) # list of control patient indices
   train_idx <- sample(ctrl_idx, floor(length(ctrl_idx) / 2)) # randomly select 1/2 of control indices
   pred_idx  <- setdiff(seq_len(nrow(data)), train_idx) # everyone else is prediction set
   train_df <- data[train_idx, , drop = FALSE] # make dataset of only training patients
   
   pred_ctrl_idx <- pred_idx[data$pain[pred_idx] == 0] # Identify which prediction patients are controls (for reference/validation)
   
   # Fit DRS model
   mod1 <- glm(drs_formula, data = train_df, family = binomial())
   data$DRS_M1 <- NA_real_
   data$DRS_M1[pred_idx] <- predict(mod1, newdata = data[pred_idx, ], type = "response") # Predict DRS scores for all prediction patients (both pain==0 and pain==1)
   data$DRS_M1_Q <- NA_character_
   # stratify DRS scores into quartiles based on cutpoints from SSS
   data$DRS_M1_Q[pred_idx] <- as.character(cut(data$DRS_M1[pred_idx],breaks = c(-Inf, drs_cutpoints, Inf), labels = paste0("Q", 1:4)))
   data$DRS_M1_Q <- factor(data$DRS_M1_Q, levels = paste0("Q", 1:4)) # make sure it's a factor with correct level order
   
   
   # Make prediction set
   pred_data<- data[pred_idx, ]

   # Balancing weights to estimte IPTW
   X <- scale(model.matrix(as.formula(basis), pred_data)) # prepare a scaled matrix
   trt <- pred_data$pain
   # use lambda = 0.05 from 01_data_prep.R

   # Identify Effect Modifier
   Z <- pred_data$DRS_M1_Q # a factor

   # Balance Weights targeting ATT
   out.pain <- multilevel_qp(X, trt, Z, lambda = 0.05,
                             lowlim = 0, uplim = 1,  verbose= TRUE,
                             exact_global = TRUE, scale_sample_size = FALSE)

   # Process
   pred_data$ATTwts_in_DRS_M1_Q <- pmax(out.pain$weights, 0)
   summary(pred_data$ATTwts_in_DRS_M1_Q)
   pred_data$ATTwts_in_DRS_M1_Q[pred_data$pain == 1] <- 1
   summary(pred_data$ATTwts_in_DRS_M1_Q)
   sd(pred_data$ATTwts_in_DRS_M1_Q)
   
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
     #kEver ~ pain * ns(DRS_M1, df = 4) + offset(log(pTime1000)), # Spline on DRS
     kEver ~ pain * ns(DRS_M1, knots = quantile(DRS_M1, c(.1,.5,.9))) + offset(log(pTime1000)),  # Spline with Harrell's Percentiles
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

RSS_bootstrap_parallel <- function(data, n_boot, drs_formula, covs_sp, basis, M) {
  
  registerDoParallel(parallel::detectCores() - 1)
  
  # Pre-generate all bootstrap index vectors in the main process
  set.seed(123)
  boot_indices <- lapply(1:n_boot, function(i) sample(seq_len(nrow(data)), replace = TRUE))
  
  # Build full grid of (boot_id, rep_id) combinations
  task_grid <- expand.grid(boot_id = 1:n_boot, rep_id = 1:M)
  
  results <- foreach(t = 1:nrow(task_grid),
                     .combine = rbind,
                     .packages = c("dplyr", "emmeans", "splines")
                     ,.options.RNG = 123
                     ) %dorng% {
                       boot_id <- task_grid$boot_id[t]
                       boot_data <- data[boot_indices[[boot_id]], ]
                       
                       result <- RSS_once(boot_data, drs_formula, covs_sp, basis)
                       result$boot_id <- boot_id
                       result
                     }
  
  # Average within each bootstrap sample (replacing what RSS_repeated used to do)
  results_summarized <- results %>%
    group_by(boot_id) %>%
    summarise(across(everything(), mean, na.rm = TRUE)) %>%
    ungroup()
  
  return(results_summarized)
}

# Bootstrap in chunks 
# Make boot indices and save 
set.seed(123)
boot_indices <- lapply(
  1:500,
  function(i) sample(seq_len(nrow(data)), replace = TRUE))

saveRDS(boot_indices, "./data/RSS/boot_indices.rds")

# make a function to run RSS_once in parallel but in chunks 
RSS_bootstrap_parallel_chunk <- function(data, boot_indices, boot_ids, drs_formula, covs_sp, basis, M) {
  registerDoParallel(parallel::detectCores() - 1)
  task_grid <- expand.grid(
    boot_id = boot_ids,
    rep_id = 1:M)  
  
  results <- foreach(t = 1:nrow(task_grid),
    .combine = rbind,
    .packages = c("dplyr", "emmeans", "splines"),
    .options.RNG = 123
  ) %dorng% {
    boot_id <- task_grid$boot_id[t]
    boot_data <- data[boot_indices[[boot_id]], ]
    
    result <- RSS_once(boot_data, drs_formula, covs_sp, basis)
    result$boot_id <- boot_id
    result
  }
  # Average within each bootstrap sample 
  results_summarized <- results %>%
    group_by(boot_id) %>%
    summarise(across(everything(), mean, na.rm = TRUE)) %>%
    ungroup()
  
  return(results_summarized)
}

#read in boot_indices 
#boot_indices <- readRDS("./data/RSS/boot_indices.rds")
chunk_size <- 25
n_boot <- 500
M <- 50
# Full run took 13.4 hours, using 9 cores
system.time(for (start in seq(1, n_boot, by = chunk_size)) {
  end <- min(start + chunk_size - 1, n_boot)
  boot_ids <- start:end
  message("Running bootstraps ", start, " to ", end)
  res_chunk <- RSS_bootstrap_parallel_chunk(
    data = data,
    boot_indices = boot_indices,
    boot_ids = boot_ids,
    drs_formula = drs_formula,
    covs_sp = covs_sp,
    basis = basis,
    M = M
  )
  
  saveRDS(
    res_chunk,
    paste0("./data/RSS/rss_chunk_", start, "_", end, ".rds")
  )
}
)
# user    system   elapsed 
# 367787.82  26684.84  48376.10 ~ 13.4 hours


res_chunk1<- readRDS("./data/RSS/rss_chunk_1_10.rds")
res_chunk2<- readRDS("./data/RSS/rss_chunk_11_20.rds")

# load all chunks and combine 
all_chunks <- list.files("./data/RSS/", pattern = "rss_chunk_.*\\.rds", full.names = TRUE)

bootstrap_results <- do.call(rbind, lapply(all_chunks, readRDS))

# 5. Calculate 95% CI ----
# Calculate 95% CI from bootstrap results 
# Wald 95% CI
boot_results_no_id <- bootstrap_results %>% select(-boot_id)
boot_se <- apply(boot_results_no_id, 2, sd, na.rm = TRUE)

# Get point estimates aligned to boot_results columns
pe <- as.numeric(point_estimates[1, colnames(boot_results_no_id)])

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

# 6. Figures ----
# 6a. Presentation of RSS quartile results ----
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

# Helper: pull estimate + CI from pe_ci by rowname
get_est <- function(nm) {
  row <- pe_ci[rownames(pe_ci) == nm, ]
  if (nrow(row) == 0) stop(paste("Not found in pe_ci:", nm))
  as.numeric(row[1, ])
}

# 6b Fig S5: Forest plot — IRD by DRS quartile (RSS) ----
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
    ird_fmt = sprintf("%.2f\n(%.2f, %.2f)", ird,    ird_lo, ird_hi))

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


figs5 <- (p_left | p_forest | p_right) +
  plot_layout(widths = c(2.0, 2.5, 0.6)) & 
  theme(plot.margin = margin(4, 0, 4, 0))
figs5

ggsave("./results/FigureS5_RSS_IRD_ForestPlot.png", plot = figs5, width = 10.0, height = 4.5, units = "in", dpi = 350)

# 6c. Figure S6: IRD and IRR by continuous DRS (RSS) ----

# Shared quartile label positions
q_bounds    <- c(min(pe_ci2$estimate[grepl("^ird_drs", rownames(pe_ci))], na.rm = TRUE),
                 drs_cutpoints, 0.20)
q_bounds    <- c(0.01, drs_cutpoints, 0.20)
q_midpoints <- (q_bounds[-1] + q_bounds[-length(q_bounds)]) / 2

## Panel A: IRD by continuous DRS
figS5a_data <- pe_ci2 %>%
  filter(grepl("^ird_drs", term)) %>%
  mutate(DRS = as.numeric(str_extract(term, "(?<=ird_drs)\\d+")) / 100) 

ird_ymax <- max(figS5a_data$ci_upper, na.rm = TRUE)

figS5a <- ggplot(figS5a_data, aes(x = DRS, y = estimate)) +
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
figS6a

ggsave("./results/FigureS6_RSS_Continuous_DRS.png", plot = figS6a,
       width = 4, height = 3.5, units = "in", dpi = 350)

## Panel B: IRR by continuous DRS
figS6b_data <- pe_ci2 %>%
  filter(grepl("^irr_drs", term)) %>%
  mutate(DRS = as.numeric(str_extract(term, "\\d+")) / 100)

irr_ymax <- max(figS6b_data$ci_upper, na.rm = TRUE)

figS6b <- ggplot(fig6b_data, aes(x = DRS, y = estimate)) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
              fill = col_oxy, alpha = 0.15) +
  geom_line(linewidth = 0.9, color = col_oxy) +
  geom_hline(yintercept = 1, linetype = "solid",
             color = "black", linewidth = 0.4) +
  geom_vline(xintercept = drs_cutpoints, linetype = "dashed",
             color = "grey50", linewidth = 0.4) +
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
    expand = expansion(mult = c(0.05, 0.18))) +
  coord_cartesian(clip = "off") +
  my_theme()

figS6 <- (figS6a + figS6b) +
  plot_annotation(
    tag_levels = "A",
    tag_suffix = ")"
  )&
  my_theme()

# ggsave("./results/FigureS6_RSS_Continuous_DRS.png", plot = figS6,
#        width = 7.0, height = 3.5, units = "in", dpi = 350)