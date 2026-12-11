# These are functions that are used to sample parameters that are assigned identically for both index cases and relative populations

#' @details
#' Converts a reported median/IQR into a normal-distribution SD.
#' Standard case: SD = (Q3-Q1)/1.349 (valid only if Q1 < median < Q3).

f.sd_from_IQR <- function(median, q1, q3){
  if (is.na(q3) || q3 <= median) {
    (median - q1) / 0.6745
  } else {
    (q3 - q1) / 1.349
  }
}

f.pop.baseline <- function(m.pop, Param_sets, population){
###################################################################
# Assign side effects
# Define correlation coefficients between age of diagnosis and high BP or urological event
# for index cases
rho_diag_BP = 0.5 #moderate correlation
rho_diag_Uro = 0.5
# Define standard deviations (assume 10% for the normal distribution)
sd_diag_BP <- 0.1  # Standard deviation for BP age conditional on diagnosis age
sd_diag_Uro <- 0.1  # Standard deviation for Urological age conditional on diagnosis age

# Proportion of people who ever have the event, by mutation (PKD1_PT, PKD1_NT, PKD2, Other).
# The age distribution among people with the event is unchanged.
# Urological event: calibrated in index cases so that the share with an event before age 35
# matches Elhassan et al. (2024): 0.418, 0.667, 0.111, 0.625
# (proportion = reported share before 35 / simulated share before 35, capped at 1).
# Hypertension: proportion of patients with hypertension reported in the same study.
p_Uro_ever   <- c(0.73, 1, 1, 0.97) # proportion with uro event(cap) for each mutation subtypes. 
# Calculated as a ratio difference between the different mutations from Elhassan
p_BP_ever    <- rep(0.808, 4) # proportion with hypertension
no_event_age <- 999   # age used for "never has the event"

for (N in 1:4) {

  if (sum(m.pop[,"Mutation_type"] == N) == 0) next

  if(population =="index"){
  # Parameters for age at diagnosis
  mean_age_diag <- PKD_mutation_age_sex["Age_median", N]
  sd_age_diag <- f.sd_from_IQR(mean_age_diag, PKD_mutation_age_sex["Age_IQR1", N], PKD_mutation_age_sex["Age_IQR2", N])

  # Sample age at diagnosis (primary variable)
  # sum(...) is used instead of nrow(m.pop[m.pop[,"Mutation_type"]==N, ]) because when
  # exactly one row matches, matrix subsetting drops to a plain vector and nrow()
  # returns NULL (small population sizes / rare mutation types).
  age_diag_samples <- f.rtruncnorm(
    n = sum(m.pop[,"Mutation_type"] == N),
    a = 18,  # Lower bound  for age
    b = 101,  # Upper bound
    mean = mean_age_diag,
    sd = sd_age_diag
  )

  } else if(population =="relative"){
    # Parameters for age at diagnosis
    mean_age_diag <- PKD_mutation_age_sex["Age_median", N]
    sd_age_diag <- f.sd_from_IQR(mean_age_diag, PKD_mutation_age_sex["Age_IQR1", N], PKD_mutation_age_sex["Age_IQR2", N])

    # Sample age at diagnosis (primary variable)
    age_diag_samples <- f.rtruncnorm(
      n = sum(m.pop[,"Mutation_type"] == N),
      a = m.pop[(m.pop[,"Mutation_type"] == N),"Age_0"],  # Lower bound  for age - current age at the time when index case is diagnosed
      b = 101,  # Upper bound
      mean = mean_age_diag,
      sd = sd_age_diag
    )
    age_diag_samples[age_diag_samples>100] <-100

  }

  # Regression-based approach for correlated variables
  # Parameters for log-normal distribution of secondary variables
  median_BP <- PKD_mutation_complications["Age.hyp.diag", N]
  IQR_BP <- PKD_mutation_complications["Age.hyp.diag_IQR2", N] - PKD_mutation_complications["Age.hyp.diag_IQR1", N]
  sdlog_BP <- sqrt(log(1 + (IQR_BP / median_BP)^2))

  median_Uro <- PKD_mutation_complications["Age.urol.diag", N]
  IQR_Uro <- PKD_mutation_complications["Age.urol.diag_IQR2", N] - PKD_mutation_complications["Age.urol.diag_IQR1", N]
  sdlog_Uro <- sqrt(log(1 + (IQR_Uro / median_Uro)^2))

  # Generate BP and Urological event ages conditioned on age of diagnosis
  BP_samples <- exp(log(median_BP) + rho_diag_BP * (age_diag_samples - mean_age_diag) / sd_age_diag * sdlog_BP +
                      rnorm(length(age_diag_samples), mean = 0, sd = sd_diag_BP))

  Uro_samples <- exp(log(median_Uro) + rho_diag_Uro * (age_diag_samples - mean_age_diag) / sd_age_diag * sdlog_Uro +
                       rnorm(length(age_diag_samples), mean = 0, sd = sd_diag_Uro))

  # Keep the event only for the proportion of people who ever have it
  BP_samples[runif(length(BP_samples))   > p_BP_ever[N]]  <- no_event_age
  Uro_samples[runif(length(Uro_samples)) > p_Uro_ever[N]] <- no_event_age
  
  # Store the samples
  m.pop[(m.pop[,"Mutation_type"] == N), "Age_diag"] <- floor(age_diag_samples)
  m.pop[(m.pop[,"Mutation_type"] == N), "High_BP"] <- BP_samples
  m.pop[(m.pop[,"Mutation_type"] == N), "Urol_event"] <- Uro_samples
}

######################################################################################

# Allocate stage based on eGFR values
# Based on https://ukkidney.org/health-professionals/information-resources/uk-eckd-guide/ckd-staging

# Assign  the stages
# Those with eGFR >= 90 assigned CKD stage 1 if they have genetic mutation.
# If they don't have a genetic mutation, they are assigned 0
m.pop[(m.pop[,"eGFR"] >= 90 & (m.pop[, "Mutation"] >0 | m.pop[,"Age_diag"] >0)), "CKD_stage"] <- 1
m.pop[(m.pop[,"eGFR"] < 90 & m.pop[,"eGFR"] >= 60), "CKD_stage"] <- 2
m.pop[(m.pop[,"eGFR"] < 60 & m.pop[,"eGFR"] >= 30), "CKD_stage"] <- 3
m.pop[(m.pop[,"eGFR"] < 30 & m.pop[,"eGFR"] >= 15), "CKD_stage"] <- 4
m.pop[(m.pop[,"eGFR"] < 15 & m.pop[,"eGFR"] >=7), "CKD_stage"] <- 5
m.pop[(m.pop[,"eGFR"] < 7), "CKD_stage"] <- 6

return(m.pop)

}
