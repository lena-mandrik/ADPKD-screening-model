# This script creates the simulated population of index cases

# set seed
set.seed(seed)

# define index case characteristics
ind.char <- c("Age","Age_0", "Age_diag", "Sex", "Has_mutation", "Mutation", "Mutation_type", "Mutation_known", "Invited" ,"Screened", "eGFR", "CKD_stage", "High_BP", "Urol_event", "N_sibl", "N_child")
m.pop.index <- matrix(0, ncol=length(ind.char), nrow=N.index)
colnames(m.pop.index) <- ind.char

# sample age and sex for each index case
# 1 - male, 0 -female
m.pop.index[ ,"Sex"] <- rbinom(N.index, size=1, prob= Param_sets[p.set, "p.ind_M"])

# Assign a probability of mutation type independent on age and sex

# Create a matrix with random numbers for the index cases
m.Rand.ind <- f.m.Rand(N.index, 10)
colnames(m.Rand.ind) <- c("Mutation_type", "Mutation", "High_BP", "Urol_event", "i.Sibling",
                          "i.Offspring", "Elig_transpl", "invited", "screened", "Sens.gen.test")

#######################################################################
# Use PKD_mutation_age_sex to sample randomly a mutation type
# and sample the age of index cases by mutation types

# Calculate cumulative probabilities
cum.PKD.type <- t(apply(PKD_mutation_age_sex["Prob", , drop = FALSE], MARGIN = 1, FUN = cumsum))

# Generate the state assignment based on random numbers and cumulative probabilities
Rand.mut <- as.matrix(m.Rand.ind[,"Mutation_type"], ncol=1)

# Assign whether any mutation is present (based on the existing PROPKD guideline)
m.pop.index[ ,"Has_mutation"] <- m.Rand.ind[,"Mutation"] > Param_sets[p.set, "p_i_no_genetics"]

# Assign type of mutation
# 1- PKD1_PT; 2 - PKD1_NT; 3 - PKD2; 4 - Other
m.pop.index[ ,"Mutation_type"] <- apply(Rand.mut, 1, function(rand_value) {
  # Compare random value with cumulative probabilities and determine the state
  (1 + sum(rand_value > cum.PKD.type))
})

m.pop.index[ ,"Mutation"] <- ifelse(m.pop.index[ ,"Has_mutation"],
                                   m.pop.index[ ,"Mutation_type"],
                                   0)

######################################################################################
# Allocate starting eGFR value by sex
# Ignore this parameter in the Param_sets and sample here for each individual as it is not the mean

# eGFR.ind_F / eGFR.ind_M in Parameters.txt  hold the two SHAPE parameters of a
# Beta distribution fitted to the reported median and IQR on the eGFR/130 scale (see the
# "Additional info" column of Parameters.xlsx: fit_beta_q()).
eGFR.max <- 130   # upper bound used when the Beta was fitted
# females
m.pop.index[(m.pop.index[,"Sex"]==0), "eGFR"] <- eGFR.max * rbeta(n= sum(m.pop.index[,"Sex"]==0),
                                                        shape1 = Parameters["eGFR.ind_F", "PARAM1"],
                                                        shape2 = Parameters["eGFR.ind_F", "PARAM2"])
# males
m.pop.index[(m.pop.index[,"Sex"]==1), "eGFR"] <- eGFR.max * rbeta(n= sum(m.pop.index[,"Sex"]==1),
                                                        shape1 = Parameters["eGFR.ind_M", "PARAM1"],
                                                        shape2 = Parameters["eGFR.ind_M", "PARAM2"])

# Guard: the sampled medians must be close to the reported medians held in the MEAN column
# (69.2 females, 63.4 males). This stops the run if the parameter file and this script are
# out of step (e.g. lognormal parameters supplied to the Beta sampler, or vice versa).
eGFR.med.sampled  <- c(F = median(m.pop.index[m.pop.index[,"Sex"]==0, "eGFR"]),
                       M = median(m.pop.index[m.pop.index[,"Sex"]==1, "eGFR"]))
eGFR.med.reported <- c(F = Parameters["eGFR.ind_F", "MEAN"], M = Parameters["eGFR.ind_M", "MEAN"])
if (any(abs(eGFR.med.sampled / eGFR.med.reported - 1) > 0.25, na.rm = TRUE)) {
  stop("Baseline eGFR of index cases is not consistent with Parameters.txt: sampled medians F/M = ",
       paste(round(eGFR.med.sampled, 1), collapse = " / "), ", reported medians = ",
       paste(eGFR.med.reported, collapse = " / "),
       ". Check that eGFR.ind_F / eGFR.ind_M PARAM1, PARAM2 are Beta shape parameters on the eGFR/130 scale.")
}

# Truncate eGFR to 130 so that index cases don't have eGFR higher than their relatives
m.pop.index[m.pop.index[, "eGFR"]>eGFR.max, "eGFR"] <- eGFR.max

################################################################################################
# Sample complications, CKD stage, PROPKD, EQ-5D values
m.pop.index <- f.pop.baseline(m.pop.index, Param_sets, population="index")

# Save the baseline Age_0, age of clinical diagnosis through US (i.e. when symptoms would become observed - Age_diag, and their variable Age)
m.pop.index[ ,"Age_0"] <- m.pop.index[ ,"Age"] <- m.pop.index[ ,"Age_diag"]

#################################################################################################
# Sample the number of siblings and offsprings for each individual
# Calculate cumulative probabilities
cum_index.offsprings <- t(apply(index.offsprings, MARGIN = 1, FUN = cumsum))
cum_index.siblings <- t(apply(index.siblings, MARGIN = 1, FUN = cumsum))

#  Extract random numbers for individuals on number of siblings and children
Rand.sib <- as.matrix(m.Rand.ind[,"i.Sibling"] , ncol=1)
Rand.child <- as.matrix(m.Rand.ind[,"i.Offspring"] , ncol=1)

age_breaks <- as.numeric(rownames(cum_index.siblings))

# Sample for each person
for (i in 1:nrow(m.pop.index)) {

  age_i <- m.pop.index[i, "Age_0"]

  # findInterval returns the index of the highest break <= age_i
  row_break <- min(
    findInterval(age_i, age_breaks) + 1,
    nrow(cum_index.siblings))
  
  row_break_c <- min(
    findInterval(age_i, as.numeric(
      rownames(cum_index.offsprings))) + 1,
    nrow(cum_index.offsprings))
  
  # If age_i is below the smallest break, row_break becomes 0
  if(row_break > 0){
    m.pop.index[i, "N_sibl"]  <- which(Rand.sib[i]   <= cum_index.siblings[row_break, ])[1] - 1
    m.pop.index[i, "N_child"] <- which(Rand.child[i] <= cum_index.offsprings[row_break_c,])[1] - 1
  } else {
    # handle ages below first break (if needed)
    m.pop.index[i, "N_sibl"]  <- 0
    m.pop.index[i, "N_child"] <- 0
  }
}
