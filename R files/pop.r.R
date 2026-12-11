# This script creates the simulated population of relatives, based on the index cases sampled earlier

# set seed
set.seed(seed)

# define relatives characteristics
r.char <- c("N_index", "Relation_status","Age_0", "Age", "Age_diag", "Age_ind", "Sex", "Mutation", "Mutation_type", "eGFR", "CKD_stage", "High_BP", "Urol_event",
            "Invited" ,"Screened")

# Age_0 - age at the model start
# Age - age updated during the simulation
# Age_diag - age when they get diagnosis

# Calculate number of relatives in the sample. Include all siblings and children
# only model those relatives who are related to indexes with mutations (m.pop.index[,"Has_mutation"]==1)

# Keep a record of WHICH ROWS of the full m.pop.index the subset corresponds to,
# so that "N_index" stored below can hold the ORIGINAL index-case row numbers.
# Storing subset row numbers instead would silently break every downstream lookup
# that indexes the full m.pop.index by N_index (e.g. m.pop.index[m.pop.rel[,"N_index"], ]
# in Run_relatives.R), matching relatives to the wrong index case.
index_rows <- which(m.pop.index[,"Has_mutation"]==1)
index_subset <- m.pop.index[index_rows, ,drop=FALSE]
N.relatives <- sum(index_subset[,c("N_sibl","N_child")])
m.pop.rel <- matrix(0, ncol=length(r.char), nrow=N.relatives)
colnames(m.pop.rel) <- r.char

################################################################################
# Assign the relation status to each index case and the number of the index case they relate to
# Also, assign the mutation type, assuming it is the same as one of the index cases

# Assign the order number (identifying index) of the index case to each relative
N_sibl  <- as.numeric(index_subset[, "N_sibl"])
N_child <- as.numeric(index_subset[, "N_child"])
# Row numbers WITHIN index_subset - used for all the sampling below, which reads
# from index_subset
N_index_sub <- rep(seq_len(nrow(index_subset)), N_sibl + N_child)

# The SAME index cases expressed as row numbers in the FULL m.pop.index - this is
# what gets stored in m.pop.rel[,"N_index"] and used by all downstream scripts
N_index_orig <- index_rows[N_index_sub]

# Backwards-compatible alias: everything below indexes index_subset
N_index <- N_index_sub

m.pop.rel[, "Relation_status"] <- unlist(
  mapply(function(s, c) c(rep(1, s), rep(2, c)),
         index_subset[,"N_sibl"],
         index_subset[,"N_child"]
))

# save some index characteristics into relatives matrix
m.pop.rel[,"Age_ind"] <- index_subset[N_index, "Age_diag"] #age  of index cases at the time they have been clinically diagnosed
# Store the ORIGINAL index-case row number (not the subset row number), so that
# m.pop.index[m.pop.rel[,"N_index"], ] returns the correct index case everywhere
m.pop.rel[,"N_index"] <- N_index_orig

# Half inherit the mutation
m.pop.rel[, "Mutation"] <- sample(c(0,1), N.relatives, replace = TRUE) * index_subset[N_index, "Mutation"]

# Index-level age and sex for each relative
index_age <- index_subset[N_index, "Age_diag"]
index_sex <- index_subset[N_index, "Sex"]

child_f <- m.pop.rel[, "Relation_status"] == 2  & index_subset[N_index, "Sex"] == 0
child_m <-  m.pop.rel[, "Relation_status"] == 2  & index_subset[N_index, "Sex"] == 1

idx_child_f <- which(child_f)

# for females
n_f <- sum(child_f)
a_f <- 18                                   # earliest childbirth age
b_f <- pmin(index_age[child_f], 45)         # latest possible childbirth age

# Enforce valid interval
b_f[b_f <= a_f] <- a_f + 0.001

if (n_f > 0) {
  diff_f <- f.rtruncnorm(
    n    = n_f,
    a    = a_f,
    b    = b_f,
    mean = Parameters["r_ofs.age_i.fem", "PARAM1"],
    sd   = Parameters["r_ofs.age_i.fem", "PARAM2"]
  )

  m.pop.rel[idx_child_f, "Age_0"] <- index_age[child_f] - diff_f
  m.pop.rel[idx_child_f, "Age_0"] <- pmax(m.pop.rel[idx_child_f, "Age_0"], 0)
  }

# for males
n_m <- sum(child_m)
a_m <- 18                                   # earliest childbirth age
b_m <- pmin(index_age[child_m], 60)         # latest possible childbirth age
idx_child_m <- which(child_m)

# Enforce valid interval
b_m[b_m <= a_m] <- a_m + 0.001

if (n_m > 0) {
  diff_m <- f.rtruncnorm(
    n    = n_m,
    a    = a_m,
    b    = b_m,
    mean = Parameters["r_ofs.age_i.male", "PARAM1"],
    sd   = Parameters["r_ofs.age_i.male", "PARAM2"]
  )

  m.pop.rel[idx_child_m, "Age_0"] <- index_age[child_m] - diff_m
  m.pop.rel[idx_child_m, "Age_0"] <- pmax(m.pop.rel[idx_child_m, "Age_0"], 0)
  }

######################################################
# for siblings

idx_sib <- which(m.pop.rel[, "Relation_status"] == 1)

if (length(idx_sib) > 0) {

  age_diff <- f.rtruncnorm(
    n     = length(idx_sib),
    a     = 0,
    b     = index_age[idx_sib],
    mean  = Parameters["r_sib.age", "PARAM1"],
    sd    = Parameters["r_sib.age", "PARAM2"]
  )

  selector <- sample(c(-1, 1), length(idx_sib), replace = TRUE)

  # prevent impossible ages
  selector[(index_age[idx_sib] - age_diff) < 0] <- 1

  raw_age <- index_age[idx_sib] + selector * age_diff
  m.pop.rel[idx_sib, "Age_0"] <- pmax(raw_age, 1)
}

################################################################################
# Allocated Sex assuming it is 50% of the relatives
m.pop.rel[, "Sex"] <- sample(c(0, 1), size =nrow(m.pop.rel), replace = TRUE, prob = c(0.5, 0.5))

# Sample eGFR values in the population
# This is based on a regression model fitted to van den Brand et al (2011) data

# for males
# Because eGFR is sampled differently for index cases and relatives, some index cases could have a higher eGFR
# than relatives; eGFR of index cases is therefore limited to 130 (see pop.i.R)
m.pop.rel[m.pop.rel[, "Sex"]==1, "eGFR"] <-  Param_sets[p.set, "r_eGFRm_age.int.lm"] + Param_sets[p.set, "r_eGFRm_age.x.lm"]*m.pop.rel[m.pop.rel[, "Sex"]==1, "Age_0"]
m.pop.rel[m.pop.rel[, "Sex"]==0, "eGFR"] <-  Param_sets[p.set, "r_eGFRf_age.int.lm"] + Param_sets[p.set, "r_eGFRf_age.x.lm"]*m.pop.rel[m.pop.rel[, "Sex"]==0, "Age_0"]

###################################################################################################
# Assign starting age equal to current age
m.pop.rel[m.pop.rel[ , "Age_0"]>100, "Age_0"] <- 100 #limit age to 100
m.pop.rel[ , "Age"] <- floor(m.pop.rel[ , "Age_0"])

# Sample characteristics for those who have mutation
# Sample age of complications (for those with mutations), CKD stage, PROPKD, EQ-5D values
# The assumption is that the age of complications is only dependent on the genetic mutation and not on the current eGFR level

# assign the same mutation type as the index case
m.pop.rel[, "Mutation_type"] <- index_subset[N_index, "Mutation_type"]

m.pop.rel[m.pop.rel[ ,"Mutation"]!=0, ] <- f.pop.baseline(m.pop.rel[m.pop.rel[ ,"Mutation"]!=0, ,drop=FALSE], Param_sets, "relative")

###################################################################################################
# Sample age of hypertension for those without mutation
# Parameters for log-normal distribution of secondary variables
m.pop.rel[m.pop.rel[ ,"Mutation"]==0,"High_BP"] <- rlnorm(n= length(m.pop.rel[m.pop.rel[ ,"Mutation"]==0,"High_BP"]),
                                                         meanlog = Parameters["r_hyp.age_no.mut","PARAM1"],
                                                         sdlog = Parameters["r_hyp.age_no.mut","PARAM2"])

# For those who do not have genetic mutation, assign the age of the urological event as 100
# This means that unless the age of urological event is assigned, assign 100 years (i.e. doesn't happen during the lifetime)
m.pop.rel[m.pop.rel[ ,"Mutation"]==0,"Urol_event"] <- 100

###################################################################################################

