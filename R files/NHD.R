#' @details
#' This function returns individual probabilities to die or survive in the population
#' @param
#'  p.Dial.Death - Matrix with the probabilities of death in different states by age
#'  m.Mort Matrix with individual probabilities for each cycle
#'  m.M - matrix with states
#' @return A a matrix with probabilities to die or survive
#'

f.Prob <- function(p.Dial.Death, m.M, m.pop, m.Diag.out, m.CKD, cycle){

# sample individual death probabilities
m.Mort <- f.Mort(p.Dial.Death, m.Diag.out, m.pop, m.CKD, cycle)

# create array of state transition probabilities
a.p.it <- array(data = NA, dim = c(nrow(m.pop), 2, 2)) # only 2 states are here

a.p.it[, 1,]  <- matrix(nrow = nrow(m.pop), ncol = 2, c(1-m.Mort[, ],  m.Mort[, ]))
# For alive
a.p.it[, 2,]  <- matrix(nrow = nrow(m.pop), ncol = 2, c(rep(0,1),1), byrow = TRUE)
# for dead

# summaries the outcomes

sample_reps <- rep(1:nrow(m.pop), times = 2)
m.M_reps <- m.M[sample_reps]
n.s_reps <- rep(1:2, each = nrow(m.pop))

selection_idx <- cbind(sample_reps, m.M_reps, n.s_reps)

# Create the output matrix
m.p.it <- matrix(a.p.it[selection_idx], nrow = nrow(m.pop), ncol = 2)

m.p.it #return the matrix of  probabilities

}

##############################################
#' @details
#' This function returns mortality based on the health states
#' @params
#' p.Dial.Death: matrix with transitions based on health state
#' m.pop: matrix of individuals
#' m.CKD: matrix with CKD states
#' @return a matrix with individual probabilities of death

f.Mort <- function(p.Dial.Death, m.Diag.out, m.pop, m.CKD, cycle){

# 1. Calculate probability to die for those who are alive
# Sample mortality by age for each individual
age_idx <- as.integer(m.pop[, "Age"])
mortality_by_age <- p.Dial.Death[(age_idx+1), 2:ncol(p.Dial.Death)] # exclude the first column with a probability of dialysis, Age 0 mortality is in the row 1

# all cause mortality
col_idx <- ifelse(
  m.pop[,"Sex"] == 1,
  match("all_cause_male", colnames(p.Dial.Death)),
  match("all_cause_female", colnames(p.Dial.Death))
)

#p.Dial.Death - matrix with death by stage, sex, interventions (transplant, not transplant)

m.all_cause_vec <- p.Dial.Death[cbind(m.pop[,"Age"]+1, col_idx)]
m.all_cause <- matrix(m.all_cause_vec, ncol = 1)

# Create matrix to save annual death probabilities
m.Mort <- matrix(NA, nrow= nrow(m.pop), ncol = 1)

# For males who have CKD 6 (eGFR<7) and are eligible for transplantation but didn't have transplantation yet

condition <- (m.CKD[, cycle] == 6 & m.pop[,"Sex"] == 1 & # if they have CKD stage 5 and males
                m.Diag.out[, "elig_transpl"] == 1 &  m.Diag.out[, "age_transpl_to.be"] > m.pop[,"Age"]) #if they didn't reach yet the age of their transplant

if(sum(condition) >0){
m.Mort[condition, ] <- pmax(mortality_by_age[condition, "P_death.wait.T.m"], mortality_by_age[condition, "all_cause_male"])
}

# For females who have CKD 6 and are eligible for transplantation but didn't have transplantation yet
# if they have CKD stage 6 and females
condition <- (m.CKD[, cycle] == 6 & m.pop[,"Sex"] ==0 & m.Diag.out[, "elig_transpl"] ==1 &  m.Diag.out[, "age_transpl_to.be"] > m.pop[,"Age"])

if(sum(condition)>0){
m.Mort[condition, ] <- pmax(mortality_by_age[condition, "P_death.wait.T.f"], mortality_by_age[condition, "all_cause_female"])   #if they didn't reach yet the age of their transplant
}

# For males who have CKD 6 and are not eligible for transplantation and are on dialysis
condition <- (m.CKD[, cycle] == 6 & m.pop[,"Sex"] ==1 & m.Diag.out[, "elig_transpl"] ==0)
if(sum(condition) >0){
m.Mort[condition, ] <- pmax(mortality_by_age[condition, "P_death.noT.m"], mortality_by_age[condition, "all_cause_male"])  # death for those on dialysis
}

# For females who have CKD 6 and are not eligible for transplantation
condition <- (m.CKD[, cycle] == 6 & m.pop[,"Sex"] ==0 & m.Diag.out[, "elig_transpl"] ==0)
if(sum(condition) >0){
m.Mort[condition, ] <- pmax(mortality_by_age[condition, "P_death.noT.f"], mortality_by_age[condition, "all_cause_female"])  # death for those on dialysis
}

# For any gender who had transplant this year
condition <- (m.CKD[, cycle] == 6 & m.Diag.out[, "age_transpl_to.be"] ==m.pop[,"Age"] & m.Diag.out[, "elig_transpl"] ==1)
if(sum(condition) >0){
m.Mort[condition, ] <- pmax(mortality_by_age[condition, "mort.T.Y1"], m.all_cause[condition]) # death for those who had transplantation during the last year
}

# For any gender who had successful transplant not this year
condition <- (m.CKD[, cycle] == 6 & m.Diag.out[, "age_transpl_to.be"] < m.pop[,"Age"] & m.Diag.out[, "elig_transpl"] ==1)
if(sum(condition) >0){
  m.Mort[condition, ] <- m.all_cause[condition] # all-cause mortality from the second year after transplantation
}

# For anyone else in other CKD stages (males)

# CKD 1
m.Mort[(m.CKD[, cycle] ==1 |m.CKD[, cycle] ==0) & m.pop[,"Sex"] ==1, ] <- mortality_by_age[(m.CKD[, cycle] ==1|m.CKD[, cycle] ==0) & m.pop[,"Sex"] ==1, "all_cause_male"]
m.Mort[(m.CKD[, cycle] ==1 |m.CKD[, cycle] ==0) & m.pop[,"Sex"] ==0, ] <- mortality_by_age[(m.CKD[, cycle] ==1|m.CKD[, cycle] ==0) & m.pop[,"Sex"] ==0, "all_cause_female"]
# CKD 2
m.Mort[m.CKD[, cycle] ==2 & m.pop[,"Sex"] ==1, ] <- pmax(mortality_by_age[m.CKD[, cycle] ==2 & m.pop[,"Sex"] ==1, "CKD2_m"],
                                                          m.all_cause[m.CKD[, cycle] ==2 & m.pop[,"Sex"] ==1])
m.Mort[m.CKD[, cycle] ==2 & m.pop[,"Sex"] ==0, ] <- pmax(mortality_by_age[m.CKD[, cycle] ==2 & m.pop[,"Sex"] ==0, "CKD2_f"],
                                                          m.all_cause[m.CKD[, cycle] ==2 & m.pop[,"Sex"] ==0])
# CKD 3
m.Mort[m.CKD[, cycle] ==3 & m.pop[,"Sex"] ==1, ] <- pmax(mortality_by_age[m.CKD[, cycle] ==3 & m.pop[,"Sex"] ==1, "CKD3_m"],
                                                          m.all_cause[m.CKD[, cycle] ==3 & m.pop[,"Sex"] ==1])
m.Mort[m.CKD[, cycle] ==3 & m.pop[,"Sex"] ==0, ] <- pmax(mortality_by_age[m.CKD[, cycle] ==3 & m.pop[,"Sex"] ==0, "CKD3_f"],
                                                          m.all_cause[m.CKD[, cycle] ==3 & m.pop[,"Sex"] ==0])
# CKD 4
m.Mort[m.CKD[, cycle] ==4 & m.pop[,"Sex"] ==1, ] <- pmax(mortality_by_age[m.CKD[, cycle] ==4 & m.pop[,"Sex"] ==1, "CKD4_m"],
                                                          m.all_cause[m.CKD[, cycle] ==4 & m.pop[,"Sex"] ==1])
m.Mort[m.CKD[, cycle] ==4 & m.pop[,"Sex"] ==0, ] <- pmax(mortality_by_age[m.CKD[, cycle] ==4 & m.pop[,"Sex"] ==0, "CKD4_f"],
                                                          m.all_cause[m.CKD[, cycle] ==4 & m.pop[,"Sex"] ==0])
# CKD 5
m.Mort[m.CKD[, cycle] ==5 & m.pop[,"Sex"] ==1, ] <- pmax(mortality_by_age[m.CKD[, cycle] ==5 & m.pop[,"Sex"] ==1, "CKD5_m"],
                                                          m.all_cause[m.CKD[, cycle] ==5 & m.pop[,"Sex"] ==1])
m.Mort[m.CKD[, cycle] ==5 & m.pop[,"Sex"] ==0, ] <- pmax(mortality_by_age[m.CKD[, cycle] ==5 & m.pop[,"Sex"] ==0, "CKD5_f"],
                                                          m.all_cause[m.CKD[, cycle] ==5 & m.pop[,"Sex"] ==0])
# Scenario only: mortality by PROPKD risk group, independent of CKD stage.
# Mort_mult_low applies to people with ADPKD and a PROPKD score <= 6, Mort_mult_high to a score > 6
# (both 1 in the base case). The score uses the person's true characteristics (sex, hypertension and
# first urological event before age 35, variant type), whether or not the variant is known.
# The multiplier scales the annual hazard in every state (all CKD stages, dialysis, waiting for and
# after transplantation): p' = 1 - (1 - p)^multiplier. Non-carrier relatives are not affected.
# Index cases without an identified variant get no points for variant type.
mm.lo <- if (exists("Mort_mult_low")) Mort_mult_low else 1
mm.hi <- if (exists("Mort_mult_high")) Mort_mult_high else 1
if (mm.lo != 1 || mm.hi != 1) {
  s.true <- m.pop[, "Sex"] + 2 * (m.pop[, "High_BP"] < 35) + 2 * (m.pop[, "Urol_event"] < 35) +
            4 * (m.pop[, "Mutation"] == 1) + 2 * (m.pop[, "Mutation"] == 2)
  adpkd <- if ("Has_mutation" %in% colnames(m.pop)) rep(TRUE, nrow(m.pop)) else m.pop[, "Mutation"] != 0
  mult <- ifelse(!adpkd, 1, ifelse(s.true > 6, mm.hi, mm.lo))
  m.Mort[, 1] <- 1 - (1 - m.Mort[, 1])^mult
}

# Assume everyone is dead at 100
m.Mort[m.pop[ ,"Age"]>=100,] <- 1

m.Mort

}

#######################################################

#' @details
#' This function implements the state transition and updates health states
#' @params
#' m.p: matrix of transition probabilities for each individual
#' m.Rand: matrix of individual random numbers
#' t: current cycle
#' @return a vector of new health states
f.samplev <- function (m.p, m.Rand, cycle) {

  lev <- 1:2 # 2 states
  U <- apply(m.p, 1, cumsum)

  if (any((U[2, ] - 1) > 1e-05)){
    stop("error in multinom: probabilities do not sum to 1")}

  rand <- rep(m.Rand[, "PROBS", cycle], rep(2, nrow(m.p)))
  new <- lev[1 + colSums(rand > U)]

  new

  return(new)

}

#' @details
#' This function returns annual eGFR decline for each person based on their mutation status
#' @params
#' pop - matrix with the population
#' PKD_mutation_age_sex: matrix with eGFR decline by mutation status
#' Param_sets: model parameters
#' @return a matrix with eGFR declines for each person depending on their stage and tolvaptan status

f.eGFR.decl <- function(m.pop, PKD_mutation_age_sex, Param_sets, p.set){

# Assuming that eGFR changes with the constant rate sample annual eGFR decline
i.eGFR.decl <- matrix(0, nrow(m.pop), ncol =3)
colnames(i.eGFR.decl) <- c("eGFR_dec", "eGFR_dec_T.St1.2", "eGFR_dec_T.St3.4")

# for those without tolvaptan treatment
for (N in 1:4) {
  # the eGFR decline based on mutation type if based on the Elhassan paper
  # Parameters for log-normal distribution of secondary variables
  median_eGFR <- PKD_mutation_age_sex["eGFR_decline_Param1", N]
  sigma <- PKD_mutation_age_sex["eGFR_decline_Param2", N]
  i.eGFR.decl[m.pop[,"Mutation"]==N, "eGFR_dec"] <- rlnorm(sum(m.pop[,"Mutation"]==N), meanlog = median_eGFR, sdlog = sigma)
}

#  Index cases without a conclusive genetic result (Has_mutation == 0, a proportion
# p_i_no_genetics of index cases) have Mutation == 0. They are given the age-related
# decline of the general population: minus the slope of the linear regression of eGFR on age
# fitted to van den Brand et al. (2011), Fig 1-2 (sheet "eGFR_by.age_healthy"), which is already
# in the parameter file as r_eGFRm_age.x.lm (males) and r_eGFRf_age.x.lm (females), i.e. about
# 0.91 and 0.92 ml/min/1.73m2 per year. This applies to INDEX cases only (recognised by the
# "Has_mutation" column): relatives with Mutation == 0 are non-carriers and keep zero decline.
if ("Has_mutation" %in% colnames(m.pop)) {
  no.mut <- m.pop[,"Mutation"] == 0
  i.eGFR.decl[no.mut, "eGFR_dec"] <- ifelse(m.pop[no.mut, "Sex"] == 1,
                                            -Param_sets[p.set, "r_eGFRm_age.x.lm"],
                                            -Param_sets[p.set, "r_eGFRf_age.x.lm"])
}

i.eGFR.decl[ ,"eGFR_dec_T.St1.2"] <- i.eGFR.decl[ ,"eGFR_dec"] - Param_sets[p.set, "Tolv_eGFR.dec_st2"]
i.eGFR.decl[ ,"eGFR_dec_T.St3.4"] <- i.eGFR.decl[ ,"eGFR_dec"] - Param_sets[p.set, "Tolv_eGFR.dec_st3.4"]
i.eGFR.decl[i.eGFR.decl <0] <- 0 # Replace negative values with zero; this is for relatives who do not have mutations and assumed to have no decline

i.eGFR.decl
}
