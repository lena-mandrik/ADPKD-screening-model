# Creating a matrix with random numbers for each individual for each parameter
#################################################################################################################################
#' @details
#' This function creates two matrices with random numbers based on population size with the uniform distribution
#' @param
#'  N.pop The number of people (1 row = 1 person).
#'  N.param The number of parameters (columns) for which random numbers are generated.
#' @return A matrix with dimensions N.pop x N.param, filled with random numbers.

f.m.Rand <- function(N.pop, N.param) {

    matrix_rand <- matrix(runif(N.pop * N.param), nrow = N.pop, ncol = N.param)

    matrix_rand
}

#' @details
#' This function creates arrays with random numbers based on population size with the uniform distribution
#' @param
#'  N.pop The number of people (1 row = 1 person).
#' @return An array with dimensions N.pop * N.param * t.horizon , filled with random numbers.

f.generate_random <- function(N.pop, t.horizon) {
  events <- c("Tolv.disc", "Mort", "PROBS", "US_test", "US_result")
  array(runif(N.pop * length(events) * (t.horizon+1)), dim = c(N.pop, length(events), t.horizon+1), dimnames = list(NULL, events, NULL))
}

# Generating parameter sets
#################################################################################################################################
#' @details
#' This function generates parameter sets for PSA from parameter distributions
#' @params
#' Params: Input parameter file containing mean value and distribution information for each model parameter.
#' N_sets: The number of PSA parameter sets to generate
#' @return sets of parameters for PSA. The first row contains mean parameter values for deterministic analysis.

f.generate_parameters <- function(Params, N.sets){

  #Set up matrix for parameter sets
  Param_sets <- matrix(0, ncol = N.sets, nrow = length(Params[,1]))
  rownames(Param_sets) <- rownames(Params)
  Param_sets[,1] <- Params[,"MEAN"]

  if(N.sets > 1){

    #Sample from Distribution 1=Beta; 2=Normal, 3= gamma, 4 = Log-normal, 5=Uniform, 6=Constant, 7 = truncated normal

    # Beta
    Param_sets[which(Params[, "DISTRIBUTION"] ==1),2:N.sets] <- rbeta(length(Param_sets[which(Params[, "DISTRIBUTION"] ==1),1])*(N.sets-1),
                                                                           shape1=Params[which(Params[, "DISTRIBUTION"] ==1), "PARAM1"],
                                                                           shape2=Params[which(Params[, "DISTRIBUTION"] ==1), "PARAM2"])
    # Normal
    Param_sets[which(Params[, "DISTRIBUTION"] ==2),2:N.sets] <- rnorm(length(Param_sets[which(Params[, "DISTRIBUTION"] ==2),1])*(N.sets-1),
                                                                           mean=Params[which(Params[, "DISTRIBUTION"] ==2), "PARAM1"],
                                                                           sd=Params[which(Params[, "DISTRIBUTION"] ==2), "PARAM2"])
    # Gamma
    Param_sets[which(Params[, "DISTRIBUTION"] ==3),2:N.sets] <- rgamma(length(Param_sets[which(Params[, "DISTRIBUTION"] ==3),1])*(N.sets-1),
                                                                            shape=Params[which(Params[, "DISTRIBUTION"] ==3), "PARAM1"],
                                                                            scale=Params[which(Params[, "DISTRIBUTION"] ==3), "PARAM2"])
    # Log normal
    Param_sets[which(Params[, "DISTRIBUTION"] ==4),2:N.sets] <- rlnorm(length(Param_sets[which(Params[, "DISTRIBUTION"] ==4),1])*(N.sets-1),
                                                                            meanlog=Params[which(Params[, "DISTRIBUTION"]==4), "PARAM1"],
                                                                            sdlog=Params[which(Params[, "DISTRIBUTION"] ==4), "PARAM2"])
    # Uniform
    Param_sets[which(Params[, "DISTRIBUTION"] ==5),2:N.sets] <- runif(length(Param_sets[which(Params[, "DISTRIBUTION"] ==5),1])*(N.sets-1),
                                                                           min=Params[which(Params[, "DISTRIBUTION"] ==5), "PARAM1"],
                                                                           max=Params[which(Params[, "DISTRIBUTION"] ==5), "PARAM2"])

    # Constant
    Param_sets[which(Params[, "DISTRIBUTION"] ==6),2:N.sets] <- Param_sets[which(Params[, "DISTRIBUTION"] ==6),1]

    # For utilities adjust that multipliers are lower in more advanced stages
    # This is truncated normal

    # multipliers by stage
    # Truncated to the previous stage

    Param_sets["u_hemo_dial",2:N.sets] <- f.rtruncnorm((N.sets-1), a=0, b=Param_sets["u_st.5",2:N.sets], mean=Params["u_hemo_dial", "PARAM1"],
                                                           sd=Params["u_hemo_dial", "PARAM2"])
    Param_sets["u_transpl",2:N.sets] <- f.rtruncnorm((N.sets-1), a=Param_sets["u_hemo_dial",2:N.sets], b=1, mean=Params["u_transpl", "PARAM1"],
                                                                sd=Params["u_transpl", "PARAM2"]) #better than for dialysis

    Param_sets["scr_invite",2:N.sets] <- f.rtruncnorm((N.sets-1), a=0, b=1, mean=Params["scr_invite", "PARAM1"],
                                                              sd=Params["scr_invite", "PARAM2"])
    Param_sets["scr_uptake",2:N.sets] <- f.rtruncnorm((N.sets-1), a=0, b=1, mean=Params["scr_uptake", "PARAM1"],
                                                               sd=Params["scr_uptake", "PARAM2"])

  }

  Param_sets <- t(Param_sets)

  Param_sets

}


############################################################
#' @details
#' This function is to sample from beta distribution the parameters related to dialysis by age
#'  It also samples mortality by age and sex for people in other CKD stages
#'  And mortality in the first year after transplant
#' @params
#' par.Dialysis.by.age -  matrix with the parameters
#' deterministic - TRUE: use the expected value shape1/(shape1+shape2) of every Beta distribution
#'                 (no random number is drawn); FALSE: sample from the Beta (PSA).
#'                 Default: TRUE for parameter set 1 (the mean set, used for the deterministic
#'                 analysis AND as set 1 of the PSA), FALSE for all other sets.
#'
#' @return
#'Matrix with parameters by age from 18 to 100 years
#'

f.Param.Dial <- function(par.Dialysis.by.age, Death.All.cause, Death.HR, Param_sets, p.set,
                         deterministic = (p.set == 1)){

f.beta <- function(shape1, shape2) {
  if (deterministic) shape1 / (shape1 + shape2) else rbeta(1, shape1 = shape1, shape2 = shape2)
}

# For Dialysis related parameters
P_dial.noT <- rep(1, 101)
m.Param.Dial <- cbind(P_dial.noT, Death.All.cause, Death.All.cause)
colnames(m.Param.Dial) <- c("P_dial.noT", "P_death.wait.T.m", "P_death.wait.T.f", "P_death.noT.m", "P_death.noT.f")

# For probability not be eligible for kidney transplant
m.Param.Dial[1:20,"P_dial.noT"] <- f.beta(shape1= par.Dialysis.by.age["20","P_dial.noT_PARM1"], shape2= par.Dialysis.by.age["20","P_dial.noT_PARM2"])
m.Param.Dial[21:40,"P_dial.noT"] <- f.beta(shape1= par.Dialysis.by.age["40","P_dial.noT_PARM1"], shape2= par.Dialysis.by.age["40","P_dial.noT_PARM2"])
m.Param.Dial[41:60,"P_dial.noT"] <- f.beta(shape1= par.Dialysis.by.age["60","P_dial.noT_PARM1"], shape2= par.Dialysis.by.age["60","P_dial.noT_PARM2"])
m.Param.Dial[61:70,"P_dial.noT"] <- f.beta(shape1= par.Dialysis.by.age["70","P_dial.noT_PARM1"], shape2= par.Dialysis.by.age["70","P_dial.noT_PARM2"])
# Assume no one is eligible for transplant if 70 yo or above

# Annual probability of death on dialysis if on waiting list for transplant
m.Param.Dial[1:20,"P_death.wait.T.m"] <- m.Param.Dial[1:20,"P_death.wait.T.f"] <- f.beta(shape1= par.Dialysis.by.age["20","P_death.wait.T_PARM1"], shape2= par.Dialysis.by.age["20","P_death.wait.T_PARM2"])
m.Param.Dial[21:40,"P_death.wait.T.m"] <- m.Param.Dial[21:40,"P_death.wait.T.f"] <- f.beta(shape1= par.Dialysis.by.age["40","P_death.wait.T_PARM1"], shape2= par.Dialysis.by.age["40","P_death.wait.T_PARM2"])
m.Param.Dial[41:60,"P_death.wait.T.m"] <- m.Param.Dial[41:60,"P_death.wait.T.f"] <- f.beta(shape1= par.Dialysis.by.age["60","P_death.wait.T_PARM1"], shape2= par.Dialysis.by.age["60","P_death.wait.T_PARM2"])
m.Param.Dial[61:70,"P_death.wait.T.m"] <- m.Param.Dial[61:70,"P_death.wait.T.f"] <- f.beta(shape1= par.Dialysis.by.age["70","P_death.wait.T_PARM1"], shape2= par.Dialysis.by.age["70","P_death.wait.T_PARM2"])

# Consider the largest mortality (either ESRD or all cause)
max_mort_wait_m <- pmax(rep(m.Param.Dial[70, "P_death.wait.T.m"], length.out = 31),
                        m.Param.Dial[71:101, "P_death.wait.T.m"])

max_mort_wait_f <- pmax(rep(m.Param.Dial[70, "P_death.wait.T.f"], length.out = 31),
                        m.Param.Dial[71:101, "P_death.wait.T.f"])

m.Param.Dial[71:101,"P_death.wait.T.m"] <- max_mort_wait_m
m.Param.Dial[71:101,"P_death.wait.T.f"] <- max_mort_wait_f

# Annual probability of death on dialysis  if not eligible for transplant
m.Param.Dial[1:20,"P_death.noT.m"] <- m.Param.Dial[1:20,"P_death.noT.f"] <- f.beta(shape1= par.Dialysis.by.age["20","P_death.noT_PARM1"], shape2= par.Dialysis.by.age["20","P_death.noT_PARM2"])
m.Param.Dial[21:40,"P_death.noT.m"] <- m.Param.Dial[21:40,"P_death.noT.f"] <- f.beta(shape1= par.Dialysis.by.age["40","P_death.noT_PARM1"], shape2= par.Dialysis.by.age["40","P_death.noT_PARM2"])
m.Param.Dial[41:60,"P_death.noT.m"] <- m.Param.Dial[41:60,"P_death.noT.f"] <- f.beta(shape1= par.Dialysis.by.age["60","P_death.noT_PARM1"], shape2= par.Dialysis.by.age["60","P_death.noT_PARM2"])
m.Param.Dial[61:70,"P_death.noT.m"] <- m.Param.Dial[61:70,"P_death.noT.f"] <- f.beta(shape1= par.Dialysis.by.age["70","P_death.noT_PARM1"], shape2= par.Dialysis.by.age["70","P_death.noT_PARM2"])

# Consider the largest mortality (either ESRD or all cause)
max_nT.mort_m <- pmax(rep(m.Param.Dial[70, "P_death.noT.m"], length.out = 31),
                        m.Param.Dial[71:101, "P_death.noT.m"])

max_nT.mort_f <- pmax(rep(m.Param.Dial[70, "P_death.noT.f"], length.out = 31),
                        m.Param.Dial[71:101, "P_death.noT.f"])

m.Param.Dial[71:101,"P_death.noT.m"] <- max_nT.mort_m
m.Param.Dial[71:101,"P_death.noT.f"] <- max_nT.mort_f

# For mortality in the first year after transplantation
# Assume the mortality in the years 2 and after is the same as age and sex specific mortality
mort.T.Y1 <- rep(Param_sets[p.set, "P.Mort.T.50"], 101)
# apply HR by age relative to those aged 50yo or younger
mort.T.Y1[51:60] <- mort.T.Y1[51:60]*Param_sets[p.set, "HR.Mort.T.50_59"]
mort.T.Y1[61:70] <- mort.T.Y1[61:70]*Param_sets[p.set, "HR.Mort.T.60_69"]
mort.T.Y1[71:80] <- mort.T.Y1[71:80]*Param_sets[p.set, "HR.Mort.T.70_79"]
mort.T.Y1[81:101] <- mort.T.Y1[81:101]*Param_sets[p.set, "HR.Mort.T.80"]

# Adjust mortality by HR
m.CKD2 <- rbind(Death.All.cause[1:65, ] * Death.HR[Death.HR[, "Stage"] == 2, "HR_up65"],
  Death.All.cause[66:101, ] * Death.HR[Death.HR[, "Stage"] == 2, "HR_ab65"])
m.CKD2[m.CKD2>1] <-1

m.CKD3 <- rbind(Death.All.cause[1:65, ] * Death.HR[Death.HR[, "Stage"] == 3, "HR_up65"],
                Death.All.cause[66:101, ] * Death.HR[Death.HR[, "Stage"] == 3, "HR_ab65"])
m.CKD3[m.CKD3>1] <-1

m.CKD4 <- rbind(Death.All.cause[1:65, ] * Death.HR[Death.HR[, "Stage"] == 4, "HR_up65"],
                Death.All.cause[66:101, ] * Death.HR[Death.HR[, "Stage"] == 4, "HR_ab65"])
m.CKD4[m.CKD4>1] <-1

m.CKD5 <- rbind(Death.All.cause[1:65, ] * Death.HR[Death.HR[, "Stage"] == 5, "HR_up65"],
                Death.All.cause[66:101, ] * Death.HR[Death.HR[, "Stage"] == 5, "HR_ab65"])
m.CKD5[m.CKD5>1] <-1

# Combine all mortality outputs in one matrix
m.Death <- cbind(m.Param.Dial, mort.T.Y1, Death.All.cause, m.CKD2, m.CKD3, m.CKD4, m.CKD5)

colnames(m.Death) <- c(colnames(m.Param.Dial), "mort.T.Y1", colnames(Death.All.cause), "CKD2_m", "CKD2_f", "CKD3_m", "CKD3_f",
                       "CKD4_m", "CKD4_f", "CKD5_m", "CKD5_f")

# Return the outputs
m.Death

}
