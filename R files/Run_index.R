#' Run microsimulation model for index cases with CKD progression
#'
#' @description
#' This function runs an individual-level microsimulation model for a cohort of index cases,
#' simulating disease progression, treatment pathways, and survival over time. The model tracks
#' annual changes in eGFR, CKD stage transitions, mortality, and key clinical events such as
#' initiation and discontinuation of tolvaptan, dialysis eligibility, and kidney transplantation.
#'
#' Screening, genetic testing, and treatment eligibility are incorporated based on scenario-specific
#' assumptions and parameter inputs. Individual trajectories are updated in annual cycles until
#' death or the end of the time horizon.
#'
#' @details
#' The function:
#' \itemize{
#' \item Initialises individual-level state matrices (eGFR, CKD stage, survival, treatment status)
#' \item Simulates screening, genetic testing, and mutation awareness
#' \item Updates mortality and disease progression in annual cycles
#' \item Models eligibility, initiation, and discontinuation of tolvaptan treatment
#' \item Tracks key clinical outcomes (e.g. ESRD, dialysis eligibility, transplantation, death)
#' \item Updates eGFR trajectories conditional on treatment and disease state
#' \item Computes summary outcomes using \code{f.outcomes}
#' }
#'
#' @param m.pop.index Data frame of baseline characteristics for index population
#' @param a.Rand Matrix/array of random numbers for stochastic sampling
#' @param t.transplant Time to transplant (or distribution-derived values)
#' @param i.eGFR.decl Individual-level eGFR decline parameters
#' @param Tolv_elig Indicator for tolvaptan eligibility criteria (either 1  - based on CKD stage or 2 - based on either CKD stage or genetic risk)
#' @param PKD_mutation_age_sex Parameters related to PKD mutation
#' @param Param_sets Matrix of model parameters
#' @param p.Dial.Death Transition probabilities for mortality in different states and dialysis
#' @param t.horizon Time horizon (number of cycles)
#' @param m.Rand.ind Individual-level random draws for screening and events
#' @param p.set Index of parameter set used
#' @param Screening.sc Screening scenario indicator
#'
#' @return
#' A list of model outputs depending on \code{run_mode}, which may include:
#' \itemize{
#' \item \code{m.Diag.out}: Matrix of individual-level clinical outcomes
#' \item \code{m.pop.index}: Simulated population with updated population characteristics
#' \item \code{m.Out}: Aggregated outcomes (costs, effects)
#' \item \code{m.M}: Survival matrix (alive/dead states over time)
#' \item Additional matrices (eGFR, CKD, PROPKD) in testing mode
#' }
#'
#' @seealso \code{f.Prob}, \code{f.samplev}, \code{f.outcomes}
#'
f.run.index <- function(m.pop.index, a.Rand = a.Rand.i, t.transplant =t.transplant, i.eGFR.decl=i.eGFR.decl,
                        Tolv_elig, PKD_mutation_age_sex, Param_sets, p.Dial.Death,
                        t.horizon, m.Rand.ind, p.set, Screening.sc, Tolv_stop = NULL){

  # One stopping rule for the whole analysis. There is NO
  # default value: if the argument is not supplied, the global `Tolv_stop` set in the Rmd is used,
  # and the rule used is returned with the results so that summary_outcomes.R can check that
  # index cases and relatives of every scenario were run with the same rule.
  if (is.null(Tolv_stop)) {
    if (!exists("Tolv_stop", envir = .GlobalEnv)) stop("Tolv_stop is not defined: set Tolv_stop (1, 2 or 3) in the main script.")
    Tolv_stop <- get("Tolv_stop", envir = .GlobalEnv)
  }
  if (length(Tolv_stop) != 1 || !Tolv_stop %in% 1:3) stop("Tolv_stop must be 1, 2 or 3.")
  # Tolv_stop - tolvaptan STOPPING rule. Fully independent of the INITIATION
  # criteria (Tolv_elig): Tolv_elig decides who starts treatment; Tolv_stop
  # decides how people already on treatment stop.
  #   1 (BASECASE, "suggested"): stop when eGFR <= 15 (kidney failure).
  #   2 ("current"): trial-based probabilistic discontinuation only
  #     (Tolv_disc_Y1..Y4 by age group and year on treatment); NOT linked to eGFR.
  #   3 (SCENARIO, "both"): rules 1 and 2 apply together.
  # Transplant and death stop treatment under every option.
  # Once on treatment, patients continue through CKD stage 4 (activating the
  # stage 3-4 treatment effect eGFR_dec_T.St3.4) until the stopping rule fires.

# Create the matrices to track different intermediary outcomes and processes
m.eGFR <- m.CKD <- m.Tolv <- m.PROPKD <- matrix(0, nrow=nrow(m.pop.index), ncol= t.horizon+1)
m.M <- matrix(NA, nrow=nrow(m.pop.index), ncol= t.horizon+1)

# Add a matrix with diagnosed outcomes
Diag.out <- c("age.tolv", "yr_tolv", "age.disc.tolv", "elig_transpl", "age_transpl_to.be", "age_transpl_act",
              "age_ESRD", "age_dial_elig", "age.death")
m.Diag.out <- matrix(0, nrow = nrow(m.pop.index), ncol = length(Diag.out))
colnames(m.Diag.out) <- Diag.out

# Assign the indicators for the first year
m.eGFR[,1] <- m.pop.index[,"eGFR"] #for the 0 cycle use the baseline population values
m.CKD[,1] <- m.pop.index[,"CKD_stage"] #for the 0 cycle use the baseline population values
m.M[, 1] <- 1 #Everyone is alive at time 0

# Assign PROPKD score depending whether on screening scenario (i.e. whether they know their genetic status or not)
# Define who have been invited

scr_invite_p <- if (Screening.sc==2) 1 else Param_sets[p.set, "scr_invite"] # organised screening: everyone eligible is proposed screening
m.pop.index[ ,"Invited"] <- (m.Rand.ind[ , "invited"] < scr_invite_p)*(Screening.sc!=0) # 0 -no screening, return 1 if screening and 0 if no screening

# Scenario: only index cases younger than Index_max_age at diagnosis are offered testing
# (base case Inf = no age limit)
index.max.age <- if (exists("Index_max_age")) Index_max_age else Inf
m.pop.index[ ,"Invited"] <- m.pop.index[ ,"Invited"] * (m.pop.index[ ,"Age_0"] < index.max.age)

# Define who have been screened
m.pop.index[ ,"Screened"] <- (m.Rand.ind[ , "screened"] < Param_sets[p.set, "scr_uptake"] & m.pop.index[ ,"Invited"]==1)*1
# Assume that the uptake - proportion of people who agreed to be tested from those who were proposed - is the same in opportunistic and organised screening

# Index cases know their mutation
# The cases who know their mutation are those who attended the screening and whose test resulted in True positive
# Assume that there are no false positive

if (!exists("apply_gen_test_sens")) apply_gen_test_sens <- TRUE

m.pop.index[ ,"Mutation_known"] <- if (apply_gen_test_sens) {
  (m.pop.index[ ,"Screened"]==1 & m.pop.index[ ,"Has_mutation"]==1 &
     m.Rand.ind[,"Sens.gen.test"] < Param_sets[p.set, "Sens.gen.test.i"])
} else {
  (m.pop.index[ ,"Screened"]==1 & m.pop.index[ ,"Has_mutation"]==1)
}

# Mark those who were already with kidney failure from the start
m.Diag.out[m.pop.index[ ,"eGFR"]< 15,"age_ESRD"] <- m.pop.index[m.pop.index[ ,"eGFR"]< 15,"Age_0"]
m.Diag.out[m.pop.index[ ,"eGFR"] < 7,"age_dial_elig"] <- m.pop.index[m.pop.index[ ,"eGFR"] < 7,"Age_0"]

# Add a model with annual cycles
for (cycle in 1:t.horizon){

  # Update individual probabilities to die or survive that year
  m.p <- f.Prob(p.Dial.Death, m.M[,cycle], m.pop.index, m.Diag.out, m.CKD, cycle)

  # Sample the next health state based on the transition probabilities
  m.M[, cycle+1] <- f.samplev(m.p, a.Rand, cycle)

  # Record death
  m.Diag.out[(m.M[ , cycle+1]==2 & m.M[ ,cycle]!=2),"age.death"] <- m.pop.index[(m.M[ , cycle+1]==2 & m.M[ ,cycle]!=2),"Age"]

  # For those who are alive, define how their state deteriorates (NHD)
  # Update PROPKD score
  # PROPKD score only exists for those who have their mutation known
  m.PROPKD[ ,cycle+1] <- (m.pop.index[, "Sex"] + # 1 point if male
                            (m.pop.index[, "High_BP"] < 35 & m.pop.index[, "High_BP"] < m.pop.index[, "Age"])*2 + # high BP before age 35
                            (m.pop.index[, "Urol_event"] < 35 & m.pop.index[, "Urol_event"] < m.pop.index[, "Age"])*2 + # first urological event before age 35
                            (m.pop.index[, "Mutation_type"] ==1)*4 + # PKD1 truncating
                            (m.pop.index[, "Mutation_type"] ==2)*2) * # PKD1 non-truncating
                            (m.M[ ,cycle+1] !=2) * m.pop.index[ ,"Mutation_known"] # alive and mutation known

   # Assume that those who discontinue tolvaptan will not restart the treatment
   # based on https://www.ukkidney.org/sites/default/files/FINAL%20VERSION%20-%20UKKA%20Tolvaptan%20commentary%20-%20March%202024_1.pdf
    Tolv_stage <- (((m.CKD[,cycle]==2 | m.CKD[,cycle]==3) & i.eGFR.decl[,"eGFR_dec"]>3 & cycle>3) &
                        (m.Diag.out[ ,"age_transpl_to.be"] > m.pop.index[, "Age"] | # quit if they get a transplant
                           m.Diag.out[ ,"age_transpl_to.be"]==0) & #eligible if don't get transplant
                        m.Diag.out[ ,"age.disc.tolv"]==0 & #eligible if did not discontinue
                        m.M[ ,cycle] != 2)*1 # 1 - alive, 2 -dead

    # PROPKD score > PROPKD_cut; base case PROPKD_cut = 6, i.e. score > 6 (high-risk group 7-9).
    # Crit2_strict = TRUE (scenario) also requires age < 55 and eGFR decline >= 3 ml/min/year.
    propkd.cut <- if (exists("PROPKD_cut")) PROPKD_cut else 6
    crit2.strict <- exists("Crit2_strict") && isTRUE(Crit2_strict)
    Tolv_PROPKD <- (m.PROPKD[ ,cycle+1] > propkd.cut &
                          (!crit2.strict | (m.pop.index[,"Age"] < 55 &
                                            i.eGFR.decl[,"eGFR_dec"] >= 3 & cycle > 1)) &
                          m.eGFR[ ,cycle] >=30 &
                          (m.Diag.out[ ,"age_transpl_to.be"] > m.pop.index[, "Age"] |m.Diag.out[ ,"age_transpl_to.be"]==0) &
                          m.Diag.out[ ,"age.disc.tolv"]==0 &
                          m.M[, cycle+1] !=2)*1 # Assume that if they had kidney transplant they are not eligible for tolvaptan anymore

    # Criterion 2 as coded above (Tolv_PROPKD): PROPKD score > 6 and eGFR >= 30 ml/min/1.73 m2

    if(Tolv_elig == 1){ # if Tolvaptan is prescribed only by CKD stage (Criterion 1)
      m.Tolv[ ,cycle+1] <- Tolv_stage
      } else if(Tolv_elig == 2){ # if Tolvaptan is prescribed by PROPKD score (Criterion 2)
        m.Tolv[ ,cycle+1] <- (Tolv_stage | Tolv_PROPKD)*1
      }

    # Continuation: the criteria above apply to NEW starts. Anyone already on
    # treatment stays on it - regardless of current CKD stage - until they
    # discontinue (stopping rule below), receive a transplant, or die.
    Tolv_cont <- (m.Tolv[ ,cycle]==1 &
                  m.Diag.out[ ,"age.disc.tolv"]==0 &
                  (m.Diag.out[ ,"age_transpl_to.be"] > m.pop.index[, "Age"] | m.Diag.out[ ,"age_transpl_to.be"]==0) &
                  m.M[ ,cycle+1] != 2)*1
    m.Tolv[ ,cycle+1] <- pmax(m.Tolv[ ,cycle+1], Tolv_cont)

  # Count years on tolvaptan
  # Increase the years on tolvaptan for everyone who had their first year
  m.Diag.out[ ,"yr_tolv"][m.Diag.out[ ,"yr_tolv"]>=1 & (m.Tolv[ ,cycle+1]==1 & m.M[ ,cycle] !=2)] <- m.Diag.out[ ,"yr_tolv"][m.Diag.out[ ,"yr_tolv"]>=1 & (m.Tolv[ ,cycle+1]==1 & m.M[ ,cycle] !=2)] +1
  # Record their first year
  m.Diag.out[ ,"yr_tolv"][m.Tolv[ ,cycle+1]==1 & m.Tolv[ ,cycle]!=1] <-1

  # Record age when a person started tolvaptan treatment
  m.Diag.out[m.Tolv[ ,cycle+1]==1 & m.Tolv[ ,cycle]!=1,"age.tolv"] <- m.pop.index[m.Tolv[ ,cycle+1]==1 & m.Tolv[ ,cycle]!=1,"Age"]

  # Calculate current eGFR based on the sampled eGFR decline for each individual
  # depending on the mutation type (i.eGFR.decl) and the tolvaptan treatment
  m.eGFR[, cycle+1] <- (m.eGFR[, cycle] -
    ifelse(m.Tolv[, cycle] == 0,
           i.eGFR.decl[,"eGFR_dec"],
           ifelse(m.CKD[, cycle] %in% c(1,2),
                  i.eGFR.decl[,"eGFR_dec_T.St1.2"],
                  i.eGFR.decl[,"eGFR_dec_T.St3.4"])))*(m.M[, cycle+1] != 2)

  # This will assign eGFR ==0 to everyone who died

  # Negative eGFR values are reassigned to an arbitrary small positive value (so that they are not 0)
  m.eGFR[m.eGFR[,cycle+1] <0, (cycle+1)] <- 0.1
  m.eGFR[(m.Diag.out[,"age_transpl_to.be"] < m.pop.index[, "Age"] & m.Diag.out[,"age_transpl_to.be"]>0), (cycle+1)] <- 108.143 # those who had transplant, will have eGFR of 108 but remain in the CKD =6 for post-transplant mortality
  # Remember that CKD ==6 now will include dead

  # Capture the CKD stage
  m.CKD[m.eGFR[,(cycle+1)] >= 90, (cycle+1)] <- 1
  m.CKD[m.eGFR[,(cycle+1)] < 90 & m.eGFR[,(cycle+1)]>= 60, (cycle+1)] <- 2
  m.CKD[m.eGFR[,(cycle+1)] < 60 & m.eGFR[,(cycle+1)]>= 30, (cycle+1)] <- 3
  m.CKD[m.eGFR[,(cycle+1)] < 30 & m.eGFR[,(cycle+1)]>= 15, (cycle+1)] <- 4
  m.CKD[m.eGFR[,(cycle+1)] <15 & m.eGFR[,(cycle+1)] >=7, (cycle+1)] <- 5 # CKD 5 without a transplant or dialysis
  m.CKD[(m.eGFR[,(cycle+1)] < 7) & m.eGFR[,(cycle+1)] >0, (cycle+1)] <- 6
  m.CKD[(m.Diag.out[,"age_transpl_to.be"] < m.pop.index[, "Age"] & m.Diag.out[,"age_transpl_to.be"]>0 & m.eGFR[,(cycle+1)] >0), (cycle+1)] <- 6
  # those who had transplant, will have eGFR of 108 but remain in the CKD =6 for post-transplant mortality

  # Because all of the index cases are diagnosed and accumulate costs by eGFR level,
  # no additional surveillance costs are included (eGFR-based costs already include surveillance)

  # Assume those who get transplant get eGFR ==108. This would not impact any outcomes and simply assume that costs based on eGFR will be 0

  esrd.now <- m.eGFR[,cycle+1] < 15 & m.eGFR[,cycle+1] > 0 & m.eGFR[,cycle] >= 15 & (m.M[,cycle+1] != 2)
  m.Diag.out[esrd.now,"age_ESRD"] <- m.pop.index[esrd.now,"Age"]
  m.Diag.out[m.eGFR[,cycle+1] < 7 & m.eGFR[,cycle+1] >0 & m.eGFR[,cycle] >= 7,"age_dial_elig"] <- m.pop.index[m.eGFR[,cycle+1] < 7 & m.eGFR[,cycle+1] >0  & m.eGFR[,cycle] >= 7,"Age"]

  # For those who have CKD 6 (eGFR <7) sample whether they are eligible for kidney transplant
  # A person reaches kidney failure -  waits - starts dialysis - later may get transplanted.
  # So CKD ==6 doesn't automatically mean that they get dialysis or transplant

  # Transplant eligibility and the transplant date are assessed ONLY in the cycle
  # in which a person first reaches kidney failure (eGFR falls below 7), or in cycle 1 for people
  # who already start with eGFR < 7.
  new.KF <- (m.eGFR[,cycle+1] < 7 & m.eGFR[,cycle+1] > 0 & m.eGFR[,cycle] >= 7) |
            (cycle == 1 & m.eGFR[,1] < 7 & m.eGFR[,1] > 0)

m.Diag.out[, "elig_transpl"] <- ifelse(
    m.Diag.out[, "elig_transpl"] == FALSE, # Only assess if not already eligible
    ((1 - p.Dial.Death[m.pop.index[,"Age"]+1, "P_dial.noT"]) > m.Rand.ind[, "Elig_transpl"]) &
      new.KF & # Assess eligibility when they first reach CKD6
      (m.M[, cycle+1] != 2), # Alive individuals
    m.Diag.out[, "elig_transpl"] # Keep existing eligibility value
  )

  # If index case is eligible for kidney transplant, sample age the transplant is received
  # Sample at the time when patient just moves to stage 6
  # time of transplant is sampled from a distribution even in a deterministic model
  m.Diag.out[, "age_transpl_to.be"] <- floor(ifelse(
  m.Diag.out[, "age_transpl_to.be"] == FALSE,  # condition
  new.KF *
    m.Diag.out[, "elig_transpl"] *
    (m.pop.index[ ,"Age"] + t.transplant),     # yes
  m.Diag.out[, "age_transpl_to.be"]            # no
))

  #########################################################
  # Define who discontinue tolvaptan
  # Retrieve individual probabilities on discontinuing tolvaptan during the cycle t
  # NICE used this treatment discontinuation plus discontinuation if someone progressed to ESRD
  i.Tolv.disc <- Param_sets[p.set, "Tolv_disc_Y1_51y"]*(m.pop.index[,"Age"]>50)*(m.Diag.out[ ,"yr_tolv"]==1) +
    Param_sets[p.set, "Tolv_disc_Y1_50y"]*(m.pop.index[,"Age"]<=50)*(m.Diag.out[ ,"yr_tolv"]==1) +
    Param_sets[p.set, "Tolv_disc_Y2_51y"]*(m.pop.index[,"Age"]>50)*(m.Diag.out[ ,"yr_tolv"]==2) +
    Param_sets[p.set, "Tolv_disc_Y2_50y"]*(m.pop.index[,"Age"]<=50)*(m.Diag.out[ ,"yr_tolv"]==2) +
    Param_sets[p.set, "Tolv_disc_Y3_51y"]*(m.pop.index[,"Age"]>50)*(m.Diag.out[ ,"yr_tolv"]==3) +
    Param_sets[p.set, "Tolv_disc_Y3_50y"]*(m.pop.index[,"Age"]<=50)*(m.Diag.out[ ,"yr_tolv"]==3) +
    Param_sets[p.set, "Tolv_disc_Y4"]*(m.Diag.out[ ,"yr_tolv"]>3)

  # In the end of the cycle, assign as discontinued to those who discontinue tolvaptan based on probabilities
  # This is not the same as not being eligible for tolvaptan (because of age or death)

  # Stopping rule, selected by Tolv_stop:
  #  1 - eGFR <= 15 only; 2 - probabilistic only; 3 - both
  stop_eGFR <- (Tolv_stop %in% c(1, 3)) & (m.eGFR[, cycle+1] <= 15)
  stop_prob <- (Tolv_stop %in% c(2, 3)) & (i.Tolv.disc > a.Rand[ , "Tolv.disc", cycle+1])
  tolv_disc_criteria <- (stop_eGFR | stop_prob) & m.Tolv[ ,cycle+1]==1
  m.Diag.out[tolv_disc_criteria ==1,"age.disc.tolv"] <- m.pop.index[tolv_disc_criteria ==1,"Age"]

  # Update parameters in the end of the cycle
  # Update Age (for those who are alive)
  m.pop.index[(m.M[ ,cycle+1] !=2), "Age"] <- m.pop.index[(m.M[ ,cycle+1] !=2), "Age"] +1
} #loop for the cycles

# Record the age of transplant for those who actually had it before they died
m.Diag.out[m.Diag.out[ ,"age_transpl_to.be"] <= m.Diag.out[ ,"age.death"],"age_transpl_act"] <- m.Diag.out[m.Diag.out[ ,"age_transpl_to.be"] <= m.Diag.out[ ,"age.death"],"age_transpl_to.be"]

# Calculate the outcomes for each year of the model
# The outcomes are calculated per population at the model start
m.Out <- f.outcomes(Param_sets, m.Diag.out, m.M, m.pop.index, m.eGFR, m.CKD, v.dwe, v.dwc, t.horizon, p.set)

# Return (define the outputs)
results <- switch(run_mode,
                  Deterministic = list(m.Diag.out=m.Diag.out,
                                 m.pop.index=m.pop.index,
                                 m.Out = m.Out,
                                 m.M= m.M),
                  Testing = list(m.Diag.out=m.Diag.out,
                                 m.pop.index=m.pop.index,
                                 m.Out = m.Out,
                                 m.M= m.M,
                                 m.eGFR=m.eGFR,
                                 m.PROPKD=m.PROPKD,
                                 m.CKD=m.CKD),
                  PSA =list(m.Diag.out=m.Diag.out,
                            m.pop.index=m.pop.index,
                            m.Out = m.Out))  # m.Out is required to collect PSA costs/QALYs

# stopping rule actually used (checked across scenarios and populations in summary_outcomes.R)
results$Tolv_stop <- Tolv_stop

results
}
