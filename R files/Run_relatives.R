#' Run microsimulation model for relatives of index cases with CKD progression
#'
#' @description
#' This function runs an individual-level microsimulation model for relatives of index cases,
#' simulating disease progression, treatment pathways, and survival over time. Relatives are
#' linked to index cases and may be invited to genetic testing depending on whether the index
#' case has a known mutation. The model tracks annual changes in eGFR, CKD stage transitions,
#' mortality, and key clinical events such as initiation and discontinuation of tolvaptan,
#' dialysis eligibility, and kidney transplantation.
#'
#' Screening and mutation awareness are determined through cascade testing from index cases.
#' Individual trajectories are updated in annual cycles until death or the end of the time horizon.
#'
#' @details
#' The function:
#' \itemize{
#' \item Links relatives to corresponding index cases and determines eligibility for screening
#' \item Simulates genetic testing uptake and mutation awareness in relatives
#' \item Initialises individual-level state matrices (eGFR, CKD stage, survival, treatment status)
#' \item Updates mortality and disease progression in annual cycles
#' \item Models eligibility, initiation, and discontinuation of tolvaptan treatment
#' \item Tracks key clinical outcomes (e.g. ESRD, dialysis eligibility, transplantation, death)
#' \item Updates eGFR trajectories conditional on treatment, mutation status, and disease state
#' \item Computes summary outcomes using \code{f.outcomes}
#' }
#'
#' @param m.pop.rel matrix of baseline characteristics for relatives of index cases
#' @param m.pop.index matrix of index case characteristics used to determine cascade screening eligibility
#' @param a.Rand Array/matrix of random numbers for stochastic sampling
#' @param t.transplant Time to kidney transplantation after eligibility (or distribution-based input)
#' @param i.eGFR.decl Individual-level eGFR decline parameters under different treatment states
#' @param Tolv_elig Indicator defining tolvaptan eligibility criteria (CKD-based or CKD + PROPKD-based)
#' @param PKD_mutation_age_sex Parameters related to PKD mutation effects and age/sex interactions
#' @param Param_sets Matrix of model parameter sets (probabilities, costs, treatment effects)
#' @param p.Dial.Death Matrix of transition probabilities for dialysis and mortality by age/state
#' @param t.horizon Time horizon of the model in annual cycles
#' @param m.Rand.rel Matrix of individual-level random draws for relatives (screening, events, sampling)
#' @param p.set Index identifying the current parameter set used in the simulation
#'
#' @return
#' A list of model outputs depending on \code{run_mode}, which may include:
#' \itemize{
#' \item \code{m.Diag.out}: Matrix of individual-level clinical outcomes (mutation status, treatment duration, ESRD, dialysis, transplant, death)
#' \item \code{m.pop.rel}: Simulated relative population with updated characteristics over time
#' \item \code{m.Out}: Aggregated outcomes (costs, effects) computed via \code{f.outcomes}
#' \item \code{m.M}: Survival matrix (alive/dead states over time)
#' \item Additional matrices (eGFR, CKD, PROPKD) in testing mode
#' }
#'
#' @seealso \code{f.Prob}, \code{f.samplev}, \code{f.outcomes}, \code{f.US.surveillance}
#'
#' NOTE: requires 'R files/suppl_US_func.R' to be sourced (US surveillance /
#' clinical-ascertainment pathway) alongside suppl_rel_func.R.

# This code cycles the model based on annual eGFR reduction for the population of relatives

f.run.relative <- function(m.pop =m.pop.rel, a.Rand = a.Rand.rel, t.transplant =t.transplant.rel, i.eGFR.decl=i.eGFR.decl.rel,
                       Tolv_elig, PKD_mutation_age_sex, Param_sets, p.Dial.Death,
                        t.horizon, m.Rand =m.Rand.rel, p.set, m.pop.index, Tolv_stop = NULL){

  # One stopping rule for the whole analysis.
  if (is.null(Tolv_stop)) {
    if (!exists("Tolv_stop", envir = .GlobalEnv)) stop("Tolv_stop is not defined: set Tolv_stop (1, 2 or 3) in the main script.")
    Tolv_stop <- get("Tolv_stop", envir = .GlobalEnv)
  }
  if (length(Tolv_stop) != 1 || !Tolv_stop %in% 1:3) stop("Tolv_stop must be 1, 2 or 3.")
  # Tolv_stop - tolvaptan STOPPING rule (independent on starting rule - Tolv_elig).
  #   1 (BASECASE, "suggested"): stop when eGFR <= 15 (kidney failure).
  #   2 ("current"): trial-based probabilistic discontinuation only, NOT linked to eGFR.
  #   3 (SCENARIO, "both"): rules 1 and 2 apply together.
  # Transplant and death stop treatment under every option. Continuation runs
  # through CKD stage 4 (activating eGFR_dec_T.St3.4) until the rule fires.

  # Create the matrices to track different intermediary outcomes and processes
  m.eGFR <- m.CKD <- m.Tolv <- m.PROPKD <- matrix(0, nrow=nrow(m.pop), ncol= t.horizon+1)
  m.M <- matrix(NA, nrow=nrow(m.pop), ncol= t.horizon+1)

  # Add a matrix with diagnosed outcomes
  # US-pathway additions (see suppl_US_func.R):
  #   in_surv        - 1 if the (unscreened) relative entered US surveillance
  #                    (sampled once with p_r_scr_no_mutation)
  #   age_diag_US    - age of clinical ascertainment via a surveillance US (true positive)
  #   age_diag_sympt - age of symptomatic clinical diagnosis (natural Age_diag reached)
  #   age_FP_US      - age of the first false-positive US in a non-carrier
  #   age_diag_clin  - effective age of clinical diagnosis (first of any route;
  #                    -1 = never clinically diagnosed). Used for tolvaptan
  #                    "under care" gating and, via m.pop.rel[,"Age_diag"],
  #                    for eGFR-based costs in f.Costs
  #   diag_route     - 0 never; 1 surveillance US; 2 symptomatic; 3 kidney failure (eGFR<7);
  #                    4 false-positive US in a non-carrier
  Diag.out <- c("mutation_known", "in_surv",
                "age_diag_US", "age_diag_sympt", "age_FP_US", "age_diag_clin", "diag_route",
                "age.tolv", "yr_tolv", "age.disc.tolv", "elig_transpl", "age_transpl_to.be", "age_transpl_act",
                "age_ESRD", "age_dial_elig", "age.death")
  m.Diag.out <- matrix(0, nrow = nrow(m.pop), ncol = length(Diag.out))
  colnames(m.Diag.out) <- Diag.out
  m.Diag.out[,"age_diag_clin"] <- -1 # -1 rather than 0, because relatives can be aged 0

  # Assign the indicators for the first year
  m.eGFR[,1] <- m.pop[,"eGFR"] #for the 0 cycle use the baseline population values
  m.CKD[,1] <- m.pop[,"CKD_stage"] #for the 0 cycle use the baseline population values
  m.M[, 1] <- 1 #Everyone is alive at time 0

  # Only those who could be invited who had their index cases screened
  # It is also assumed that all relatives are invited if their index case is screened
  # Relatives "Age_diag" - is the age they would get diagnosed if they hadn't genetic testing

  # convert to a long matrix where each relative have a matching index case description
  m.pop.index_long <- m.pop.index[m.pop[, "N_index"], ]

  # Everyone who has an index case with diagnosed mutation "Mutation_known" is invited
  m.pop[ ,"Invited"] <- (m.pop.index_long[,"Mutation_known"]==1)*1

  # Scenario: cascade testing offered to offspring only (siblings not invited);
  # base case Cascade_children_only = FALSE (siblings and offspring invited)
  if (exists("Cascade_children_only") && isTRUE(Cascade_children_only)) {
    m.pop[ ,"Invited"] <- m.pop[ ,"Invited"] * (m.pop[ ,"Relation_status"] == 2)   # 1 sibling, 2 offspring
  }

  # Assume that index genetic-test uptake parameter is applicable for the relatives as well
  m.pop[ ,"Screened"] <- m.pop[ ,"Invited"]*(m.Rand[,"Screened"] < Param_sets[p.set, "scr_uptake"])

  # We assume that the accuracy of genetic test for a specific mutation is 100%
  # change here if imperfect test is assumed
  m.Diag.out[ ,"mutation_known"] <- m.pop[ ,"Screened"]

  #######################################################################################
  # Surveillance pathway
  # Select those who have mutation, were detected genetically and know about their mutation
  # These people may benefit from early detection by early treatment based on PROPKD eligibility
  # They will also receive monitoring if genetically detected
  gene_know <- m.pop[ ,"Mutation"]!=0 & m.Diag.out[ ,"mutation_known"]==1

  # Select those who don't have mutation and know that they don't have mutation
  # These people will benefit from avoiding monitoring and monitoring costs
  nogene_know <- m.pop[ ,"Mutation"]==0 & m.pop[ ,"Screened"]==1

  # Select those who don't have mutation but don't know that they don't have mutation
  # These people should receive regular monitoring
  nogene_dontknow <- m.pop[ ,"Mutation"]==0 & m.pop[ ,"Screened"]==0

  # Select those who have mutation, but were not detected genetically and so don't know about their mutation
  # These people should receive regular monitoring
  gene_dontknow <- m.pop[ ,"Mutation"]!=0 & m.Diag.out[ ,"mutation_known"]==0

  #######################################################################################
  # surveillance
  r.surv <- if ("Surv" %in% colnames(m.Rand)) {
    m.Rand[, "Surv"]
  } else {
    message("m.Rand.rel has no 'Surv' column - using runif() for surveillance entry. Add 'Surv' where m.Rand.rel is generated to keep common random numbers across scenarios.")
    runif(nrow(m.pop))
  }
  m.Diag.out[, "in_surv"] <- ((gene_dontknow | nogene_dontknow) &
                                (r.surv < Param_sets[p.set, "p_r_scr_no_mutation"]))*1

  # Mark those who were already with kidney failure from the start
  m.Diag.out[m.pop[ ,"eGFR"]< 15,"age_ESRD"] <- m.pop[m.pop[ ,"eGFR"]< 15,"Age_0"]
  m.Diag.out[m.pop[ ,"eGFR"] < 7,"age_dial_elig"] <- m.pop[m.pop[ ,"eGFR"] < 7,"Age_0"]

  # Kidney failure at baseline is clinically unmissable - such relatives (mutation
  # carriers) count as diagnosed from the start (route 3)
  base.KF <- m.pop[ ,"eGFR"] < 7 & m.pop[ ,"Mutation"] != 0
  m.Diag.out[base.KF, "age_diag_clin"] <- m.pop[base.KF, "Age_0"]
  m.Diag.out[base.KF, "diag_route"]    <- 3

  #######################################################################################

  # Add a model with annual cycles
  for (cycle in 1:t.horizon){

    # Update individual probabilities to die or survive that year
    m.p <- f.Prob(p.Dial.Death, m.M[,cycle], m.pop, m.Diag.out, m.CKD, cycle)

    # Sample the next health state based on the transition probabilities
    m.M[, cycle+1] <- f.samplev(m.p, a.Rand, cycle)

    # Record death
    m.Diag.out[(m.M[ , cycle + 1]==2 & m.M[ ,cycle]!=2),"age.death"] <- m.pop[(m.M[ , cycle + 1]==2 & m.M[ ,cycle] != 2),"Age"]

    # For those who are alive, define how their state deteriorates (NHD)

    m.PROPKD[ ,cycle+1] <- (m.pop[, "Sex"] + # 1 score  if males
                              (m.pop[, "High_BP"] < 35 & m.pop[, "High_BP"] < m.pop[, "Age"])*2 + # high BP registered before age 35
                              (m.pop[, "Urol_event"] < 35 & m.pop[, "Urol_event"] < m.pop[, "Age"])*2 + #first urological event registered before age 35
                              ((m.pop[, "Mutation"] ==1)*4)  + #  mutation PKD 1, since 1- PKD1_PT; 2 - PKD1_NT; 3 - PKD2; 4 - Other
                              ((m.pop[, "Mutation"] ==2)*2)*(m.M[ ,cycle+1] !=2))*m.Diag.out[ ,"mutation_known"] # for those who are alive AND whose mutation status is known

    # Assume that those who discontinue tolvaptan will not restart the treatment
    # Two criteria for tolvaptan are used: Scenario 1: by CKD stage only
    # General tolvaptan criteria based on https://pmc.ncbi.nlm.nih.gov/articles/PMC11827152/

    #########################################################
    # Each cycle, before treatment eligibility is assessed:
    #  - carriers reaching their natural Age_diag are diagnosed symptomatically
    #  - relatives under surveillance may receive an US (frequency by age band
    #    and genetic-status group); sensitivity applies to carriers, specificity
    #  - anyone with kidney failure (eGFR<7) is diagnosed regardless
    # All routes and ages are recorded in m.Diag.out (age_diag_US /
    # age_diag_sympt / age_diag_clin / diag_route).
    m.Diag.out <- f.US.surveillance(cycle, m.pop, m.Diag.out, m.M, m.eGFR,
                                    a.Rand, Param_sets, p.set)

    # A relative can only be prescribed tolvaptan once their kidney disease is
    # actually known to a clinician: clinically diagnosed through any route
    # (symptomatic, detected by a surveillance US, or kidney failure), i.e.
    # diag_route > 0. Without this, CKD-stage-only eligibility (Tolv_stage
    # below) could trigger treatment for relatives nobody in the
    # model has ever diagnosed. US-detected relatives are hence eligible for
    # tolvaptan if permitted by their CKD stage, from the cycle of detection.

    clin_dx <- (m.Diag.out[ ,"diag_route"] > 0 &
                  m.pop[ ,"Age"] >= m.Diag.out[ ,"age_diag_clin"])

    # A relative is diagnosed (and under care) from the earlier of a positive genetic
    # test or a clinical diagnosis (surveillance US, symptoms or kidney failure).
    # This applies under both tolvaptan criteria.
    gen_confirmed_pos <- (m.Diag.out[ ,"mutation_known"]==1 & m.pop[,"Mutation"]!=0)
    under_care <- gen_confirmed_pos | clin_dx

    Tolv_general <- m.pop[, "Age"] >=18 & under_care & 
      (m.Diag.out[ ,"age_transpl_to.be"] > m.pop[, "Age"] | m.Diag.out[ ,"age_transpl_to.be"]==0) & #eligible if don't get transplant
      m.Diag.out[ ,"age.disc.tolv"]==0 & # eligible if did not discontinue
      m.M[ ,cycle] != 2                  # alive (1 - alive, 2 - dead)

    # Scenario 1: By stage only
    rapid_eGFR <- i.eGFR.decl[ ,"eGFR_dec"] > 3 & cycle > 3
    
    # Criterion 1: CKD stage 2-3 with rapid eGFR decline
    Tolv_stage <- (m.CKD[,cycle]==2 | m.CKD[,cycle]==3) & rapid_eGFR & Tolv_general

    # Scenario 2: By EITHER CKD stage or PROPKD
    # PROPKD score > PROPKD_cut (base case 6, i.e. score > 6); Crit2_strict = TRUE (scenario)
    # also requires age < 55 and eGFR decline >= 3 ml/min/year, as for index cases (scenario only)
    propkd.cut <- if (exists("PROPKD_cut")) PROPKD_cut else 6
    crit2.strict <- exists("Crit2_strict") && isTRUE(Crit2_strict)
    Tolv_PROPKD <- ((m.PROPKD[ ,cycle+1] > propkd.cut & m.eGFR[ ,cycle] >=30 &
                       (!crit2.strict | (m.pop[,"Age"] < 55 &
                                         i.eGFR.decl[ ,"eGFR_dec"] >= 3 & cycle > 1))) | Tolv_stage) &
                    Tolv_general
    

    if(Tolv_elig == 1){ # if Tolvaptan is prescribed only by CKD stage (Criterion 1)
      m.Tolv[ ,cycle+1] <- Tolv_stage*1
    } else if(Tolv_elig == 2){ # if Tolvaptan is prescribed by PROPKD score (Criterion 2)
      m.Tolv[ ,cycle+1] <- Tolv_PROPKD*1
    }

    # Continuation: initiation criteria above apply to new starts only. Anyone
    # already on treatment stays on it until they discontinue (stopping rule
    # below), receive a transplant, or die.
    Tolv_cont <- (m.Tolv[ ,cycle]==1 &
                  m.Diag.out[ ,"age.disc.tolv"]==0 &
                  (m.Diag.out[ ,"age_transpl_to.be"] > m.pop[, "Age"] | m.Diag.out[ ,"age_transpl_to.be"]==0) &
                  m.M[ ,cycle+1] != 2)*1
    m.Tolv[ ,cycle+1] <- pmax(m.Tolv[ ,cycle+1], Tolv_cont)

    # Count years on tolvaptan
    # Increase the years on tolvaptan for everyone who had their first year
    m.Diag.out[ ,"yr_tolv"][m.Diag.out[ ,"yr_tolv"]>=1 & (m.Tolv[ ,cycle+1]==1 & m.M[ ,cycle] !=2)] <- m.Diag.out[ ,"yr_tolv"][m.Diag.out[ ,"yr_tolv"]>=1 & (m.Tolv[ ,cycle+1]==1 & m.M[ ,cycle] !=2)] +1
    # Record their first year
    m.Diag.out[ ,"yr_tolv"][m.Tolv[ ,cycle+1]==1 & m.Tolv[ ,cycle]!=1] <-1

    # Record age when a person started tolvaptan treatment
    m.Diag.out[m.Tolv[ ,cycle+1]==1 & m.Tolv[ ,cycle]!=1,"age.tolv"] <- m.pop[m.Tolv[ ,cycle+1]==1 & m.Tolv[ ,cycle]!=1,"Age"]

    # Calculate current eGFR based on the sampled eGFR decline for each individual
    # depending on the mutation type (i.eGFR.decl) and the tolvaptan treatment
    # eGFR is only declining in people with mutations
    m.eGFR[, cycle+1] <- (m.eGFR[, cycle] -
                            ifelse(m.Tolv[, cycle] == 0,
                                   i.eGFR.decl[,"eGFR_dec"],
                                   ifelse(m.CKD[, cycle] %in% c(1,2),
                                          i.eGFR.decl[,"eGFR_dec_T.St1.2"],
                                          i.eGFR.decl[,"eGFR_dec_T.St3.4"])))*(m.M[, cycle+1] != 2)

    # This will assign eGFR ==0 to everyone who died
    # Negative eGFR values are reassigned to an arbitrary small positive value (so that they are not 0)
    m.eGFR[m.eGFR[,cycle+1] <0, (cycle+1)] <- 0.1
    m.eGFR[(m.Diag.out[,"age_transpl_to.be"] < m.pop[, "Age"] & m.Diag.out[,"age_transpl_to.be"]>0), (cycle+1)] <- 108.143 # those who had transplant, will have eGFR of 108 but remain in the CKD =6 for post-transplant mortality
    # Remember that CKD ==6 now will include dead

    # Capture the CKD stage
    # CKD stage is only assigned to people with mutation
    m.CKD[m.eGFR[,(cycle+1)] >= 90, (cycle+1)] <- 1*(m.pop[m.eGFR[,(cycle+1)] >= 90, "Mutation"] !=0)
    m.CKD[m.eGFR[,(cycle+1)] < 90 & m.eGFR[,(cycle+1)]>= 60, (cycle+1)] <- 2*(m.pop[m.eGFR[,(cycle+1)] < 90 & m.eGFR[,(cycle+1)]>= 60, "Mutation"] !=0)
    m.CKD[m.eGFR[,(cycle+1)] < 60 & m.eGFR[,(cycle+1)]>= 30, (cycle+1)] <- 3*(m.pop[m.eGFR[,(cycle+1)] < 60 & m.eGFR[,(cycle+1)]>= 30, "Mutation"] !=0)
    m.CKD[m.eGFR[,(cycle+1)] < 30 & m.eGFR[,(cycle+1)]>= 15, (cycle+1)] <- 4*(m.pop[m.eGFR[,(cycle+1)] < 30 & m.eGFR[,(cycle+1)]>= 15, "Mutation"] !=0)
    m.CKD[m.eGFR[,(cycle+1)] <15 & m.eGFR[,(cycle+1)] >=7, (cycle+1)] <- 5*(m.pop[m.eGFR[,(cycle+1)] <15 & m.eGFR[,(cycle+1)] >=7, "Mutation"] !=0) # CKD 5 without a transplant or dialysis
    m.CKD[(m.eGFR[,(cycle+1)] < 7) & m.eGFR[,(cycle+1)] >0, (cycle+1)] <- 6*(m.pop[(m.eGFR[,(cycle+1)] < 7) & m.eGFR[,(cycle+1)] >0, "Mutation"] !=0)
    m.CKD[(m.Diag.out[,"age_transpl_to.be"] < m.pop[, "Age"] & m.Diag.out[,"age_transpl_to.be"]>0 & m.eGFR[,(cycle+1)] >0), (cycle+1)] <- 6 *(m.pop[(m.Diag.out[,"age_transpl_to.be"] < m.pop[, "Age"] & m.Diag.out[,"age_transpl_to.be"]>0 & m.eGFR[,(cycle+1)] >0), "Mutation"] !=0)
    # those who had transplant, will have eGFR of 108 but remain in the CKD =6 for post-transplant mortality

    # Assume those who get transplant get eGFR ==108. This would not impact any outcomes and simply assume that costs based on eGFR will be 0
    # because their costs are added separately on top.
    # Update with the age when one first got eligibility for transplant and dialysis
    # It is assumed that ESRD starts from the eGFR score of 15.
    # It is assumed that one becomes eligible for transplantation when eGFR score reaches 7

    esrd.now <- m.eGFR[,cycle+1] < 15 & m.eGFR[,cycle+1] > 0 & m.eGFR[,cycle] >= 15 & (m.M[,cycle+1] != 2)
    m.Diag.out[esrd.now,"age_ESRD"] <- m.pop[esrd.now,"Age"]
    m.Diag.out[m.eGFR[,cycle+1] < 7 & m.eGFR[,cycle+1] >0 & m.eGFR[,cycle] >= 7,"age_dial_elig"] <- m.pop[m.eGFR[,cycle+1] < 7 & m.eGFR[,cycle+1] >0  & m.eGFR[,cycle] >= 7,"Age"]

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
      ((1 - p.Dial.Death[(m.pop[,"Age"]+1), "P_dial.noT"]) > m.Rand[, "Elig_transpl"]) & #row 1 is mortality at age 0
        new.KF & # Assess eligibility when they first reach CKD6
        (m.M[, cycle+1] != 2), # Alive individuals
      m.Diag.out[, "elig_transpl"] # Keep existing eligibility value
    )

    # If the relative is eligible for kidney transplant, sample age the transplant is received
    # Sample at the time when patient just moves to stage 6
    # time of transplant is sampled from a distribution even in a deterministic model
    m.Diag.out[, "age_transpl_to.be"] <- floor(ifelse(
      m.Diag.out[, "age_transpl_to.be"] == FALSE,  # condition
      new.KF *
        m.Diag.out[, "elig_transpl"] *
        (m.pop[ ,"Age"] + t.transplant),     # yes
      m.Diag.out[, "age_transpl_to.be"]            # no
    ))

    #########################################################
    # Define who discontinue tolvaptan
    # Retrieve individual probabilities on discontinuing tolvaptan during the cycle t
    i.Tolv.disc <- Param_sets[p.set, "Tolv_disc_Y1_51y"]*(m.pop[,"Age"]>50)*(m.Diag.out[ ,"yr_tolv"]==1) +
      Param_sets[p.set, "Tolv_disc_Y1_50y"]*(m.pop[,"Age"]<=50)*(m.Diag.out[ ,"yr_tolv"]==1) +
      Param_sets[p.set, "Tolv_disc_Y2_51y"]*(m.pop[,"Age"]>50)*(m.Diag.out[ ,"yr_tolv"]==2) +
      Param_sets[p.set, "Tolv_disc_Y2_50y"]*(m.pop[,"Age"]<=50)*(m.Diag.out[ ,"yr_tolv"]==2) +
      Param_sets[p.set, "Tolv_disc_Y3_51y"]*(m.pop[,"Age"]>50)*(m.Diag.out[ ,"yr_tolv"]==3) +
      Param_sets[p.set, "Tolv_disc_Y3_50y"]*(m.pop[,"Age"]<=50)*(m.Diag.out[ ,"yr_tolv"]==3) +
      Param_sets[p.set, "Tolv_disc_Y4"]*(m.Diag.out[ ,"yr_tolv"]>3)

    # In the end of the cycle, assign as discontinued to those who discontinue tolvaptan based on probabilities
    # This is not the same as not being eligible for tolvaptan (because of age or death)
    # Stopping rule, selected by Tolv_stop (same rule as for index cases):
    #  1 - eGFR <= 15 only; 2 - probabilistic only; 3 - both
    stop_eGFR <- (Tolv_stop %in% c(1, 3)) & (m.eGFR[, cycle+1] <= 15)
    stop_prob <- (Tolv_stop %in% c(2, 3)) & (i.Tolv.disc > a.Rand[ , "Tolv.disc", cycle+1])
    tolv_disc_criteria <- (stop_eGFR | stop_prob) & m.Tolv[ ,cycle+1]==1
    m.Diag.out[tolv_disc_criteria ==1,"age.disc.tolv"] <- m.pop[tolv_disc_criteria ==1,"Age"]

    # Update parameters in the end of the cycle
    # Update Age (for those who are alive)
    m.pop[(m.M[ ,cycle+1] !=2), "Age"] <- m.pop[(m.M[ ,cycle+1] !=2), "Age"] +1
  } #loop for the cycles

  # Record the age of transplant for those who actually had it before they died
  m.Diag.out[m.Diag.out[ ,"age_transpl_to.be"] <= m.Diag.out[ ,"age.death"],"age_transpl_act"] <- m.Diag.out[m.Diag.out[ ,"age_transpl_to.be"] <= m.Diag.out[ ,"age.death"],"age_transpl_to.be"]

  # Replace the sampled natural diagnosis age with the REALISED diagnosis age
  # (first of: positive genetic test, surveillance US, symptomatic, kidney failure;
  # 0 = never diagnosed, e.g. died before any route fired).
  # f.Costs (Outcomes.R) starts the eGFR-based treatment cost from
  # Age_diag > 0, so this makes costs begin exactly at ascertainment -
  # including the earlier start for US-detected relatives - and prevents
  # costs accruing for carriers who were never ascertained. The originally
  # sampled value remains available in the returned population as the age
  # symptomatic presentation would have occurred (recorded in
  # m.Diag.out[,"age_diag_sympt"] where it actually happened).
  # undiagnosed relatives must be written back as 0
  # Diagnosis age = the earlier of the positive genetic test (done at model entry,
  # Age_0) and the clinical diagnosis (US, symptoms or kidney failure).
  age.clin <- ifelse(m.Diag.out[ ,"diag_route"] > 0, m.Diag.out[ ,"age_diag_clin"], Inf)
  gen.pos  <- m.Diag.out[ ,"mutation_known"] == 1 & m.pop[ ,"Mutation"] != 0
  age.gen  <- ifelse(gen.pos, m.pop[ ,"Age_0"], Inf)
  age.dx   <- pmin(age.clin, age.gen)
  m.pop[ ,"Age_diag"] <- ifelse(is.finite(age.dx), pmax(age.dx, 1), 0)
  # safety net: tolvaptan cannot start before diagnosis, but keep costs consistent if it did
  tolv.first <- m.Diag.out[ ,"age.tolv"] > 0 & (m.pop[ ,"Age_diag"] == 0 | m.Diag.out[ ,"age.tolv"] < m.pop[ ,"Age_diag"])
  m.pop[tolv.first, "Age_diag"] <- m.Diag.out[tolv.first, "age.tolv"]
  
  # Calculate the outcomes for each year of the model
  # The outcomes are calculated per population at the model start
  m.Out <- f.outcomes(Param_sets, m.Diag.out, m.M, m.pop, m.eGFR, m.CKD, v.dwe, v.dwc, t.horizon, p.set, population = "relative")

  # Return (define the outputs)
  results <- switch(run_mode,
                    Deterministic = list(m.Diag.out=m.Diag.out,
                                         m.pop.rel=m.pop,
                                         m.Out = m.Out,
                                         m.M= m.M),
                    Testing = list(m.Diag.out=m.Diag.out,
                                   m.pop.rel=m.pop,
                                   m.Out = m.Out,
                                   m.M= m.M,
                                   m.eGFR=m.eGFR,
                                   m.PROPKD=m.PROPKD,
                                   m.CKD=m.CKD),
                    PSA =list(m.Diag.out=m.Diag.out,
                              m.pop.rel=m.pop,
                            m.Out = m.Out))  # m.Out is required to collect PSA costs/QALYs

  # stopping rule actually used (checked across scenarios and populations in summary_outcomes.R)
  results$Tolv_stop <- Tolv_stop

  results
}
