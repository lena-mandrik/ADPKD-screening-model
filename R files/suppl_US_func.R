################################################################################
# Supplementary functions for the ultrasound (US) surveillance / detection
# pathway for relatives
#
# Logic implemented here:
#  * The four surveillance categories defined in Run_relatives.R are used:
#      gene_know       - mutation carriers, genetically confirmed positive
#                        -> surveilled at the "known positive" US frequency
#                           (t_US_gen_positive_child / t_US_gen_positive_18_39)
#      gene_dontknow   - mutation carriers, not genetically screened
#      nogene_dontknow - non-carriers, not genetically screened
#                        -> both "unknown status" groups enter US surveillance
#                           with probability p_r_scr_no_mutation (sampled once),
#                           and are then scanned at the "unknown" US frequency
#                           (t_US_gen_unknown_child / t_US_gen_unknown_18_39)
#      nogene_know     - confirmed negative -> no surveillance, no US
#  * <18 rates are additionally scaled by the p_US_child uptake probability.
#    No frequency parameters exist for age 40+.
#  * US accuracy depends on true mutation status and age:
#      carrier + US     -> detected with probability US sensitivity (age-banded)
#      non-carrier + US -> "positive" with probability (1 - US_spec); recorded
#                          as a false positive (age_FP_US, diag_route = 4) and
#                          moved to the diagnosed pathway for costs (see step 3
#                          in f.US.surveillance); no utility decrement, no tolvaptan.
#  * A US-detected carrier moves to the clinically diagnosed ("symptomatic")
#    pathway: from that age they are eligible for tolvaptan if the CKD stage
#    permits, and eGFR-based costs apply (max of eGFR-based vs surveillance
#    cost - see f.Costs in Outcomes.R).
#  * Carriers who reach their sampled natural diagnosis age (Age_diag) before
#    US detects them are diagnosed symptomatically that cycle.
#  * Safety net: anyone whose eGFR falls below 7 (kidney failure) is diagnosed
#    that cycle regardless of surveillance history.
#  * Every clinical diagnosis is recorded in m.Diag.out with its age
#    (age_diag_US / age_diag_sympt), the effective age (age_diag_clin, used by
#    the cost function) and the route (diag_route: 1 = surveillance US,
#    2 = symptomatic at Age_diag, 3 = kidney failure eGFR<7, 4 = false-positive US).
################################################################################

#' Age-dependent ultrasound sensitivity
#'
#' US sensitivity for detecting ADPKD in at-risk relatives depends strongly on
#' age
f.US.sens <- function(age, Param_sets, p.set){
  pn <- colnames(Param_sets)
  if (all(c("US_sens_till_14", "US_sens_15_19", "US_sens_20_29", "US_sens_30_59",
            "US_sens_60_") %in% pn)) {
    # band edges inclusive of the named upper age (15_19 covers ages 15-19 etc.)
    ifelse(age < 15, Param_sets[p.set, "US_sens_till_14"],
    ifelse(age < 20, Param_sets[p.set, "US_sens_15_19"],
    ifelse(age < 30, Param_sets[p.set, "US_sens_20_29"],
    ifelse(age < 60, Param_sets[p.set, "US_sens_30_59"],
                     Param_sets[p.set, "US_sens_60_"]))))
  } else if ("US_sens" %in% pn) {
    rep(Param_sets[p.set, "US_sens"], length(age))
  } else {
    stop(paste("US sensitivity parameter(s) missing from the Parameters file.",
               "Add either age-banded values",
               "(source Demetriou 2005"))
  }
}

#' Age-dependent ultrasound specificity
#'
#' US specificity for detecting ADPKD in at-risk relatives depends strongly on
#' age
f.US.spec <- function(age, Param_sets, p.set){
  pn <- colnames(Param_sets)
  if (all(c("US_spec_till_14", "US_spec_15_19", "US_spec_20_29", "US_spec_30_59",
            "US_spec_60_") %in% pn)) {
    # band edges inclusive of the named upper age (15_19 covers ages 15-19 etc.)
    ifelse(age < 15, Param_sets[p.set, "US_spec_till_14"],
           ifelse(age < 20, Param_sets[p.set, "US_spec_15_19"],
                  ifelse(age < 30, Param_sets[p.set, "US_spec_20_29"],
                         ifelse(age < 60, Param_sets[p.set, "US_spec_30_59"],
                                Param_sets[p.set, "US_spec_60_"]))))
  } else if ("US_spec" %in% pn) {
    rep(Param_sets[p.set, "US_spec"], length(age))
  } else {
    stop(paste("US specificity parameter(s) missing from the Parameters file.",
               "Add either age-banded values",
               "(source Demetriou 2005"))
  }
}

#' One annual cycle of ultrasound surveillance and clinical ascertainment
#'
#' @param cycle       current model cycle
#' @param m.pop.rel   relatives population matrix (with current "Age")
#' @param m.Diag.out  diagnostic-outcomes matrix (updated and returned)
#' @param m.M         alive/dead matrix
#' @param m.eGFR      eGFR matrix
#' @param a.Rand.rel  3-D random-number array with "US_test" and "US_result"
#'                    slices (common random numbers across scenarios).
#' @param Param_sets, p.set  parameter set matrix and current row
#' @return updated m.Diag.out
f.US.surveillance <- function(cycle, m.pop.rel, m.Diag.out, m.M, m.eGFR,
                              a.Rand.rel, Param_sets, p.set){

  alive <- (m.M[, cycle + 1] != 2)
  age   <- m.pop.rel[, "Age"]

  # not yet clinically ascertained through any route
  undx <- (m.Diag.out[, "diag_route"] == 0)

  ##############################################################################
  # 1. Symptomatic diagnosis: carriers reaching their sampled natural
  #    diagnosis age (Age_diag) present clinically, whether surveilled or not.
  sympt <- undx & alive & (m.pop.rel[, "Mutation"] != 0) &
           (m.pop.rel[, "Age_diag"] > 0) & (age >= m.pop.rel[, "Age_diag"])
  m.Diag.out[sympt, "age_diag_sympt"] <- age[sympt]
  m.Diag.out[sympt, "age_diag_clin"]  <- age[sympt]
  m.Diag.out[sympt, "diag_route"]     <- 2
  undx  <- (m.Diag.out[, "diag_route"] == 0)    # refresh

  ##############################################################################
  # 2. Ultrasound surveillance testing this cycle
  # expected annual number of scans = 1 / interval (continuous-hazard
  # approximation, consistent with the surveillance cost in f.Costs);
  # <18 additionally scaled by uptake p_US_child; no data for 40+ -> 0
  us.max.age <- if (exists("US_max_age")) US_max_age else 40  # adult surveillance up to 40 (scenario: US_max_age)
  rate.pos <- ifelse(age < 18, Param_sets[p.set, "p_US_child"] / Param_sets[p.set, "t_US_gen_positive_child"],
              ifelse(age < us.max.age, 1 / Param_sets[p.set, "t_US_gen_positive_18_39"], 0))
  rate.unk <- ifelse(age < 18, Param_sets[p.set, "p_US_child"] / Param_sets[p.set, "t_US_gen_unknown_child"],
              ifelse(age < us.max.age, 1 / Param_sets[p.set, "t_US_gen_unknown_18_39"], 0))

  known.pos <- (m.Diag.out[, "mutation_known"] == 1 & m.pop.rel[, "Mutation"] != 0)
  in.surv   <- (m.Diag.out[, "in_surv"] == 1)     # unknown-status surveillance

  p.US <- known.pos * rate.pos + in.surv * rate.unk   # groups are exclusive
  p.US <- pmin(p.US, 1)

  # Extract random numbers
  r.test <- a.Rand.rel[, "US_test", cycle + 1]
  r.res <- a.Rand.rel[, "US_result", cycle + 1]

  tested <- undx & alive & (r.test < p.US)

  ##############################################################################
  # 3. Ultrasound result: sensitivity applies to (undiagnosed) carriers,
  #    specificity to non-carriers

  sens <- f.US.sens(age, Param_sets, p.set)
  spec <- f.US.spec(age, Param_sets, p.set)

  US.TP <- tested & (m.pop.rel[, "Mutation"] != 0) & (r.res < sens)
  US.FP <- tested & (m.pop.rel[, "Mutation"] == 0) & (r.res < (1 - spec))

  # True positives move to the clinically diagnosed pathway
  m.Diag.out[US.TP, "age_diag_US"]   <- age[US.TP]
  m.Diag.out[US.TP, "age_diag_clin"] <- age[US.TP]
  m.Diag.out[US.TP, "diag_route"]    <- 1

  # False positives: record first occurrence only. They are moved to the
  # diagnosed pathway (age_diag_clin>0 -> Age_diag write-back in Run_relatives.R
  # -> f.Costs applies the eGFR-based treatment cost from this age, taken as
  # pmax() with their continuing in_surv surveillance cost - i.e. FPs accrue
  # surveillance or eGFR-based costs like other diagnosed subgroups). Their CKD
  # stage stays 0 (Mutation gate), so no utility decrement and no tolvaptan.
  # diag_route = 4 marks them as a false-positive diagnosis so summaries can
  # separate them from true-positive US detections (route 1).
  newFP <- US.FP & (m.Diag.out[, "age_FP_US"] == 0)
  m.Diag.out[newFP, "age_FP_US"] <- age[newFP]
  m.Diag.out[newFP, "age_diag_US"]   <- age[newFP]
  m.Diag.out[newFP, "age_diag_clin"] <- age[newFP]
  m.Diag.out[newFP, "diag_route"]    <- 4

  ##############################################################################
  # 4. Safety net: kidney failure is clinically unmissable - assume everyone
  #    with eGFR < 7 is diagnosed, whatever their surveillance history.
  #    The function is called at the top of the annual cycle (before the eGFR
  #    update), so the current-cycle column is used: a crossing below 7 during
  #    cycle t is therefore picked up at the start of cycle t+1.
  undx  <- (m.Diag.out[, "diag_route"] == 0)
  eGFR7 <- undx & alive & (m.eGFR[, cycle] < 7) & (m.eGFR[, cycle] > 0) &
           (m.pop.rel[, "Mutation"] != 0)
  m.Diag.out[eGFR7, "age_diag_clin"] <- age[eGFR7]
  m.Diag.out[eGFR7, "diag_route"]    <- 3

  m.Diag.out
}
