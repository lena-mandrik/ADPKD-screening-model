#' @details
#' This function allocates EQ-5D values based on the linear model from the HSE 2018 based on age and disease status (CKD stage)
#' @param
#'  m.pop_ -population matrix
#'  m.CKD - matrix with CKD stages by time
#'  Param_sets - set of parameters
#'  p.set - current parameter set
#' @return m.EQ5D matrix with individual utilities by time

f.utilities <- function(m.pop_, m.M_, m.CKD_, Param_sets_, m.Diag.out_, p.set){

t_steps <- t.horizon + 1
n <- nrow(m.pop_)

# Pre-define m.EQ5D
m.EQ5D <- matrix(0, nrow = n, ncol = t_steps)

# Pre-compute the baseline utility components
v.Age <- m.pop_[ , "Age_0"]
m.Age <- matrix(rep(v.Age, t_steps), nrow = n) + matrix(rep(0:(t_steps-1), each = n), nrow = n)  # Age increases over time

# Baseline utility without CKD or mortality adjustment
m.EQ5D <- Param_sets_[p.set, "u_intercept"] +
  Param_sets_[p.set, "u_age"] * m.Age +
  Param_sets_[p.set, "u_sex"] * m.pop_[, "Sex"]

# Multiplier for transplant by time
t.transpl <- ceiling(m.Diag.out_[,"age_transpl_act"]- m.pop_[ ,"Age_0"])
t.transpl[t.transpl<0 |
            m.Diag.out_[,"age_transpl_act"] <= 0] <- NA

m.transpl.u <- matrix(0, nrow = n, ncol = t_steps)
for (i in 1:n) {
  if (!is.na(t.transpl[i])) {  # Skip if transplant time is NA
    m.transpl.u[i, t.transpl[i]:t_steps] <- Param_sets_[p.set, "u_transpl"]
  }
}

# Apply health state multipliers
m.EQ5D <- m.EQ5D * (
  (m.CKD_ == 0) * 1 +
    (m.CKD_ == 1) * Param_sets_[p.set, "u_st.1"] +
    (m.CKD_ == 2) * Param_sets_[p.set, "u_st.2"] +
    (m.CKD_ == 3) * Param_sets_[p.set, "u_st.3"] +
    (m.CKD_ == 4) * Param_sets_[p.set, "u_st.4"] +
    (m.CKD_ == 5) * Param_sets_[p.set, "u_st.5"] +
    (m.CKD_ == 6 & m.transpl.u > 0) * Param_sets_[p.set, "u_transpl"] +
    (m.CKD_ == 6 & m.transpl.u == 0) * Param_sets_[p.set, "u_hemo_dial"]
)

# Adjust for mortality (alive population only)
m.EQ5D <- m.EQ5D * (m.M_ ==1)

# Cap values between 1 and -0.594
m.EQ5D[m.EQ5D > 1] <- 1
m.EQ5D[m.EQ5D < -0.594] <- -0.594

m.EQ5D
}

#' @details
#' This function allocates costs based on the regression function fitted to Pollock et al 2022.
#' The function is based on the individuals' eGFR values
#' @param
#'  m.M -matrix with states alive/dead
#'  m.eGFR - matrix with m.eGFR values by time/cycle
#'  Param_sets - set of parameters
#'  p.set - current parameter set
#' @return m.Cost matrix with individual costs by time

f.Costs <- function(Param_sets_, m.eGFR_, m.M_, m.Diag.out_, m.pop_, N.pop_, population_ ="index", p.set = 1){
  # Cost of treatment for those who do not have dialysis or transplant
  #' Assume that:
  #' 1) costs increase linearly based on eGFR values
  #' 2) Costs can't be negative and when the extrapolation goes beyond 0 it is assigned as 0
  #' 3) costs are only assigned to alive
  #' 4) Costs are only assigned to diagnosed
  #' 5) because eGFR values can't be negative, there will be up limit as well
  # Cycle offsets are computed against floor(Age_0) - the age basis the model counts from.
  v.Age0.int <- floor(m.pop_[ ,"Age_0"])

  threshold <- -Param_sets_[p.set, "cost.eGFR.inter"] / Param_sets_[p.set, "cost.eGFR.slope"]
  Cost.0 <- m.eGFR_ < matrix(threshold, nrow = N.pop_, ncol = t.horizon + 1)

  start_col <- m.pop_[ ,"Age_diag"] + 1 - v.Age0.int          # integer age basis
  time_mat <- matrix(rep(1:(t.horizon + 1), each = N.pop_),
                     nrow = N.pop_)
  # Compare each row with its own start_col.
  # Age_diag==0 means "never diagnosed" (relatives who did not inherit the mutation and
  # mutation carriers who were never clinically ascertained). Age_diag==0 makes start_col
  # negative, which would otherwise make (time_mat >= start_col) TRUE for every cycle;
  # Age_diag>0 is required explicitly so these individuals accrue no eGFR-based treatment cost.
  DiagAlive <- (time_mat >= start_col) & (m.M_ == 1) & (m.pop_[ ,"Age_diag"] > 0)

  # Handle never diagnosed (NA start_col)
  DiagAlive[is.na(DiagAlive)] <- 0

  # Only if diagnosed
  m.Cost.treat <- (Param_sets_[p.set, "cost.eGFR.inter"] + Param_sets_[p.set, "cost.eGFR.slope"]*m.eGFR_)*DiagAlive*Cost.0
  m.Cost.treat[m.eGFR_ == 108.143] <- 0
  # Relatives diagnosed by a genetic test, between the test and clinical diagnosis
  # (surveillance US, symptoms or kidney failure): Precl_cost sets their disease-management
  # cost. Base case (v4) Precl_cost = 0: no eGFR-based cost before clinical diagnosis, so
  # they incur surveillance costs only (plus tolvaptan when eligible). A number > 0 is a
  # fixed annual monitoring cost from age 18. NA (scenario): eGFR-based cost from the
  # genetic test (larger of eGFR-based and surveillance cost each year).
  precl.cost <- if (exists("Precl_cost")) Precl_cost else 0
  if (!is.na(precl.cost) && population_ == "relative") {
    age.clin <- ifelse(m.Diag.out_[ ,"diag_route"] > 0, m.Diag.out_[ ,"age_diag_clin"], Inf)
    clin_col <- age.clin + 1 - v.Age0.int
    precl <- DiagAlive & (time_mat < clin_col)
    m.Cost.treat[precl] <- 0                                   # no eGFR-based cost before clinical diagnosis
    adult <- (v.Age0.int + time_mat - 1) >= 18                 # monitoring cost from age 18
    m.Cost.treat[precl & adult] <- precl.cost
    m.Cost.treat[is.na(m.Cost.treat)] <- 0
  }

  # create an empty matrix
  m.Cost.transpl <- m.Cost.dial <-m.Cost.T <- matrix(0, nrow = N.pop_, ncol = t.horizon+1)

  no.event.col <- t.horizon + 2
  i.Y0_transpl <- m.Diag.out_[,"age_transpl_act"] - v.Age0.int
  i.Y0_transpl[m.Diag.out_[,"age_transpl_act"] <= 0 | i.Y0_transpl < 0] <- no.event.col - 1

  col_transpl <- i.Y0_transpl + 1
  rows <- 1:N.pop_
  valid_idx <- m.Diag.out_[,"age_transpl_act"] > 0 & col_transpl <= (t.horizon + 1)
  m.Cost.transpl[cbind(rows[valid_idx], col_transpl[valid_idx])] <- Param_sets_[p.set, "cost.transplant.Y1"]

  # How long post-transplant costs are assigned
  i.Yend_transpl <- rep(0, N.pop_)
  i.Yend_transpl[m.Diag.out_[,"age_transpl_act"]>0] <- m.Diag.out_[m.Diag.out_[,"age_transpl_act"]>0,"age.death"] - m.Diag.out_[m.Diag.out_[,"age_transpl_act"]>0,"age_transpl_act"]

  start_col <- col_transpl + 1   # post-transplant years start the cycle AFTER the transplant
  end_col <- start_col + i.Yend_transpl - 1

  col_indices <- col(m.Cost.transpl)
  mask <- col_indices >= start_col &
    col_indices <= end_col &
    col_indices <= (t.horizon + 1)

  m.Cost.transpl[mask] <- Param_sets_[p.set, "cost.transplant.Y2"]

  # Add costs of dialysis
  start_col <- m.Diag.out_[,"age_dial_elig"]+1 - v.Age0.int   # integer age basis
  start_col[m.Diag.out_[,"age_dial_elig"] <= 0 | start_col < 0] <- no.event.col
  duration_dial <- rep(0, N.pop_)
  duration_dial[m.Diag.out_[,"age_transpl_act"]>0] <- m.Diag.out_[m.Diag.out_[,"age_transpl_act"]>0,"age_transpl_act"] - m.Diag.out_[m.Diag.out_[,"age_transpl_act"]>0,"age_dial_elig"]
  duration_dial[m.Diag.out_[,"age_transpl_act"]==0 & m.Diag.out_[,"age_dial_elig"]!=0] <- m.Diag.out_[m.Diag.out_[,"age_transpl_act"]==0 & m.Diag.out_[,"age_dial_elig"]!=0,"age.death"] - m.Diag.out_[m.Diag.out_[,"age_transpl_act"]==0 & m.Diag.out_[,"age_dial_elig"]!=0,"age_dial_elig"]
  end_col <- start_col + duration_dial-1

  mask.d <- col_indices >= start_col &
    col_indices <= end_col &
    col_indices <= (t.horizon + 1)

  m.Cost.dial[mask.d] <- Param_sets_[p.set, "cost.dialysis"]

  # Add costs of tolvaptan
  start_col <- m.Diag.out_[,"age.tolv"] +1 - v.Age0.int       # integer age basis
  start_col[m.Diag.out_[,"age.tolv"] <= 0 | start_col < 0] <- no.event.col
  end_col <- start_col + m.Diag.out_[,"yr_tolv"]-1 #since the start year also counted in
  mask.tolv <- col_indices >= start_col &
    col_indices <= end_col &
    col_indices <= (t.horizon + 1)

  m.Cost.T[mask.tolv] <- Param_sets_[p.set, "cost.tolv"]

  ###############################################################################
  # Relatives only: annual GP-visit cost associated with US surveillance follow-up
  # parameters depend on whether the relative's genetic status is known-positive
  # (t_US_gen_positive_*) or unknown (t_US_gen_unknown_*), and on age band:
  # <18 (also scaled by the p_US_child uptake probability) and 18-39.
  # No frequency parameters exist for age 40+, so no scheduled surveillance cost is
  # applied from age 40 onward. Screened-negative relatives (mutation_known==1 &
  # Mutation==0) and relatives who are neither screened nor under surveillance get zero here.
  m.Cost.surv <- matrix(0, nrow = N.pop_, ncol = t.horizon + 1)
  if (identical(population_, "relative")) {

    m.Age  <- matrix(rep(v.Age0.int, t.horizon + 1), nrow = N.pop_) +
      matrix(rep(0:t.horizon, each = N.pop_), nrow = N.pop_)

    is.child      <- m.Age < 18
    us.max.age    <- if (exists("US_max_age")) US_max_age else 40  # scenario: US_max_age
    is.adult18_39 <- m.Age >= 18 & m.Age < us.max.age

    # Two surveillance groups (mutually exclusive), matching f.US.surveillance:
    #  - genetically confirmed positive -> "known positive" US frequency
    #  - unknown genetic status who entered surveillance (in_surv, sampled once
    #    with p_r_scr_no_mutation in Run_relatives.R) -> "unknown" US frequency,
    #    from the model start (not from Age_diag: surveillance is what may
    #    PRODUCE the diagnosis, via a positive US)

    known.pos <- (m.Diag.out_[ ,"mutation_known"]==1 & m.pop_[ ,"Mutation"]!=0)
    in.surv   <- (m.Diag.out_[ ,"in_surv"]==1)

    # rate = expected number of US visits per year (1/interval in years); for
    # the <18 band this is additionally scaled by the p_US_child uptake probability
    rate.pos <- ifelse(is.child, Param_sets_[p.set, "p_US_child"]/Param_sets_[p.set, "t_US_gen_positive_child"],
                 ifelse(is.adult18_39, 1/Param_sets_[p.set, "t_US_gen_positive_18_39"], 0))
    rate.unk <- ifelse(is.child, Param_sets_[p.set, "p_US_child"]/Param_sets_[p.set, "t_US_gen_unknown_child"],
                 ifelse(is.adult18_39, 1/Param_sets_[p.set, "t_US_gen_unknown_18_39"], 0))

    # per-visit cost: GP consultation plus the ultrasound itself (cost.US, if present
    # in the parameter file; GP-only costing otherwise)
    cost.visit <- Param_sets_[p.set, "cost.GP"] +
      (if ("cost.US" %in% colnames(Param_sets_)) Param_sets_[p.set, "cost.US"] else 0)

    m.Cost.surv <- cost.visit * (known.pos*rate.pos + in.surv*rate.unk) * (m.M_ == 1)
  }

  # Once a relative is clinically diagnosed (Age_diag>0, whether symptomatically
  # or through a positive surveillance US) the eGFR-based treatment cost applies
  # from that cycle. Where a diagnosed relative is still within a surveillance
  # stream, the LARGER of the eGFR-based and surveillance cost is taken in each
  # cycle (they are alternative representations of routine follow-up, so summing
  # them would double count; pre-diagnosis m.Cost.treat is 0, so pmax reduces to
  # the surveillance cost there). For index cases m.Cost.surv is 0 and this
  # reduces to m.Cost.treat.
  m.Cost.treat.surv <- pmax(m.Cost.treat, m.Cost.surv)

  m.Cost.total.nd <- m.Cost.transpl + m.Cost.treat.surv + m.Cost.dial + m.Cost.T

  # costs of the screening invitations per person invited
  # relatives use the (cheaper) cascade-testing genetic-test cost
  # 'cost.genetic.f' instead of the index-case cost 'cost.genetic.i'.
  genetic_cost_col <- if (identical(population_, "relative")) "cost.genetic.f" else "cost.genetic.i"
  m.Cost.screen <- matrix(0, nrow= N.pop_, ncol= 2)
  m.Cost.screen[,1] <- m.pop_[,"Invited"] * Param_sets_[p.set, "cost.invite"]
  m.Cost.screen[,2] <- m.pop_[,"Screened"] * Param_sets_[p.set, genetic_cost_col]
  v.Cost.screen <- rowSums(m.Cost.screen)
  m.Cost.total.nd[,1] <- m.Cost.total.nd[,1] + v.Cost.screen

  # return total costs
  outcome <- list(m.Cost.total.nd=m.Cost.total.nd,
                  v.Cost.screen =v.Cost.screen,
                  mask.tolv =mask.tolv,
                  mask.d =mask.d,
                  year_tranpl=col_transpl)   # cycle COLUMN of the transplant (offset+1)

  return(outcome)

}
################################################################################
#' @details
#' This function calculates summary outputs
#' It aims to returned combined values per population at the model start
#' @param
#'  m.Diag.out - an individual level matrix with diagnostic outcomes
#'  m.M -matrix with states alive/dead
#'  m.pop.index - original population
#'  m.eGFR - matrix with m.eGFR values by time/cycle
#'  N.pop - number of population simulated
#'  m.CKD - matrix with CKD states
#'  Param_sets - set of parameters
#'  p.set - current parameter set
#'  v.dwe, v.dwc - discounting for effect and costs
#'  t.horizon  -time horizon of the model
#' @return
#'
#'

f.outcomes <- function(Param_sets_, m.Diag.out_, m.M_, m.pop_, m.eGFR_, m.CKD_, v.dwe, v.dwc, t.horizon, p.set, population = "index"){

  # number of people under evaluation
  N.pop = nrow(m.pop_)

  # Calculate utilities
  m.Utilities <- f.utilities(m.pop_, m.M_, m.CKD_, Param_sets_, m.Diag.out_, p.set)

  # Calculate costs and rates of costly events
  # population_ is forwarded so relatives get the cheaper cascade-testing genetic
  # test cost (cost.genetic.f) and the surveillance/GP-visit cost.
  l.Events <- f.Costs(Param_sets_, m.eGFR_, m.M_, m.Diag.out_, m.pop_, N.pop, population_ = population, p.set = p.set)
  m.Costs <- l.Events$m.Cost.total.nd

  # Create a matrix for the outputs
  # NOTE on units: CKD1-5, Dial_transpl, Dialysis and Tolvaptan are the PROPORTION
  # of the starting cohort in that state in each year (so summing across years gives
  # expected person-YEARS per person). "Transplant" is different: it flags only the
  # single year in which the transplant happens, so summing across years gives the
  # PROPORTION of the cohort who ever received a transplant - not person-years.
  m.Out.names <- c("LYS_n.d", "LYS_d", "QALY_n.d", "QALY_d", "Costs_n.d", "Costs_d", "Cost_screen", "CKD1", "CKD2", "CKD3", "CKD4", "CKD5", "Dial_transpl",
                   "Dialysis", "Transplant", "Tolvaptan", "Yrs_Tolv_mean", "Yrs_Tolv_mean_treated")
  m.Out <- matrix(0, nrow=length(m.Out.names), ncol=t.horizon+1)
  rownames(m.Out) <- m.Out.names

  # LYS: calculate per population at the model start, apply half-cycle correction, and discount
  LYS <- colSums(m.M_==1)/N.pop
  LYS_HCC <- 0.5 * (LYS[-length(LYS)] + LYS[-1])
  m.Out["LYS_n.d", ] <- c(LYS_HCC, 0)
  m.Out["LYS_d", ] <- m.Out["LYS_n.d", ]*v.dwe

  # QALYs: calculate per population at the model start, apply half-cycle correction, and discount
  QALY <- colSums(m.Utilities)/N.pop
  QALY_HCC <- 0.5 * (QALY[-length(QALY)] + QALY[-1])
  m.Out["QALY_n.d", ] <- c(QALY_HCC, 0)
  m.Out["QALY_d", ] <- m.Out["QALY_n.d", ]*v.dwe

  # Costs: calculate per population at the model start, apply half-cycle correction, and discount
  # The screening cost (invitation + genetic test) is a one-off cost at the model
  # start, so it is excluded from the half-cycle correction and added once, in full, to the
  # first cycle.

  Cost_screen <- sum(l.Events$v.Cost.screen)/N.pop
  Costs <- colSums(m.Costs)/N.pop
  Costs[1] <- Costs[1] - Cost_screen
  Costs_HCC <- 0.5 * (Costs[-length(Costs)] + Costs[-1])
  m.Out["Costs_n.d", ] <- c(Costs_HCC, 0)
  m.Out["Costs_n.d", 1] <- m.Out["Costs_n.d", 1] + Cost_screen
  m.Out["Costs_d", ] <- m.Out["Costs_n.d", ]*v.dwc
  m.Out["Cost_screen", 1] <- Cost_screen #undiscounted as they only happen in the Y1

  # Add proportion of people at CKD stages each year
  m.Out["CKD1", ] <- colSums(m.CKD_[]==1)/N.pop
  m.Out["CKD2", ] <- colSums(m.CKD_[]==2)/N.pop
  m.Out["CKD3", ] <- colSums(m.CKD_[]==3)/N.pop
  m.Out["CKD4", ] <- colSums(m.CKD_[]==4)/N.pop
  m.Out["CKD5", ] <- colSums(m.CKD_[]==5)/N.pop
  m.Out["Dial_transpl", ] <- colSums(m.CKD_[]==6 & m.M_==1)/N.pop

  # Add proportion of people on "Dialysis", "Transplant", "Tolvaptan" each year
  # proportion transplanted IN each year (sums to the proportion ever transplanted)
  m.Out["Transplant", ] <- colSums(col(m.M_)==l.Events$year_tranpl)/N.pop
  m.Out["Dialysis", ] <- colSums(l.Events$mask.d)/N.pop
  m.Out["Tolvaptan", ] <- colSums(l.Events$mask.tolv)/N.pop

  # Mean years on tolvaptan: over everyone, and over those ever treated
  # (discontinuation is permanent).
  m.Out["Yrs_Tolv_mean", 1] <- mean(m.Diag.out_[, "yr_tolv"])
  treated <- m.Diag.out_[, "yr_tolv"] > 0
  m.Out["Yrs_Tolv_mean_treated", 1] <- if (any(treated)) mean(m.Diag.out_[treated, "yr_tolv"]) else 0

  return(m.Out)

}
