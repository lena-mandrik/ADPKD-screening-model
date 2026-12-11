################################################################################
# run_scenarios.R
#
# Runs the deterministic base case and all scenario / one-way sensitivity
# analyses in one go, for index cases and relatives, and saves each one the
# same way the model does (Process_DA_combined.R: CSVs + PNGs) into its own
# sub-folder:  <out.root>/Deterministic_<scenario>/
#
# The population, the individual random numbers and the baseline eGFR declines
# are generated ONCE (seed 2024, as in ADPKD_report.Rmd) and reused in every
# scenario, so differences between scenarios come only from the inputs changed.
#
# Usage (from the project root):
#   Rscript "R files/run_scenarios.R"                         # all scenarios
#   Rscript "R files/run_scenarios.R" basecase tolv_stop2     # selected ones
# Optional environment variables:
#   OUT_ROOT  results folder (default Results/Scenarios_PROPKD_gt6)
#   N_INDEX   number of index cases (default 100000)
################################################################################

user_lib <- file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", "4.6")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages({
  library(utils); library(mvtnorm)
  library(dplyr); library(tidyr); library(ggplot2)
})

# --- settings, as in the first chunk of ADPKD_report.Rmd ----------------------
run_mode  <- "Deterministic"
p.set     <- 1
N.index   <- as.numeric(Sys.getenv("N_INDEX", "100000"))
d.c       <- 0.035
d.e       <- 0.035
t.horizon <- 101   # as in ADPKD_report.Rmd (101 cycles incl. cycle 0)
lambda    <- 20000
N.sets    <- 1
Tolv_stop <- 1
seed      <- 2024
out.root  <- Sys.getenv("OUT_ROOT", "Results/Scenarios_v4")

# base-case switches (see Run_index.R, Run_relatives.R, Outcomes.R, suppl_US_func.R)
PROPKD_cut   <- 6      # tolvaptan by PROPKD if score > 6
Crit2_strict <- FALSE  # TRUE adds age < 55 and eGFR decline >= 3 to Criterion 2
US_max_age   <- 40     # adult ultrasound surveillance up to age 40
Precl_cost   <- 0      # relatives between genetic test and clinical diagnosis: 0 = surveillance
                       # costs only (base case); a number = fixed annual cost from age 18;
                       # NA = eGFR-based cost from the genetic test (scenario)
Index_max_age <- Inf   # index cases offered genetic testing only if diagnosed before this age
Cascade_children_only <- FALSE  # TRUE: cascade testing offered to offspring only, not siblings
Mort_mult_low  <- 1    # mortality hazard multiplier, people with ADPKD and PROPKD score <= 6 (see NHD.R)
Mort_mult_high <- 1    # mortality hazard multiplier, people with ADPKD and PROPKD score > 6
# Values for the scenario "mort_propkd": high/low ratio 1.7, calibrated by calibrate_mort_PROPKD.R so that
# life expectancy without testing is unchanged (Results/Mortality_PROPKD_calibration.csv)
Mort_mult_PROPKD <- c(low = 0.8826535, high = 1.5005109)

# --- model, population and random numbers (same order as the Rmd) -------------
source("Main_model.R")
source("R files/pop.i.R")
source("R files/pop.r.R")
source("R files/Run_index.R")
source("R files/suppl_ind_func.R")
source("R files/suppl_rel_func.R")
source("R files/suppl_US_func.R")
source("R files/Run_relatives.R")
source("R files/summary_outcomes.R")

# keep the base-case inputs so every scenario starts from them
base <- list(Param_sets = Param_sets, p.Dial.Death = p.Dial.Death,
             i.eGFR.decl = i.eGFR.decl, i.eGFR.decl.rel = i.eGFR.decl.rel,
             d.c = d.c, d.e = d.e, Tolv_stop = Tolv_stop, PROPKD_cut = PROPKD_cut,
             Crit2_strict = Crit2_strict, US_max_age = US_max_age, Precl_cost = Precl_cost,
             Index_max_age = Index_max_age, Cascade_children_only = Cascade_children_only,
             Mort_mult_low = Mort_mult_low, Mort_mult_high = Mort_mult_high)

# --- helpers used by the scenario definitions ---------------------------------
# recalculate treated eGFR declines from (possibly changed) untreated declines
f.treated.decl <- function(decl, P) {
  decl[, "eGFR_dec_T.St1.2"] <- pmax(decl[, "eGFR_dec"] - P[1, "Tolv_eGFR.dec_st2"],   0)
  decl[, "eGFR_dec_T.St3.4"] <- pmax(decl[, "eGFR_dec"] - P[1, "Tolv_eGFR.dec_st3.4"], 0)
  decl
}
# scale the untreated eGFR decline of mutation carriers by f
f.scale.decline <- function(f) {
  i.eGFR.decl[m.pop.index[, "Mutation"] != 0, "eGFR_dec"] <<-
    i.eGFR.decl[m.pop.index[, "Mutation"] != 0, "eGFR_dec"] * f
  i.eGFR.decl.rel[m.pop.rel[, "Mutation"] != 0, "eGFR_dec"] <<-
    i.eGFR.decl.rel[m.pop.rel[, "Mutation"] != 0, "eGFR_dec"] * f
  i.eGFR.decl     <<- f.treated.decl(i.eGFR.decl, Param_sets)
  i.eGFR.decl.rel <<- f.treated.decl(i.eGFR.decl.rel, Param_sets)
}
# scale the tolvaptan treatment effect on eGFR decline by f
f.scale.tolv.effect <- function(f) {
  Param_sets[1, c("Tolv_eGFR.dec_st2", "Tolv_eGFR.dec_st3.4")] <<-
    Param_sets[1, c("Tolv_eGFR.dec_st2", "Tolv_eGFR.dec_st3.4")] * f
  i.eGFR.decl     <<- f.treated.decl(i.eGFR.decl, Param_sets)
  i.eGFR.decl.rel <<- f.treated.decl(i.eGFR.decl.rel, Param_sets)
}
# scale the utility DECREMENTS (1 - multiplier) of CKD stages 2-5 and kidney failure
f.scale.utility.decrement <- function(f) {
  u <- c("u_st.2", "u_st.3", "u_st.4", "u_st.5", "u_hemo_dial", "u_transpl")
  Param_sets[1, u] <<- pmin(1, pmax(0, 1 - (1 - Param_sets[1, u]) * f))
}
# scale disease-management costs (eGFR-related care, dialysis, transplant)
f.scale.health.costs <- function(f) {
  cc <- c("cost.eGFR.inter", "cost.eGFR.slope", "cost.transplant.Y1",
          "cost.transplant.Y2", "cost.dialysis")
  Param_sets[1, cc] <<- Param_sets[1, cc] * f
}
# scale all mortality probabilities (general, CKD-stage, dialysis, post-transplant)
f.scale.mortality <- function(f) {
  cols <- setdiff(colnames(p.Dial.Death), "P_dial.noT")
  p.Dial.Death[, cols] <<- pmin(1, as.matrix(p.Dial.Death[, cols]) * f)
}

# --- scenario definitions ------------------------------------------------------
# Each entry: a short label and a function that changes the base-case inputs.
scenarios <- list(
  # base case
  basecase            = list("Base case (PROPKD > 6; relatives: surveillance costs only until clinical diagnosis)", function() NULL),
  # scenarios listed in the manuscript
  tolv_stop2          = list("Tolvaptan stopping: trial-based discontinuation only", function() Tolv_stop <<- 2),
  tolv_stop3          = list("Tolvaptan stopping: both rules", function() Tolv_stop <<- 3),
  cost.genetic.i0     = list("Index-case genetic test cost = 0", function() Param_sets[1, "cost.genetic.i"] <<- 0),
  cost.tolv0          = list("Tolvaptan cost = 0", function() Param_sets[1, "cost.tolv"] <<- 0),
  disc0               = list("Discount rate 0%", function() { d.c <<- 0; d.e <<- 0 }),
  disc5               = list("Discount rate 5%", function() { d.c <<- 0.05; d.e <<- 0.05 }),
  US_over40           = list("Ultrasound surveillance continues after age 40", function() US_max_age <<- Inf),
  # one-way sensitivity analyses, +/- 20%
  util_decr_m20       = list("Utility decrements -20%", function() f.scale.utility.decrement(0.8)),
  util_decr_p20       = list("Utility decrements +20%", function() f.scale.utility.decrement(1.2)),
  cost_health_m20     = list("Disease-management costs -20%", function() f.scale.health.costs(0.8)),
  cost_health_p20     = list("Disease-management costs +20%", function() f.scale.health.costs(1.2)),
  mort_m20            = list("Mortality -20%", function() f.scale.mortality(0.8)),
  mort_p20            = list("Mortality +20%", function() f.scale.mortality(1.2)),
  eGFR_decl_m20       = list("eGFR decline -20%", function() f.scale.decline(0.8)),
  eGFR_decl_p20       = list("eGFR decline +20%", function() f.scale.decline(1.2)),
  # additional scenarios / sensitivity analyses
  crit2_strict        = list("Criterion 2 with age < 55 and eGFR decline >= 3", function() Crit2_strict <<- TRUE),
  cost.tolv_m50       = list("Tolvaptan cost -50% (e.g. generic price)", function() Param_sets[1, "cost.tolv"] <<- Param_sets[1, "cost.tolv"] * 0.5),
  cost.tolv_m20       = list("Tolvaptan cost -20%", function() Param_sets[1, "cost.tolv"] <<- Param_sets[1, "cost.tolv"] * 0.8),
  cost.tolv_p20       = list("Tolvaptan cost +20%", function() Param_sets[1, "cost.tolv"] <<- Param_sets[1, "cost.tolv"] * 1.2),
  tolv_effect_m20     = list("Tolvaptan effect on eGFR decline -20%", function() f.scale.tolv.effect(0.8)),
  tolv_effect_p20     = list("Tolvaptan effect on eGFR decline +20%", function() f.scale.tolv.effect(1.2)),
  cost.genetic_m20    = list("Genetic test costs (index and relatives) -20%", function() Param_sets[1, c("cost.genetic.i", "cost.genetic.f")] <<- Param_sets[1, c("cost.genetic.i", "cost.genetic.f")] * 0.8),
  cost.genetic_p20    = list("Genetic test costs (index and relatives) +20%", function() Param_sets[1, c("cost.genetic.i", "cost.genetic.f")] <<- Param_sets[1, c("cost.genetic.i", "cost.genetic.f")] * 1.2),
  uptake100           = list("Genetic test uptake 100%", function() Param_sets[1, "scr_uptake"] <<- 1),
  uptake60            = list("Genetic test uptake 60%", function() Param_sets[1, "scr_uptake"] <<- 0.6)
)

scenarios_extra <- list(
  # costs of relatives between a positive genetic test and clinical diagnosis
  egfr_gen       = list("Relatives: eGFR-based cost from the genetic test (larger of eGFR-based and surveillance cost)",
                        function() Precl_cost <<- NA),
  egfr_gen_tolv0 = list("Relatives: eGFR-based cost from the genetic test, tolvaptan cost = 0",
                        function() { Precl_cost <<- NA; Param_sets[1, "cost.tolv"] <<- 0 }),
  precl250       = list("Relatives before clinical diagnosis: monitoring cost 250 per year from age 18",
                        function() Precl_cost <<- 250),
  # who is offered testing
  index_under40  = list("Only index cases diagnosed before age 40 offered genetic testing",
                        function() Index_max_age <<- 40),
  children_only  = list("Cascade testing offered to offspring only (siblings not invited)",
                        function() Cascade_children_only <<- TRUE),
  # mortality by PROPKD risk group (same life expectancy without testing as the base case)
  mort_propkd    = list("Mortality higher with PROPKD score > 6 than <= 6 (hazard ratio 1.7), same overall life expectancy",
                        function() { stopifnot(all(is.finite(Mort_mult_PROPKD)))
                                     Mort_mult_low <<- Mort_mult_PROPKD[["low"]]; Mort_mult_high <<- Mort_mult_PROPKD[["high"]] })
)
args <- commandArgs(trailingOnly = TRUE)
all.sc <- c(scenarios, scenarios_extra)
to.run <- if (length(args) == 0) names(scenarios) else args
stopifnot(all(to.run %in% names(all.sc)))

# --- run --------------------------------------------------------------------------
f.run.12 <- function() {
  args.i <- list(m.pop.index = m.pop.index, a.Rand = a.Rand.i, t.transplant = t.transplant,
                 i.eGFR.decl = i.eGFR.decl, PKD_mutation_age_sex = PKD_mutation_age_sex,
                 Param_sets = Param_sets, p.Dial.Death = p.Dial.Death, t.horizon = t.horizon,
                 m.Rand.ind = m.Rand.ind, p.set = 1, Tolv_stop = Tolv_stop)
  res <- list()
  for (T in 1:2) for (s in 0:2) {
    nm <- paste0(c("ns", "os", "orgs")[s + 1], "_T", T)
    res[[nm]] <- do.call(f.run.index, c(args.i, list(Tolv_elig = T, Screening.sc = s)))
  }
  for (nm in names(res)[1:6]) {
    T <- as.numeric(substring(nm, nchar(nm)))
    res[[paste0(nm, "_rel")]] <- f.run.relative(
      m.pop = m.pop.rel, a.Rand = a.Rand.rel, t.transplant = t.transplant.rel,
      i.eGFR.decl = i.eGFR.decl.rel, Tolv_elig = T, PKD_mutation_age_sex, Param_sets,
      p.Dial.Death, t.horizon, m.Rand = m.Rand.rel, p.set = 1,
      m.pop.index = res[[nm]]$m.pop.index, Tolv_stop = Tolv_stop)
  }
  res
}

dir.create(out.root, recursive = TRUE, showWarnings = FALSE)
log.file <- file.path(out.root, "run_log.txt")
# baseline simulated populations (used for the population figures in the supplement)
saveRDS(list(index = m.pop.index, relatives = m.pop.rel), file.path(out.root, "population_baseline.rds"))
cat("Run started", format(Sys.time()), "| N.index =", N.index, "\n", file = log.file, append = TRUE)

for (sc in to.run) {
  t0 <- Sys.time()
  # restore base case, then apply the scenario change
  for (nm in names(base)) assign(nm, base[[nm]], envir = .GlobalEnv)
  all.sc[[sc]][[2]]()
  v.dwc <- 1 / (1 + d.c) ^ (0:t.horizon)
  v.dwe <- 1 / (1 + d.e) ^ (0:t.horizon)

  res <- f.run.12()
  list2env(res, envir = .GlobalEnv)
  out.dir.det <- file.path(out.root, paste0("Deterministic_", sc))
  sink(file.path(tempdir(), "process_out.txt"))   # keep the console output short
  pdf(NULL)
  source("R files/Process_out/Process_DA_combined.R")
  dev.off(); sink()
  writeLines(all.sc[[sc]][[1]], file.path(out.dir.det, "scenario_description.txt"))
  # outcomes by model cycle for each arm and population (used for the over-time figures)
  saveRDS(lapply(res, function(r) r$m.Out), file.path(out.dir.det, "m_Out_by_cycle.rds"))
  rm(list = names(res)); rm(res); gc(verbose = FALSE)

  msg <- sprintf("%-20s %-55s %5.1f min", sc, all.sc[[sc]][[1]],
                 as.numeric(difftime(Sys.time(), t0, units = "mins")))
  cat(msg, "\n"); cat(msg, "\n", file = log.file, append = TRUE)
}

# --- one table with the incremental results of every scenario run so far --------
dirs <- list.dirs(out.root, recursive = FALSE)
dirs <- dirs[file.exists(file.path(dirs, "summary_lifetime_CE_pooled_per_index.csv"))]
tab <- do.call(rbind, lapply(dirs, function(d) {
  ce <- read.csv(file.path(d, "summary_lifetime_CE_pooled_per_index.csv"), row.names = 1, check.names = FALSE)
  desc <- if (file.exists(file.path(d, "scenario_description.txt"))) readLines(file.path(d, "scenario_description.txt"))[1] else ""
  do.call(rbind, lapply(colnames(ce), function(cmp) data.frame(
    scenario = sub("^Deterministic_", "", basename(d)), description = desc, comparison = cmp,
    incr_cost = ce["Incr_Costs_d", cmp], incr_QALY = ce["Incr_QALY_d", cmp],
    incr_LY = ce["Incr_LYS_d", cmp], ICER = ce["ICER", cmp], NMB_20k = ce["NMB", cmp],
    NMB_30k = ce["Incr_QALY_d", cmp] * 30000 - ce["Incr_Costs_d", cmp])))
}))
write.csv(tab, file.path(out.root, "Scenario_summary_CE_per_index_case.csv"), row.names = FALSE)
cat("Saved", file.path(out.root, "Scenario_summary_CE_per_index_case.csv"), "\n")
