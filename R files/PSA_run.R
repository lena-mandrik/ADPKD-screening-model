# =============================================================================
# PSA_run.R - runs ONE PSA parameter set (one HPC array task)
#
# Array task k uses parameter set k and saves Results/PSA/sets/PSA_set_000k.rds
# For each set it runs the 6 scenarios for index cases, and then the relatives
# of those index cases under the same scenario.

# Requires: PSA_setup.R has been run (Results/PSA/PSA_setup.rds exists)
# =============================================================================

if (!exists("PSA_local")) PSA_local <- FALSE

job_ID   <- Sys.getenv("SLURM_ARRAY_JOB_ID", unset = format(Sys.time(), "%Y%m%d-%H%M%S"))
array_ID <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = Sys.getenv("PSA_SET", unset = "1"))
cat("Job ID:", job_ID, " Array ID:", array_ID, "\n")

suppressPackageStartupMessages({
  library(utils); library(mvtnorm); library(truncnorm); library(dplyr); library(tidyr)
})

setup.file <- Sys.getenv("PSA_SETUP", unset = file.path("Results", "PSA", "PSA_setup.rds"))
out.dir    <- Sys.getenv("PSA_OUT",   unset = file.path("Results", "PSA", "sets"))
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

# ---- Functions and input data -----------------------------------------------------
source("R files/Load.Data.R")
source("R files/Set.Params.R")
source("R files/pop.func.R")
source("R files/NHD.R")
source("R files/Outcomes.R")
source("R files/Run_index.R")
source("R files/Run_relatives.R")

# ---- Load the common setup ---------------------------------------------------------
if (!file.exists(setup.file)) stop("Setup file not found: ", setup.file, ". Run PSA_setup.R first.")
PSA_setup <- readRDS(setup.file)

if (!identical(PSA_setup$meta$Parameters, Parameters)) {
  stop("Data/Parameters.txt has changed since PSA_setup.rds was created (",
       format(PSA_setup$meta$created), "). Re-run PSA_setup.R.")
}

# Settings (N.index, t.horizon, d.c, d.e, lambda, Tolv_stop, ...) and the fixed
# population (m.pop.index, m.pop.rel, random numbers, ...) go to the global space,
# because the model functions read some of these objects from there
list2env(PSA_setup$settings, envir = .GlobalEnv)
list2env(PSA_setup$pop,      envir = .GlobalEnv)

source("R files/suppl_US_func.R")
run_mode <- "PSA"

v.dwc <- 1 / (1 + d.c) ^ (0:t.horizon)
v.dwe <- 1 / (1 + d.e) ^ (0:t.horizon)

# Scenarios: 0 - no screening, 1 - opportunistic, 2 - organised;
# Tolv_elig: 1 - CKD stage, 2 - CKD stage or PROPKD
scenarios <- data.frame(scenario     = c("ns_T1", "ns_T2", "os_T1", "os_T2", "orgs_T1", "orgs_T2"),
                        Screening.sc = c(0, 0, 1, 1, 2, 2),
                        Tolv_elig    = c(1, 2, 1, 2, 1, 2),
                        stringsAsFactors = FALSE)

# ---- Helpers -------------------------------------------------------------------------

# Individual eGFR decline without tolvaptan is part of the fixed population, but
# the tolvaptan effect is a PSA parameter, so the treated columns are rebuilt
# for each set (same formula as f.eGFR.decl)
f.update_tolv_effect <- function(i.decl, Param_1) {
  i.decl[, "eGFR_dec_T.St1.2"] <- pmax(i.decl[, "eGFR_dec"] - Param_1[1, "Tolv_eGFR.dec_st2"],   0)
  i.decl[, "eGFR_dec_T.St3.4"] <- pmax(i.decl[, "eGFR_dec"] - Param_1[1, "Tolv_eGFR.dec_st3.4"], 0)
  i.decl
}

# Lifetime totals per person from m.Out (rows x cycles)
f.summarise_out <- function(m.Out) {
  s <- function(r) if (r %in% rownames(m.Out)) sum(m.Out[r, ]) else NA_real_
  f <- function(r) if (r %in% rownames(m.Out)) m.Out[r, 1]      else NA_real_
  c(LYS_d = s("LYS_d"),   LYS_nd  = s("LYS_n.d"),
    QALY_d = s("QALY_d"), QALY_nd = s("QALY_n.d"),
    Costs_d = s("Costs_d"), Costs_nd = s("Costs_n.d"),
    Cost_screen = f("Cost_screen"),
    PY_dialysis = s("Dialysis"), N_transplant = s("Transplant"), PY_tolvaptan = s("Tolvaptan"),
    Yrs_Tolv_mean = f("Yrs_Tolv_mean"))
}

f.check_out <- function(res, who) {
  if (is.null(res$m.Out)) {
    stop("f.run.", who, " returned no m.Out in PSA mode. In the `results <- switch(run_mode, ...)` ",
         "block of Run_", who, ".R, add `m.Out = m.Out` to the PSA list.")
  }
}

# ---- Run one parameter set -------------------------------------------------------------
f.run_psa_set <- function(psa_id, overwrite = FALSE) {

  psa_id   <- as.integer(psa_id)
  out.file <- file.path(out.dir, sprintf("PSA_set_%04i.rds", psa_id))
  if (file.exists(out.file) && !overwrite) {
    message("Set ", psa_id, " already done, skipping: ", out.file)
    return(invisible(out.file))
  }
  if (is.na(psa_id) || psa_id < 1 || psa_id > nrow(PSA_setup$Param_sets)) {
    stop("PSA set ", psa_id, " outside 1:", nrow(PSA_setup$Param_sets))
  }

  t0 <- Sys.time()
  cat("Started PSA set", psa_id, "at", format(t0, "%H:%M:%S"), "\n")

  # One-row parameter matrix, used with p.set = 1. This also protects against any
  # code that indexes Param_sets[, "x"] without p.set (it would otherwise recycle
  # a whole column of 1000 values across individuals).
  Param_1      <- PSA_setup$Param_sets[psa_id, , drop = FALSE]
  p.Dial.Death <- PSA_setup$l.Dial.Death[[psa_id]]
  i.decl.ind   <- f.update_tolv_effect(PSA_setup$pop$i.eGFR.decl,     Param_1)
  i.decl.rel   <- f.update_tolv_effect(PSA_setup$pop$i.eGFR.decl.rel, Param_1)

  # Same objects in the global space, for functions that read globals
  assign("Param_sets",      Param_1,      envir = .GlobalEnv)
  assign("p.set",           1,            envir = .GlobalEnv)
  assign("p.Dial.Death",    p.Dial.Death, envir = .GlobalEnv)
  assign("i.eGFR.decl",     i.decl.ind,   envir = .GlobalEnv)
  assign("i.eGFR.decl.rel", i.decl.rel,   envir = .GlobalEnv)

  N_ind <- nrow(m.pop.index)
  N_rel <- nrow(m.pop.rel)
  l.mOut  <- list(index = list(), relatives = list())
  summ    <- list()

  for (k in seq_len(nrow(scenarios))) {
    sc <- scenarios[k, ]
    set.seed(psa_id)   # all randomness is pre-generated; seed only as a safeguard

    # ---- Index cases
    res_i <- f.run.index(m.pop.index = m.pop.index, a.Rand = a.Rand.i, t.transplant = t.transplant,
                         i.eGFR.decl = i.decl.ind, Tolv_elig = sc$Tolv_elig,
                         PKD_mutation_age_sex = PKD_mutation_age_sex, Param_sets = Param_1,
                         p.Dial.Death = p.Dial.Death, t.horizon = t.horizon,
                         m.Rand.ind = m.Rand.ind, p.set = 1,
                         Screening.sc = sc$Screening.sc, Tolv_stop = Tolv_stop)
    f.check_out(res_i, "index")

    # ---- Relatives of these index cases (same scenario)
    res_r <- f.run.relative(m.pop = m.pop.rel, a.Rand = a.Rand.rel, t.transplant = t.transplant.rel,
                            i.eGFR.decl = i.decl.rel, Tolv_elig = sc$Tolv_elig,
                            PKD_mutation_age_sex = PKD_mutation_age_sex, Param_sets = Param_1,
                            p.Dial.Death = p.Dial.Death, t.horizon = t.horizon,
                            m.Rand = m.Rand.rel, p.set = 1,
                            m.pop.index = res_i$m.pop.index, Tolv_stop = Tolv_stop)
    f.check_out(res_r, "relatives")

    l.mOut$index[[sc$scenario]]     <- res_i$m.Out
    l.mOut$relatives[[sc$scenario]] <- res_r$m.Out

    s_i <- f.summarise_out(res_i$m.Out)   # per index case
    s_r <- f.summarise_out(res_r$m.Out)   # per relative
    s_p  <- (N_ind * s_i + N_rel * s_r) / N_ind             # index + their relatives, per index case
    s_pp <- (N_ind * s_i + N_rel * s_r) / (N_ind + N_rel)   # index + relatives, per person (as in the deterministic "pooled" table)

    summ[[k]] <- data.frame(psa_id = psa_id, scenario = sc$scenario,
                            Screening.sc = sc$Screening.sc, Tolv_elig = sc$Tolv_elig,
                            population = c("index", "relatives", "pooled_per_index", "pooled_per_person"),
                            N = c(N_ind, N_rel, N_ind, N_ind + N_rel),
                            rbind(s_i, s_r, s_p, s_pp), row.names = NULL, check.names = FALSE)
    cat("  ", sc$scenario, "done\n")
  }

  out <- list(psa_id   = psa_id,
              job_ID   = job_ID,
              params   = PSA_setup$Param_sets[psa_id, ],
              summary  = do.call(rbind, summ),
              m.Out    = l.mOut,
              settings = PSA_setup$settings,
              runtime_min = as.numeric(difftime(Sys.time(), t0, units = "mins")))

  # Write to a temporary file first, so an interrupted job never leaves a
  # half-written result that looks complete
  tmp <- paste0(out.file, ".tmp")
  saveRDS(out, tmp)
  file.rename(tmp, out.file)

  cat("Finished PSA set", psa_id, "in", round(out$runtime_min, 1), "min:", out.file, "\n")
  invisible(out.file)
}

# ---- Run when called by Rscript / HPC ------------------------------------------------------
if (!PSA_local) {
  tryCatch(f.run_psa_set(as.integer(array_ID)),
           error = function(e) {
             message("PSA set ", array_ID, " FAILED: ", conditionMessage(e))
             if (!interactive()) quit(status = 1)
           })
}
