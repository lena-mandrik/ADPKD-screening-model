# =============================================================================
# PSA_setup.R - run ONCE to save all parameters and the population for the PSA
#
# Creates everything that must be identical across all PSA runs and saves it
# to one .rds file:
#   1. Param_sets    - N.sets parameter sets (row s = PSA set s)
#   2. l.Dial.Death  - dialysis/mortality matrix for each set (element s = set s)
#   3. pop           - the simulated population of index cases AND relatives,
#                      with all their random numbers. Generated once with the
#                      mean parameter set (row 1), so every PSA set runs on the
#                      same people and differences between sets reflect
#                      parameter uncertainty only.
#
# Run from the project root (the folder containing "R files/" and "Data/"):
#   Rscript "R files/PSA_setup.R"                         (uses defaults below)
#   PSA_RUNS=1000 N_INDEX=5000 Rscript "R files/PSA_setup.R"
# or source() it from the Rmd (values already defined there are used).
# =============================================================================

cat("PSA setup started:", format(Sys.time()), "\n")

suppressPackageStartupMessages({
  library(utils); library(mvtnorm); library(truncnorm); library(dplyr); library(tidyr)
})

# ---- 1. Settings --------------------------------------------------------------
# Priority: environment variable (HPC) > object already defined (Rmd) > default
f.setting <- function(name, env_var, default) {
  v <- Sys.getenv(env_var, unset = NA)
  if (!is.na(v)) return(as.numeric(v))
  if (exists(name, envir = .GlobalEnv)) return(get(name, envir = .GlobalEnv))
  default
}

PSA_settings <- list(
  PSA_runs    = f.setting("N.sets",    "PSA_RUNS",    1000),
  N.index     = f.setting("N.index",   "N_INDEX",     100000),
  t.horizon   = f.setting("t.horizon", "T_HORIZON",   100),
  d.c         = f.setting("d.c",       "DISC_C",      0.035),
  d.e         = f.setting("d.e",       "DISC_E",      0.035),
  lambda      = f.setting("lambda",    "LAMBDA",      20000),
  Tolv_stop   = f.setting("Tolv_stop", "TOLV_STOP",   1),
  seed.params = f.setting("seed",      "SEED_PARAMS", 2024)
)
setup.file <- Sys.getenv("PSA_SETUP", unset = file.path("Results", "PSA", "PSA_setup.rds"))
dir.create(dirname(setup.file), recursive = TRUE, showWarnings = FALSE)

# Put settings in the global space: the population scripts read them from there
list2env(PSA_settings, envir = .GlobalEnv)
run_mode <- "PSA"
p.set    <- 1          # population is generated with the mean parameter set
print(unlist(PSA_settings))

# ---- 2. Functions and input data -----------------------------------------------
source("R files/Load.Data.R")
source("R files/Set.Params.R")
source("R files/pop.func.R")
source("R files/NHD.R")
source("R files/Outcomes.R")

# ---- 3. Parameter sets ---------------------------------------------------------
set.seed(seed.params)
Param_sets <- f.generate_parameters(Parameters, PSA_runs)
stopifnot(nrow(Param_sets) == PSA_runs, !anyNA(Param_sets))

# Dialysis / mortality matrices, one per set (same order as Param_sets rows)
dial_has_pset <- "p.set" %in% names(formals(f.Param.Dial))
l.Dial.Death  <- vector("list", PSA_runs)
for (s in seq_len(PSA_runs)) {
  if (dial_has_pset) {
    l.Dial.Death[[s]] <- as.matrix(f.Param.Dial(par.Dialysis.by.age, Death.All.cause, Death.HR,
                                                Param_sets, p.set = s))
  } else {
    # older version of f.Param.Dial reads p.set from the global space
    assign("p.set", s, envir = .GlobalEnv)
    l.Dial.Death[[s]] <- as.matrix(f.Param.Dial(par.Dialysis.by.age, Death.All.cause, Death.HR,
                                                Param_sets))
  }
  if (s %% 100 == 0) message("Dialysis/mortality set ", s, " of ", PSA_runs)
}
p.set <- 1

prob.ok <- sapply(l.Dial.Death, function(m) all(m >= 0 & m <= 1, na.rm = TRUE))
if (!all(prob.ok)) warning("Probabilities outside [0,1] in sets: ",
                           paste(which(!prob.ok), collapse = ", "))

# ---- 4. Population (index cases + relatives), generated once ---------------------
needed <- c("m.pop.index", "m.Rand.ind", "a.Rand.i", "t.transplant", "i.eGFR.decl",
            "m.pop.rel", "m.Rand.rel", "a.Rand.rel", "t.transplant.rel", "i.eGFR.decl.rel")

# Remove population objects left over from earlier chunks/runs in this session,
# so the saved ones are guaranteed to be generated here
rm(list = intersect(needed, ls(envir = .GlobalEnv)), envir = .GlobalEnv)

objs_before <- ls(envir = .GlobalEnv, all.names = TRUE)

pop_scripts <- c("R files/pop.i.R",           # index cases (uses set.seed(p.set))
                 "R files/pop.r.R",           # relatives
                 "R files/suppl_ind_func.R",  # random numbers, transplant times, eGFR decline: index
                 "R files/suppl_rel_func.R",  # same for relatives
                 "R files/suppl_US_func.R")   # ultrasound inputs for relatives

not_found <- pop_scripts[!file.exists(pop_scripts)]
if (length(not_found) > 0) stop("Population scripts not found (check file names): ",
                                paste(not_found, collapse = ", "))

for (f in pop_scripts) {
  message("Sourcing ", f)
  source(f)
}

# Save the required objects plus anything else the scripts created
new_objs <- setdiff(ls(envir = .GlobalEnv, all.names = TRUE), c(objs_before, "objs_before", "f"))
pop_objs <- union(needed, new_objs)

missing_objs <- setdiff(needed, ls(envir = .GlobalEnv))
if (length(missing_objs) > 0) stop("Population objects not created: ", paste(missing_objs, collapse = ", "))

pop <- mget(pop_objs, envir = .GlobalEnv)
cat("Saved population objects:", paste(names(pop), collapse = ", "), "\n")
cat("Index cases:", nrow(pop$m.pop.index), " Relatives:", nrow(pop$m.pop.rel), "\n")

# ---- 5. Save ---------------------------------------------------------------------
saveRDS(list(settings     = PSA_settings,
             Param_sets   = Param_sets,
             l.Dial.Death = l.Dial.Death,
             pop          = pop,
             meta = list(created             = Sys.time(),
                         R.version           = R.version.string,
                         Parameters          = Parameters,     # to detect later input changes
                         par.Dialysis.by.age = par.Dialysis.by.age,
                         Death.All.cause     = Death.All.cause,
                         Death.HR            = Death.HR)),
        setup.file)

cat("Saved:", setup.file, "(", round(file.size(setup.file) / 1e6, 1), "MB )\n")
cat("PSA setup finished:", format(Sys.time()), "\n")
