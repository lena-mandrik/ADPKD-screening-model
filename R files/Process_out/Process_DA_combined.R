################################################################################
# Process_DA_combined.R
#
# DETERMINISTIC summary across BOTH populations (index cases + relatives).
# Complements Process_DA.R (index only). Source this from the Rmd AFTER the
# relatives chunk, when all twelve scenario objects exist in the workspace:
#   index:     ns_T1, os_T1, orgs_T1, ns_T2, os_T2, orgs_T2
#   relatives: ns_T1_rel, os_T1_rel, orgs_T1_rel, ns_T2_rel, os_T2_rel, orgs_T2_rel
# e.g. in the Rmd:
#   if (run_mode == "Deterministic") source("R files/Process_out/Process_DA_combined.R")
#
# Produces, in the Global space and in Results/Deterministic/ as CSV/PNG:
#   res.tables   - $index / $relatives / $pooled lifetime summary tables
#                  (all m.Out outcomes + event counts; pooled,
#                   per person over the pooled population)
#   res.tables$pooled_per_index and res.CE.index - the same pooled results expressed per
#                  INDEX CASE (index + their relatives), the unit used by the PSA
#   res.CE       - incremental costs/QALYs/LYS, ICER, NMB (pooled, discounted),
#                  each screening scenario vs no screening, same tolvaptan criterion
#   res.overdiag - relatives overdiagnosis =
#                  (incidence screening - incidence no screening)/screen-detected
#   res.plots    - list of ggplot objects (also printed and saved as PNG)
################################################################################

stopifnot(exists("f.lifetime.summary") || {source("R files/summary_outcomes.R"); TRUE})

# --- assemble the scenario lists (names must match between the two lists) ----
l.index.det <- list(ns_T1 = ns_T1, os_T1 = os_T1, orgs_T1 = orgs_T1,
                    ns_T2 = ns_T2, os_T2 = os_T2, orgs_T2 = orgs_T2)
l.rel.det   <- list(ns_T1 = ns_T1_rel, os_T1 = os_T1_rel, orgs_T1 = orgs_T1_rel,
                    ns_T2 = ns_T2_rel, os_T2 = os_T2_rel, orgs_T2 = orgs_T2_rel)

# screening scenario vs its no-screening comparator (same tolvaptan criterion)
comparisons.det <- list(c("os_T1", "ns_T1"), c("orgs_T1", "ns_T1"),
                        c("os_T2", "ns_T2"), c("orgs_T2", "ns_T2"))

# --- lifetime tables: index / relatives / pooled  ------------------
res.tables <- f.summary.tables(l.index.det, l.rel.det)

cat("\nPopulation sizes: N.index =", res.tables$N.index,
    "; N.relatives =", res.tables$N.relatives,
    "(", round(res.tables$N.relatives / res.tables$N.index, 2),
    "relatives per index case)\n")

cat("\n==== Lifetime outcomes per INDEX CASE ====\n")
print(round(res.tables$index, 3))
cat("\n==== Lifetime outcomes per RELATIVE ====\n")
print(round(res.tables$relatives, 3))
cat("\n==== Lifetime outcomes per person, POOLED  ====\n")
print(round(res.tables$pooled, 3))
cat("\n==== Lifetime outcomes per INDEX CASE including their relatives, POOLED ====\n")
cat("(per-person rows x", round((res.tables$N.index + res.tables$N.relatives) / res.tables$N.index, 4),
    "people per index case; same unit as 'pooled_per_index' in the PSA)\n")
print(round(res.tables$pooled_per_index, 3))

# --- incremental CE on the pooled values -------------------------------------
res.CE <- f.ce.table(res.tables$pooled, comparisons.det, lambda. = lambda)
colnames(res.CE) <- sapply(comparisons.det, function(cmp) paste0(cmp[1], "_vs_", cmp[2]))
cat("\n==== Incremental CE (pooled, discounted), lambda =", lambda, "====\n")
cat("(ICER = -Inf flags a dominant strategy: more QALYs at lower cost;",
    "Inf flags a dominated one - read NMB alongside)\n")
print(round(res.CE, 3))

# the same incremental analysis per index case (index + their relatives). The ICER is
# identical; incremental costs, QALYs, life years and NMB are scaled by people per index case.
res.CE.index <- f.ce.table(res.tables$pooled_per_index, comparisons.det, lambda. = lambda)
colnames(res.CE.index) <- colnames(res.CE)
cat("\n==== Incremental CE (per index case incl. relatives, discounted), lambda =", lambda, "====\n")
print(round(res.CE.index, 3))

# --- relatives overdiagnosis -------------------------------------------------
res.overdiag <- f.overdiag.table(l.rel.det, comparisons.det)
colnames(res.overdiag) <- colnames(res.CE)
cat("\n==== Overdiagnosis in relatives ====\n")
print(round(res.overdiag, 4))

# --- effect of screening on age at kidney failure, person by person ----------
res.ESRD <- f.esrd.paired(l.index.det, l.rel.det, comparisons.det)
colnames(res.ESRD) <- colnames(res.CE)
cat("\n==== Age at kidney failure (ESRD): same people compared between arms ====\n")
cat("(Mean_delay_yrs = change in ESRD age among people reaching ESRD in both arms;",
    "Diff_mean_age_ESRD = Within_person + Composition, plus a small term for new ESRD cases)\n")
print(round(res.ESRD, 4))

# --- write CSVs and plots ----------------------------------------------------
if (!exists("out.dir.det")) out.dir.det <- "Results/Deterministic"  # set out.dir.det beforehand to save elsewhere
f.write.summary.csvs(res.tables, ce = res.CE, overdiag = res.overdiag,
                     out.dir = out.dir.det, prefix = "summary_lifetime", ce.index = res.CE.index, esrd = res.ESRD)

res.plots <- f.summary.plots(l.index.det, l.rel.det, res.tables$pooled,
                             comparisons.det, lambda. = lambda)
for (p in res.plots) print(p)          # render inline (knits into the Rmd)
f.save.plots(res.plots, out.dir = out.dir.det)

cat("\nSaved CSVs and plots to '", out.dir.det, "'\n", sep = "")
