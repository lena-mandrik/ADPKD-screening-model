################################################################################
# summary_outcomes.R
#
# Summary-outcome engine for the ADPKD model. Used by Process_DA_combined.R
# (Deterministic mode, sourced from the Rmd).
#
# Provides:
#   f.lifetime.summary(res, population)  - lifetime summary of ONE run:
#       every m.Out outcome summed over the horizon + event counts and mean
#       event ages from m.Diag.out (+ relatives-only diagnosis-route and
#       false-positive breakdowns)
#   f.pool(v.i, v.r, N.i, N.r)   - pooling (per person over
#       the pooled population): per-person rows population-weighted, count
#       rows summed, Yrs_Tolv_mean_treated weighted by numbers treated
#   f.summary.tables(l.index, l.rel)     - three matrices (index / relatives /
#       pooled), one column per scenario
#   f.ce.table(tbl.pooled, comparisons, lambda) - incremental costs/QALYs/LYS,
#       ICER and NMB on the pooled discounted values
#   f.overdiag.table(l.rel, comparisons) - overdiagnosis =
#       (incidence screening arm - incidence no-screening arm) /
#        number of screen-detected cases, plus FP counts
#   f.summary.plots(l.index, l.rel, tbl.pooled, comparisons, lambda) - list of
#       ggplot objects (survival, CKD person-years, treatment states over time,
#       cumulative discounted cost/QALY, CE plane, relatives diagnosis routes)
#   f.save.plots(plots, out.dir)         - write the plots as PNGs
#   f.write.summary.csvs(...)            - write all tables as CSVs
#   f.summary.checks(tbls, l.rel, comparisons, l.index) - logic checks
#       returned as a flat pass/fail table
#
# Every scenario object is the list returned by f.run.index()/f.run.relative()
# (Deterministic or Testing mode: both contain m.Out, m.Diag.out and the
# population matrix, which is all this script uses).
################################################################################

# ---------------------------------------------------------------------------
# Row classification, used for pooling: per-person rows are population-weighted
# averages; count rows are summed; derived rows are recomputed after pooling.
.rows.perperson <- c("LYS_n.d","LYS_d","QALY_n.d","QALY_d","Costs_n.d","Costs_d",
                     "Cost_screen","Yrs_CKD1","Yrs_CKD2","Yrs_CKD3","Yrs_CKD4",
                     "Yrs_CKD5","Yrs_Dial_transpl","Yrs_Dialysis","Prop_Transplant",
                     "Yrs_Tolvaptan","Yrs_Tolv_mean")
.rows.counts    <- c("N","N_disease","N_invited","N_screened","N_mutation_known",
                     "N_ESRD_ever","N_dial_elig","N_transplant","N_tolv_ever","N_deaths")

# ---------------------------------------------------------------------------
#' Lifetime summary of one scenario run
#' @param res        list returned by f.run.index() / f.run.relative()
#' @param population "index" or "relative"
#' @return named numeric vector (relatives get extra rows; index gets NA there)
f.lifetime.summary <- function(res, population = "index"){

  m.Out  <- res$m.Out
  m.Diag <- res$m.Diag.out
  m.pop  <- if (population == "index") res$m.pop.index else res$m.pop.rel
  N      <- nrow(m.pop)

  mean.if.any <- function(x) if (length(x) > 0) mean(x) else NA_real_

  v <- c(
    # ---- all m.Out outcomes, over the lifetime -------------------------------
    LYS_n.d    = sum(m.Out["LYS_n.d", ]),
    LYS_d      = sum(m.Out["LYS_d", ]),
    QALY_n.d   = sum(m.Out["QALY_n.d", ]),
    QALY_d     = sum(m.Out["QALY_d", ]),
    Costs_n.d  = sum(m.Out["Costs_n.d", ]),
    Costs_d    = sum(m.Out["Costs_d", ]),
    Cost_screen = unname(m.Out["Cost_screen", 1]),   # year-1 only by design
    # annual state proportions summed = expected YEARS in the state per person
    Yrs_CKD1   = sum(m.Out["CKD1", ]),
    Yrs_CKD2   = sum(m.Out["CKD2", ]),
    Yrs_CKD3   = sum(m.Out["CKD3", ]),
    Yrs_CKD4   = sum(m.Out["CKD4", ]),
    Yrs_CKD5   = sum(m.Out["CKD5", ]),
    Yrs_Dial_transpl = sum(m.Out["Dial_transpl", ]),
    Yrs_Dialysis     = sum(m.Out["Dialysis", ]),
    N_disease = if (population == "relative") sum(m.pop[, "Mutation"] != 0) else N,

    # "Transplant" in m.Out flags only the YEAR OF the transplant, so summing it
    # gives the PROPORTION of the cohort ever transplanted - not person-years.
    Prop_Transplant  = sum(m.Out["Transplant", ]),
    Yrs_Tolvaptan    = sum(m.Out["Tolvaptan", ]),
    Yrs_Tolv_mean         = unname(m.Out["Yrs_Tolv_mean", 1]),
    Yrs_Tolv_mean_treated = unname(m.Out["Yrs_Tolv_mean_treated", 1]),

    # ---- event counts from m.Diag.out / population ---------------------------
    N           = N,
    N_invited   = sum(m.pop[, "Invited"]),
    N_screened  = sum(m.pop[, "Screened"]),
    N_mutation_known = if (population == "index") sum(m.pop[, "Mutation_known"])
                       else sum(m.Diag[, "mutation_known"]),
    N_ESRD_ever  = sum(m.Diag[, "age_ESRD"] > 0),
    N_dial_elig  = sum(m.Diag[, "age_dial_elig"] > 0),
    N_transplant = sum(m.Diag[, "age_transpl_act"] > 0),
    N_tolv_ever  = sum(m.Diag[, "yr_tolv"] > 0),
    N_deaths     = sum(m.Diag[, "age.death"] > 0),

    # ---- mean event ages (illogical-value checks read these) -----------------
    mean_age_ESRD  = mean.if.any(m.Diag[m.Diag[, "age_ESRD"] > 0, "age_ESRD"]),
    mean_age_death = mean.if.any(m.Diag[m.Diag[, "age.death"] > 0, "age.death"]),
    mean_age_tolv  = mean.if.any(m.Diag[m.Diag[, "age.tolv"] > 0, "age.tolv"]),
    # mean age at kidney failure OR death, whichever comes first, over EVERYONE
    # with the disease (all index cases; relatives who carry the mutation). mean_age_ESRD above
    # is a mean over only those who reach ESRD, and that group changes between scenarios:
    # people whose ESRD is delayed beyond their death leave it, and they are the ones with the
    # latest ESRD, so mean_age_ESRD can FALL although nobody reaches ESRD earlier. This row is
    # computed over the same people in every scenario, so it moves in the direction of the
    # effect. See also f.esrd.paired() below.
    mean_age_ESRD_or_death = {
      dis <- if (population == "relative") m.pop[, "Mutation"] != 0 else rep(TRUE, N)
      mean.if.any(ifelse(m.Diag[dis, "age_ESRD"] > 0, m.Diag[dis, "age_ESRD"], m.Diag[dis, "age.death"]))
    }
  )

  # ---- relatives-only: subgroups, diagnosis routes, false positives ----------
  if (population == "relative") {
    carr <- m.pop[, "Mutation"] != 0
    v <- c(v,
      N_carriers        = sum(carr),
      N_conf_positive   = sum(carr  & m.Diag[, "mutation_known"] == 1),
      N_conf_negative   = sum(!carr & m.pop[, "Screened"] == 1),
      N_in_surv         = sum(m.Diag[, "in_surv"] == 1),
      N_diag_clin       = sum(m.Diag[, "diag_route"] > 0),
      N_diag_US         = sum(m.Diag[, "diag_route"] == 1),
      N_diag_sympt      = sum(m.Diag[, "diag_route"] == 2),
      N_diag_KF         = sum(m.Diag[, "diag_route"] == 3),
      N_FP_US           = sum(m.Diag[, "diag_route"] == 4),
      N_carrier_never_dx = sum(carr & m.Diag[, "diag_route"] == 0),
      mean_age_diag_clin = mean.if.any(m.Diag[m.Diag[, "age_diag_clin"] > 0, "age_diag_clin"])
    )
  }
  v
}

# ---------------------------------------------------------------------------
#'  per person over the pooled (index + relatives) population
f.pool <- function(v.i, v.r, N.i, N.r){
  shared <- intersect(names(v.i), names(v.r))
  v <- setNames(rep(NA_real_, length(shared)), shared)

  pp <- intersect(shared, .rows.perperson)
  v[pp] <- (N.i * v.i[pp] + N.r * v.r[pp]) / (N.i + N.r)

  ct <- intersect(shared, .rows.counts)
  v[ct] <- v.i[ct] + v.r[ct]

  # mean years on tolvaptan among the treated: weight by numbers treated
  n.t <- c(v.i["N_tolv_ever"], v.r["N_tolv_ever"])
  v["Yrs_Tolv_mean_treated"] <-
    if (sum(n.t) > 0) (n.t[1] * v.i["Yrs_Tolv_mean_treated"] +
                       n.t[2] * v.r["Yrs_Tolv_mean_treated"]) / sum(n.t) else 0

  # mean event ages: weight by numbers with the event
  for (pair in list(c("mean_age_ESRD",  "N_ESRD_ever"),
                    c("mean_age_death", "N_deaths"),
                    c("mean_age_tolv",  "N_tolv_ever"),
                    c("mean_age_ESRD_or_death", "N_disease"))) {
    a <- pair[1]; n <- pair[2]
    tot <- v.i[n] + v.r[n]
    v[a] <- if (tot > 0) sum(c(v.i[n] * v.i[a], v.r[n] * v.r[a]), na.rm = TRUE) / tot else NA_real_
  }
  v
}

# ---------------------------------------------------------------------------
#' Re-express a pooled per-PERSON table per INDEX CASE (index case + their relatives).
#' Per-person rows are multiplied by (N.i + N.r) / N.i, i.e. the number of people in an
#' average family; this is the same unit as "pooled_per_index" in the PSA
#' ((N.i * index + N.r * relatives) / N.i). Counts, mean event ages and mean years on
#' tolvaptan among the treated do not depend on the denominator and are left unchanged.
#' Yrs_Tolv_mean (a mean over all people) is rescaled like the other per-person rows.
f.per.index <- function(tbl.pooled, N.i, N.r){
  tbl <- tbl.pooled
  pp  <- intersect(rownames(tbl), .rows.perperson)
  tbl[pp, ] <- tbl[pp, , drop = FALSE] * (N.i + N.r) / N.i
  tbl
}

# ---------------------------------------------------------------------------
#' Build the summary tables (scenarios as columns):
#'   index, relatives, pooled (per person over index + relatives) and
#'   pooled_per_index (index case + their relatives, per index case)
#' @param l.index,l.rel named lists of scenario objects, SAME names/order
f.summary.tables <- function(l.index, l.rel){
  stopifnot(identical(names(l.index), names(l.rel)))
  # every scenario, index cases and relatives, must have been run with the same tolvaptan stopping rule
  stop.rules <- unlist(lapply(c(l.index, l.rel), function(s) s$Tolv_stop))
  if (length(unique(stop.rules)) > 1)
    stop("Scenarios were run with different tolvaptan stopping rules (Tolv_stop): ",
         paste(c(paste0(names(l.index), " index"), paste0(names(l.rel), " relatives")), stop.rules, sep = " = ", collapse = "; "))
  tbl.i <- sapply(l.index, f.lifetime.summary, population = "index")
  tbl.r <- sapply(l.rel,   f.lifetime.summary, population = "relative")
  N.i <- nrow(l.index[[1]]$m.pop.index)
  N.r <- nrow(l.rel[[1]]$m.pop.rel)
  tbl.p <- sapply(names(l.index), function(sc)
    f.pool(tbl.i[, sc], tbl.r[, sc], N.i, N.r))
  list(index = tbl.i, relatives = tbl.r, pooled = tbl.p,
       pooled_per_index = f.per.index(tbl.p, N.i, N.r),
       N.index = N.i, N.relatives = N.r)
}

# ---------------------------------------------------------------------------
#' Incremental CE on the pooled per-person discounted values
#' @param comparisons list of c(screening_scenario, no_screening_comparator)
f.ce.table <- function(tbl.pooled, comparisons, lambda. = 20000){
  sapply(comparisons, function(cmp){
    scr <- cmp[1]; ns <- cmp[2]
    dC <- tbl.pooled["Costs_d", scr] - tbl.pooled["Costs_d", ns]
    dQ <- tbl.pooled["QALY_d",  scr] - tbl.pooled["QALY_d",  ns]
    dL <- tbl.pooled["LYS_d",   scr] - tbl.pooled["LYS_d",   ns]
    ICER <- if (dQ > 0 & dC <= 0) -Inf        # dominant
            else if (dQ <= 0 & dC >= 0) Inf   # dominated
            else dC / dQ
    c(Incr_Costs_d = dC, Incr_QALY_d = dQ, Incr_LYS_d = dL,
      ICER = ICER, NMB = lambda. * dQ - dC)
  })
}

# ---------------------------------------------------------------------------
#' Effect of screening on the age at kidney failure (ESRD), person by person.
#' The same simulated people are followed in the screening arm and in its comparator, so each
#' person's ESRD age can be compared directly. For each comparison (index + relatives together):
#'   N_ESRD_comparator / N_ESRD_screening - people reaching ESRD in each arm
#'   N_ESRD_both      - reach ESRD in both arms
#'   N_later / N_same / N_earlier - of those, ESRD later / unchanged / earlier with screening
#'   Mean_delay_yrs   - mean change in ESRD age among those reaching ESRD in both arms
#'                      (this is "how much later do people reach ESRD")
#'   N_ESRD_avoided   - reach ESRD in the comparator but die without ESRD with screening
#'   Mean_age_avoided - ESRD age of those people in the comparator
#'   N_ESRD_new       - reach ESRD only with screening (they live longer and so reach it)
#'   Diff_mean_age_ESRD - change in the conditional mean_age_ESRD of the summary table
#'   Within_person / Composition - its two parts (new ESRD cases in the screening arm are in neither):
#'                      delay in people with ESRD in both arms, and the effect of late-ESRD
#'                      people leaving the group over which the mean is taken
f.esrd.paired <- function(l.index, l.rel, comparisons){
  ages <- function(sc) c(l.index[[sc]]$m.Diag.out[, "age_ESRD"], l.rel[[sc]]$m.Diag.out[, "age_ESRD"])
  sapply(comparisons, function(cmp){
    b <- ages(cmp[1]); a <- ages(cmp[2])              # b = screening arm, a = comparator
    both <- a > 0 & b > 0; lost <- a > 0 & b == 0; new <- a == 0 & b > 0
    c(N_ESRD_comparator = sum(a > 0), N_ESRD_screening = sum(b > 0), N_ESRD_both = sum(both),
      N_later = sum(b[both] > a[both]), N_same = sum(b[both] == a[both]), N_earlier = sum(b[both] < a[both]),
      Mean_delay_yrs   = if (any(both)) mean(b[both] - a[both]) else NA,
      N_ESRD_avoided   = sum(lost),
      Mean_age_avoided = if (any(lost)) mean(a[lost]) else NA,
      Mean_age_others  = if (any(both)) mean(a[both]) else NA,
      N_ESRD_new       = sum(new),
      Diff_mean_age_ESRD = mean(b[b > 0]) - mean(a[a > 0]),
      Within_person    = sum(b[both] - a[both]) / sum(b > 0),
      Composition      = mean(a[both]) - mean(a[a > 0]))
  })
}

# ---------------------------------------------------------------------------
#' Relatives overdiagnosis per screening comparison:
#'   (incidence in screening arm - incidence in no-screening arm)
#'     / number of cases detected by the GENETIC TEST in the screening arm
#'
#' Denominator: cascade GENETIC test detections only - carriers with
#' mutation_known == 1. Ultrasound detections are deliberately EXCLUDED: US
#' surveillance also happens in the no-screening arm (Scenario 2, the in_surv
#' group), so it is not an effect of the genetic screening programme being
#' evaluated, and counting it would inflate the denominator with cases the
#' programme did not find.
#'
#' Incidence: carriers ever "labelled" in that arm - genetically confirmed
#' (mutation_known == 1) OR clinically diagnosed by any route (age_diag_clin > 0).
#' The numerator is therefore the EXTRA carriers labelled because of screening,
#' whichever route ultimately labelled them, over the genetic detections that
#' drove it.
#'
#' US false positives (non-carriers, diag_route == 4) are reported as counts but
#' kept out of the ratio - they are US artefacts, not genetic-screening findings.
f.overdiag.table <- function(l.rel, comparisons){
  n.diag <- function(s){
    carr <- s$m.pop.rel[, "Mutation"] != 0
    sum(carr & (s$m.Diag.out[, "mutation_known"] == 1 |
                s$m.Diag.out[, "age_diag_clin"] > 0))
  }
  # genetic-test detections only (cascade testing of a known familial variant)
  n.gdet <- function(s){
    carr <- s$m.pop.rel[, "Mutation"] != 0
    sum(carr & s$m.Diag.out[, "mutation_known"] == 1)
  }
  n.us <- function(s) sum(s$m.Diag.out[, "diag_route"] == 1)   # US true positives
  n.fp <- function(s) sum(s$m.Diag.out[, "diag_route"] == 4)   # US false positives

  sapply(comparisons, function(cmp){
    scr <- l.rel[[cmp[1]]]; ns <- l.rel[[cmp[2]]]
    d.scr <- n.diag(scr); d.ns <- n.diag(ns); g <- n.gdet(scr)
    c(N_diag_screening      = d.scr,
      N_diag_no_screening   = d.ns,
      N_genetic_detected    = g,
      N_US_detected_screening    = n.us(scr),
      N_US_detected_no_screening = n.us(ns),
      N_FP_US_screening          = n.fp(scr),
      N_FP_US_no_screening       = n.fp(ns),
      Overdiagnosis = if (g > 0) (d.scr - d.ns) / g else NA)
  })
}

# ---------------------------------------------------------------------------
#' Plots (ggplot2). Returns a named list of plot objects.
f.summary.plots <- function(l.index, l.rel, tbl.pooled, comparisons,
                            lambda. = 20000){
  requireNamespace("ggplot2"); library(ggplot2)
  scen <- names(l.index)
  yrs  <- 0:t.horizon

  long.row <- function(l.runs, row, pop){
    do.call(rbind, lapply(names(l.runs), function(sc)
      data.frame(Scenario = sc, Population = pop, Year = yrs,
                 value = as.numeric(l.runs[[sc]]$m.Out[row, ]))))
  }

  plots <- list()

  # 1. Proportion alive over time (half-cycle corrected LYS)
  d <- rbind(long.row(l.index, "LYS_n.d", "Index"),
             long.row(l.rel,   "LYS_n.d", "Relatives"))
  plots$survival <- ggplot(d, aes(Year, value, colour = Scenario)) +
    geom_line() + facet_wrap(~Population) +
    labs(title = "Proportion alive over time (half-cycle corrected)",
         x = "Model year", y = "Proportion alive") + theme_minimal()

  # 2. Lifetime person-years by CKD stage (stacked)
  st.rows <- c("CKD1","CKD2","CKD3","CKD4","CKD5","Dial_transpl")
  d <- do.call(rbind, lapply(scen, function(sc){
    rbind(data.frame(Scenario = sc, Population = "Index", Stage = st.rows,
                     Years = sapply(st.rows, function(rw) sum(l.index[[sc]]$m.Out[rw, ]))),
          data.frame(Scenario = sc, Population = "Relatives", Stage = st.rows,
                     Years = sapply(st.rows, function(rw) sum(l.rel[[sc]]$m.Out[rw, ]))))
  }))
  d$Stage <- factor(d$Stage, levels = st.rows)
  plots$ckd_years <- ggplot(d, aes(Scenario, Years, fill = Stage)) +
    geom_col() + facet_wrap(~Population, scales = "free_y") +
    labs(title = "Expected lifetime years per person, by CKD stage",
         y = "Years per person") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

  # 3. Proportions on tolvaptan / dialysis / transplant over time
  tr.rows <- c("Tolvaptan","Dialysis","Transplant")
  d <- do.call(rbind, lapply(tr.rows, function(rw)
    rbind(cbind(long.row(l.index, rw, "Index"),     Measure = rw),
          cbind(long.row(l.rel,   rw, "Relatives"), Measure = rw))))
  plots$treatment <- ggplot(d, aes(Year, value, colour = Scenario)) +
    geom_line() + facet_grid(Measure ~ Population, scales = "free_y") +
    labs(title = "Proportion on treatment states over time",
         x = "Model year", y = "Proportion of the starting cohort") + theme_minimal()

  # 4. Cumulative discounted costs & QALYs, pooled per person
  N.i <- nrow(l.index[[1]]$m.pop.index); N.r <- nrow(l.rel[[1]]$m.pop.rel)
  d <- do.call(rbind, lapply(scen, function(sc){
    pooled <- function(row) (N.i * l.index[[sc]]$m.Out[row, ] +
                             N.r * l.rel[[sc]]$m.Out[row, ]) / (N.i + N.r)
    rbind(data.frame(Scenario = sc, Year = yrs, Measure = "Cumulative discounted costs (GBP)",
                     value = cumsum(pooled("Costs_d"))),
          data.frame(Scenario = sc, Year = yrs, Measure = "Cumulative discounted QALYs",
                     value = cumsum(pooled("QALY_d"))))
  }))
  plots$cum_cost_qaly <- ggplot(d, aes(Year, value, colour = Scenario)) +
    geom_line() + facet_wrap(~Measure, scales = "free_y") +
    labs(title = "Cumulative discounted costs and QALYs (pooled, per person)",
         x = "Model year", y = NULL) + theme_minimal()

  # 5. CE plane (pooled incrementals vs comparator, WTP line)
  ce <- f.ce.table(tbl.pooled, comparisons, lambda.)
  colnames(ce) <- sapply(comparisons, function(cmp) paste(cmp[1], "vs", cmp[2]))
  d <- data.frame(Comparison = colnames(ce),
                  dQ = ce["Incr_QALY_d", ], dC = ce["Incr_Costs_d", ])
  lim <- max(abs(d$dQ), 1e-6)
  plots$ce_plane <- ggplot(d, aes(dQ, dC, colour = Comparison)) +
    geom_point(size = 3) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_abline(slope = lambda., intercept = 0, linetype = "dashed") +
    expand_limits(x = c(-lim, lim)) +
    labs(title = "Cost-effectiveness plane (pooled, per person)",
         subtitle = paste0("Dashed line: lambda = ", format(lambda., big.mark = ","), "/QALY"),
         x = "Incremental discounted QALYs", y = "Incremental discounted costs (GBP)") +
    theme_minimal()

  # 6. Relatives: how carriers are detected (diagnosis routes) + false positives
  d <- do.call(rbind, lapply(scen, function(sc){
    dg <- l.rel[[sc]]$m.Diag.out; carr <- l.rel[[sc]]$m.pop.rel[, "Mutation"] != 0
    data.frame(Scenario = sc,
               Route = c("Genetic only (no clinical dx)", "Surveillance US", "Symptomatic",
                         "Kidney failure", "Never diagnosed", "False positive (non-carrier)"),
               N = c(sum(carr & dg[, "mutation_known"] == 1 & dg[, "diag_route"] == 0),
                     sum(dg[, "diag_route"] == 1), sum(dg[, "diag_route"] == 2),
                     sum(dg[, "diag_route"] == 3),
                     sum(carr & dg[, "mutation_known"] == 0 & dg[, "diag_route"] == 0),
                     sum(dg[, "diag_route"] == 4)))
  }))
  plots$diag_routes <- ggplot(d, aes(Scenario, N, fill = Route)) +
    geom_col(position = "stack") +
    labs(title = "Relatives: ascertainment route (carriers) and US false positives",
         y = "Number of relatives") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

  plots
}

#' Save the plots as PNGs
f.save.plots <- function(plots, out.dir = "Results"){
  if (!dir.exists(out.dir)) dir.create(out.dir, recursive = TRUE)
  for (nm in names(plots))
    ggplot2::ggsave(file.path(out.dir, paste0("plot_", nm, ".png")),
                    plots[[nm]], width = 10, height = 6, dpi = 300)
  invisible(file.path(out.dir, paste0("plot_", names(plots), ".png")))
}

# ---------------------------------------------------------------------------
#' Write the summary tables as CSVs
f.write.summary.csvs <- function(tbls, ce = NULL, overdiag = NULL,
                                 out.dir = "Results", prefix = "summary", ce.index = NULL, esrd = NULL){
  if (!dir.exists(out.dir)) dir.create(out.dir, recursive = TRUE)
  write.csv(round(tbls$index, 4),     file.path(out.dir, paste0(prefix, "_index.csv")))
  write.csv(round(tbls$relatives, 4), file.path(out.dir, paste0(prefix, "_relatives.csv")))
  write.csv(round(tbls$pooled, 4),    file.path(out.dir, paste0(prefix, "_pooled.csv")))
  # same outcomes per index case (index + their relatives) - comparable with the PSA "pooled_per_index"
  if (!is.null(tbls$pooled_per_index))
    write.csv(round(tbls$pooled_per_index, 4), file.path(out.dir, paste0(prefix, "_pooled_per_index.csv")))
  if (!is.null(ce.index))
    write.csv(round(ce.index, 4), file.path(out.dir, paste0(prefix, "_CE_pooled_per_index.csv")))
  if (!is.null(ce))       write.csv(round(ce, 4),       file.path(out.dir, paste0(prefix, "_CE_pooled.csv")))
  if (!is.null(overdiag)) write.csv(round(overdiag, 4), file.path(out.dir, paste0(prefix, "_overdiagnosis.csv")))
  if (!is.null(esrd))     write.csv(round(esrd, 4),     file.path(out.dir, paste0(prefix, "_ESRD_paired.csv")))
  invisible(out.dir)
}

# ---------------------------------------------------------------------------
#' Logic checks on the summary tables, for Testing mode.
#' Returns a data.frame (check | scenario | population | value | pass) that can
#' be saved as CSV; FALSE rows are the ones to investigate.
f.summary.checks <- function(tbls, l.rel, comparisons = NULL, l.index = NULL){
  out <- list()
  add <- function(check, scenario, population, value, pass)
    out[[length(out) + 1]] <<- data.frame(check = check, scenario = scenario,
                                          population = population,
                                          value = round(unname(as.numeric(value))[1], 4),
                                          pass = isTRUE(unname(as.logical(pass))[1]),
                                          row.names = NULL)

  for (pop in c("index", "relatives")) {
    tb <- tbls[[pop]]
    for (sc in colnames(tb)) {
      v <- tb[, sc]
      add("Discounted LYS <= undiscounted",  sc, pop, v["LYS_d"] - v["LYS_n.d"],  v["LYS_d"]  <= v["LYS_n.d"]  + 1e-9)
      add("Discounted QALY <= undiscounted", sc, pop, v["QALY_d"] - v["QALY_n.d"], v["QALY_d"] <= v["QALY_n.d"] + 1e-9)
      add("QALYs <= life years (nd)",        sc, pop, v["QALY_n.d"] - v["LYS_n.d"], v["QALY_n.d"] <= v["LYS_n.d"] + 1e-9)
      add("Costs non-negative (nd)",         sc, pop, v["Costs_n.d"], v["Costs_n.d"] >= 0)
      add("LYS within horizon",              sc, pop, v["LYS_n.d"], v["LYS_n.d"] <= t.horizon + 1)
      add("Deaths <= N",                     sc, pop, v["N_deaths"], v["N_deaths"] <= v["N"])
      add("Screened <= Invited",             sc, pop, v["N_screened"] - v["N_invited"], v["N_screened"] <= v["N_invited"])
      add("Dialysis-eligible <= ESRD",       sc, pop, v["N_dial_elig"] - v["N_ESRD_ever"], v["N_dial_elig"] <= v["N_ESRD_ever"])
      add("Transplants <= dialysis-eligible",sc, pop, v["N_transplant"] - v["N_dial_elig"], v["N_transplant"] <= v["N_dial_elig"])
      add("Mean tolv yrs (all) <= (treated)",sc, pop, v["Yrs_Tolv_mean_treated"] - v["Yrs_Tolv_mean"], v["Yrs_Tolv_mean"] <= v["Yrs_Tolv_mean_treated"] + 1e-9)
      add("Mean age at death <= 100",        sc, pop, v["mean_age_death"], is.na(v["mean_age_death"]) || v["mean_age_death"] <= 100)
      if (!is.na(v["mean_age_ESRD"]) && !is.na(v["mean_age_death"]))
        add("Mean age ESRD <= mean age death", sc, pop, v["mean_age_death"] - v["mean_age_ESRD"], v["mean_age_ESRD"] <= v["mean_age_death"] + 5)
    }
  }

  # relatives-specific, individual-level checks
  for (sc in names(l.rel)) {
    s <- l.rel[[sc]]; dg <- s$m.Diag.out; pp <- s$m.pop.rel
    carr <- pp[, "Mutation"] != 0
    conf.neg <- !carr & pp[, "Screened"] == 1
    add("Confirmed negatives: zero ESRD",      sc, "relatives", sum(dg[conf.neg, "age_ESRD"] > 0),      sum(dg[conf.neg, "age_ESRD"] > 0) == 0)
    add("Non-carriers: zero tolvaptan",        sc, "relatives", sum(dg[!carr, "yr_tolv"] > 0),          sum(dg[!carr, "yr_tolv"] > 0) == 0)
    add("Non-carriers: zero ESRD",             sc, "relatives", sum(dg[!carr, "age_ESRD"] > 0),         sum(dg[!carr, "age_ESRD"] > 0) == 0)
    add("FPs are non-carriers only",           sc, "relatives", sum(dg[, "diag_route"] == 4 & carr),    sum(dg[, "diag_route"] == 4 & carr) == 0)
    add("FPs not on tolvaptan",                sc, "relatives", sum(dg[, "diag_route"] == 4 & dg[, "yr_tolv"] > 0), sum(dg[, "diag_route"] == 4 & dg[, "yr_tolv"] > 0) == 0)
    add("ESRD only in mutation carriers", sc, "relatives", sum(dg[!carr, "age_ESRD"] > 0), sum(dg[!carr, "age_ESRD"] > 0) == 0)
    add("N with ESRD <= N carriers", sc, "relatives", sum(dg[, "age_ESRD"] > 0) - sum(carr), sum(dg[, "age_ESRD"] > 0) <= sum(carr))
    add("Transplants <= dialysis-eligible (individual)", sc, "relatives",
        sum(dg[, "age_transpl_act"] > 0) - sum(dg[, "age_dial_elig"] > 0),
        sum(dg[, "age_transpl_act"] > 0) <= sum(dg[, "age_dial_elig"] > 0))
    add("No transplant without kidney failure (eGFR<7)", sc, "relatives",
        sum(dg[, "age_transpl_to.be"] > 0 & dg[, "age_dial_elig"] == 0 & pp[, "eGFR"] >= 7),
        sum(dg[, "age_transpl_to.be"] > 0 & dg[, "age_dial_elig"] == 0 & pp[, "eGFR"] >= 7) == 0)
    add("Some transplants occur if any reach kidney failure", sc, "relatives",
        sum(dg[, "age_transpl_act"] > 0),
        sum(dg[, "age_dial_elig"] > 0) == 0 | sum(dg[, "age_transpl_act"] > 0) > 0)
    add("Someone enters US surveillance (in_surv)", sc, "relatives", sum(dg[, "in_surv"] == 1), sum(dg[, "in_surv"] == 1) > 0)
    add("All simulated relatives die within the horizon", sc, "relatives",
        sum(dg[, "age.death"] == 0), sum(dg[, "age.death"] == 0) == 0)
    add("Route set whenever clinically dx",    sc, "relatives", sum(dg[, "age_diag_clin"] > 0 & dg[, "diag_route"] == 0), sum(dg[, "age_diag_clin"] > 0 & dg[, "diag_route"] == 0) == 0)
    add("Clin dx age >= starting age",         sc, "relatives", sum(dg[, "age_diag_clin"] > 0 & dg[, "age_diag_clin"] < floor(pp[, "Age_0"])), sum(dg[, "age_diag_clin"] > 0 & dg[, "age_diag_clin"] < floor(pp[, "Age_0"])) == 0)
    add("US dx earlier than natural Age_diag", sc, "relatives",
        sum(dg[, "diag_route"] == 1 & dg[, "age_diag_US"] > dg[, "age_diag_sympt"] & dg[, "age_diag_sympt"] > 0),
        sum(dg[, "diag_route"] == 1 & dg[, "age_diag_sympt"] > 0) == 0)  # route-1 people should have no symptomatic record
    add("Tolvaptan only if under care",        sc, "relatives",
        sum(dg[, "yr_tolv"] > 0 & dg[, "diag_route"] == 0 & dg[, "mutation_known"] == 0),
        sum(dg[, "yr_tolv"] > 0 & dg[, "diag_route"] == 0 & dg[, "mutation_known"] == 0) == 0)
  }

  # linkage checks (need the matching index runs). m.pop.rel[,"N_index"] holds the
  # ORIGINAL row number in the full m.pop.index (pop.r.R stores
  # index_rows[N_index_sub]), so it must (a) point only at mutation-positive index
  # cases and (b) reproduce each relative's Invited flag.
  if (!is.null(l.index)) for (sc in intersect(names(l.rel), names(l.index))) {
    idx <- l.index[[sc]]$m.pop.index
    rel <- l.rel[[sc]]$m.pop.rel
    linked <- idx[rel[, "N_index"], , drop = FALSE]
    n.neg <- sum(linked[, "Has_mutation"] != 1)
    add("N_index points at mutation-positive index cases", sc, "relatives", n.neg, n.neg == 0)
    n.bad <- sum(rel[, "Invited"] != (linked[, "Mutation_known"] == 1) * 1)
    add("Relative Invited == linked index Mutation_known", sc, "relatives", n.bad, n.bad == 0)
  }

  # cross-arm checks: screening arm should not detect FEWER than no screening
  if (!is.null(comparisons)) {
    for (cmp in comparisons) {
      d <- tbls$relatives["N_mutation_known", cmp[1]] - tbls$relatives["N_mutation_known", cmp[2]]
      add("Screening arm detects >= comparator (mutation known)", paste(cmp[1], "vs", cmp[2]),
          "relatives", d, d >= 0)
    }
  }

  do.call(rbind, out)
}
