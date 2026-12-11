# =============================================================================
# PSA_combine.R - collects all PSA_set_XXXX.rds files and produces the
# probabilistic results: means with 95% credible intervals, incremental and
# fully incremental analysis, and the standard probabilistic plots.
#
#   Rscript "R files/PSA_combine.R"        (from the project root)
#
# Outputs, for each population (pooled_per_index, pooled_per_person, index, relatives), in
# Results/PSA/summary/<population>/:
#   Tables
#     Results_table_formatted.csv   mean (95% CrI) for costs, QALYs, LYs, incrementals vs
#                                   comparator, ICER, iNMB, iNHB, P(CE) - ready for the report
#     Results_table_numeric.csv     the same as numbers (mean, lower, upper)
#     Fully_incremental.csv         dominance / extended dominance and ICERs on means
#     Secondary_outcomes.csv        dialysis, transplant, tolvaptan, screening costs: mean (95% CrI)
#     CEAC.csv, CEAC_pairwise.csv, CEAF.csv, EVPI.csv, ENMB.csv   data behind the plots
#   Plots (.png)
#     CE_plane_all.png              all strategies vs comparator, with means and WTP lines
#     CE_plane_<strategy>.png       one plane per strategy
#     CEAC.png                      probability each strategy has the highest net benefit
#     CEAC_pairwise.png             probability each strategy is CE vs comparator
#     CEAF.png                      cost-effectiveness acceptability frontier
#     EVPI.png                      per-person (or population, if pop_EVPI set) EVPI
#     ENMB.png                      expected net monetary benefit by threshold
#     iNMB_distribution.png         distribution of iNMB vs comparator at the main threshold
#     Convergence.png               running mean of incremental costs and QALYs
# Across populations, in Results/PSA/summary/:
#   PSA_results.rds                 all probabilistic results (sets, parameters, tables, curves)
#   PSA_all_sets.csv                lifetime outcomes for every set, scenario and population
#   PSA_params.csv, Parameter_summary.csv   parameter values used and their distribution
#   PSA_missing_sets.txt            sets without a result (re-submit these)
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
})
options(scipen = 999)

# ---- 1. Settings ------------------------------------------------------------------
setup.file <- Sys.getenv("PSA_SETUP", unset = file.path("Results", "PSA", "PSA_setup.rds"))
out.dir    <- Sys.getenv("PSA_OUT",   unset = file.path("Results", "PSA", "sets"))
sum.dir    <- file.path(dirname(out.dir), "summary")
dir.create(sum.dir, recursive = TRUE, showWarnings = FALSE)

comparator  <- if (exists("comparator"))  comparator  else "ns_T1"
thresholds  <- if (exists("thresholds"))  thresholds  else c(20000, 30000)   # WTP shown in tables/plots
lambda_grid <- if (exists("lambda_grid")) lambda_grid else seq(0, 50000, by = 500)
CrI         <- c(0.025, 0.975)

# Population size for population EVPI (e.g. annual number of index cases x years).
# Leave NA to report per-person EVPI only.
pop_EVPI    <- if (exists("pop_EVPI")) pop_EVPI else NA

scenario_labels <- c(
  ns_T1   = "No screening, tolvaptan by CKD stage",
  ns_T2   = "No screening, tolvaptan by CKD stage or PROPKD",
  os_T1   = "Opportunistic screening, tolvaptan by CKD stage",
  os_T2   = "Opportunistic screening, tolvaptan by CKD stage or PROPKD",
  orgs_T1 = "Organised screening, tolvaptan by CKD stage",
  orgs_T2 = "Organised screening, tolvaptan by CKD stage or PROPKD")

population_labels <- c(pooled_per_index  = "Index cases and relatives (per index case)",
                       pooled_per_person = "Index cases and relatives (per person)",
                       index            = "Index cases",
                       relatives        = "Relatives")

settings   <- readRDS(setup.file)$settings
lambda     <- if (!is.null(settings$lambda)) settings$lambda else thresholds[1]
thresholds <- sort(unique(c(lambda, thresholds)))

# ---- 2. Read all PSA sets -------------------------------------------------------------
files <- list.files(out.dir, pattern = "^PSA_set_\\d{4}\\.rds$", full.names = TRUE)
if (length(files) == 0) stop("No PSA results found in ", out.dir)
res <- lapply(files, readRDS)

all_sets <- do.call(rbind, lapply(res, `[[`, "summary"))
params   <- do.call(rbind, lapply(res, function(x) c(psa_id = x$psa_id, x$params)))
params   <- params[order(params[, "psa_id"]), , drop = FALSE]
ids      <- sort(unique(all_sets$psa_id))

# Per-person pooled results (the unit of the deterministic "pooled" table). PSA_run.R now saves
# them; for set files created before that change they are rebuilt here from the index and
# relatives rows: (N_index * index + N_relatives * relatives) / (N_index + N_relatives).
if (!"pooled_per_person" %in% all_sets$population) {
  num.cols <- setdiff(names(all_sets)[sapply(all_sets, is.numeric)],
                      c("psa_id", "Screening.sc", "Tolv_elig", "N"))
  s.i <- all_sets[all_sets$population == "index", ]
  s.r <- all_sets[all_sets$population == "relatives", ]
  s.r <- s.r[match(paste(s.i$psa_id, s.i$scenario), paste(s.r$psa_id, s.r$scenario)), ]
  s.pp <- s.i
  s.pp$population <- "pooled_per_person"
  s.pp$N <- s.i$N + s.r$N
  s.pp[num.cols] <- (s.i$N * s.i[num.cols] + s.r$N * s.r[num.cols]) / (s.i$N + s.r$N)
  all_sets <- rbind(all_sets, s.pp)
  rm(s.i, s.r, s.pp, num.cols)
}

missing_sets <- setdiff(seq_len(settings$PSA_runs), ids)
writeLines(as.character(missing_sets), file.path(sum.dir, "PSA_missing_sets.txt"))
cat("Sets completed:", length(ids), "of", settings$PSA_runs, "\n")
if (length(missing_sets) > 0) {
  cat("Missing sets (re-submit with sbatch --array=<list> run_PSA.sh):",
      paste(head(missing_sets, 50), collapse = ","), if (length(missing_sets) > 50) "...", "\n")
}
cat("Mean runtime per set:", round(mean(sapply(res, `[[`, "runtime_min")), 1), "min\n")
rm(res)

write.csv(all_sets, file.path(sum.dir, "PSA_all_sets.csv"), row.names = FALSE)
write.csv(params,   file.path(sum.dir, "PSA_params.csv"),   row.names = FALSE)

# Distribution of the sampled parameters (check against Parameters.txt)
par_only <- params[, colnames(params) != "psa_id", drop = FALSE]
par_summary <- data.frame(parameter = colnames(par_only),
                          mean   = colMeans(par_only),
                          sd     = apply(par_only, 2, sd),
                          lower  = apply(par_only, 2, quantile, CrI[1]),
                          median = apply(par_only, 2, median),
                          upper  = apply(par_only, 2, quantile, CrI[2]),
                          row.names = NULL)
write.csv(par_summary, file.path(sum.dir, "Parameter_summary.csv"), row.names = FALSE)

# ---- 3. Helper functions --------------------------------------------------------------

lab <- function(x) unname(ifelse(x %in% names(scenario_labels), scenario_labels[x], x))
pound <- "\u00a3"
gbp <- function(x) paste0(pound, formatC(x, format = "d", big.mark = ","))

# Wide matrix: rows = PSA sets, columns = scenarios
f.wide <- function(d, outcome, scen) {
  m <- sapply(scen, function(s) {
    x <- d[d$scenario == s, c("psa_id", outcome)]
    x[match(ids, x$psa_id), outcome]
  })
  matrix(m, nrow = length(ids), dimnames = list(ids, scen))
}

f.mean_ci <- function(x) c(mean  = mean(x, na.rm = TRUE),
                           lower = unname(quantile(x, CrI[1], na.rm = TRUE)),
                           upper = unname(quantile(x, CrI[2], na.rm = TRUE)))

f.fmt <- function(x, digits) {
  if (all(is.na(x))) return(NA_character_)
  v <- f.mean_ci(x)
  f <- function(z) formatC(z, format = "f", digits = digits, big.mark = ",")
  paste0(f(v["mean"]), " (", f(v["lower"]), ", ", f(v["upper"]), ")")
}

f.icer_label <- function(dc, dq) {
  if (is.na(dc) || is.na(dq)) return(NA_character_)
  if (dq == 0 && dc == 0) return("-")
  if (dq >= 0 && dc <= 0) return("Dominant")
  if (dq <= 0 && dc >= 0) return("Dominated")
  txt <- formatC(dc / dq, format = "f", digits = 0, big.mark = ",")
  if (dq < 0) paste0(txt, " (less costly, less effective)") else txt
}

# Fully incremental analysis on mean costs and QALYs
f.full_incremental <- function(mean_cost, mean_qaly) {
  d <- data.frame(scenario = names(mean_cost), cost = mean_cost, qaly = mean_qaly,
                  status = "", inc_cost = NA_real_, inc_qaly = NA_real_, ICER = NA_real_,
                  stringsAsFactors = FALSE)
  d <- d[order(d$cost, -d$qaly), ]
  # Strict dominance: costs more and gains no more QALYs than a cheaper option
  for (i in seq_len(nrow(d))) {
    if (i > 1 && any(d$qaly[1:(i - 1)] >= d$qaly[i])) d$status[i] <- "Dominated"
  }
  # Extended dominance: ICERs on the frontier must increase
  repeat {
    nd <- which(d$status == "")
    if (length(nd) < 3) break
    ic  <- diff(d$cost[nd]) / diff(d$qaly[nd])
    ext <- which(diff(ic) < 0)
    if (length(ext) == 0) break
    d$status[nd[ext[1] + 1]] <- "Extendedly dominated"
  }
  nd <- which(d$status == "")
  if (length(nd) > 1) {
    d$inc_cost[nd[-1]] <- diff(d$cost[nd])
    d$inc_qaly[nd[-1]] <- diff(d$qaly[nd])
    d$ICER[nd[-1]]     <- d$inc_cost[nd[-1]] / d$inc_qaly[nd[-1]]
  }
  d$status[nd] <- "On frontier"
  d$label <- lab(d$scenario)
  rownames(d) <- NULL
  d
}

theme_psa <- theme_minimal(base_size = 13) +
  theme(axis.title = element_text(face = "bold"),
        legend.position = "bottom", legend.direction = "vertical",
        plot.title = element_text(face = "bold"))

f.save <- function(p, dir, name, w = 10, h = 7) {
  ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
}

wtp_lines   <- lapply(seq_along(thresholds), function(k)
  geom_abline(intercept = 0, slope = thresholds[k], linetype = k + 1, colour = "grey30"))
wtp_vlines  <- lapply(seq_along(thresholds), function(k)
  geom_vline(xintercept = thresholds[k], linetype = k + 1, colour = "grey30"))
lty_names   <- c("dashed", "dotted", "dotdash", "longdash", "twodash")
wtp_caption <- paste0("Threshold lines (per QALY gained): ",
                      paste0(gbp(thresholds), " ", lty_names[seq_along(thresholds)], collapse = ", "))
x_wtp       <- scale_x_continuous(labels = gbp)

# ---- 4. Analysis for one population ---------------------------------------------------------
f.analyse_population <- function(pop_name) {

  pdir <- file.path(sum.dir, pop_name)
  dir.create(pdir, showWarnings = FALSE)
  ptitle <- population_labels[[pop_name]]

  d    <- all_sets[all_sets$population == pop_name, ]
  scen <- unique(d$scenario)
  if (!comparator %in% scen) stop("Comparator ", comparator, " not found")
  scen   <- c(comparator, setdiff(scen, comparator))
  others <- setdiff(scen, comparator)
  comp_lab <- lab(comparator)
  flab <- function(x) factor(lab(x), levels = lab(scen))   # keeps colours and legend order consistent
  pal  <- setNames(scales::hue_pal()(length(scen)), lab(scen))  # same colour per strategy in every plot
  psa_style <- list(theme_psa, scale_colour_manual(values = pal), scale_fill_manual(values = pal))

  cost <- f.wide(d, "Costs_d", scen)
  qaly <- f.wide(d, "QALY_d",  scen)
  lys  <- if ("LYS_d" %in% names(d)) f.wide(d, "LYS_d", scen) else NULL

  inc_c <- cost - cost[, comparator]
  inc_q <- qaly - qaly[, comparator]
  inc_l <- if (!is.null(lys)) lys - lys[, comparator] else NULL

  prob_best <- function(l) {
    b <- max.col(l * qaly - cost, ties.method = "first")
    sapply(seq_along(scen), function(j) mean(b == j))
  }

  # ---- 4a. Results table: mean (95% CrI)
  tab_f <- data.frame(Strategy = lab(scen), Code = scen, stringsAsFactors = FALSE, check.names = FALSE)
  tab_f[["Costs, GBP"]] <- apply(cost, 2, f.fmt, 0)
  tab_f[["QALYs"]]    <- apply(qaly, 2, f.fmt, 4)
  if (!is.null(lys)) tab_f[["Life years"]] <- apply(lys, 2, f.fmt, 4)
  tab_f[["Incremental costs, GBP"]] <- c("-", apply(inc_c[, others, drop = FALSE], 2, f.fmt, 0))
  tab_f[["Incremental QALYs"]]    <- c("-", apply(inc_q[, others, drop = FALSE], 2, f.fmt, 4))
  if (!is.null(lys)) tab_f[["Incremental life years"]] <- c("-", apply(inc_l[, others, drop = FALSE], 2, f.fmt, 4))
  tab_f[["ICER vs comparator, GBP/QALY"]] <-
    c("-", unname(mapply(f.icer_label, colMeans(inc_c)[others], colMeans(inc_q)[others])))

  for (l in thresholds) {
    inmb <- l * inc_q - inc_c
    nhb  <- inc_q - inc_c / l
    tab_f[[paste0("iNMB at GBP ", formatC(l, format = "d", big.mark = ","), ", GBP")]]            <- c("-", apply(inmb[, others, drop = FALSE], 2, f.fmt, 0))
    tab_f[[paste0("iNHB at GBP ", formatC(l, format = "d", big.mark = ","), ", QALYs")]]        <- c("-", apply(nhb[, others, drop = FALSE], 2, f.fmt, 4))
    tab_f[[paste0("P(CE vs comparator) at GBP ", formatC(l, format = "d", big.mark = ","))]]    <- c("-", sprintf("%.3f", colMeans(inmb[, others, drop = FALSE] > 0)))
    tab_f[[paste0("P(highest net benefit) at GBP ", formatC(l, format = "d", big.mark = ","))]] <- sprintf("%.3f", prob_best(l))
  }
  write.csv(tab_f, file.path(pdir, "Results_table_formatted.csv"), row.names = FALSE)

  # Numeric version (long format) for further use
  f.num <- function(m, outcome) {
    do.call(rbind, lapply(colnames(m), function(s)
      data.frame(scenario = s, outcome = outcome, t(f.mean_ci(m[, s])), row.names = NULL)))
  }
  tab_n <- rbind(f.num(cost, "Costs"), f.num(qaly, "QALYs"),
                 if (!is.null(lys)) f.num(lys, "LYs"),
                 f.num(inc_c[, others, drop = FALSE], "Incremental costs"),
                 f.num(inc_q[, others, drop = FALSE], "Incremental QALYs"),
                 if (!is.null(lys)) f.num(inc_l[, others, drop = FALSE], "Incremental LYs"),
                 do.call(rbind, lapply(thresholds, function(l)
                   f.num((l * inc_q - inc_c)[, others, drop = FALSE], paste0("iNMB_", l)))),
                 do.call(rbind, lapply(thresholds, function(l)
                   f.num((inc_q - inc_c / l)[, others, drop = FALSE], paste0("iNHB_", l)))))
  tab_n$label      <- lab(tab_n$scenario)
  tab_n$population <- pop_name
  write.csv(tab_n, file.path(pdir, "Results_table_numeric.csv"), row.names = FALSE)

  # ---- 4b. Fully incremental analysis (on means)
  full_inc <- f.full_incremental(colMeans(cost), colMeans(qaly))
  write.csv(full_inc, file.path(pdir, "Fully_incremental.csv"), row.names = FALSE)

  # ---- 4c. Secondary outcomes
  sec_out <- intersect(c("Costs_nd", "QALY_nd", "LYS_nd", "Cost_screen", "PY_dialysis",
                         "N_transplant", "PY_tolvaptan", "Yrs_Tolv_mean"), names(d))
  sec_out <- sec_out[sapply(sec_out, function(o) any(!is.na(d[[o]])))]
  sec_tab <- data.frame(Strategy = lab(scen), Code = scen, check.names = FALSE)
  for (o in sec_out) sec_tab[[o]] <- apply(f.wide(d, o, scen), 2, f.fmt, 3)
  write.csv(sec_tab, file.path(pdir, "Secondary_outcomes.csv"), row.names = FALSE)

  # ---- 4d. CEAC, pairwise CEAC, CEAF, EVPI, ENMB over the threshold grid
  curves <- lapply(lambda_grid, function(l) {
    nmb <- l * qaly - cost
    b   <- max.col(nmb, ties.method = "first")
    p   <- sapply(seq_along(scen), function(j) mean(b == j))
    en  <- colMeans(nmb)
    opt <- which.max(en)
    list(ceac    = data.frame(lambda = l, scenario = scen, P_CE = p),
         ceac_pw = data.frame(lambda = l, scenario = others,
                              P_CE = colMeans((l * inc_q - inc_c)[, others, drop = FALSE] > 0)),
         ceaf    = data.frame(lambda = l, scenario = scen[opt], P_CE = p[opt]),
         evpi    = data.frame(lambda = l, EVPI_per_person = mean(apply(nmb, 1, max)) - max(en)),
         enmb    = data.frame(lambda = l, scenario = scen, ENMB = en))
  })
  bind <- function(part) {
    x <- do.call(rbind, lapply(curves, `[[`, part)); rownames(x) <- NULL
    if ("scenario" %in% names(x)) x$label <- flab(x$scenario)
    x
  }
  ceac <- bind("ceac"); ceac_pw <- bind("ceac_pw"); ceaf <- bind("ceaf")
  evpi <- bind("evpi"); enmb <- bind("enmb")
  if (!is.na(pop_EVPI)) evpi$EVPI_population <- evpi$EVPI_per_person * pop_EVPI

  write.csv(ceac,    file.path(pdir, "CEAC.csv"),          row.names = FALSE)
  write.csv(ceac_pw, file.path(pdir, "CEAC_pairwise.csv"), row.names = FALSE)
  write.csv(ceaf,    file.path(pdir, "CEAF.csv"),          row.names = FALSE)
  write.csv(evpi,    file.path(pdir, "EVPI.csv"),          row.names = FALSE)
  write.csv(enmb,    file.path(pdir, "ENMB.csv"),          row.names = FALSE)

  # ---- 4e. Plots
  # CE plane, all strategies vs comparator
  plane <- data.frame(scenario = rep(others, each = nrow(inc_c)),
                      inc_qaly = as.vector(inc_q[, others]),
                      inc_cost = as.vector(inc_c[, others]))
  plane$label <- flab(plane$scenario)
  plane_mean  <- aggregate(cbind(inc_qaly, inc_cost) ~ scenario + label, data = plane, FUN = mean)

  p_plane <- ggplot(plane, aes(inc_qaly, inc_cost, colour = label)) +
    geom_hline(yintercept = 0) + geom_vline(xintercept = 0) +
    geom_point(alpha = 0.25, size = 1) +
    wtp_lines +
    geom_point(data = plane_mean, aes(fill = label), shape = 23, size = 4, colour = "black") +
    labs(x = "Incremental QALYs", y = paste0("Incremental costs (", pound, ")"),
         colour = NULL, title = paste("Cost-effectiveness plane -", ptitle),
         subtitle = paste("Comparator:", comp_lab),
         caption = paste(wtp_caption, "| diamonds: mean")) +
    guides(fill = "none") + psa_style
  f.save(p_plane, pdir, "CE_plane_all")

  for (s in others) {
    p_s <- ggplot(plane[plane$scenario == s, ], aes(inc_qaly, inc_cost)) +
      geom_hline(yintercept = 0) + geom_vline(xintercept = 0) +
      geom_point(alpha = 0.35, size = 1.2, colour = "steelblue") +
      wtp_lines +
      geom_point(data = plane_mean[plane_mean$scenario == s, ], shape = 23, size = 4, fill = "red") +
      labs(x = "Incremental QALYs", y = paste0("Incremental costs (", pound, ")"),
           title = lab(s), subtitle = paste0(ptitle, ". Comparator: ", comp_lab),
           caption = paste(wtp_caption, "| red diamond: mean")) + psa_style
    f.save(p_s, pdir, paste0("CE_plane_", s), w = 8, h = 6)
  }

  # CEAC: probability each strategy has the highest net benefit
  p_ceac <- ggplot(ceac, aes(lambda, P_CE, colour = label)) + geom_line(linewidth = 1) + wtp_vlines +
    scale_y_continuous(limits = c(0, 1)) + x_wtp +
    labs(x = paste0("Willingness-to-pay threshold (", pound, " per QALY gained)"),
         y = "Probability of highest net benefit", colour = NULL,
         title = paste("Cost-effectiveness acceptability curves -", ptitle)) + psa_style
  f.save(p_ceac, pdir, "CEAC")

  # Pairwise CEACs vs comparator
  p_ceac_pw <- ggplot(ceac_pw, aes(lambda, P_CE, colour = label)) + geom_line(linewidth = 1) + wtp_vlines +
    scale_y_continuous(limits = c(0, 1)) + x_wtp +
    labs(x = paste0("Willingness-to-pay threshold (", pound, " per QALY gained)"),
         y = "Probability cost-effective vs comparator", colour = NULL,
         title = paste("Pairwise CEACs -", ptitle), subtitle = paste("Comparator:", comp_lab)) + psa_style
  f.save(p_ceac_pw, pdir, "CEAC_pairwise")

  # CEAF
  p_ceaf <- ggplot() +
    geom_line(data = ceac, aes(lambda, P_CE, colour = label), linewidth = 0.6, alpha = 0.4) +
    geom_point(data = ceaf, aes(lambda, P_CE, colour = label), size = 1.8) + wtp_vlines +
    scale_y_continuous(limits = c(0, 1)) + x_wtp +
    labs(x = paste0("Willingness-to-pay threshold (", pound, " per QALY gained)"),
         y = "Probability cost-effective", colour = NULL,
         title = paste("Cost-effectiveness acceptability frontier -", ptitle),
         caption = "Points: strategy with the highest expected net benefit (frontier); faint lines: CEACs") +
    psa_style
  f.save(p_ceaf, pdir, "CEAF")

  # EVPI
  evpi_col <- if (!is.na(pop_EVPI)) "EVPI_population" else "EVPI_per_person"
  p_evpi <- ggplot(evpi, aes(lambda, .data[[evpi_col]])) +
    geom_line(linewidth = 1, colour = "darkred") + wtp_vlines + x_wtp +
    labs(x = paste0("Willingness-to-pay threshold (", pound, " per QALY gained)"),
         y = if (!is.na(pop_EVPI)) paste0("Population EVPI (", pound, ")") else paste0("Per-person EVPI (", pound, ")"),
         title = paste("Expected value of perfect information -", ptitle)) + psa_style
  f.save(p_evpi, pdir, "EVPI")

  # ENMB
  p_enmb <- ggplot(enmb, aes(lambda, ENMB, colour = label)) + geom_line(linewidth = 1) + wtp_vlines + x_wtp +
    labs(x = paste0("Willingness-to-pay threshold (", pound, " per QALY gained)"), y = paste0("Expected net monetary benefit (", pound, ")"),
         colour = NULL, title = paste("Expected net monetary benefit -", ptitle)) + psa_style
  f.save(p_enmb, pdir, "ENMB")

  # iNMB distribution at the main threshold
  inmb_d <- data.frame(label = flab(rep(others, each = nrow(inc_c))),
                       iNMB  = as.vector((lambda * inc_q - inc_c)[, others]))
  inmb_m <- aggregate(iNMB ~ label, data = inmb_d, FUN = mean)
  p_inmb <- ggplot(inmb_d, aes(iNMB, fill = label)) +
    geom_histogram(bins = 40, alpha = 0.8, colour = "white") +
    geom_vline(xintercept = 0) +
    geom_vline(data = inmb_m, aes(xintercept = iNMB), linetype = 2, colour = "red") +
    facet_wrap(~ label, ncol = 1, scales = "free_y") +
    labs(x = paste0("iNMB vs comparator at ", gbp(lambda), " per QALY (", pound, ")"), subtitle = paste("Comparator:", comp_lab),
         y = "Number of PSA sets", title = paste("Distribution of iNMB -", ptitle),
         caption = "Red dashed line: mean") +
    psa_style + theme(legend.position = "none")
  f.save(p_inmb, pdir, "iNMB_distribution", w = 8, h = 2 + 1.8 * length(others))

  # Convergence: running mean of incremental costs and QALYs
  n_sets <- seq_along(ids)
  conv <- do.call(rbind, lapply(others, function(s) rbind(
    data.frame(label = flab(s), n = n_sets, outcome = paste0("Incremental costs (", pound, ")"),
               value = cumsum(inc_c[, s]) / n_sets),
    data.frame(label = flab(s), n = n_sets, outcome = "Incremental QALYs",
               value = cumsum(inc_q[, s]) / n_sets))))
  p_conv <- ggplot(conv, aes(n, value, colour = label)) + geom_line() +
    facet_wrap(~ outcome, ncol = 1, scales = "free_y") +
    labs(x = "Number of PSA sets", y = "Running mean", colour = NULL,
         title = paste("Convergence of the PSA -", ptitle)) + psa_style
  f.save(p_conv, pdir, "Convergence", w = 9, h = 8)

  cat("\n====", ptitle, "====\n")
  print(tab_f[, c("Strategy", "Costs, GBP", "QALYs", "Incremental costs, GBP",
                  "Incremental QALYs", "ICER vs comparator, GBP/QALY")], row.names = FALSE)

  list(table_formatted = tab_f, table_numeric = tab_n, fully_incremental = full_inc,
       secondary = sec_tab, CEAC = ceac, CEAC_pairwise = ceac_pw, CEAF = ceaf,
       EVPI = evpi, ENMB = enmb,
       sets = list(costs = cost, QALYs = qaly, LYs = lys))
}

# ---- 5. Run for all populations and save --------------------------------------------------
pops   <- intersect(names(population_labels), unique(all_sets$population))
PSA_CE <- lapply(pops, f.analyse_population)
names(PSA_CE) <- pops

saveRDS(list(results       = PSA_CE,
             all_sets      = all_sets,
             params        = params,
             param_summary = par_summary,
             settings      = settings,
             comparator    = comparator,
             thresholds    = thresholds,
             sets_done     = ids,
             sets_missing  = missing_sets,
             created       = Sys.time()),
        file.path(sum.dir, "PSA_results.rds"))

cat("\nAll probabilistic results saved in", sum.dir, "\n")
