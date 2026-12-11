# Tolvaptan price reduction needed for genetic testing to be cost-effective
#
# Method
# The tolvaptan price changes only the tolvaptan cost. It does not change who is
# treated, for how long, or any QALYs. With the same simulated people (common
# random numbers), the incremental cost is therefore a straight line in the price:
#
#   dC(r) = dC0 + (1 - r) * dT
#
#   r   = price reduction (0 = current price, 1 = free)
#   dC0 = incremental cost when tolvaptan is free   (scenario "cost.tolv0")
#   dT  = incremental tolvaptan cost at the current price
#       = dC(base case) - dC0
#
# The ICER equals the threshold lambda when dC(r) = lambda * dQ, so
#
#   r = 1 - (lambda * dQ - dC0) / dT
#
# r > 100% means testing is not cost-effective even if tolvaptan is free.
# r < 0 means it is already cost-effective at the current price.
#
# The script also checks the straight line against the tolvaptan-price scenarios
# that were run (-20%, -50%, +20%): predicted and simulated incremental costs
# should agree.
#
# Run from the model folder (ADPKD-screening-model):
#   Rscript "R files/tolvaptan_price_threshold.R" [results folder]
# Default results folder: Results/Scenarios_v4

args <- commandArgs(trailingOnly = TRUE)
res  <- if (length(args) >= 1) args[1] else "Results/Scenarios_v4"
lams <- c(20000, 30000)

S <- read.csv(file.path(res, "Scenario_summary_CE_per_index_case.csv"))
P <- read.delim("Data/Parameters.txt", header = FALSE, row.names = 1)
price <- as.numeric(P["cost.tolv", 1])            # current annual tolvaptan cost

g <- function(sc, cmp, v) S[S$scenario == sc & S$comparison == cmp, v]
cmps <- c("os_T1_vs_ns_T1", "orgs_T1_vs_ns_T1", "os_T2_vs_ns_T2", "orgs_T2_vs_ns_T2")

out <- do.call(rbind, lapply(cmps, function(cm) {
  dC  <- g("basecase", cm, "incr_cost")
  dQ  <- g("basecase", cm, "incr_QALY")
  dC0 <- g("cost.tolv0", cm, "incr_cost")
  dT  <- dC - dC0
  row <- data.frame(comparison = cm, incr_cost = dC, incr_QALY = dQ, ICER = dC / dQ,
                    incr_cost_tolv0 = dC0, ICER_tolv0 = dC0 / dQ, incr_tolv_cost = dT)
  for (l in lams) {
    r <- 1 - (l * dQ - dC0) / dT
    row[[paste0("reduction_", l / 1000, "k_pct")]]  <- round(100 * r, 1)
    row[[paste0("annual_price_", l / 1000, "k")]]    <- if (r >= 0 && r <= 1) round(price * (1 - r)) else NA
  }
  row
}))

cat("Current annual tolvaptan cost: £", format(price, big.mark = ","), "\n\n", sep = "")
print(out[, c("comparison", "ICER", "ICER_tolv0", grep("reduction|annual", names(out), value = TRUE))], row.names = FALSE)
cat("\nreduction > 100%: not cost-effective even if tolvaptan were free (annual price NA)\n")

# Check the straight line against the simulated price scenarios
chk <- data.frame(scenario = c("cost.tolv_m20", "cost.tolv_m50", "cost.tolv_p20"), r = c(0.2, 0.5, -0.2))
chk <- chk[chk$scenario %in% S$scenario, ]
if (nrow(chk)) {
  v <- do.call(rbind, lapply(seq_len(nrow(chk)), function(i) do.call(rbind, lapply(cmps, function(cm) {
    dC0 <- g("cost.tolv0", cm, "incr_cost"); dT <- g("basecase", cm, "incr_cost") - dC0
    data.frame(scenario = chk$scenario[i], comparison = cm,
               predicted = dC0 + (1 - chk$r[i]) * dT, simulated = g(chk$scenario[i], cm, "incr_cost"))
  }))))
  v$diff <- v$simulated - v$predicted
  cat("\nCheck: predicted vs simulated incremental cost (£ per index case)\n")
  print(transform(v, predicted = round(predicted, 2), simulated = round(simulated, 2), diff = signif(diff, 3)), row.names = FALSE)
}

f <- file.path(res, "Tolvaptan_price_threshold.csv")
write.csv(out, f, row.names = FALSE)
cat("\nSaved", f, "\n")
