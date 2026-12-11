# This script provides analysis of deterministic results (index cases)

# for cost-effectiveness outputs
ns_T1_m.Out <- ns_T1$m.Out
os_T1_m.Out <- os_T1$m.Out
orgs_T1_m.Out <- orgs_T1$m.Out

# For tolvaptan 2 scenarios
ns_T2_m.Out <- ns_T2$m.Out
os_T2_m.Out <- os_T2$m.Out
orgs_T2_m.Out <- orgs_T2$m.Out

scenario1 <- list(
  ns_T1_m.Out   = ns_T1_m.Out,
  os_T1_m.Out   = os_T1_m.Out,
  orgs_T1_m.Out = orgs_T1_m.Out
)

scenario2 <- list(
  ns_T2_m.Out   = ns_T2_m.Out,
  os_T2_m.Out   = os_T2_m.Out,
  orgs_T2_m.Out = orgs_T2_m.Out
)

# Function to extract discounted QALYs and Costs
f.extract_totals <- function(res) {
  data.frame(
    Costs = sum(res["Costs_d", ], na.rm = TRUE),
    QALYs = sum(res["QALY_d", ],  na.rm = TRUE)
  )
}

# Function to calculate incremental values vs No Screening
f.calc_incremental <- function(results_list, lambda) {
  df <- do.call(rbind, lapply(results_list, f.extract_totals))
  df$Scenario <- rownames(df)
  rownames(df) <- NULL
  df <- df[, c("Scenario", "Costs", "QALYs")]

  # Calculate incremental values vs the first row (assumed No Screening)
  df$Inc_Costs <- df$Costs - df$Costs[1]
  df$Inc_QALYs <- df$QALYs - df$QALYs[1]
  df$NMB  <- lambda * df$Inc_QALYs - df$Inc_Costs

  return(df)
}

# Scenario 1
results_s1 <- f.calc_incremental(scenario1, lambda)
# Scenario 2
results_s2 <- f.calc_incremental(scenario2, lambda)

# Add scenario labels
results_s1$Type <- "Scenario 1"
results_s2$Type <- "Scenario 2"

# Combine into one table
results_all <- rbind(results_s1, results_s2)

# Optional: order by Scenario and then by Type
results_all <- results_all[order(results_all$Type, results_all$Scenario), ]

results_all

####################################################################
# plot cumulative outcomes
cum_vars <- c("LYS_d", "QALY_d", "Costs_d")

# for scenario 1
scenarios <- scenario1
source("R files/Process_out/DA_plots.R")

# for scenario 2
scenarios <- scenario2
source("R files/Process_out/DA_plots.R")

# For tolvaptan 1 scenarios
Diag_index_ns_T1 <- ns_T1$m.Diag.out
m.pop.index_ns_T1 <- ns_T1$m.pop.index

Diag_index_os_T1 <- os_T1$m.Diag.out
m.pop.index_os_T1 <- os_T1$m.pop.index

Diag_index_orgs_T1 <- orgs_T1$m.Diag.out
m.pop.index_org_T1 <- orgs_T1$m.pop.index

# For tolvaptan 2 scenarios
Diag_index_ns_T2 <- ns_T2$m.Diag.out
m.pop.index_ns_T2 <- ns_T2$m.pop.index

Diag_index_os_T2 <- os_T2$m.Diag.out
m.pop.index_os_T12 <- os_T2$m.pop.index

Diag_index_orgs_T2 <- orgs_T2$m.Diag.out
m.pop.index_org_T2 <- orgs_T2$m.pop.index

col_means_posit_Diag_index_ns_T1 <- apply(Diag_index_ns_T1, 2, function(x) mean(x[x > 0]))
col_means_posit_Diag_index_os_T1 <- apply(Diag_index_os_T1, 2, function(x) mean(x[x > 0]))
col_means_posit_Diag_index_orgs_T1 <- apply(Diag_index_orgs_T1, 2, function(x) mean(x[x > 0]))

col_means_posit_Diag_index_ns_T2 <- apply(Diag_index_ns_T2, 2, function(x) mean(x[x > 0]))
col_means_posit_Diag_index_os_T2 <- apply(Diag_index_os_T2, 2, function(x) mean(x[x > 0]))
col_means_posit_Diag_index_orgs_T2 <- apply(Diag_index_orgs_T2, 2, function(x) mean(x[x > 0]))

v.elig_transpl <- c(mean(Diag_index_ns_T1[,"elig_transpl"]), mean(Diag_index_ns_T2[,"elig_transpl"]), mean(Diag_index_os_T1[,"elig_transpl"]), mean(Diag_index_os_T2[,"elig_transpl"]), mean(Diag_index_orgs_T1[,"elig_transpl"]), mean(Diag_index_orgs_T2[,"elig_transpl"]))
v.elig.tolvaptan <- c(mean(Diag_index_ns_T1[,"yr_tolv"]>0), mean(Diag_index_ns_T2[,"yr_tolv"]>0), mean(Diag_index_os_T1[,"yr_tolv"]>0), mean(Diag_index_os_T2[,"yr_tolv"]>0), mean(Diag_index_orgs_T1[,"yr_tolv"]>0), mean(Diag_index_orgs_T2[,"yr_tolv"]>0))

Summary_i <- rbind(col_means_posit_Diag_index_ns_T1[c(1,3,5:7)], col_means_posit_Diag_index_ns_T2[c(1,3,5:7)],
                   col_means_posit_Diag_index_os_T1[c(1,3,5:7)], col_means_posit_Diag_index_os_T2[c(1,3,5:7)],
                   col_means_posit_Diag_index_orgs_T1[c(1,3,5:7)], col_means_posit_Diag_index_orgs_T2[c(1,3,5:7)])

Summary_i <- cbind(Summary_i, v.elig_transpl, v.elig.tolvaptan)

rownames(Summary_i) <- c("Diag_index_ns_T1", "Diag_index_ns_T2", "Diag_index_os_T1", "Diag_index_os_T2", "Diag_index_orgs_T1", "Diag_index_orgs_T2")
print(Summary_i)
