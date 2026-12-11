cum_data <- lapply(names(scenarios), function(sc) {
  out <- scenarios[[sc]]

  df <- as.data.frame(t(out[cum_vars, ]))
  df$Cycle <- seq_len(nrow(df))

  df %>%
    mutate(
      Scenario = sc,
      LYS_d_cum   = cumsum(LYS_d),
      QALY_d_cum  = cumsum(QALY_d),
      Costs_d_cum = cumsum(Costs_d)
    ) %>%
    select(Scenario, Cycle, LYS_d_cum, QALY_d_cum, Costs_d_cum)
}) %>% bind_rows()

plot.QALY <- ggplot(cum_data, aes(x = Cycle, y = QALY_d_cum, colour = Scenario)) +
  geom_line(size = 1) +
  labs(
    title = "Cumulative discounted QALYs over time",
    x = "Model cycle",
    y = "Cumulative discounted QALYs"
  ) +
  theme_minimal()

print(plot.QALY)

# discounted costs
plot.costs <- ggplot(cum_data, aes(x = Cycle, y = Costs_d_cum, colour = Scenario)) +
  geom_line(size = 1) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = "Cumulative discounted costs over time",
    x = "Model cycle",
    y = "Cumulative discounted costs (£)"
  ) +
  theme_minimal()

print(plot.costs)

# cumulative NMB over time
cum_data <- cum_data %>%
  mutate(NMB_20k_cum = lambda * QALY_d_cum - Costs_d_cum)

plot.NMB <- ggplot(cum_data, aes(x = Cycle, y = NMB_20k_cum, colour = Scenario)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(size = 1) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = "Cumulative net monetary benefit over time (£20,000/QALY)",
    x = "Model cycle",
    y = "Cumulative NMB (£)"
  ) +
  theme_minimal()

print(plot.NMB)

## non-cumulative outcomes
prev_vars <- c("CKD1","CKD2","CKD3","CKD4","CKD5","Dialysis","Transplant")

prev_data <- lapply(names(scenarios), function(sc) {
  out <- scenarios[[sc]]

  df <- as.data.frame(t(out[prev_vars, ]))
  df$Cycle <- seq_len(nrow(df))

  df %>%
    pivot_longer(-Cycle, names_to = "State", values_to = "Proportion") %>%
    mutate(Scenario = sc)
}) %>% bind_rows()

# Organised screening
plot.orgs <- ggplot(prev_data[grepl("^orgs",
                                    prev_data$Scenario), ],
                       aes(x = Cycle, y = Proportion, fill = State)) +
  geom_area() +
  labs(
    title = "Disease state distribution over time (Organised screening)",
    x = "Model cycle",
    y = "Population proportion"
  ) +
  theme_minimal()

print(plot.orgs)

# Opportunistic screening
plot.os <- ggplot(prev_data[grepl("^os",
                                  prev_data$Scenario), ],
                     aes(x = Cycle, y = Proportion, fill = State)) +
  geom_area() +
  labs(
    title = "Disease state distribution over time (Oportunistic screening)",
    x = "Model cycle",
    y = "Population proportion"
  ) +
  theme_minimal()

print(plot.os)

# No screening
plot.ns <- ggplot(prev_data[grepl("^ns",
                                  prev_data$Scenario), ],
                     aes(x = Cycle, y = Proportion, fill = State)) +
  geom_area() +
  labs(
    title = "Disease state distribution over time (No screening)",
    x = "Model cycle",
    y = "Population proportion"
  ) +
  theme_minimal()

print(plot.ns)

# Check: screening cost per scenario
compare_screen_cost <- function(scenarios, cost_var = "Cost_screen") {

  # scenarios: a named list of scenario outputs, e.g., list(ns_T1 = ns_T1, os_T1 = os_T1, ...)

  # Extract first-cycle cost
  df <- lapply(names(scenarios), function(sc) {
    out <- scenarios[[sc]]

    if(!cost_var %in% rownames(out)) stop(paste("Variable", cost_var, "not found in scenario", sc))

    data.frame(
      Scenario = sc,
      Cycle = 1,
      Cost_screen = out[cost_var, 1]
    )
  }) %>% bind_rows()

  return(df)
}

print(compare_screen_cost(scenarios, cost_var = "Cost_screen"))
