# Set matrix with random numbers for each relative
# Matrix with random numbers
a.Rand.rel <- f.generate_random(nrow(m.pop.rel), (t.horizon+1))

# generate time of transplant (time from they become eligible )
t.transplant.rel <- rlnorm(
  nrow(m.pop.rel),
  meanlog = Parameters["T_transpl", "PARAM1"],
  sdlog   = Parameters["T_transpl", "PARAM2"]
)

# Create a matrix with individual annual eGFR declines
i.eGFR.decl.rel <- f.eGFR.decl(m.pop.rel, PKD_mutation_age_sex, Param_sets, p.set)

##########################################################################
# Create a matrix with random numbers for the relatives
m.Rand.rel <- f.m.Rand(nrow(m.pop.rel), 8)
colnames(m.Rand.rel) <- c("Screened", "High_BP", "Urol_event",
                          "i.Offspring", "Elig_transpl", "Sens.gen.test", "Opportunistic", "Surv")
