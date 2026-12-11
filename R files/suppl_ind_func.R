# Set matrix with random numbers for each individual
# Matrix with random numbers
a.Rand.i <- f.generate_random(nrow(m.pop.index), (t.horizon+1))

# generate time of transplant (time from they become eligible )
t.transplant <- rlnorm(
  nrow(m.pop.index),
  meanlog = Parameters["T_transpl", "PARAM1"],
  sdlog   = Parameters["T_transpl", "PARAM2"]
)

# Create a matrix with individual annual eGFR declines
i.eGFR.decl <- f.eGFR.decl(m.pop.index, PKD_mutation_age_sex, Param_sets, p.set)
