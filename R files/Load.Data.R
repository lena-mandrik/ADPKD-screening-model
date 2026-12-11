# This script loads all the data
# Loading all characteristics for index cases

# Age and sex of index cases by the mutation subtype
PKD_mutation_age_sex <- read.table("Data//PKD_mutation_age_sex.txt", header = T, row.names=1)

# Data quality check: a reported Q3 (Age_IQR2) must be above the median for the
# IQR to be usable directly. If not, f.sd_from_IQR() (R files/pop.func.R) falls
# back to deriving the SD from the lower half only (median-Q1).
invalid_IQR_cols <- colnames(PKD_mutation_age_sex)[PKD_mutation_age_sex["Age_IQR2", ] <= PKD_mutation_age_sex["Age_median", ]]
if (length(invalid_IQR_cols) > 0) {
  warning("PKD_mutation_age_sex.txt: Age_IQR2 <= Age_median (impossible IQR) for: ",
          paste(invalid_IQR_cols, collapse = ", "),
          ". Using provisional fallback SD - see f.sd_from_IQR() in pop.func.R.", call. = FALSE)
}

# Urological events and CVD events by mutation subtypes
PKD_mutation_complications <- read.table("Data//PKD_mutation_complications.txt", header = T, row.names=1)

# Load the parameters to inform the relatives
# Number of siblings by age
index.siblings <- read.table("Data//index.siblings.txt", header = T, row.names=1)

# Number of children by age
index.offsprings <- read.table("Data//index.offsprings.txt", header = T, row.names=1)

# Load data on dialysis by age: proportion not eligible for transplant, mortality
# among those who eligible and those who are not eligible
par.Dialysis.by.age <- read.table("Data//Dialysis_param.txt", header = T, row.names=1)

# Load data on death from all causes (currently 2022 data is used)
Death.All.cause <- read.table("Data//Death_AllC.txt", header = T)

# Load additional HR defining higher mortality
Death.HR <- read.table("Data//Mortality_HR.txt", header = T)

# Load parameters.
Parameters <- utils::read.table("Data//Parameters.txt", header = T, row.names=1)


#Parameters["u_hemo_dial", "MEAN"] <- 0.695
#Parameters["u_transpl", "MEAN"] <- 0.71
#Parameters["u_st.5", "MEAN"] <- 0.53

