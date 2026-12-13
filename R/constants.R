# Statistical tests that return a tail probability
PVALUE_CALLERS <- c("binomial", "entropy", "fisher", "poisson")

# Statistical tests that read a site table
SUPPORTED_CLASSICAL_TESTS <- c(
    "binomial", "counting", "entropy", "fisher", "poisson"
)

# Criteria accepted by callSnvs()
SUPPORTED_CALLERS <- c(SUPPORTED_CLASSICAL_TESTS, "ml")

# Columns of a pileup frequency table
PILEUP_COLUMNS <- c("position", "reference", "A", "C", "G", "T")

# Nucleotides stored as site-table assays
BASES <- c("A", "C", "G", "T")

# Features stored inside an SNPModel from SNPSimulatoR
FEATURE_COLUMNS <- c("x_sum_norm", "total")

# Classifiers SNPSimulatoR can save and callSnvs() can score
SUPPORTED_ML_MODELS <- c(
    "rpart", "SVM", "log_reg", "rand_forest", "xgboost", "nnet"
)

# Default substitution rate for the binomial and Poisson callers
DEFAULT_RATE <- 0.001
