# Supported classical statistical tests for SNV calling
SUPPORTED_CLASSICAL_TESTS <- c(
    "binomial", "counting", "entropy",
    "fisher", "poisson"
)

# All supported criteria for callSNVs()
SUPPORTED_CALLERS <- c(
    SUPPORTED_CLASSICAL_TESTS, "fisherRSubread",
    "gatk", "ml"
)

# Supported machine learning models for SNV calling
SUPPORTED_ML_MODELS <- c("log_reg", "rand_forest", "rpart", "SVM", "xgboost")

# Criteria that require a site table in fr_data
SUPPORTED_TABLE_CALLERS <- c(SUPPORTED_CLASSICAL_TESTS, "ml")

# Criteria that require bamFile
SUPPORTED_BAM_CALLERS <- c("fisherRSubread", "gatk")

# Columns of a pileup frequency table
PILEUP_COLUMNS <- c("position", "reference", "A", "C", "G", "T")

# Nucleotides stored as site-table assays
BASES <- c("A", "C", "G", "T")
