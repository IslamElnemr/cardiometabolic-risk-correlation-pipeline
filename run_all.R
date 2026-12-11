# ==============================================================================
# run_all.R
# Runs the whole pipeline end to end from the repository root.
# ==============================================================================

message("Step 1/3: Generating the synthetic dataset...")
source(file.path("R", "00_generate_synthetic_data.R"))

message("Step 2/3: Running the statistical analysis (Tables 1-8)...")
source(file.path("R", "01_statistical_analysis.R"))

message("Step 3/3: Generating 300-dpi figures (Figures 1-4)...")
source(file.path("R", "02_generate_figures.R"))

message("Pipeline finished successfully.")
