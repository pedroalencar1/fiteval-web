#!/usr/bin/env Rscript

# Run from the repository root:
# Rscript examples/fiteval_example.R

if (!file.exists("R/fiteval.R")) {
  stop("Run this script from the repository root.", call. = FALSE)
}

source("R/fiteval.R")

# Synthetic example data. Replace these vectors with local measurements.
position <- seq(1, 100)
observed <- 10 + 0.08 * position +
  sin(position / 5) * 2 +
  rnorm(length(position), mean = 0, sd = 0.8)
modelled <- 9.7 + 0.082 * position +
  sin(position / 5) * 1.8 +
  rnorm(length(position), mean = 0, sd = 0.7)

# Introduce one missing pair and evaluate the remaining data.
observed[25] <- NA

result <- fiteval_nse(
  observed,
  modelled,
  n_boot = 5000,
  confidence = 0.95,
  seed = 42,
  method = "bca"
)

print(result)

plot_fiteval(
  result,
  title = "FITEVAL R example",
  file = "examples/fiteval_example_plots.pdf"
)
plot_fiteval(
  result,
  title = "FITEVAL R example",
  file = "examples/fiteval_example_plots.png",
  width = 12,
  height = 9,
  dpi = 180
)

cat("Plots written to examples/fiteval_example_plots.pdf and ",
    "examples/fiteval_example_plots.png\n",
    sep = "")
