# Standalone R NSE evaluation

The functions in [`R/fiteval.R`](../R/fiteval.R) provide local NSE
calculation and plots without Dash or other R packages. They only use R base
and recommended graphics packages.

## Requirements

- R 3.6 or later
- A terminal or RStudio
- The repository working directory as the current directory

## Loading the functions

From the repository root:

```r
source("R/fiteval.R")
```

You can also run the complete example:

```bash
Rscript examples/fiteval_example.R
```

## `fiteval_nse()`

```r
fiteval_nse(
  observed,
  modelled,
  n_boot = 2000,
  confidence = 0.95,
  seed = NULL,
  method = c("bca", "percentile")
)
```

### Arguments

| Argument | Description | Default |
|---|---|---|
| `observed` | Numeric vector of observed values. | Required |
| `modelled` | Numeric vector of modelled values, in the same order and with the same length. | Required |
| `n_boot` | Number of bootstrap samples. It must be at least 100. | `2000` |
| `confidence` | Confidence level, strictly between 0 and 1. | `0.95` |
| `seed` | Optional integer seed for reproducible bootstrap output. | `NULL` |
| `method` | `"bca"` for bias-corrected and accelerated bootstrap or `"percentile"` for percentile bootstrap. | `"bca"` |

The function removes paired observations where either value is missing or
non-finite. It requires at least three remaining observations and variation
in the observed values.

NSE is calculated as:

```text
NSE = 1 - sum((observed - modelled)^2) /
          sum((observed - mean(observed))^2)
```

### Example

```r
source("R/fiteval.R")

observed <- c(1.2, 1.8, 2.1, 2.8, 3.1, 3.7)
modelled <- c(1.1, 1.9, 2.3, 2.6, 3.4, 3.5)

result <- fiteval_nse(
  observed,
  modelled,
  n_boot = 5000,
  confidence = 0.95,
  seed = 42,
  method = "bca"
)

print(result)
```

The result is an object of class `fiteval_nse`. It contains:

| Field | Description |
|---|---|
| `nse` | The point estimate of NSE |
| `ci` | A length-two vector containing the lower and upper confidence limits |
| `confidence` | Requested confidence level |
| `n_boot` | Number of requested bootstrap samples |
| `boot_nse` | Finite bootstrap NSE estimates |
| `method` | `"bca"` or `"percentile"` |
| `observed` | Complete observed values used by the analysis |
| `modelled` | Complete modelled values used by the analysis |

It is also possible to access values directly:

```r
result$nse
result$ci
result$boot_nse
```

## `plot_fiteval()`

```r
plot_fiteval(
  x,
  title = "FITEVAL",
  file = NULL,
  width = 10,
  height = 8,
  dpi = 150
)
```

`x` must be the object returned by `fiteval_nse()`. The function displays
four panels:

1. Observed versus modelled values
2. Observed and modelled series
3. Cumulative distribution of bootstrap NSE estimates, with confidence
   interval limits highlighted
4. Residual distribution

The plots can be displayed interactively:

```r
plot_fiteval(result)
```

Or exported to PDF or PNG:

```r
plot_fiteval(result, file = "fiteval_plots.pdf")
plot_fiteval(
  result,
  title = "River discharge evaluation",
  file = "fiteval_plots.png",
  width = 12,
  height = 9,
  dpi = 200
)
```

The `file` extension must be `.pdf` or `.png`.

## Complete implementation example

[`examples/fiteval_example.R`](../examples/fiteval_example.R) generates
synthetic data, evaluates NSE, prints the result, opens an interactive plot,
and writes a PDF and PNG. It can be run from the repository root with:

```bash
Rscript examples/fiteval_example.R
```

## Using a CSV file

For a CSV containing `observed` and `modelled` columns:

```r
source("R/fiteval.R")

data <- read.csv("your_data.csv")
result <- fiteval_nse(
  data$observed,
  data$modelled,
  n_boot = 5000,
  seed = 42
)

print(result)
plot_fiteval(result, file = "fiteval_plots.pdf")
```
