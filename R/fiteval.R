# Base-R functions for local NSE evaluation and plotting.

# Calculate the Nash-Sutcliffe efficiency (NSE) and a bootstrap confidence
# interval. Returns a "fiteval_nse" object containing the estimate, interval,
# bootstrap replicates, and the paired data used in the calculation.
fiteval_nse <- function(observed,
                        modelled,
                        n_boot = 2000,
                        confidence = 0.95,
                        seed = NULL,
                        method = c("bca", "percentile")) {
  method <- match.arg(method)

  # Fail early when the required vectors cannot describe paired observations.
  if (!is.numeric(observed) || !is.numeric(modelled)) {
    stop("`observed` and `modelled` must be numeric vectors.", call. = FALSE)
  }
  if (length(observed) != length(modelled)) {
    stop("`observed` and `modelled` must have the same length.", call. = FALSE)
  }

  # Missing values are removed as pairs so a value is never dropped without
  # also removing its matching observation or modelled value.
  keep <- is.finite(observed) & is.finite(modelled)
  observed <- as.numeric(observed[keep])
  modelled <- as.numeric(modelled[keep])
  if (length(observed) < 3L) {
    stop("At least 3 complete observations are required.", call. = FALSE)
  }
  if (length(unique(observed)) < 2L) {
    stop("Observed values must vary.", call. = FALSE)
  }
  if (!is.numeric(n_boot) || length(n_boot) != 1L ||
      !is.finite(n_boot) || n_boot < 100L || n_boot != floor(n_boot)) {
    stop("`n_boot` must be an integer of at least 100.", call. = FALSE)
  }
  if (!is.numeric(confidence) || length(confidence) != 1L ||
      !is.finite(confidence) || confidence <= 0 || confidence >= 1) {
    stop("`confidence` must be strictly between 0 and 1.", call. = FALSE)
  }

  n <- length(observed)
  # NSE uses the observed mean as the reference model. A zero denominator
  # means the observed values have no variation and NSE is undefined.
  nse_value <- function(obs, mod) {
    denominator <- sum((obs - mean(obs))^2)
    if (denominator == 0) {
      return(NA_real_)
    }
    1 - sum((obs - mod)^2) / denominator
  }

  nse <- nse_value(observed, modelled)
  if (!is.finite(nse)) {
    stop("NSE is not finite for the supplied data.", call. = FALSE)
  }

  # Setting the seed before resampling makes the bootstrap result reproducible.
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed)) {
      stop("`seed` must be a single finite number.", call. = FALSE)
    }
    set.seed(as.integer(seed))
  }

  # IID nonparametric bootstrap: resample observation positions and apply the
  # same selected positions to both observed and modelled values.
  n_boot <- as.integer(n_boot)
  boot_nse <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    indices <- sample.int(n, n, replace = TRUE)
    boot_nse[b] <- nse_value(observed[indices], modelled[indices])
  }
  boot_nse <- boot_nse[is.finite(boot_nse)]
  if (length(boot_nse) < 10L) {
    stop("Too few finite bootstrap NSE estimates.", call. = FALSE)
  }

  alpha <- 1 - confidence
  if (method == "percentile") {
    # Percentile intervals use empirical quantiles of the bootstrap replicates.
    ci <- as.numeric(stats::quantile(
      boot_nse,
      probs = c(alpha / 2, 1 - alpha / 2),
      names = FALSE,
      type = 7
    ))
  } else {
    # BCa correction uses leave-one-out estimates to calculate the
    # bias-correction factor and acceleration (skewness) adjustment.
    jackknife_nse <- numeric(n)
    for (i in seq_len(n)) {
      jackknife_nse[i] <- nse_value(observed[-i], modelled[-i])
    }
    jackknife_nse <- jackknife_nse[is.finite(jackknife_nse)]
    if (length(jackknife_nse) < 3L) {
      stop("Too few finite jackknife NSE estimates.", call. = FALSE)
    }

    # Bias correction is based on the proportion of bootstrap estimates
    # below the original NSE estimate.
    proportion <- mean(boot_nse < nse) +
      0.5 * mean(boot_nse == nse)
    z0 <- stats::qnorm(proportion)

    # Acceleration measures the jackknife estimates' skewness.
    jackknife_mean <- mean(jackknife_nse)
    differences <- jackknife_mean - jackknife_nse
    denominator <- sum(differences^2)
    acceleration <- if (denominator == 0) {
      0
    } else {
      sum(differences^3) /
        (6 * denominator^(3 / 2))
    }

    # Transform the normal-tail probabilities before reading the bootstrap
    # quantiles. Clipping keeps numerical rounding from producing invalid
    # probabilities.
    z_alpha <- stats::qnorm(c(alpha / 2, 1 - alpha / 2))
    adjusted_probabilities <- stats::pnorm(
      z0 + (z0 + z_alpha) /
        (1 - acceleration * (z0 + z_alpha))
    )
    adjusted_probabilities <- pmax(0, pmin(1, adjusted_probabilities))
    ci <- as.numeric(stats::quantile(
      boot_nse,
      probs = adjusted_probabilities,
      names = FALSE,
      type = 7
    ))
  }

  # Order the limits and respect NSE's theoretical upper bound of 1.
  ci <- sort(pmin(1, ci))

  # Store the cleaned input as well as the result so plotting and later
  # inspection use exactly the observations included in the calculation.
  structure(
    list(
      n = n,
      nse = nse,
      ci = ci,
      confidence = confidence,
      n_boot = n_boot,
      boot_nse = boot_nse,
      method = method,
      observed = observed,
      modelled = modelled
    ),
    class = "fiteval_nse"
  )
}

# Print a concise, human-readable summary for "fiteval_nse" objects.
print.fiteval_nse <- function(x, digits = 4, ...) {
  cat(sprintf("NSE: %.*f\n", digits, x$nse))
  cat(sprintf(
    "%.1f%% confidence interval: [%.*f, %.*f]\n",
    100 * x$confidence,
    digits,
    x$ci[1],
    digits,
    x$ci[2]
  ))
  cat(sprintf("Method: %s; bootstrap samples: %d; n: %d\n",
              if (x$method == "bca") "BCa" else "percentile",
              x$n_boot,
              x$n))
  invisible(x)
}

# Plot the fitted series, one-to-one relationship, NSE cumulative distribution,
# and residual distribution for an object returned by fiteval_nse().
plot_fiteval <- function(x,
                         title = "FITEVAL",
                         file = NULL,
                         width = 10,
                         height = 8,
                         dpi = 150) {
  # Validate the object explicitly because the plotting fields depend on the
  # cleaned observed and modelled vectors stored by fiteval_nse().
  if (inherits(x, "fiteval_nse")) {
    observed <- x$observed
    modelled <- x$modelled
  } else {
    stop("`x` must be returned by `fiteval_nse()`.", call. = FALSE)
  }

  residuals <- observed - modelled
  if (!is.null(file)) {
    # Device selection is based on the output filename extension.
    extension <- tolower(sub(".*[.]([^.]*)$", "\\1", file))
    if (extension == "pdf") {
      grDevices::pdf(file, width = width, height = height)
    } else if (extension == "png") {
      grDevices::png(
        file,
        width = width,
        height = height,
        units = "in",
        res = dpi
      )
    } else {
      stop("`file` must end in .pdf or .png.", call. = FALSE)
    }
  }

  # Restore the user's graphics parameters after plotting and, for file
  # output, close the graphics device even if an error occurs.
  old_par <- graphics::par(
    mfrow = c(2, 2),
    mar = c(4.2, 4.2, 2.8, 1),
    oma = c(0, 0, 2, 0)
  )
  on.exit(graphics::par(old_par), add = TRUE)
  if (!is.null(file)) {
    on.exit(grDevices::dev.off(), add = TRUE)
  }

  # Give observed and modelled values a shared axis range and a small padding.
  limits <- range(c(observed, modelled), finite = TRUE)
  pad <- 0.05 * max(diff(limits), 1)
  limits <- c(limits[1] - pad, limits[2] + pad)

  # Panel 1: observed versus modelled values with the one-to-one reference line.
  graphics::plot(
    modelled,
    observed,
    xlab = "Modelled values",
    ylab = "Observed values",
    main = "Observed vs modelled",
    xlim = limits,
    ylim = limits,
    pch = 21,
    bg = "steelblue",
    col = "navy"
  )
  graphics::abline(0, 1, lty = 2, lwd = 1.5)
  graphics::text(
    limits[1] + 0.04 * diff(limits),
    limits[2] - 0.08 * diff(limits),
    sprintf("NSE = %.3f\nCI = [%.3f, %.3f]",
            x$nse, x$ci[1], x$ci[2]),
    adj = c(0, 1)
  )

  # Panel 2: compare both series over their original observation positions.
  position <- seq_along(observed)
  graphics::plot(
    position,
    observed,
    type = "b",
    xlab = "Position",
    ylab = "Value",
    main = "Time series",
    pch = 16,
    col = "black"
  )
  graphics::lines(position, modelled, type = "b", pch = 17,
                  col = "steelblue")
  graphics::legend(
    "topright",
    legend = c("Observed", "Modelled"),
    col = c("black", "steelblue"),
    lty = 1,
    pch = c(16, 17),
    bty = "n"
  )

  # Panel 3: show the bootstrap NSE distribution and confidence interval.
  graphics::plot(
    stats::ecdf(x$boot_nse),
    xlim = range(c(x$boot_nse, x$ci)),
    xlab = "NSE",
    ylab = "Cumulative probability",
    main = "NSE cumulative distribution",
    verticals = TRUE,
    do.points = FALSE,
    col = "steelblue",
    lwd = 2
  )
  ci_colours <- c("darkorange", "firebrick")
  graphics::abline(v = x$ci, col = ci_colours, lty = 2, lwd = 2)
  graphics::legend(
    "bottomright",
    legend = sprintf(
      c("Lower %.1f%% CI: %.3f", "Upper %.1f%% CI: %.3f"),
      100 * x$confidence,
      x$ci
    ),
    col = ci_colours,
    lty = 2,
    lwd = 2,
    bty = "n",
    cex = 0.8
  )

  # Panel 4: inspect the overall shape and spread of the residuals.
  graphics::hist(
    residuals,
    breaks = "FD",
    xlab = "Observed - modelled",
    main = "Residual distribution",
    col = "lightsteelblue",
    border = "white"
  )
  graphics::mtext(title, outer = TRUE, cex = 1.3, font = 2)

  invisible(NULL)
}
