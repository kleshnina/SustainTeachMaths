################################################################################
# example_run.R
#
# Wrapper script demonstrating use of mvf_pelagic.R.
#
# Two example scenarios:
#   (1) Run the model with no fishing               -> diagnostic plot
#   (2) Run the model with fishing across a range   -> yield-vs-delta plot
#       of delta_fishing values for 100 years each.
#       Plot the total catch in the 100th year on
#       the y-axis vs delta_fishing on the x-axis.
#
# Usage:
#   Rscript example_run.R
#
# Outputs:
#   example_no_fishing.png       full diagnostic from the no-fishing run
#   example_yield_vs_delta.png   yield at year 100 vs delta_fishing
################################################################################

# Source the model (provides run_pelagic() and plot_results()).
source("mvf_pelagic.R")

# Convenience wrapper: run the model with optional parameter overrides.
# Overrides are passed as a named list, e.g. list(F_max = 1, delta_fishing = 5).
# The function writes a temporary copy of parameters.xlsx with the overrides
# applied, runs the model on the temp copy, then deletes it.

run_with_overrides <- function(overrides = list(),
                               base_xlsx = "parameters.xlsx",
                               verbose   = TRUE) {
  if (length(overrides) == 0) {
    return(run_pelagic(base_xlsx, verbose = verbose))
  }
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("Package 'openxlsx' is required for parameter overrides. ",
         "Install with: install.packages('openxlsx')")
  }
  tmp_xlsx <- tempfile(fileext = ".xlsx")
  file.copy(base_xlsx, tmp_xlsx, overwrite = TRUE)
  on.exit(unlink(tmp_xlsx), add = TRUE)
  wb <- openxlsx::loadWorkbook(tmp_xlsx)
  df <- openxlsx::readWorkbook(wb, sheet = "Parameters")
  for (name in names(overrides)) {
    row <- which(df$Parameter == name)
    if (length(row) == 0) {
      warning("Parameter '", name, "' not found in spreadsheet; skipping.")
      next
    }
    df$Value[row] <- overrides[[name]]
  }
  openxlsx::writeData(wb, sheet = "Parameters", x = df, startRow = 1,
                      colNames = TRUE)
  openxlsx::saveWorkbook(wb, tmp_xlsx, overwrite = TRUE)
  run_pelagic(tmp_xlsx, verbose = verbose)
}

# ============================================================================
# (1) Baseline — no fishing
# ============================================================================
message("\n=========  Baseline run (no fishing)  =========")
res_base <- run_with_overrides(list(F_max = 0, t_max = 100, m_fishing_50 = 100))
plot_results(res_base, "example_no_fishing.png")
message(sprintf("Baseline final biomass: %.4g g/m^3",
                tail(res_base$biomass, 1)))

# ============================================================================
# (2) Sweep across delta_fishing and F_max values
# ============================================================================
# delta_fishing controls the steepness of the size-selectivity sigmoid:
#   small delta = gradual selection across many size classes
#   large delta = knife-edge selection just above m_fishing_50

deltas       <- c(0.01, 0.1, 0.2, 0.5, 1, 2, 3)
F_max_swept  <- c(0.01, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0)           # asymptotic fishing mortality (yr^-1)
m_fishing_50_t <- 0.1           # body size at which fishing pressure at 50% of F_max_swept
t_run        <- 100           # years per run

sweep <- data.frame(
  F_max_swept = rep(F_max_swept, each = length(deltas)),
  delta_fishing = rep(deltas, times = length(F_max_swept)),
  yield    = NA_real_,
  biomass  = NA_real_
)

for(j in seq_along(F_max_swept)){
for (i in seq_along(deltas)) {
  message(paste("  Running delta = ", deltas[i], ", and F_max = ", F_max_swept[j], sep = ""))
  res_i <- run_with_overrides(
    list(F_max = F_max_swept[j],
         delta_fishing = deltas[i],
         m_fishing_50 = m_fishing_50_t,
         t_max = t_run),
    verbose = FALSE)
  # Average over the last 10 years of saved output
  window      <- 10                                   # years
  keep        <- which(res_i$t >= max(res_i$t) - window)
  sweep$yield[(j-1)*length(F_max_swept) + i]   <- mean(res_i$yield[keep])
  sweep$biomass[(j-1)*length(F_max_swept) + i] <- mean(res_i$biomass[keep])
}
}
print(sweep)

# Plot: yield at year 100 vs delta_fishing
png("example_yield_vs_delta.png", width = 700, height = 500, res = 110)
op <- par(mar = c(4.5, 4.5, 3, 1), las = 1)

plot(sweep$delta_fishing, sweep$yield_t100,
     type = "b", lwd = 2, pch = 19, col = "darkorange",
     log = "x",
     xlab = expression(delta[fishing] ~ ~ "(selectivity slope)"),
     ylab = expression(Yield ~ at ~ t == 100 ~ yr ~ ~ (g ~ m^-3 ~ yr^-1)),
     main = sprintf("Catch at year 100 vs selectivity slope  (F_max = %g /yr)",
                    F_max_swept))
grid()

par(op)
dev.off()
