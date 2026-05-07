################################################################################
# mvf_pelagic.R
#
# R implementation of the PELAGIC subsystem of the Blanchard et al. (2011)
# coupled benthic-pelagic dynamic size-spectrum model.
#
# Notation:
#   Ntilde_i = N(m_i) * dm_i  =  individuals per m^3 in size bin i
# where N(m) is the conventional density-per-mass spectrum and dm_i is the
# bin width (varying in mass space because the grid is logarithmic).
#
# Reference:
#   Blanchard, J.L., Law, R., Castle, M.D. & Jennings, S. (2011).
#   Coupled energy pathways and the resilience of size-structured food webs.
#   Theoretical Ecology 4(3): 289-300.   DOI: 10.1007/s12080-010-0078-9
#
# Equations follow Table S1 of the Electronic Supplementary Material; parameter
# values follow Table S2. The benthic detritivore spectrum, detritus pool, and
# benthic-pelagic coupling are all omitted: the predator preference for benthic
# prey is fixed at omega_B = 0 (omega_P = 1).
#
# Modifications applied:
#  - reproductive allocation R_alloc(m) is a SIGMOID in log-mass running from
#    ~0 at m_P_min to ~1 at m_max, replacing the constant R_P from the paper.
#
# Numerical scheme: first-order upwind finite-volume on a logarithmic size
# grid, with semi-implicit treatment of the local advection-out and mortality
# terms. The forward sweep starts from a recruitment-flux boundary at m_P_min.
#
# Parameters are read from parameters.xlsx (sheet "Parameters").
################################################################################


suppressPackageStartupMessages({
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Package 'readxl' is required. Install with: install.packages('readxl')")
  }
})

# ---- 1. Load parameters from Excel -------------------------------------------

read_params <- function(xlsx_path = "parameters.xlsx") {
  df <- readxl::read_excel(xlsx_path, sheet = "Parameters")
  pars <- as.list(setNames(as.numeric(df$Value), df$Parameter))
  pars$n_w             <- as.integer(round(pars$n_w))
  pars$output_interval <- as.integer(round(pars$output_interval))

  # Cap F_max at 1 yr^-1. Although F is an instantaneous per-capita rate
  # (so F > 1 is mathematically well-defined and not over-fishing the
  # population), values above 1 yr^-1 represent extremely intense fishing
  # rarely seen in real fisheries. We enforce F_max <= 1 to keep runs in
  # an ecologically meaningful range and warn if the input exceeds this.
  if (!is.null(pars$F_max) && is.finite(pars$F_max) && pars$F_max > 1) {
    warning("F_max = ", pars$F_max,
            " exceeds the allowed maximum of 1 yr^-1; capping at 1.",
            call. = FALSE)
    pars$F_max <- 1
  }

  pars
}

# ---- 2. Size grid ------------------------------------------------------------

build_grid <- function(p) {
  u  <- seq(log(p$m_min), log(p$m_max), length.out = p$n_w)
  m  <- exp(u)
  du <- u[2] - u[1]
  dm <- m * du                         # bin widths in mass space
  i_Pmin <- which.min(abs(m - p$m_P_min))
  list(u = u, m = m, du = du, dm = dm,
       i_Pmin = i_Pmin, n_w = p$n_w)
}

# ---- 3. Predation kernel  phi(m / m')  ---------------------------------------

build_phi <- function(p, grid) {
  log_ratio <- outer(log(grid$m), log(grid$m), "-")
  Phi <- exp( - (log_ratio - p$beta_log)^2 / (2 * p$sigma^2) ) /
         (p$sigma * sqrt(2 * pi))
  for (i in seq_along(grid$m)) Phi[i, grid$m[i] <= grid$m] <- 0
  Phi
}

# ---- 4. Fixed plankton resource spectrum (counts)  ---------------------------

# Ntilde_pp_i = c * m_i^slope * dm_i  (counts per m^3 in bin i).

build_plankton_counts <- function(p, grid) {
  Ntilde_pp <- numeric(grid$n_w)
  idx <- seq_len(grid$i_Pmin - 1)
  if (length(idx) > 0) {
    Ntilde_pp[idx] <- p$c_plankton * grid$m[idx]^p$plankton_slope * grid$dm[idx]
  }
  Ntilde_pp
}

# ---- 5. Other (intrinsic + senescence) mortality  ----------------------------

# D_O(m) is a per-capita rate (yr^-1).

build_D_other <- function(p, grid) {
  p$intrinsic_a * grid$m^p$intrinsic_b +
    p$senesc_a   * (grid$m / p$m_s)^p$senesc_b
}

# ---- 5b. Fishing mortality (optional)  --------------------------------------

# Sigmoidal size-selectivity:
#   S(m) = 1 / (1 + (m / m_fishing_50)^(-delta))
# At m = m_fishing_50, S = 0.5; selectivity rises sharply above this size,
# with steepness controlled by delta_fishing.
# Total fishing mortality: F_fishing(m) = F_max * S(m).
# Set F_max = 0 in the parameter file to disable fishing entirely.

build_F_fishing <- function(p, grid) {
  S <- 1 / (1 + (grid$m / p$m_fishing_50)^(-p$delta_fishing))
  p$F_max * S
}

# ---- 6. Feeding and predation -- count form ---------------------------------

# Feeding rate of a predator of size m_i:
#   F_i = omega * A_P * m_i^alpha * sum_j Phi[i,j] * m_j * Ntilde_j
# (since N(m') m' dm' = m_j * Ntilde_j)

feeding_rate_counts <- function(Ntilde_full, p, grid, Phi) {
  prey_integral <- as.numeric(Phi %*% (grid$m * Ntilde_full))
  V <- p$A_P * grid$m^p$alpha_P
  V * prey_integral
}

# Per-capita predation mortality on prey of size m_j from predators:
#   D_iP_j = omega * A_P * sum_i Phi[i,j] * m_i^alpha * Ntilde_i
# (since N(m') dm' = Ntilde_i)

predation_mortality_counts <- function(Ntilde_pred, p, grid, Phi) {
  V_pred  <- p$A_P * grid$m^p$alpha_P
  weights <- V_pred * Ntilde_pred
  as.numeric(t(Phi) %*% weights)
}

# ---- 7. Main solver ----------------------------------------------------------

run_pelagic <- function(xlsx_path = "parameters.xlsx") {

  p     <- read_params(xlsx_path)
  grid  <- build_grid(p)
  Phi   <- build_phi(p, grid)
  Ntilde_pp <- build_plankton_counts(p, grid)
  D_O   <- build_D_other(p, grid)
  F_fishing <- build_F_fishing(p, grid)

  # ---- Arrhenius temperature scaling ---------------------------------------
  # f(T) = exp[ (Ea / k_B) * (1/T_ref - 1/T) ], normalised so f(T_ref) = 1.
  # k_B is the Boltzmann constant in eV/K (Ea is in eV in the MTE convention).
  # Two independent activation energies are read from the parameter file:
  #   Ea_feeding_predation
  #                      scales the encounter rate. It is applied to BOTH
  #                      the feeding rate F_P (driving growth and
  #                      reproduction) AND the predation mortality D_pred,
  #                      because they share the same predator search-volume
  #                      kernel A_P * m^alpha and must scale identically.
  #   Ea_other_mortality scales the intrinsic + senescence mortality D_O.
  k_B          <- 8.617333262e-5             # eV/K
  T_K          <- p$T_celsius      + 273.15
  T_ref_K      <- p$T_ref_celsius  + 273.15
  arrhenius    <- function(Ea) exp((Ea / k_B) * (1 / T_ref_K - 1 / T_K))
  fT_feeding   <- arrhenius(p$Ea_feeding_predation)
  fT_other_mort <- arrhenius(p$Ea_other_mortality)

  # Apply once to the static D_O vector
  D_O <- D_O * fT_other_mort

  # Initial pelagic predator counts: power law N(m) = init_N0*(m/m_Pmin)^slope
  # converted to counts via Ntilde = N * dm.
  Ntilde <- numeric(grid$n_w)
  pred_idx <- grid$i_Pmin:grid$n_w
  N_init   <- p$init_N0 * (grid$m[pred_idx] / p$m_P_min)^p$init_slope
  Ntilde[pred_idx] <- N_init * grid$dm[pred_idx]

  # Sigmoidal reproductive allocation (precomputed).
  # Centered at m_half on a log axis; if m_half is not in the parameter file,
  # default to the geometric midpoint of the predator size range.
  log_m     <- log(grid$m)
  log_range <- log(p$m_max) - log(p$m_P_min)
  if (!is.null(p$m_half) && is.finite(p$m_half) && p$m_half > 0) {
    log_half <- log(p$m_half)
  } else {
    log_half <- log(p$m_P_min) + 0.5 * log_range
  }
  R_alloc   <- 1 / (1 + exp(-p$repro_steep * (log_m - log_half) / log_range))

  n_steps <- floor(p$t_max / p$dt)
  n_save  <- floor(n_steps / p$output_interval) + 1
  N_hist  <- matrix(0, nrow = grid$n_w, ncol = n_save)
  t_hist  <- numeric(n_save)
  R_hist  <- numeric(n_save)
  B_hist  <- numeric(n_save)
  Y_hist  <- numeric(n_save)
  N_hist[, 1] <- Ntilde
  t_hist[1]   <- 0
  B_hist[1]   <- sum(Ntilde[pred_idx] * grid$m[pred_idx])
  Y_hist[1]   <- sum(F_fishing[pred_idx] * Ntilde[pred_idx] *
                     grid$m[pred_idx])
  save_idx    <- 1

  # ---- Time loop -----------------------------------------------------------

  for (step in seq_len(n_steps)) {

    # 1. Combined count spectrum for feeding and predation
    Ntilde_full <- Ntilde_pp
    Ntilde_full[pred_idx] <- Ntilde[pred_idx]

    # 2. Feeding rate at every size, with Arrhenius temperature scaling.
    #    Scaling F_P automatically scales both G_P and r_P (both proportional
    #    to F_P) by the same factor.
    F_P <- p$omega_P * feeding_rate_counts(Ntilde_full, p, grid, Phi) * fT_feeding

    # 3. Growth and reproduction (sigmoidal allocation).
    G_P <- (1 - R_alloc) * p$K_P * (1 - p$E_P) * F_P
    r_P <-      R_alloc           * (1 - p$E_P) * F_P
    G_P <- pmax(G_P, 0)
    r_P <- pmax(r_P, 0)

    # 4. Per-capita mortality. Predation mortality scales with the same
    #    Arrhenius factor as feeding (it is the same encounter rate viewed
    #    from the prey side: predator search volume A_P*m^alpha is a
    #    temperature-sensitive metabolic rate). Fishing mortality is
    #    temperature-independent (a human-imposed rate, not a metabolic one).
    D_pred <- p$omega_P * predation_mortality_counts(Ntilde, p, grid, Phi) *
              fT_feeding
    D_tot  <- D_pred + D_O + F_fishing

    # 5. Recruitment R(t) = (eps / m_P_min) * sum_i r_P_i * Ntilde_i
    #    Units: individuals per m^3 per yr (a flux into the smallest bin).
    R_t <- (p$eps_recruit / p$m_P_min) *
           sum(r_P[pred_idx] * Ntilde[pred_idx])

    # 6. Sanity check
    if (!is.finite(R_t) || any(!is.finite(G_P[pred_idx])) ||
        any(!is.finite(D_tot[pred_idx]))) {
      stop(sprintf(paste0("Numerical blow-up at step %d (t = %.3f yr).\n",
                          "  R = %.3g, max(G_P) = %.3g, max(D_tot) = %.3g.\n",
                          "  Try smaller init_N0 or different init_slope."),
                  step, step * p$dt, R_t,
                  max(G_P[pred_idx]), max(D_tot[pred_idx])))
    }

    # 7. Semi-implicit upwind forward sweep through predator bins.
    #
    # Cell-balance for an interior bin i (i > i_Pmin):
    #   (Ntilde_i^{n+1} - Ntilde_i^n) / dt =
    #       + (G_{i-1} / dm_{i-1}) * Ntilde_{i-1}^{n+1}
    #       - (G_i     / dm_i    ) * Ntilde_i^{n+1}
    #       - D_i * Ntilde_i^{n+1}
    #
    # Cell-balance for the smallest predator bin i_Pmin:
    #   (Ntilde_{i_Pmin}^{n+1} - Ntilde_{i_Pmin}^n) / dt =
    #       + R(t)
    #       - (G_{i_Pmin} / dm_{i_Pmin}) * Ntilde_{i_Pmin}^{n+1}
    #       - D_{i_Pmin} * Ntilde_{i_Pmin}^{n+1}

    Ntilde_new <- Ntilde

    # Boundary cell: recruitment flux is the inflow term
    i0       <- grid$i_Pmin
    adv_out0 <- p$dt * G_P[i0] / grid$dm[i0]
    denom0   <- 1 + adv_out0 + p$dt * D_tot[i0]
    Ntilde_new[i0] <- (Ntilde[i0] + p$dt * R_t) / denom0

    # Interior bins: standard upwind
    for (i in (i0 + 1):grid$n_w) {
      adv_in  <- p$dt * G_P[i - 1] * Ntilde_new[i - 1] / grid$dm[i - 1]
      adv_out <- p$dt * G_P[i]                          / grid$dm[i]
      denom   <- 1 + adv_out + p$dt * D_tot[i]
      Ntilde_new[i] <- (Ntilde[i] + adv_in) / denom
    }

    Ntilde <- Ntilde_new

    # 8. Save outputs at the requested interval
    if (step %% p$output_interval == 0) {
      save_idx <- save_idx + 1
      if (save_idx <= n_save) {
        N_hist[, save_idx] <- Ntilde
        t_hist[save_idx]   <- step * p$dt
        R_hist[save_idx]   <- R_t
        B_hist[save_idx]   <- sum(Ntilde[pred_idx] * grid$m[pred_idx])
        Y_hist[save_idx]   <- sum(F_fishing[pred_idx] * Ntilde[pred_idx] *
                                  grid$m[pred_idx])
      }
    }
  }

  used <- 1:save_idx
  list(
    params    = p,
    grid      = grid,
    Ntilde    = N_hist[, used, drop = FALSE],
    t         = t_hist[used],
    R         = R_hist[used],
    biomass   = B_hist[used],
    yield     = Y_hist[used],
    Ntilde_pp = Ntilde_pp,
    F_fishing = F_fishing,
    Phi       = Phi,
    pred_idx  = pred_idx
  )
}

# ---- 8. Diagnostic plotting --------------------------------------------------

plot_results <- function(res, file_out = NULL) {
  if (!is.null(file_out)) png(file_out, width = 1100, height = 800, res = 110)
  op <- par(mfrow = c(2, 2), mar = c(4.5, 4.5, 2.5, 1), las = 1)

  m   <- res$grid$m
  pix <- res$pred_idx
  Nm  <- res$Ntilde[pix, , drop = FALSE]
  Npp <- res$Ntilde_pp[seq_len(res$grid$i_Pmin - 1)]
  m_pp <- m[seq_len(res$grid$i_Pmin - 1)]

  # (a) Counts spectrum at start, middle, end (predators) overlaid on plankton
  pick <- unique(c(1, ceiling(ncol(Nm) / 2), ncol(Nm)))
  cols <- c("steelblue", "orange", "firebrick")
  Nm_plot <- Nm[, pick, drop = FALSE]
  Nm_plot[Nm_plot <= 0] <- NA
  ymin <- max(min(c(Nm_plot, Npp), na.rm = TRUE), 1e-30)
  ymax <- max(c(Nm_plot, Npp), na.rm = TRUE)

  matplot(m[pix], pmax(Nm_plot, ymin),
          log = "xy", type = "l", lty = 1, lwd = 2, col = cols,
          ylim = c(ymin, ymax), xlim = c(min(m), max(m)),
          xlab = "Body mass m (g)",
          ylab = expression(tilde(N)(m) ~ ~ (m^-3)),
          main = "Pelagic predator counts over time")
  lines(m_pp, Npp, col = "darkgreen", lwd = 2, lty = 2)
  legend("bottomleft",
         legend = c(paste0("predators, t = ", round(res$t[pick], 1), " yr"),
                    "plankton (fixed)"),
         col = c(cols, "darkgreen"),
         lty = c(1, 1, 1, 2), lwd = 2, bty = "n", cex = 0.85)

  # (b) Total biomass density
  plot(res$t, res$biomass, type = "l", lwd = 2, col = "darkgreen",
       xlab = "Time (yr)", ylab = expression(Total ~ pelagic ~ biomass ~ (g~m^-3)),
       main = "Pelagic predator biomass")

  # (c) Total catch (yield) through time. When fishing is off (F_max = 0)
  # the catch is identically zero and we annotate that explicitly.
  if (max(res$yield, na.rm = TRUE) > 0) {
    plot(res$t, res$yield, type = "l", lwd = 2, col = "darkorange",
         xlab = "Time (yr)",
         ylab = expression(Yield ~ (g ~ m^-3 ~ yr^-1)),
         main = "Total catch")
  } else {
    plot(res$t, res$yield, type = "l", lwd = 2, col = "darkorange",
         ylim = c(0, 1),
         xlab = "Time (yr)",
         ylab = expression(Yield ~ (g ~ m^-3 ~ yr^-1)),
         main = "Total catch  (fishing OFF)")
    text(mean(range(res$t)), 0.5,
         "F_max = 0\n(no fishing)", col = "grey40", cex = 1)
  }

  # (d) Final spectrum on Sheldon-normalised axes (biomass per log mass).
  # From counts: biomass per log m  =  Ntilde * m / d_log_m, and d_log_m = du.
  N_final <- res$Ntilde[, ncol(res$Ntilde)]
  full_y  <- N_final * m / res$grid$du
  full_y[full_y <= 0] <- NA
  pp_y    <- res$Ntilde_pp * m / res$grid$du
  pp_y[pp_y <= 0] <- NA

  plot(m[pix], full_y[pix], log = "xy", type = "l", lwd = 2, col = "firebrick",
       xlim = c(min(m), max(m)),
       ylim = range(c(full_y, pp_y), na.rm = TRUE, finite = TRUE),
       xlab = "Body mass m (g)",
       ylab = expression(biomass ~ per ~ log ~ mass ~ ~ (g ~ m^-3)),
       main = "Final spectrum (Sheldon-normalised)")
  lines(m[seq_len(res$grid$i_Pmin - 1)],
        pp_y[seq_len(res$grid$i_Pmin - 1)],
        col = "darkgreen", lwd = 2, lty = 2)
  abline(v = res$params$m_P_min, col = "grey60", lty = 3)
  legend("topright",
         legend = c("predators (final)", "plankton (fixed)"),
         col = c("firebrick", "darkgreen"), lty = c(1, 2), lwd = 2,
         bty = "n", cex = 0.85)

  par(op)
  if (!is.null(file_out)) {
    dev.off()
    message("Plot written to ", file_out)
  }
  invisible(NULL)
}

# ---- 9. Driver ---------------------------------------------------------------

if (sys.nframe() == 0) {
  args   <- commandArgs(trailingOnly = TRUE)
  xlsx   <- if (length(args) >= 1) args[1] else "parameters.xlsx"
  outpng <- if (length(args) >= 2) args[2] else "pelagic_diagnostics.png"
  res <- run_pelagic(xlsx)
  plot_results(res, outpng)
  message("Done.")
}
