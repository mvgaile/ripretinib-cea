# =============================================================================
# Cost-Effectiveness Analysis: Ripretinib vs. Placebo in Advanced GIST
# =============================================================================
#
# A reproduction of the three-state partitioned-survival model from:
#   Liao et al. (2021), Frontiers in Oncology.
#   Ripretinib for fourth-line advanced gastrointestinal stromal tumor (GIST),
#   parameterized from the INVICTUS trial.
#
# The model derives four Weibull survival curves (OS and PFS for each arm),
# constructs three-state occupancy (progression-free, progressed, dead) via the
# partitioned-survival method, applies costs and utilities, and computes the
# incremental cost-effectiveness ratio (ICER).
#
# Published result: ICER = $244,010 / QALY.
# This reproduction lands within ~3%.
#
# Author: [Your Name]
# =============================================================================


# -----------------------------------------------------------------------------
# 1. MODEL SETTINGS
# -----------------------------------------------------------------------------

n_cycles            <- 60          # model horizon in 28-day cycles
cycle_length_months <- 28 / 30.44  # one 28-day cycle expressed in months (~0.92)
disc_rate_annual    <- 0.03        # annual discount rate for costs and QALYs

cycles <- 0:n_cycles


# -----------------------------------------------------------------------------
# 2. SURVIVAL CURVES
# -----------------------------------------------------------------------------
# Each curve is a Weibull survival function in the Klein & Moeschberger
# parameterization:  S(t) = exp(-lambda * t^gamma),  with t in 28-day cycles.
# Parameters are the fitted values reported in the source paper (Table 1).

weibull_survival <- function(t, lambda, gamma) {
  exp(-lambda * t^gamma)
}

surv_params <- list(
  os_rip   = list(lambda = 0.013971806, gamma = 1.535033646),  # OS, ripretinib
  os_plac  = list(lambda = 0.105568583, gamma = 0.999014696),  # OS, placebo
  pfs_rip  = list(lambda = 0.102752314, gamma = 1.096622663),  # PFS, ripretinib
  pfs_plac = list(lambda = 0.198574770, gamma = 1.945483243)   # PFS, placebo
)

survival <- data.frame(
  cycle    = cycles,
  os_rip   = weibull_survival(cycles, surv_params$os_rip$lambda,   surv_params$os_rip$gamma),
  os_plac  = weibull_survival(cycles, surv_params$os_plac$lambda,  surv_params$os_plac$gamma),
  pfs_rip  = weibull_survival(cycles, surv_params$pfs_rip$lambda,  surv_params$pfs_rip$gamma),
  pfs_plac = weibull_survival(cycles, surv_params$pfs_plac$lambda, surv_params$pfs_plac$gamma)
)


# -----------------------------------------------------------------------------
# 3. VALIDATION: SURVIVAL MEDIANS
# -----------------------------------------------------------------------------
# Sanity check the curves against trial-reported medians before proceeding.
# The median is the cycle at which survival first falls to 0.5.

median_cycle <- function(col) which(survival[[col]] <= 0.5)[1] - 1

cat("Survival medians (cycles):\n")
cat(sprintf("  OS  ripretinib: %2d  (expected ~13-15)\n", median_cycle("os_rip")))
cat(sprintf("  OS  placebo:    %2d  (expected ~6-7)\n",   median_cycle("os_plac")))
cat(sprintf("  PFS ripretinib: %2d  (expected ~6)\n",     median_cycle("pfs_rip")))
cat(sprintf("  PFS placebo:    %2d  (expected ~1-2)\n\n", median_cycle("pfs_plac")))


# -----------------------------------------------------------------------------
# 4. STATE OCCUPANCY (PARTITIONED SURVIVAL)
# -----------------------------------------------------------------------------
# State occupancy is read directly from the two survival curves each cycle:
#   Progression-free = PFS(t)
#   Progressed (PD)  = OS(t) - PFS(t)
#   Dead             = 1 - OS(t)
# Constraint: OS must never fall below PFS, or PD would be negative.

build_occupancy <- function(os, pfs) {
  data.frame(
    cycle = cycles,
    PF    = pfs,
    PD    = os - pfs,
    Dead  = 1 - os
  )
}

occ_rip  <- build_occupancy(survival$os_rip,  survival$pfs_rip)
occ_plac <- build_occupancy(survival$os_plac, survival$pfs_plac)

# Validate: no negative progressed-state occupancy, and states sum to 1.
check_occupancy <- function(occ, label) {
  no_negative <- !any(occ$PD < 0)
  sums_to_one <- all(abs(rowSums(occ[, c("PF", "PD", "Dead")]) - 1) < 1e-9)
  cat(sprintf("%-11s  PD >= 0: %-5s | rows sum to 1: %-5s\n",
              label, no_negative, sums_to_one))
}

cat("Occupancy checks:\n")
check_occupancy(occ_rip,  "Ripretinib")
check_occupancy(occ_plac, "Placebo")
cat("\n")


# -----------------------------------------------------------------------------
# 5. COSTS AND UTILITIES
# -----------------------------------------------------------------------------
# Monthly costs and health-state utilities from the source paper (Table 1).

# Monthly costs (USD)
c_ripretinib <- 32000     # ripretinib drug cost
c_bsc        <- 3382.47   # best supportive care

# Relative dose intensity: ripretinib patients do not take full dose every
# cycle (interruptions, reductions). Applied to the drug cost.
RDI <- 0.90

# Effective crossover fraction: placebo patients who progressed and switched
# to ripretinib. Applied at full dose to the placebo progressed state.
crossover_frac <- 0.746

# Health-state utilities
u_PF   <- 0.767
u_PD   <- 0.647
u_Dead <- 0

# Per-cycle state costs (monthly cost scaled to cycle length) -----------------
# Ripretinib arm: drug (RDI-adjusted) + BSC while progression-free; BSC only
#                 after progression (ripretinib stopped at progression).
c_PF_rip  <- (c_ripretinib * RDI + c_bsc) * cycle_length_months
c_PD_rip  <- (c_bsc)                       * cycle_length_months

# Placebo arm: BSC while progression-free; BSC + crossover ripretinib
#              (full dose, effective fraction) after progression.
c_PF_plac <- (c_bsc)                                       * cycle_length_months
c_PD_plac <- (c_bsc + crossover_frac * c_ripretinib)       * cycle_length_months


# -----------------------------------------------------------------------------
# 6. DISCOUNTING
# -----------------------------------------------------------------------------
# Convert the annual discount rate to a per-cycle factor.

disc_factor <- 1 / (1 + disc_rate_annual)^(cycles * cycle_length_months / 12)


# -----------------------------------------------------------------------------
# 7. ACCUMULATE COSTS AND QALYS
# -----------------------------------------------------------------------------
# Each cycle, cohort fractions in each state accrue that state's cost and
# utility, discounted. Utilities are annual, so QALYs are scaled by cycle
# length in years.

arm_totals <- function(occ, c_PF, c_PD) {
  cost <- sum((occ$PF * c_PF + occ$PD * c_PD) * disc_factor)
  qaly <- sum((occ$PF * u_PF + occ$PD * u_PD) * disc_factor *
                (cycle_length_months / 12))
  list(cost = cost, qaly = qaly)
}

rip  <- arm_totals(occ_rip,  c_PF_rip,  c_PD_rip)
plac <- arm_totals(occ_plac, c_PF_plac, c_PD_plac)


# -----------------------------------------------------------------------------
# 8. INCREMENTAL RESULTS
# -----------------------------------------------------------------------------

inc_cost <- rip$cost - plac$cost
inc_qaly <- rip$qaly - plac$qaly
icer     <- inc_cost / inc_qaly

results <- data.frame(
  Arm   = c("Ripretinib", "Placebo", "Incremental"),
  Cost  = round(c(rip$cost, plac$cost, inc_cost)),
  QALYs = round(c(rip$qaly, plac$qaly, inc_qaly), 3)
)

cat("Results\n")
cat("-------\n")
print(results, row.names = FALSE)
cat(sprintf("\nICER: $%s / QALY   (published: $244,010)\n",
            format(round(icer), big.mark = ",")))


# -----------------------------------------------------------------------------
# 9. FIGURES
# -----------------------------------------------------------------------------

col_rip  <- "#1b7837"
col_plac <- "#d73027"

# Figure 1: four Weibull survival curves ---------------------------------------
png("fig1_survival_curves.png", width = 1600, height = 1100, res = 200)
matplot(survival$cycle, survival[, c("os_rip", "os_plac", "pfs_rip", "pfs_plac")],
        type = "l", lwd = 2.5, lty = c(1, 1, 2, 2),
        col  = c(col_rip, col_plac, col_rip, col_plac),
        xlab = "Cycle (28-day)", ylab = "Survival probability",
        main = "Weibull survival curves: ripretinib vs. placebo",
        xlim = c(0, 40))
abline(h = 0.5, col = "grey70", lty = 3)  # median reference
legend("topright", bty = "n", cex = 0.9, lwd = 2.5, lty = c(1, 1, 2, 2),
       col = c(col_rip, col_plac, col_rip, col_plac),
       legend = c("OS ripretinib", "OS placebo", "PFS ripretinib", "PFS placebo"))
dev.off()

# Figure 2: three-state occupancy, both arms -----------------------------------
occ_cols <- c("#2166ac", "#f4a582", "grey40")

png("fig2_state_occupancy.png", width = 1900, height = 1000, res = 200)
par(mfrow = c(1, 2))

matplot(occ_rip$cycle, occ_rip[, c("PF", "PD", "Dead")],
        type = "l", lwd = 2.5, lty = 1, col = occ_cols,
        xlab = "Cycle (28-day)", ylab = "Fraction of cohort",
        main = "Ripretinib arm", xlim = c(0, 40), ylim = c(0, 1))
legend("right", bty = "n", cex = 0.85, lwd = 2.5, col = occ_cols,
       legend = c("Progression-free", "Progressed", "Dead"))

matplot(occ_plac$cycle, occ_plac[, c("PF", "PD", "Dead")],
        type = "l", lwd = 2.5, lty = 1, col = occ_cols,
        xlab = "Cycle (28-day)", ylab = "Fraction of cohort",
        main = "Placebo arm", xlim = c(0, 40), ylim = c(0, 1))

par(mfrow = c(1, 1))
dev.off()

cat("\nFigures written: fig1_survival_curves.png, fig2_state_occupancy.png\n")

# =============================================================================
# End of analysis.
# =============================================================================
