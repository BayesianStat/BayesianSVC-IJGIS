# ================================================================
#  Section 1: Simulation Setup
#  
#  Main Changes: 
#    R1. Each Monte Carlo replicate uses an INDEPENDENT realisation
#        of the Matern background coefficient surfaces (N_REP_MC
#        draws pre-generated in PART 5b). Boundary geometry is held
#        fixed so that comparisons across scenarios remain paired.
#        Set SURF_RANDOM <- FALSE to reproduce the original
#        fixed-surface design.
#    R2. Transition-width, overdispersion sensitivity
#    R3. Barrier model
#    R4. Prior sensitivity
#
#  Scenarios (17):
#    Core   8 : S_base, T_d05, T_d10, T_d15,
#               H_d05, H_d10, H_d15, H_d25
#    Width  3 : T_d10_t05, T_d10_t20, T_d10_t30
#    OD     6 : S_base_s02, S_base_s16,
#               T_d10_s02, T_d10_s16,
#               H_d10_s02, H_d10_s16
#
#  Output:
#    sim_fixed_master.RData
# ================================================================

Sys.setlocale("LC_ALL", "C")

suppressPackageStartupMessages({
  library(INLA)
  library(Matrix)
  library(MASS)
})

# ================================================================
# PART 0: Global configuration
# ================================================================

N_SIDE    <- 25L
N_LOC     <- N_SIDE^2L
M_REP     <- 3L
N_OBS     <- N_LOC * M_REP
NB_SIZE   <- 8L

BASE_SEED <- 20260301L

# Monte Carlo design
N_REP_MC <- 200L

# Scenario intensity levels
DELTA_SOFT <- c(d05 = 0.5, d10 = 1.0, d15 = 1.5)
DELTA_HARD <- c(d05 = 0.5, d10 = 1.0, d15 = 1.5, d25 = 2.5)

# Soft transition width
TAU_SOFT <- 1.0

# Independent surface realisations
SURF_RANDOM <- TRUE
SURF_SEED0  <- 30000000L

# sensitivity grid
TAU_SOFT_GRID <- c(t05 = 0.5, t10 = 1.0, t20 = 2.0, t30 = 3.0)
DELTA_FOR_TAU <- 1.0   

NB_SIZE_GRID <- c(s02 = 2, s16 = 16)   
OD_PARENT    <- c("S_base", "T_d10", "H_d10")

# ================================================================
# PART 1: Smooth Matérn background parameters
# ================================================================

# beta0(s): intercept
RANGE0_BG <- 8.0
SIGMA0_BG <- 1.0
MEAN0_BG  <- 2.0

# beta1(s): slope for x1
RANGE1_BG <- 12.0
SIGMA1_BG <- 0.6
MEAN1_BG  <- 0.5

# beta2(s): slope for x2, smooth control coefficient
RANGE2_BG <- 6.0
SIGMA2_BG <- 0.5
MEAN2_BG  <- -0.3

# ================================================================
# PART 2: MGWNBR prior and kNN configuration
# ================================================================

# Maximum allowed neighbourhood size
K_MAX <- as.integer(N_LOC * 0.40)

# Precomputed neighbour order
K_PRE <- min(120L, N_LOC - 1L)

# Coefficient-specific priors for k
B0_KSHAPE <- 4.0
K0_CTR    <- 50L
K_MIN_B0  <- 15L

B1_KSHAPE <- 4.0
K1_CTR    <- 60L
K_MIN_B1  <- 20L

B2_KSHAPE <- 5.0
K2_CTR    <- 40L
K_MIN_B2  <- 12L

K0_RATE <- K0_CTR * (B0_KSHAPE + 1)
K1_RATE <- K1_CTR * (B1_KSHAPE + 1)
K2_RATE <- K2_CTR * (B2_KSHAPE + 1)

# PC-type prior on latent marginal SD through tau
V0 <- 1.0
V1 <- 0.5
V2 <- 0.8

ALPHA_PC_B0 <- 0.5
ALPHA_PC_B1 <- 0.5
ALPHA_PC_B2 <- 0.5

LAMBDA_B0 <- -log(ALPHA_PC_B0) / sqrt(V0)
LAMBDA_B1 <- -log(ALPHA_PC_B1) / sqrt(V1)
LAMBDA_B2 <- -log(ALPHA_PC_B2) / sqrt(V2)

TH1_B0 <- 2 * log(LAMBDA_B0)
TH1_B1 <- 2 * log(LAMBDA_B1)
TH1_B2 <- 2 * log(LAMBDA_B2)

# ================================================================
# PART 3: Spatial coordinates
# ================================================================

uv <- expand.grid(
  east  = seq(0, 24, length.out = N_SIDE),
  north = seq(0, 24, length.out = N_SIDE)
)

east   <- uv$east
north  <- uv$north
coords <- cbind(east, north)

cx <- 12.0
cy <- 12.0

idx_rep <- rep(seq_len(N_LOC), each = M_REP)
x0_rep  <- rep(1.0, N_OBS)

Dist0 <- as.matrix(dist(coords))
DMAX  <- max(Dist0)

D <- Dist0 / DMAX

cat(sprintf("[Coordinates] N_LOC=%d | DMAX=%.4f\n\n", N_LOC, DMAX))

# ================================================================
# PART 4: generate Matérn-3/2 Gaussian fields
# ================================================================

gen_matern_gp <- function(coords, range_val, sigma_val, mean_val = 0, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  n   <- nrow(coords)
  D_m <- as.matrix(dist(coords))

  s3  <- sqrt(3) * D_m / range_val
  Sig <- sigma_val^2 * (1 + s3) * exp(-s3)
  
  # Small jitter for numerical stability
  diag(Sig) <- diag(Sig) + 1e-6
  
  mean_val + as.vector(t(chol(Sig)) %*% rnorm(n))
}

# ================================================================
# PART 5: Matérn background fields
# ================================================================

cat("[GP] Generating Matérn background fields...\n")

beta0_smooth <- gen_matern_gp(
  coords     = coords,
  range_val  = RANGE0_BG,
  sigma_val  = SIGMA0_BG,
  mean_val   = MEAN0_BG,
  seed       = 201
)

beta1_smooth <- gen_matern_gp(
  coords     = coords,
  range_val  = RANGE1_BG,
  sigma_val  = SIGMA1_BG,
  mean_val   = MEAN1_BG,
  seed       = 202
)

beta2_smooth <- gen_matern_gp(
  coords     = coords,
  range_val  = RANGE2_BG,
  sigma_val  = SIGMA2_BG,
  mean_val   = MEAN2_BG,
  seed       = 203
)

beta2_true <- beta2_smooth

if (SURF_RANDOM) {
  
  cat("[GP] Generating independent surface draws for MC replicates...\n")
  t_draw <- proc.time()
  
  beta0_draws <- matrix(NA_real_, N_REP_MC, N_LOC)
  beta1_draws <- matrix(NA_real_, N_REP_MC, N_LOC)
  beta2_draws <- matrix(NA_real_, N_REP_MC, N_LOC)
  
  for (kk in seq_len(N_REP_MC)) {
    beta0_draws[kk, ] <- gen_matern_gp(
      coords, RANGE0_BG, SIGMA0_BG, MEAN0_BG,
      seed = SURF_SEED0 + 1000L * kk + 1L
    )
    beta1_draws[kk, ] <- gen_matern_gp(
      coords, RANGE1_BG, SIGMA1_BG, MEAN1_BG,
      seed = SURF_SEED0 + 1000L * kk + 2L
    )
    beta2_draws[kk, ] <- gen_matern_gp(
      coords, RANGE2_BG, SIGMA2_BG, MEAN2_BG,
      seed = SURF_SEED0 + 1000L * kk + 3L
    )
  }
  
  cat(sprintf("[GP] %d independent draws per coefficient | %.1fs\n",
              N_REP_MC, (proc.time() - t_draw)["elapsed"]))
  cat(sprintf("  draw sd ranges: b0 [%.3f, %.3f] | b1 [%.3f, %.3f] | b2 [%.3f, %.3f]\n\n",
              min(apply(beta0_draws, 1, sd)), max(apply(beta0_draws, 1, sd)),
              min(apply(beta1_draws, 1, sd)), max(apply(beta1_draws, 1, sd)),
              min(apply(beta2_draws, 1, sd)), max(apply(beta2_draws, 1, sd))))
  
} else {
  beta0_draws <- matrix(beta0_smooth, N_REP_MC, N_LOC, byrow = TRUE)
  beta1_draws <- matrix(beta1_smooth, N_REP_MC, N_LOC, byrow = TRUE)
  beta2_draws <- matrix(beta2_smooth, N_REP_MC, N_LOC, byrow = TRUE)
  
  cat("[GP] SURF_RANDOM=FALSE: fixed backgrounds replicated over reps.\n\n")
}
# ================================================================
# PART 6: Boundary geometry
# ================================================================

# ------------------------------------------------
# Boundary for beta0:
# vertical-horizontal cross centred at (12,12)
# ------------------------------------------------
z0_hard <- ifelse(
  east <= cx & north <= cy, -1.0,
  ifelse(
    east <= cx & north > cy, +1.0,
    ifelse(east > cx & north <= cy, +1.0, -1.0)
  )
)

# Distance to nearest vertical or horizontal boundary
dist_to_vh <- pmin(abs(east - cx), abs(north - cy))
d0_signed <- z0_hard * dist_to_vh

# ------------------------------------------------
# Boundary for beta1:
# anti-diagonal e + n = 24
# ------------------------------------------------

diag_flag <- (east + north) < 24.0

z1_hard <- ifelse(diag_flag, +1.0, -1.0)

dist_to_diag <- abs(east + north - 24.0) / sqrt(2)

d1_signed <- z1_hard * dist_to_diag

# ------------------------------------------------
# Standardised hard step functions
# ------------------------------------------------

jump0_hard_raw <- z0_hard
jump1_hard_raw <- z1_hard

jump0_hard <- jump0_hard_raw / sd(jump0_hard_raw)
jump1_hard <- jump1_hard_raw / sd(jump1_hard_raw)

# ------------------------------------------------
# Soft transition functions
# ------------------------------------------------

jump_soft_list <- lapply(TAU_SOFT_GRID, function(tau) {
  j0_raw <- tanh(d0_signed / tau)
  j1_raw <- tanh(d1_signed / tau)
  list(
    jump0 = j0_raw / sd(j0_raw),
    jump1 = j1_raw / sd(j1_raw)
  )
})

jump0_soft_raw <- tanh(d0_signed / TAU_SOFT)
jump1_soft_raw <- tanh(d1_signed / TAU_SOFT)

jump0_soft <- jump_soft_list[["t10"]]$jump0
jump1_soft <- jump_soft_list[["t10"]]$jump1

cat("[Boundary functions]\n")
cat(sprintf("  Hard jump0 sd=%.3f | Hard jump1 sd=%.3f\n",
            sd(jump0_hard), sd(jump1_hard)))
cat(sprintf("  Soft jump0 sd=%.3f | Soft jump1 sd=%.3f | tau=%.2f\n",
            sd(jump0_soft), sd(jump1_soft), TAU_SOFT))
for (tn in names(TAU_SOFT_GRID)) {
  tau_val <- TAU_SOFT_GRID[[tn]]
  cat(sprintf("  tau=%.1f | VH  d<1 mean|jump0|=%.3f | Diag d<1 mean|jump1|=%.3f\n",
              tau_val,
              mean(abs(jump_soft_list[[tn]]$jump0[dist_to_vh < 1])),
              mean(abs(jump_soft_list[[tn]]$jump1[dist_to_diag < 1]))))
}
cat("\n")

# ================================================================
# PART 7: Scenario definitions and true coefficient surfaces
# ================================================================

beta_true_list <- list()

# ------------------------------------------------
# Scenario S: Smooth baseline
# ------------------------------------------------

beta_true_list[["S_base"]] <- list(
  beta0 = beta0_smooth,
  beta1 = beta1_smooth,
  beta2 = beta2_true,
  scenario_family = "S",
  scenario_label  = "Smooth Matern",
  delta           = NA_real_,
  delta_name      = "base",
  tau             = NA_real_,
  nb_size         = NB_SIZE,
  jump0           = rep(0, N_LOC),
  jump1           = rep(0, N_LOC)
)

# ------------------------------------------------
# Scenario T: Soft transitions (original tau = 1)
# ------------------------------------------------

for (nm in names(DELTA_SOFT)) {
  delta_val <- DELTA_SOFT[[nm]]
  sid <- paste0("T_", nm)
  
  beta_true_list[[sid]] <- list(
    beta0 = beta0_smooth + delta_val * jump0_soft,
    beta1 = beta1_smooth + delta_val * jump1_soft,
    beta2 = beta2_true,
    scenario_family = "T",
    scenario_label  = "Soft transition",
    delta           = delta_val,
    delta_name      = nm,
    tau             = TAU_SOFT,
    nb_size         = NB_SIZE,
    jump0           = jump0_soft,
    jump1           = jump1_soft
  )
}

# ------------------------------------------------
# Scenario H: Hard discontinuities
# ------------------------------------------------

for (nm in names(DELTA_HARD)) {
  delta_val <- DELTA_HARD[[nm]]
  sid <- paste0("H_", nm)
  
  beta_true_list[[sid]] <- list(
    beta0 = beta0_smooth + delta_val * jump0_hard,
    beta1 = beta1_smooth + delta_val * jump1_hard,
    beta2 = beta2_true,
    scenario_family = "H",
    scenario_label  = "Hard discontinuity",
    delta           = delta_val,
    delta_name      = nm,
    tau             = NA_real_,
    nb_size         = NB_SIZE,
    jump0           = jump0_hard,
    jump1           = jump1_hard
  )
}

# ------------------------------------------------
# Scenario TW: transition-width sensitivity
# ------------------------------------------------

for (tn in setdiff(names(TAU_SOFT_GRID), "t10")) {
  tau_val <- TAU_SOFT_GRID[[tn]]
  j0 <- jump_soft_list[[tn]]$jump0
  j1 <- jump_soft_list[[tn]]$jump1
  sid <- paste0("T_d10_", tn)
  
  beta_true_list[[sid]] <- list(
    beta0 = beta0_smooth + DELTA_FOR_TAU * j0,
    beta1 = beta1_smooth + DELTA_FOR_TAU * j1,
    beta2 = beta2_true,
    scenario_family = "T",
    scenario_label  = sprintf("Soft transition, tau=%.1f", tau_val),
    delta           = DELTA_FOR_TAU,
    delta_name      = "d10",
    tau             = tau_val,
    nb_size         = NB_SIZE,
    jump0           = j0,
    jump1           = j1
  )
}

# ------------------------------------------------
# Scenario OD: overdispersion sensitivity
# ------------------------------------------------

for (parent in OD_PARENT) {
  for (sn in names(NB_SIZE_GRID)) {
    sz  <- NB_SIZE_GRID[[sn]]
    sid <- paste0(parent, "_", sn)
    p   <- beta_true_list[[parent]]
    
    beta_true_list[[sid]] <- p
    beta_true_list[[sid]]$scenario_label <-
      sprintf("%s, size=%g", p$scenario_label, sz)
    beta_true_list[[sid]]$nb_size <- sz
  }
}

# ------------------------------------------------
# Scenario table 
# ------------------------------------------------
scenario_table <- do.call(rbind, lapply(names(beta_true_list), function(sid) {
  bt <- beta_true_list[[sid]]
  data.frame(
    scenario_id     = sid,
    scenario_family = bt$scenario_family,
    scenario_label  = bt$scenario_label,
    delta           = bt$delta,
    delta_name      = bt$delta_name,
    tau             = bt$tau,
    nb_size         = bt$nb_size,
    SNR_b0          = NA_real_,
    SNR_b1          = NA_real_,
    stringsAsFactors = FALSE
  )
}))
rownames(scenario_table) <- NULL

for (ii in seq_len(nrow(scenario_table))) {
  sid       <- scenario_table$scenario_id[ii]
  bt        <- beta_true_list[[sid]]
  delta_val <- bt$delta
  
  if (!is.na(delta_val)) {
    scenario_table$SNR_b0[ii] <- delta_val * sd(bt$jump0) / sd(beta0_smooth)
    scenario_table$SNR_b1[ii] <- delta_val * sd(bt$jump1) / sd(beta1_smooth)
  }
}

cat("[Scenario table]\n")
print(scenario_table)
cat("\n")

cat("[True coefficient diagnostics]\n")
for (sid in scenario_table$scenario_id) {
  bt <- beta_true_list[[sid]]
  cat(sprintf("  %-11s | family=%s | delta=%s | tau=%s | size=%s | sd(b0)=%.3f | sd(b1)=%.3f\n",
              sid,
              bt$scenario_family,
              ifelse(is.na(bt$delta), "NA", sprintf("%.1f", bt$delta)),
              ifelse(is.na(bt$tau),   "NA", sprintf("%.1f", bt$tau)),
              bt$nb_size,
              
              sd(bt$beta0),
              sd(bt$beta1)))
}
cat("\n")

# ================================================================
# PART 8: Boundary masks and distance bins
# ================================================================

# Near-boundary masks used for simple near/far diagnostics
near_vhbnd <- abs(east - cx) < 2 | abs(north - cy) < 2
near_diag  <- abs(east + north - 24.0) < 3

# Distance bins for boundary-distance RMSE decomposition
BND_BREAKS <- c(0, 1, 2, 4, 8, Inf)
BND_LABELS <- c("[0,1)", "[1,2)", "[2,4)", "[4,8)", "[8,Inf)")

bnd_bin_vh <- cut(
  dist_to_vh,
  breaks = BND_BREAKS,
  labels = BND_LABELS,
  right = FALSE,
  include.lowest = TRUE
)

bnd_bin_diag <- cut(
  dist_to_diag,
  breaks = BND_BREAKS,
  labels = BND_LABELS,
  right = FALSE,
  include.lowest = TRUE
)

# ================================================================
# PART 9: kNN precomputation for MGWNBR
# ================================================================

t_pre <- proc.time()

knn_idx_mat <- matrix(0L,  N_LOC, K_PRE)
D_knn_mat   <- matrix(0.0, N_LOC, K_PRE)

for (i in seq_len(N_LOC)) {
  ord_i <- order(D[i, ])[2:(K_PRE + 1)]
  knn_idx_mat[i, ] <- ord_i
  D_knn_mat[i, ]   <- D[i, ord_i]
}

sorted_D_mat <- apply(D, 1, function(row) sort(row[row > 1e-10]))

med_bw_at_k_vec <- sapply(seq_len(K_PRE), function(ki) {
  median(sorted_D_mat[ki, ]) * DMAX
})

# ================================================================
# PART 10: SPDE mesh and objects for SVC-NBR
# ================================================================

cat("[SPDE] Building mesh...\n")

mesh_sim <- inla.mesh.2d(
  loc      = coords,
  max.edge = c(2.0, 6.0),
  offset   = c(1.5, 4.0),
  cutoff   = 1.0
)

cat(sprintf("[SPDE] mesh nodes = %d\n", mesh_sim$n))

# PC priors
spde_sim_b0 <- inla.spde2.pcmatern(
  mesh_sim,
  alpha       = 2,
  prior.range = c(4.0, 0.05),
  prior.sigma = c(2.0, 0.05)
)

spde_sim_b1 <- inla.spde2.pcmatern(
  mesh_sim,
  alpha       = 2,
  prior.range = c(4.0, 0.05),
  prior.sigma = c(1.5, 0.05)
)

spde_sim_b2 <- inla.spde2.pcmatern(
  mesh_sim,
  alpha       = 2,
  prior.range = c(3.0, 0.05),
  prior.sigma = c(1.5, 0.05)
)

A_sim     <- inla.spde.make.A(mesh_sim, loc = coords)
A_sim_rep <- A_sim[idx_rep, ]

idx0_svc <- inla.spde.make.index("s0", n.spde = spde_sim_b0$n.spde)
idx1_svc <- inla.spde.make.index("s1", n.spde = spde_sim_b1$n.spde)
idx2_svc <- inla.spde.make.index("s2", n.spde = spde_sim_b2$n.spde)

cat("[SPDE] Objects created.\n\n")

# ================================================================
# PART 10b: Barrier-model objects 
# ================================================================

tv_sim   <- mesh_sim$graph$tv
cent_sim <- (mesh_sim$loc[tv_sim[, 1], ] +
               mesh_sim$loc[tv_sim[, 2], ] +
               mesh_sim$loc[tv_sim[, 3], ]) / 3

# beta0: vertical-horizontal cross barrier
d_vh_cent <- pmin(abs(cent_sim[, 1] - cx), abs(cent_sim[, 2] - cy))
barrier_tri_b0 <- which(d_vh_cent < 1.0)

# beta1: anti-diagonal barrier
d_diag_cent <- abs(cent_sim[, 1] + cent_sim[, 2] - 24.0) / sqrt(2)
barrier_tri_b1 <- which(d_diag_cent < 1.0)

# Priors mirror the corresponding SVC-NBR SPDE priors.
barrier_b0 <- inla.barrier.pcmatern(
  mesh_sim,
  barrier_tri_b0,
  prior.range     = c(4.0, 0.05),
  prior.sigma     = c(2.0, 0.05),
  range.fraction  = 0.1
)

barrier_b1 <- inla.barrier.pcmatern(
  mesh_sim,
  barrier_tri_b1,
  prior.range     = c(4.0, 0.05),
  prior.sigma     = c(1.5, 0.05),
  range.fraction  = 0.1
)

cat("[Barrier] Objects created.\n\n")

# ================================================================
# PART 11: Helper and Save setup
# ================================================================
summarise_counts <- function(y) {
  c(
    mean      = mean(y),
    var       = var(y),
    var_mean  = var(y) / mean(y),
    p_zero    = mean(y == 0),
    q50       = as.numeric(quantile(y, 0.50)),
    q90       = as.numeric(quantile(y, 0.90)),
    q95       = as.numeric(quantile(y, 0.95)),
    q99       = as.numeric(quantile(y, 0.99)),
    max       = max(y)
  )
}

save(
  # Global simulation settings
  N_SIDE, N_LOC, M_REP, N_OBS, NB_SIZE,
  BASE_SEED, N_REP_MC,
  DELTA_SOFT, DELTA_HARD, TAU_SOFT,
  
  # R1: independent surface realisations
  SURF_RANDOM, SURF_SEED0,
  beta0_draws, beta1_draws, beta2_draws,
  
  # R2: transition-width sensitivity
  TAU_SOFT_GRID, DELTA_FOR_TAU,
  jump_soft_list,
  
  # R3: overdispersion sensitivity
  NB_SIZE_GRID, OD_PARENT,
  
  # Background parameters
  RANGE0_BG, SIGMA0_BG, MEAN0_BG,
  RANGE1_BG, SIGMA1_BG, MEAN1_BG,
  RANGE2_BG, SIGMA2_BG, MEAN2_BG,
  
  # MGWNBR priors and k configuration
  K_MAX, K_PRE,
  K0_CTR, K_MIN_B0, B0_KSHAPE, K0_RATE, LAMBDA_B0, TH1_B0,
  K1_CTR, K_MIN_B1, B1_KSHAPE, K1_RATE, LAMBDA_B1, TH1_B1,
  K2_CTR, K_MIN_B2, B2_KSHAPE, K2_RATE, LAMBDA_B2, TH1_B2,
  V0, V1, V2,
  ALPHA_PC_B0, ALPHA_PC_B1, ALPHA_PC_B2,
  
  # Coordinates and distances
  east, north, coords, cx, cy,
  Dist0, DMAX, D,
  idx_rep, x0_rep,
  
  # Fixed smooth background fields (figures / fallback design)
  beta0_smooth, beta1_smooth, beta2_smooth, beta2_true,
  
  # Boundary objects
  diag_flag,
  z0_hard, z1_hard,
  dist_to_vh, dist_to_diag,
  d0_signed, d1_signed,
  jump0_hard_raw, jump1_hard_raw,
  jump0_hard, jump1_hard,
  jump0_soft_raw, jump1_soft_raw,
  jump0_soft, jump1_soft,
  near_vhbnd, near_diag,
  BND_BREAKS, BND_LABELS,
  bnd_bin_vh, bnd_bin_diag,
  
  # Scenarios and true coefficients
  scenario_table, beta_true_list,
  
  # kNN precomputation
  knn_idx_mat, D_knn_mat, sorted_D_mat, med_bw_at_k_vec,
  
  # SPDE objects
  mesh_sim,
  spde_sim_b0, spde_sim_b1, spde_sim_b2,
  A_sim, A_sim_rep,
  idx0_svc, idx1_svc, idx2_svc,
  
  # R4: barrier objects
  barrier_tri_b0, barrier_tri_b1,
  barrier_b0, barrier_b1,
  
  # Helper
  summarise_counts,
  
  file = "sim_fixed_master_v2.RData"
)


# ================================================================
#  Section 2: run the simulations via HPC
#
#  Arguments:
#    kk          : Monte Carlo replicate index, e.g. 1,...,200
#    scenario_id : one of scenario_table$scenario_id (17 scenarios)
#    force_rerun : 0 = skip if output exists;
#                  1 = force rerun
#
#  Required input:
#    sim_fixed_master_v2.RData
#
#  Output:
#    results_master_v2/<scenario_id>/<kk>.RData
# ================================================================

Sys.setlocale("LC_ALL", "C")

if (dir.exists("~/rlibs")) {
  .libPaths("~/rlibs")
}

args <- commandArgs(trailingOnly = TRUE)

kk          <- as.integer(args[1])
scenario_id <- as.character(args[2])
force_rerun <- as.integer(args[3])


suppressPackageStartupMessages({
  library(INLA)
  library(Matrix)
  library(MASS)
})

# INLA options
inla.setOption(num.threads = "4:1")
try(inla.setOption(smtp = "taucs"), silent = TRUE)

# ================================================================
# PART 1: Load master setup
# ================================================================

setup_file <- "sim_fixed_master_v2.RData"
load(setup_file)

valid_scenarios <- scenario_table$scenario_id

if (!scenario_id %in% valid_scenarios) {
  stop(sprintf(
    "Invalid scenario_id: %s. Valid values are: %s",
    scenario_id,
    paste(valid_scenarios, collapse = ", ")
  ))
}

scenario_info <- scenario_table[scenario_table$scenario_id == scenario_id, ]
beta_true_obj <- beta_true_list[[scenario_id]]

nb_size_use <- if (!is.null(scenario_info$nb_size) &&
                   !is.na(scenario_info$nb_size)) {
  as.numeric(scenario_info$nb_size)
} else {
  NB_SIZE
}

tau_use <- scenario_info$tau

# ================================================================
# PART 2: Output path and skip rule
# ================================================================

out_root <- "results_master_v2"
out_dir  <- file.path(out_root, scenario_id)

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

out_file <- file.path(out_dir, sprintf("%d.RData", kk))

# ================================================================
# PART 3: Helper functions
# ================================================================

mk_constr <- function(sp) {
  list(A = matrix(1, 1, sp$n.spde), e = 0)
}

mk_constr_n <- function(nn) {
  list(A = matrix(1, 1, nn), e = 0)
}

safe_extract <- function(x, nm, default = NA_real_) {
  if (is.null(x)) return(default)
  if (!nm %in% names(x)) return(default)
  x[[nm]]
}

safe_fixed_mean <- function(fe, nm) {
  if (is.null(fe) || !nm %in% rownames(fe)) return(0)
  fe[nm, "mean"]
}

calc_metrics <- function(est, true, lo, hi) {
  err <- est - true
  
  bias   <- mean(err, na.rm = TRUE)
  sd_err <- sd(err, na.rm = TRUE)
  rmse   <- sqrt(mean(err^2, na.rm = TRUE))
  mae    <- mean(abs(err), na.rm = TRUE)
  
  r2 <- if (var(true, na.rm = TRUE) < 1e-10) {
    NA_real_
  } else {
    1 - sum((est - true)^2, na.rm = TRUE) /
      sum((true - mean(true, na.rm = TRUE))^2, na.rm = TRUE)
  }
  
  cov95 <- mean(true >= lo & true <= hi, na.rm = TRUE)
  ci_w  <- mean(hi - lo, na.rm = TRUE)
  
  calib <- if (!is.finite(rmse) || rmse <= 1e-12) {
    NA_real_
  } else {
    mean((hi - lo) / (2 * 1.96), na.rm = TRUE) / rmse
  }
  
  list(
    bias        = bias,
    sd_err      = sd_err,
    rmse        = rmse,
    mae         = mae,
    r2          = r2,
    cov95       = cov95,
    ci_width    = ci_w,
    calib_ratio = calib
  )
}

bnd_rmse <- function(err_vec, mask) {
  near_rmse <- sqrt(mean(err_vec[mask]^2, na.rm = TRUE))
  far_rmse  <- sqrt(mean(err_vec[!mask]^2, na.rm = TRUE))
  
  list(
    near  = near_rmse,
    far   = far_rmse,
    ratio = near_rmse / max(far_rmse, 1e-8)
  )
}

bnd_profile <- function(err_vec,
                        dist_vec,
                        breaks = BND_BREAKS,
                        labels = BND_LABELS) {
  cuts <- cut(
    dist_vec,
    breaks = breaks,
    labels = labels,
    right = FALSE,
    include.lowest = TRUE
  )
  
  out <- tapply(err_vec^2, cuts, function(x) {
    sqrt(mean(x, na.rm = TRUE))
  })
  
  out_full <- setNames(rep(NA_real_, length(labels)), labels)
  out_full[names(out)] <- as.numeric(out)
  
  out_full
}

extract_spde_hp <- function(hp, fname) {
  if (is.null(hp) || nrow(hp) == 0L) {
    return(list(
      range_mean = NA_real_,
      range_q025 = NA_real_,
      range_q975 = NA_real_,
      sigma_mean = NA_real_,
      sigma_q025 = NA_real_,
      sigma_q975 = NA_real_
    ))
  }
  
  rn <- rownames(hp)
  
  r_row <- grep(sprintf("Range.*%s", fname), rn, ignore.case = TRUE)
  s_row <- grep(sprintf("Stdev.*%s", fname), rn, ignore.case = TRUE)
  
  out <- list(
    range_mean = NA_real_,
    range_q025 = NA_real_,
    range_q975 = NA_real_,
    sigma_mean = NA_real_,
    sigma_q025 = NA_real_,
    sigma_q975 = NA_real_
  )
  
  if (length(r_row)) {
    rr <- r_row[1]
    out$range_mean <- hp[rr, "mean"]
    out$range_q025 <- hp[rr, "0.025quant"]
    out$range_q975 <- hp[rr, "0.975quant"]
  }
  
  if (length(s_row)) {
    ss <- s_row[1]
    out$sigma_mean <- hp[ss, "mean"]
    out$sigma_q025 <- hp[ss, "0.025quant"]
    out$sigma_q975 <- hp[ss, "0.975quant"]
  }
  
  out
}
get_theta2 <- function(hp, tag) {
  if (is.null(hp) || nrow(hp) == 0L) {
    return(list(
      k_mean  = NA_real_,
      k_q025  = NA_real_,
      k_q975  = NA_real_,
      bw_mean = NA_real_
    ))
  }
  
  row <- grep(sprintf("Theta2.*%s", tag), rownames(hp), ignore.case = TRUE)
  
  if (!length(row)) {
    return(list(
      k_mean  = NA_real_,
      k_q025  = NA_real_,
      k_q975  = NA_real_,
      bw_mean = NA_real_
    ))
  }
  
  rr <- row[1]
  
  k_mean <- exp(hp[rr, "mean"])
  k_q025 <- exp(hp[rr, "0.025quant"])
  k_q975 <- exp(hp[rr, "0.975quant"])
  
  ki <- max(1L, min(round(k_mean), length(med_bw_at_k_vec)))
  
  list(
    k_mean  = k_mean,
    k_q025  = k_q025,
    k_q975  = k_q975,
    bw_mean = med_bw_at_k_vec[ki]
  )
}

get_lcpo <- function(fit) {
  if (is.null(fit$cpo) || is.null(fit$cpo$cpo)) {
    return(NA_real_)
  }
  
  cpo_v <- fit$cpo$cpo
  
  valid <- cpo_v > 0 &
    is.finite(cpo_v) &
    !is.na(cpo_v)
  
  if (!sum(valid)) {
    NA_real_
  } else {
    -mean(log(cpo_v[valid]))
  }
}

get_nb_size <- function(hp) {
  if (is.null(hp) || nrow(hp) == 0L) {
    return(NA_real_)
  }
  
  nb_row <- grep("size|nbinom|overdispersion",
                 rownames(hp),
                 ignore.case = TRUE)
  
  if (!length(nb_row)) {
    NA_real_
  } else {
    hp[nb_row[1], "mean"]
  }
}

get_ic <- function(fit) {
  list(
    dic  = if (!is.null(fit$dic) && !is.null(fit$dic$dic)) {
      fit$dic$dic
    } else {
      NA_real_
    },
    waic = if (!is.null(fit$waic) && !is.null(fit$waic$waic)) {
      fit$waic$waic
    } else {
      NA_real_
    },
    lcpo = get_lcpo(fit),
    mlik = if (!is.null(fit$mlik)) {
      as.numeric(fit$mlik[1, 1])
    } else {
      NA_real_
    }
  )
}

# ================================================================
# PART 4: MGWNBR precision model
# ================================================================

inla.rgeneric.mgwnbr.master <- function(
    cmd   = c("graph", "Q", "mu", "initial",
              "log.norm.const", "log.prior", "quit"),
    theta = NULL) {
  
  envir <- parent.env(environment())
  
  itp <- function() {
    tau <- exp(max(min(theta[1L], 12.0), -4.0))
    
    k_raw <- exp(
      max(
        min(theta[2L], log(K_MAX)),
        log(K_MIN)
      )
    )
    
    list(tau = tau, k = k_raw)
  }
  
  graph <- function() {
    K_G <- min(K_PRE_G, 60L)
    
    i_idx <- rep(seq_len(n_g), each = K_G)
    j_idx <- as.vector(t(KNN_IDX_G[, seq_len(K_G)]))
    
    all_i <- c(i_idx, j_idx, seq_len(n_g))
    all_j <- c(j_idx, i_idx, seq_len(n_g))
    
    G <- Matrix::sparseMatrix(
      i = all_i,
      j = all_j,
      x = 1.0,
      dims = c(n_g, n_g),
      use.last.ij = TRUE
    )
    
    as(as(G, "generalMatrix"), "dgCMatrix")
  }
  
  Q <- function() {
    p <- itp()
    
    k_lo <- min(max(1L, floor(p$k)), K_PRE_G)
    k_hi <- min(max(1L, ceiling(p$k)), K_PRE_G)
    al   <- p$k - k_lo
    
    bw_lo <- KNN_D_G[k_lo, ]
    bw_hi <- KNN_D_G[k_hi, ]
    
    b_vec <- (1.0 - al) * bw_lo + al * bw_hi
    b_vec <- pmax(b_vec, 1e-4)
    
    K_USE <- min(K_PRE_G, max(ceiling(p$k) + 8L, 25L))
    
    i_idx  <- rep(seq_len(n_g), each = K_USE)
    j_idx  <- as.vector(t(KNN_IDX_G[, seq_len(K_USE)]))
    d_vals <- as.vector(t(KNN_D_G[seq_len(K_USE), ]))
    b_src  <- rep(b_vec, each = K_USE)
    
    w_vals <- exp(-d_vals^2 / (2.0 * b_src^2))
    w_vals[!is.finite(w_vals)] <- 0.0
    w_vals[w_vals < 1e-7]      <- 0.0
    
    W_sp <- Matrix::sparseMatrix(
      i = i_idx,
      j = j_idx,
      x = w_vals,
      dims = c(n_g, n_g),
      use.last.ij = FALSE
    )
    
    W_sym <- (W_sp + Matrix::t(W_sp)) / 2.0
    
    rs <- Matrix::rowSums(W_sym)
    
    nug <- p$tau * max(rs, 1.0) * 1e-2 + 1e-6
    
    Q_out <- p$tau * (Matrix::Diagonal(x = rs) - W_sym) +
      nug * Matrix::Diagonal(n_g)
    
    as(as(Q_out, "CsparseMatrix"), "dgCMatrix")
  }
  
  mu <- function() {
    rep(0.0, n_g)
  }
  
  log.norm.const <- function() {
    numeric(0)
  }
  
  log.prior <- function() {
    tau <- exp(theta[1L])
    
    if (!is.finite(tau) || tau <= 0) {
      return(-1e10)
    }
    
    sigma <- 1.0 / sqrt(tau)
    
    # PC-type prior on sigma via tau.
    lp_tau <- log(LAMBDA_G / 2) -
      theta[1L] / 2 -
      LAMBDA_G * sigma
    
    # Prior on k through theta2 = log(k).
    lp_k <- -(K_SHAPE_G + 1) * theta[2L] -
      K_RATE_G * exp(-theta[2L])
    
    lp <- lp_tau + lp_k
    
    if (!is.finite(lp)) {
      return(-1e10)
    }
    
    lp
  }
  
  initial <- function() {
    c(TH1_INIT_G, log(K_CTR_G))
  }
  
  quit <- function() {
    invisible()
  }
  
  if (!length(theta) || is.null(theta)) {
    theta <- initial()
  }
  
  do.call(match.arg(cmd), args = list())
}

mk_model_mg <- function(th1, k_ctr, k_min, k_shape, k_rate, lam) {
  inla.rgeneric.define(
    inla.rgeneric.mgwnbr.master,
    n_g        = N_LOC,
    KNN_IDX_G  = knn_idx_mat,
    KNN_D_G    = t(D_knn_mat),
    K_PRE_G    = K_PRE,
    TH1_INIT_G = th1,
    K_CTR_G    = k_ctr,
    K_MIN      = k_min,
    K_MAX      = K_MAX,
    K_SHAPE_G  = k_shape,
    K_RATE_G   = k_rate,
    LAMBDA_G   = lam
  )
}

# ================================================================
# PART 5: MGWNBR fitting
# ================================================================

fit_mgwnbr_robust <- function(f, data_df, nb_prior, verbose = FALSE) {
  
  strategies <- list(
    list(
      tag = "Gaussian+EB",
      ci  = list(
        strategy     = "gaussian",
        int.strategy = "eb",
        diagonal     = 1.0,
        h            = 0.01,
        tolerance    = 1e-3
      ),
      full = FALSE
    ),
    list(
      tag = "SimpLaplace+EB",
      ci  = list(
        strategy     = "simplified.laplace",
        int.strategy = "eb",
        diagonal     = 1e-2,
        h            = 8e-3,
        tolerance    = 1e-4
      ),
      full = TRUE
    ),
    list(
      tag = "SimpLaplace+EB_safe",
      ci  = list(
        strategy     = "simplified.laplace",
        int.strategy = "eb",
        diagonal     = 0.1,
        h            = 0.02,
        tolerance    = 1e-3
      ),
      full = TRUE
    )
  )
  
  theta_mode <- NULL
  m_final    <- NULL
  fit_log    <- list()
  
  for (s in strategies) {
    cat(sprintf("  -> MGWNBR strategy: %s\n", s$tag))
    
    ctrl_mode <- if (!is.null(theta_mode)) {
      list(theta = theta_mode, restart = TRUE)
    } else {
      list(result = NULL)
    }
    
    m_try <- tryCatch(
      inla(
        f,
        family = "nbinomial",
        data = data_df,
        safe = TRUE,
        control.family = nb_prior,
        control.predictor = list(compute = s$full),
        control.compute = if (s$full) {
          list(dic = TRUE, waic = TRUE, cpo = TRUE, mlik = TRUE)
        } else {
          list(dic = FALSE, waic = FALSE, cpo = FALSE, mlik = FALSE)
        },
        control.mode = ctrl_mode,
        control.inla = s$ci,
        verbose = verbose
      ),
      error = function(e) {
        msg <- conditionMessage(e)
        cat(sprintf("     FAIL: %s\n", substr(msg, 1, 120)))
        fit_log[[s$tag]] <<- list(status = "FAIL", message = msg)
        NULL
      }
    )
    
    if (!is.null(m_try)) {
      theta_mode <- m_try$mode$theta
      
      cat(sprintf(
        "     OK | theta=%s\n",
        paste(round(theta_mode, 3), collapse = ", ")
      ))
      
      fit_log[[s$tag]] <- list(
        status = "OK",
        theta  = theta_mode
      )
      
      if (s$full) {
        m_final <- m_try
        break
      }
    }
  }
  
  list(fit = m_final, log = fit_log)
}

# ================================================================
# PART 6: Data generation
# ================================================================
if (isTRUE(SURF_RANDOM)) {
  beta0_bg <- beta0_draws[kk, ]
  beta1_bg <- beta1_draws[kk, ]
  beta2_bg <- beta2_draws[kk, ]
} else {
  beta0_bg <- beta0_smooth
  beta1_bg <- beta1_smooth
  beta2_bg <- beta2_smooth
}

fam <- beta_true_obj$scenario_family

if (fam == "T") {
  tn <- names(TAU_SOFT_GRID)[abs(TAU_SOFT_GRID - tau_use) < 1e-8]
  if (length(tn) == 0L) {
    stop(sprintf("No jump_soft_list entry for tau = %s", tau_use))
  }
  j0 <- jump_soft_list[[tn[1]]]$jump0
  j1 <- jump_soft_list[[tn[1]]]$jump1
} else if (fam == "H") {
  j0 <- jump0_hard
  j1 <- jump1_hard
} else {
  j0 <- rep(0, N_LOC)
  j1 <- rep(0, N_LOC)
}

delta_use <- ifelse(is.na(beta_true_obj$delta), 0, beta_true_obj$delta)

beta0_true <- beta0_bg + delta_use * j0
beta1_true <- beta1_bg + delta_use * j1
beta2_true <- beta2_bg

surface_diag <- c(
  sd_b0_bg = sd(beta0_bg),
  sd_b1_bg = sd(beta1_bg),
  sd_b2_bg = sd(beta2_bg),
  snr_b0   = if (delta_use > 0) delta_use * sd(j0) / sd(beta0_bg) else NA_real_,
  snr_b1   = if (delta_use > 0) delta_use * sd(j1) / sd(beta1_bg) else NA_real_
)


# ---- Observation-level data generation -------------------------
seed_this <- BASE_SEED + kk

# Scenario-specific offset in seed (kept from the original design)
scenario_offset <- match(scenario_id, valid_scenarios) * 100000L
seed_data <- seed_this + scenario_offset

set.seed(seed_data)

cat("[Data generation]\n")
cat(sprintf("  seed_data = %d\n", seed_data))

x1_rep <- rnorm(N_OBS, 0, 1)
x2_rep <- rnorm(N_OBS, 0, 1)

b0_rep <- rep(beta0_true, each = M_REP)
b1_rep <- rep(beta1_true, each = M_REP)
b2_rep <- rep(beta2_true, each = M_REP)

eta_true <- b0_rep +
  b1_rep * x1_rep +
  b2_rep * x2_rep

# Avoid numerical overflow in extreme stress tests.
eta_true_clip <- pmin(pmax(eta_true, -20), 20)

mu_true <- exp(eta_true_clip)

y_rep <- rnbinom(
  n    = N_OBS,
  size = nb_size_use,
  mu   = mu_true
)

count_diag <- summarise_counts(y_rep)

# ================================================================
# PART 7: Result object initialisation
# ================================================================

RSLT <- list(
  kk           = kk,
  seed_data    = seed_data,
  scenario_id  = scenario_id,
  scenario     = as.list(scenario_info),
  nb_size_use  = nb_size_use,
  tau_use      = tau_use,
  surface_diag = surface_diag,
  count_diag   = count_diag,
  
  mgwnbr = NULL,
  svc    = NULL,
  bar    = NULL,
  
  mgwnbr_error = NULL,
  svc_error    = NULL,
  bar_error    = NULL,
  
  fit_status = list(
    mgwnbr_ok = FALSE,
    svc_ok    = FALSE,
    bar_ok    = FALSE,
    both_ok   = FALSE,
    all_ok    = FALSE
  ),
  
  comparison = NULL
)

# ================================================================
# PART 8: MODEL 1 -- MGWNBR
# ================================================================

t0_mg <- proc.time()

m_mg <- NULL
mg_fit_log <- NULL

tryCatch({
  
  model.b0 <- mk_model_mg(
    TH1_B0,
    K0_CTR,
    K_MIN_B0,
    B0_KSHAPE,
    K0_RATE,
    LAMBDA_B0
  )
  
  model.b1 <- mk_model_mg(
    TH1_B1,
    K1_CTR,
    K_MIN_B1,
    B1_KSHAPE,
    K1_RATE,
    LAMBDA_B1
  )
  
  model.b2 <- mk_model_mg(
    TH1_B2,
    K2_CTR,
    K_MIN_B2,
    B2_KSHAPE,
    K2_RATE,
    LAMBDA_B2
  )
  
  data_mg <- data.frame(
    y    = y_rep,
    x0   = x0_rep,
    x1   = x1_rep,
    x2   = x2_rep,
    
    idx0 = idx_rep,
    idx1 = idx_rep,
    idx2 = idx_rep,
    
    mu0  = x0_rep,
    mu1  = x1_rep,
    mu2  = x2_rep
  )
  
  f_mg <- y ~ -1 + mu0 + mu1 + mu2 +
    f(
      idx0,
      x0,
      model = model.b0,
      n = N_LOC,
      extraconstr = mk_constr_n(N_LOC)
    ) +
    f(
      idx1,
      x1,
      model = model.b1,
      n = N_LOC,
      extraconstr = mk_constr_n(N_LOC)
    ) +
    f(
      idx2,
      x2,
      model = model.b2,
      n = N_LOC,
      extraconstr = mk_constr_n(N_LOC)
    )
  
  nb_prior_mg <- list(
    hyper = list(
      theta = list(
        prior   = "normal",
        param   = c(log(nb_size_use), 0.15),
        initial = log(nb_size_use)
      )
    )
  )
  
  mg_fit_obj <- fit_mgwnbr_robust(
    f        = f_mg,
    data_df  = data_mg,
    nb_prior = nb_prior_mg,
    verbose  = TRUE
  )
  
  m_mg       <- mg_fit_obj$fit
  mg_fit_log <- mg_fit_obj$log
  
}, error = function(e) {
  RSLT$mgwnbr_error <<- conditionMessage(e)
  cat(sprintf("[MGWNBR] Outer FAIL: %s\n",
              substr(conditionMessage(e), 1, 160)))
})

t_mg <- as.numeric((proc.time() - t0_mg)["elapsed"])

if (!is.null(m_mg)) {
  
  hp_mg <- m_mg$summary.hyperpar
  fe_mg <- m_mg$summary.fixed
  
  mu0_mg <- safe_fixed_mean(fe_mg, "mu0")
  mu1_mg <- safe_fixed_mean(fe_mg, "mu1")
  mu2_mg <- safe_fixed_mean(fe_mg, "mu2")
  
  rnd0_mg <- m_mg$summary.random$idx0
  rnd1_mg <- m_mg$summary.random$idx1
  rnd2_mg <- m_mg$summary.random$idx2
  
  b0_mg <- mu0_mg + rnd0_mg$mean
  b1_mg <- mu1_mg + rnd1_mg$mean
  b2_mg <- mu2_mg + rnd2_mg$mean
  
  b0_mg_lo <- mu0_mg + rnd0_mg$`0.025quant`
  b0_mg_hi <- mu0_mg + rnd0_mg$`0.975quant`
  
  b1_mg_lo <- mu1_mg + rnd1_mg$`0.025quant`
  b1_mg_hi <- mu1_mg + rnd1_mg$`0.975quant`
  
  b2_mg_lo <- mu2_mg + rnd2_mg$`0.025quant`
  b2_mg_hi <- mu2_mg + rnd2_mg$`0.975quant`
  
  err0_mg <- b0_mg - beta0_true
  err1_mg <- b1_mg - beta1_true
  err2_mg <- b2_mg - beta2_true
  
  RSLT$mgwnbr <- list(
    metrics = list(
      b0 = calc_metrics(b0_mg, beta0_true, b0_mg_lo, b0_mg_hi),
      b1 = calc_metrics(b1_mg, beta1_true, b1_mg_lo, b1_mg_hi),
      b2 = calc_metrics(b2_mg, beta2_true, b2_mg_lo, b2_mg_hi)
    ),
    
    bnd_rmse = list(
      b0_vh   = bnd_rmse(err0_mg, near_vhbnd),
      b1_diag = bnd_rmse(err1_mg, near_diag),
      b2_vh   = bnd_rmse(err2_mg, near_vhbnd),
      b2_diag = bnd_rmse(err2_mg, near_diag)
    ),
    
    bnd_profile = list(
      b0_vh   = bnd_profile(err0_mg, dist_to_vh),
      b1_diag = bnd_profile(err1_mg, dist_to_diag),
      b2_vh   = bnd_profile(err2_mg, dist_to_vh),
      b2_diag = bnd_profile(err2_mg, dist_to_diag)
    ),
    
    bandwidth = list(
      b0 = get_theta2(hp_mg, "idx0"),
      b1 = get_theta2(hp_mg, "idx1"),
      b2 = get_theta2(hp_mg, "idx2")
    ),
    
    ic = get_ic(m_mg),
    
    nb_size = get_nb_size(hp_mg),
    
    time = t_mg,
    
    fixed_ef = c(
      mu0 = mu0_mg,
      mu1 = mu1_mg,
      mu2 = mu2_mg
    ),
    
    fit_log = mg_fit_log
  )
  
  RSLT$fit_status$mgwnbr_ok <- TRUE
  
  cat(sprintf("[MGWNBR] OK | time=%.1fs | DIC=%.3f | WAIC=%.3f | LCPO=%.5f\n\n",
              t_mg,
              RSLT$mgwnbr$ic$dic,
              RSLT$mgwnbr$ic$waic,
              RSLT$mgwnbr$ic$lcpo))
  
  rm(m_mg, model.b0, model.b1, model.b2,
     rnd0_mg, rnd1_mg, rnd2_mg)
  gc(verbose = TRUE)
  
} else {
  if (is.null(RSLT$mgwnbr_error)) {
    RSLT$mgwnbr_error <- "all_mgwnbr_strategies_failed"
  }
  
  cat(sprintf("[MGWNBR] FAIL | time=%.1fs | error=%s\n\n",
              t_mg, RSLT$mgwnbr_error))
  
# ================================================================
# PART 9: MODEL 2 -- SVC-NBR with Matérn/SPDE fields
# ================================================================

  t0_svc <- proc.time()
  
  m_svc <- NULL
  
  tryCatch({
    
    A_sim1 <- Diagonal(x = x1_rep) %*% A_sim_rep
    A_sim2 <- Diagonal(x = x2_rep) %*% A_sim_rep
    
    stk_svc <- inla.stack(
      data = list(y = y_rep),
      
      A = list(
        A_sim_rep,
        A_sim1,
        A_sim2,
        1
      ),
      
      effects = list(
        idx0_svc,
        idx1_svc,
        idx2_svc,
        list(
          mu0 = x0_rep,
          mu1 = x1_rep,
          mu2 = x2_rep
        )
      ),
      
      tag = "obs"
    )
    
    f_svc <- y ~ -1 + mu0 + mu1 + mu2 +
      f(
        s0,
        model = spde_sim_b0,
        extraconstr = mk_constr(spde_sim_b0)
      ) +
      f(
        s1,
        model = spde_sim_b1,
        extraconstr = mk_constr(spde_sim_b1)
      ) +
      f(
        s2,
        model = spde_sim_b2,
        extraconstr = mk_constr(spde_sim_b2)
      )
    
    nb_prior_svc <- list(
      hyper = list(
        theta = list(
          prior   = "normal",
          param   = c(log(nb_size_use), 0.15),
          initial = log(nb_size_use)
        )
      )
    )
    
    m_svc <- inla(
      f_svc,
      family = "nbinomial",
      data   = inla.stack.data(stk_svc),
      safe   = TRUE,
      
      control.family = nb_prior_svc,
      
      control.predictor = list(
        A       = inla.stack.A(stk_svc),
        compute = TRUE
      ),
      
      control.compute = list(
        dic  = TRUE,
        waic = TRUE,
        cpo  = TRUE,
        mlik = TRUE
      ),
      
      control.inla = list(
        strategy     = "simplified.laplace",
        int.strategy = "eb"
      ),
      
      verbose = FALSE
    )
    
  }, error = function(e) {
    RSLT$svc_error <<- conditionMessage(e)
    cat(sprintf("[SVC-NBR] FAIL: %s\n",
                substr(conditionMessage(e), 1, 160)))
  })
  
  t_svc <- as.numeric((proc.time() - t0_svc)["elapsed"])
  
  if (!is.null(m_svc)) {
    
    hp_svc <- m_svc$summary.hyperpar
    fe_svc <- m_svc$summary.fixed
    
    mu0_svc <- safe_fixed_mean(fe_svc, "mu0")
    mu1_svc <- safe_fixed_mean(fe_svc, "mu1")
    mu2_svc <- safe_fixed_mean(fe_svc, "mu2")
    
    rnd0_svc <- m_svc$summary.random$s0
    rnd1_svc <- m_svc$summary.random$s1
    rnd2_svc <- m_svc$summary.random$s2
    
    b0_svc <- mu0_svc + as.vector(A_sim %*% rnd0_svc$mean)
    b1_svc <- mu1_svc + as.vector(A_sim %*% rnd1_svc$mean)
    b2_svc <- mu2_svc + as.vector(A_sim %*% rnd2_svc$mean)
    
    # Approximate marginal interval projection.
    b0_svc_lo <- mu0_svc + as.vector(A_sim %*% rnd0_svc$`0.025quant`)
    b0_svc_hi <- mu0_svc + as.vector(A_sim %*% rnd0_svc$`0.975quant`)
    
    b1_svc_lo <- mu1_svc + as.vector(A_sim %*% rnd1_svc$`0.025quant`)
    b1_svc_hi <- mu1_svc + as.vector(A_sim %*% rnd1_svc$`0.975quant`)
    
    b2_svc_lo <- mu2_svc + as.vector(A_sim %*% rnd2_svc$`0.025quant`)
    b2_svc_hi <- mu2_svc + as.vector(A_sim %*% rnd2_svc$`0.975quant`)
    
    err0_svc <- b0_svc - beta0_true
    err1_svc <- b1_svc - beta1_true
    err2_svc <- b2_svc - beta2_true
    
    RSLT$svc <- list(
      metrics = list(
        b0 = calc_metrics(b0_svc, beta0_true, b0_svc_lo, b0_svc_hi),
        b1 = calc_metrics(b1_svc, beta1_true, b1_svc_lo, b1_svc_hi),
        b2 = calc_metrics(b2_svc, beta2_true, b2_svc_lo, b2_svc_hi)
      ),
      
      bnd_rmse = list(
        b0_vh   = bnd_rmse(err0_svc, near_vhbnd),
        b1_diag = bnd_rmse(err1_svc, near_diag),
        b2_vh   = bnd_rmse(err2_svc, near_vhbnd),
        b2_diag = bnd_rmse(err2_svc, near_diag)
      ),
      
      bnd_profile = list(
        b0_vh   = bnd_profile(err0_svc, dist_to_vh),
        b1_diag = bnd_profile(err1_svc, dist_to_diag),
        b2_vh   = bnd_profile(err2_svc, dist_to_vh),
        b2_diag = bnd_profile(err2_svc, dist_to_diag)
      ),
      
      hyperpar = list(
        b0 = extract_spde_hp(hp_svc, "s0"),
        b1 = extract_spde_hp(hp_svc, "s1"),
        b2 = extract_spde_hp(hp_svc, "s2")
      ),
      
      ic = get_ic(m_svc),
      
      nb_size = get_nb_size(hp_svc),
      
      time = t_svc,
      
      fixed_ef = c(
        mu0 = mu0_svc,
        mu1 = mu1_svc,
        mu2 = mu2_svc
      )
    )
    
    RSLT$fit_status$svc_ok <- TRUE
    
    cat(sprintf("[SVC-NBR] OK | time=%.1fs | DIC=%.3f | WAIC=%.3f | LCPO=%.5f\n\n",
                t_svc,
                RSLT$svc$ic$dic,
                RSLT$svc$ic$waic,
                RSLT$svc$ic$lcpo))
    
    rm(m_svc, rnd0_svc, rnd1_svc, rnd2_svc)
    gc(verbose = FALSE)
    
  } else {
    if (is.null(RSLT$svc_error)) {
      RSLT$svc_error <- "svc_fit_failed"
    }
    
    cat(sprintf("[SVC-NBR] FAIL | time=%.1fs | error=%s\n\n",
                t_svc, RSLT$svc_error))
  }


# ================================================================
# PART 9b: MODEL 3 -- Barrier-SVC-NBR
# ================================================================

t0_bar <- proc.time()

m_bar <- NULL

tryCatch({

  A_sim1 <- Diagonal(x = x1_rep) %*% A_sim_rep
  A_sim2 <- Diagonal(x = x2_rep) %*% A_sim_rep

  stk_bar <- inla.stack(
    data = list(y = y_rep),

    A = list(
      A_sim_rep,
      A_sim1,
      A_sim2,
      1
    ),

    effects = list(
      idx0_svc,
      idx1_svc,
      idx2_svc,
      list(
        mu0 = x0_rep,
        mu1 = x1_rep,
        mu2 = x2_rep
      )
    ),

    tag = "obs"
  )

  f_bar <- y ~ -1 + mu0 + mu1 + mu2 +
    f(
      s0,
      model = barrier_b0,
      extraconstr = mk_constr(spde_sim_b0)
    ) +
    f(
      s1,
      model = barrier_b1,
      extraconstr = mk_constr(spde_sim_b1)
    ) +
    f(
      s2,
      model = spde_sim_b2,
      extraconstr = mk_constr(spde_sim_b2)
    )

  nb_prior_bar <- list(
    hyper = list(
      theta = list(
        prior   = "normal",
        param   = c(log(nb_size_use), 0.15),
        initial = log(nb_size_use)
      )
    )
  )

  m_bar <- inla(
    f_bar,
    family = "nbinomial",
    data   = inla.stack.data(stk_bar),
    safe   = TRUE,

    control.family = nb_prior_bar,

    control.predictor = list(
      A       = inla.stack.A(stk_bar),
      compute = TRUE
    ),

    control.compute = list(
      dic  = TRUE,
      waic = TRUE,
      cpo  = TRUE,
      mlik = TRUE
    ),

    control.inla = list(
      strategy     = "simplified.laplace",
      int.strategy = "eb"
    ),

    verbose = FALSE
  )

}, error = function(e) {
  RSLT$bar_error <<- conditionMessage(e)
  cat(sprintf("[BAR-NBR] FAIL: %s\n",
              substr(conditionMessage(e), 1, 160)))
})

t_bar <- as.numeric((proc.time() - t0_bar)["elapsed"])

if (!is.null(m_bar)) {

  hp_bar <- m_bar$summary.hyperpar
  fe_bar <- m_bar$summary.fixed

  mu0_bar <- safe_fixed_mean(fe_bar, "mu0")
  mu1_bar <- safe_fixed_mean(fe_bar, "mu1")
  mu2_bar <- safe_fixed_mean(fe_bar, "mu2")

  rnd0_bar <- m_bar$summary.random$s0
  rnd1_bar <- m_bar$summary.random$s1
  rnd2_bar <- m_bar$summary.random$s2

  b0_bar <- mu0_bar + as.vector(A_sim %*% rnd0_bar$mean)
  b1_bar <- mu1_bar + as.vector(A_sim %*% rnd1_bar$mean)
  b2_bar <- mu2_bar + as.vector(A_sim %*% rnd2_bar$mean)

  b0_bar_lo <- mu0_bar + as.vector(A_sim %*% rnd0_bar$`0.025quant`)
  b0_bar_hi <- mu0_bar + as.vector(A_sim %*% rnd0_bar$`0.975quant`)

  b1_bar_lo <- mu1_bar + as.vector(A_sim %*% rnd1_bar$`0.025quant`)
  b1_bar_hi <- mu1_bar + as.vector(A_sim %*% rnd1_bar$`0.975quant`)

  b2_bar_lo <- mu2_bar + as.vector(A_sim %*% rnd2_bar$`0.025quant`)
  b2_bar_hi <- mu2_bar + as.vector(A_sim %*% rnd2_bar$`0.975quant`)

  err0_bar <- b0_bar - beta0_true
  err1_bar <- b1_bar - beta1_true
  err2_bar <- b2_bar - beta2_true

  RSLT$bar <- list(
    metrics = list(
      b0 = calc_metrics(b0_bar, beta0_true, b0_bar_lo, b0_bar_hi),
      b1 = calc_metrics(b1_bar, beta1_true, b1_bar_lo, b1_bar_hi),
      b2 = calc_metrics(b2_bar, beta2_true, b2_bar_lo, b2_bar_hi)
    ),

    bnd_rmse = list(
      b0_vh   = bnd_rmse(err0_bar, near_vhbnd),
      b1_diag = bnd_rmse(err1_bar, near_diag),
      b2_vh   = bnd_rmse(err2_bar, near_vhbnd),
      b2_diag = bnd_rmse(err2_bar, near_diag)
    ),

    bnd_profile = list(
      b0_vh   = bnd_profile(err0_bar, dist_to_vh),
      b1_diag = bnd_profile(err1_bar, dist_to_diag),
      b2_vh   = bnd_profile(err2_bar, dist_to_vh),
      b2_diag = bnd_profile(err2_bar, dist_to_diag)
    ),

    hyperpar = list(
      b0 = extract_spde_hp(hp_bar, "s0"),
      b1 = extract_spde_hp(hp_bar, "s1"),
      b2 = extract_spde_hp(hp_bar, "s2")
    ),

    ic = get_ic(m_bar),

    nb_size = get_nb_size(hp_bar),

    time = t_bar,

    fixed_ef = c(
      mu0 = mu0_bar,
      mu1 = mu1_bar,
      mu2 = mu2_bar
    )
  )

  RSLT$fit_status$bar_ok <- TRUE

  cat(sprintf("[BAR-NBR] OK | time=%.1fs | DIC=%.3f | WAIC=%.3f | LCPO=%.5f\n\n",
              t_bar,
              RSLT$bar$ic$dic,
              RSLT$bar$ic$waic,
              RSLT$bar$ic$lcpo))

  rm(m_bar, rnd0_bar, rnd1_bar, rnd2_bar)
  gc(verbose = FALSE)

} else {

  if (is.null(RSLT$bar_error)) {
    RSLT$bar_error <- "bar_fit_failed"
  }

  cat(sprintf("[BAR-NBR] FAIL | time=%.1fs | error=%s\n\n",
              t_bar, RSLT$bar_error))
}
  


# ================================================================
# PART 10: Paired comparison
# ================================================================

mg_ok  <- isTRUE(RSLT$fit_status$mgwnbr_ok)
sv_ok  <- isTRUE(RSLT$fit_status$svc_ok)
ba_ok  <- isTRUE(RSLT$fit_status$bar_ok)

RSLT$fit_status$both_ok <- mg_ok && sv_ok
RSLT$fit_status$all_ok  <- mg_ok && sv_ok && ba_ok

# Helper: 
cmp_pair <- function(a, b, tag_a, tag_b) {
  
  rmse_a <- c(
    b0 = a$metrics$b0$rmse,
    b1 = a$metrics$b1$rmse,
    b2 = a$metrics$b2$rmse
  )
  rmse_b <- c(
    b0 = b$metrics$b0$rmse,
    b1 = b$metrics$b1$rmse,
    b2 = b$metrics$b2$rmse
  )
  
  dic_a  <- a$ic$dic
  dic_b  <- b$ic$dic
  waic_a <- a$ic$waic
  waic_b <- b$ic$waic
  lcpo_a <- a$ic$lcpo
  lcpo_b <- b$ic$lcpo
  
  ratio_v <- setNames(rmse_a / pmax(rmse_b, 1e-12), c("b0", "b1", "b2"))
  rmse_diff <- rmse_a - rmse_b
  win_v   <- setNames(as.integer(rmse_a < rmse_b), c("b0", "b1", "b2"))
  
  list(
    rmse_ratio = ratio_v,
    
    rmse_diff = rmse_diff,
    
    rmse_win_a = win_v,
    
    delta_ic = c(
      dic  = dic_a - dic_b,
      waic = waic_a - waic_b,
      lcpo = lcpo_a - lcpo_b
    ),
    
    ic_win_a = c(
      dic  = as.integer(is.finite(dic_a) && is.finite(dic_b) && dic_a < dic_b),
      waic = as.integer(is.finite(waic_a) && is.finite(waic_b) && waic_a < waic_b),
      lcpo = as.integer(is.finite(lcpo_a) && is.finite(lcpo_b) && lcpo_a < lcpo_b)
    ),
    
    time_ratio = a$time / max(b$time, 1e-12)
  )
}

RSLT$comparison <- list()

# ---- MGWNBR vs SVC-NBR  --
if (mg_ok && sv_ok) {
  
  cmp_mg_svc <- cmp_pair(RSLT$mgwnbr, RSLT$svc, "MGWNBR", "SVC")
  
  # Original field names for backward compatibility with 03 scripts
  RSLT$comparison <- list(
    rmse_ratio   = cmp_mg_svc$rmse_ratio,
    rmse_diff    = cmp_mg_svc$rmse_diff,
    rmse_win_mg  = cmp_mg_svc$rmse_win_a,
    delta_ic     = cmp_mg_svc$delta_ic,
    ic_win_mg    = cmp_mg_svc$ic_win_a,
    time_ratio   = cmp_mg_svc$time_ratio,
    
    mg_vs_svc    = cmp_mg_svc
  )
  
  cat("[MGWNBR vs SVC-NBR]\n")
  cat(sprintf("  RMSE ratio MG/SVC: b0=%.3f | b1=%.3f | b2=%.3f\n",
              cmp_mg_svc$rmse_ratio["b0"],
              cmp_mg_svc$rmse_ratio["b1"],
              cmp_mg_svc$rmse_ratio["b2"]))
  cat(sprintf("  Delta IC MG-SVC : DIC=%.3f | WAIC=%.3f | LCPO=%.5f\n\n",
              cmp_mg_svc$delta_ic["dic"],
              cmp_mg_svc$delta_ic["waic"],
              cmp_mg_svc$delta_ic["lcpo"]))
} else {
  
  cat("[MGWNBR vs SVC-NBR]\n")
  cat("  Not available because at least one model failed.\n\n")
}

# ---- MGWNBR vs BAR-NBR -----------------------------------------
if (mg_ok && ba_ok) {
  
  cmp_mg_bar <- cmp_pair(RSLT$mgwnbr, RSLT$bar, "MGWNBR", "BAR")
  RSLT$comparison$mg_vs_bar <- cmp_mg_bar
  
  cat("[MGWNBR vs BAR-NBR]\n")
  cat(sprintf("  RMSE ratio MG/BAR: b0=%.3f | b1=%.3f | b2=%.3f\n",
              cmp_mg_bar$rmse_ratio["b0"],
              cmp_mg_bar$rmse_ratio["b1"],
              cmp_mg_bar$rmse_ratio["b2"]))
  cat(sprintf("  Delta IC MG-BAR : DIC=%.3f | WAIC=%.3f | LCPO=%.5f\n\n",
              cmp_mg_bar$delta_ic["dic"],
              cmp_mg_bar$delta_ic["waic"],
              cmp_mg_bar$delta_ic["lcpo"]))
} else {
  
  cat("[MGWNBR vs BAR-NBR]\n")
  cat("  Not available because at least one model failed.\n\n")
}

# ---- BAR-NBR vs SVC-NBR --------------------------
if (sv_ok && ba_ok) {
  
  cmp_bar_svc <- cmp_pair(RSLT$bar, RSLT$svc, "BAR", "SVC")
  RSLT$comparison$bar_vs_svc <- cmp_bar_svc
  
  cat("[BAR-NBR vs SVC-NBR]\n")
  cat(sprintf("  RMSE ratio BAR/SVC: b0=%.3f | b1=%.3f | b2=%.3f\n\n",
              cmp_bar_svc$rmse_ratio["b0"],
              cmp_bar_svc$rmse_ratio["b1"],
              cmp_bar_svc$rmse_ratio["b2"]))
}

if (length(RSLT$comparison) == 0L) {
  RSLT$comparison <- NULL
}


# ================================================================
# PART 11: Save result
# ================================================================

save(RSLT, file = out_file)


# ================================================================
# ================================================================
#  Section 3: collect simulation results and generate plots 
#  collect simulation results 
#  summary the results 
#  generate tables and plots 
# ================================================================
# ================================================================

setup_file  <- file.path(PROJ_ROOT, "sim_fixed_master_v2.RData")
result_root <- file.path(PROJ_ROOT, "results_master_v2")
summary_dir <- file.path(PROJ_ROOT, "summary_master_v2")

RECORD_MISSING_IN_STATUS <- TRUE

# Models collected from each RSLT
MODELS <- c("mgwnbr", "svc", "bar")

# Pairwise comparison specifications
PAIRS <- list(
  mg_vs_svc = list(a = "mgwnbr", b = "svc",
                   a_name = "MGWNBR",  b_name = "SVC-NBR"),
  mg_vs_bar = list(a = "mgwnbr", b = "bar",
                   a_name = "MGWNBR",  b_name = "BAR-NBR"),
  bar_vs_svc = list(a = "bar",   b = "svc",
                    a_name = "BAR-NBR", b_name = "SVC-NBR")
)

if (!file.exists(setup_file)) {
  stop(sprintf("Cannot find setup file: %s", setup_file))
}

if (!dir.exists(result_root)) {
  stop(sprintf("Cannot find result directory: %s", result_root))
}

if (!dir.exists(summary_dir)) {
  dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
}

load(setup_file)

scenario_ids <- scenario_table$scenario_id
R_expected   <- N_REP_MC

# ================================================================
# PART 1: load file
# ================================================================

load_RSLT_safe <- function(file_path) {
  
  e <- new.env(parent = emptyenv())
  
  ok <- tryCatch({
    load(file_path, envir = e)
    TRUE
  }, error = function(err) {
    warning(sprintf(
      "Failed to load %s | error: %s",
      file_path,
      conditionMessage(err)
    ))
    FALSE
  })
  
  if (!ok) {
    return(NULL)
  }
  
  if (!exists("RSLT", envir = e, inherits = FALSE)) {
    warning(sprintf("No object named RSLT in file: %s", file_path))
    return(NULL)
  }
  
  get("RSLT", envir = e, inherits = FALSE)
}

as_num <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NA_real_)
  suppressWarnings(as.numeric(x[1]))
}

as_chr <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NA_character_)
  as.character(x[1])
}

safe_status <- function(x, nm) {
  if (is.null(x) || !is.list(x)) return(FALSE)
  if (!nm %in% names(x)) return(FALSE)
  isTRUE(x[[nm]])
}

safe_value <- function(x, nm) {
  if (is.null(x)) return(NA_real_)
  
  if (is.list(x)) {
    if (!nm %in% names(x)) return(NA_real_)
    return(as_num(x[[nm]]))
  }
  
  if (!is.null(names(x)) && nm %in% names(x)) {
    return(as_num(x[[nm]]))
  }
  
  NA_real_
}

safe_metric <- function(x, nm) {
  safe_value(x, nm)
}

safe_ic <- function(x, nm) {
  safe_value(x, nm)
}

clean_names <- function(x) {
  if (is.null(x) || is.null(names(x))) return(x)
  names(x) <- sub("[.].*$", "", names(x))
  x
}

bind_rows_base <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  x <- x[vapply(x, function(z) is.data.frame(z) && nrow(z) > 0L, logical(1))]
  if (!length(x)) return(data.frame())
  do.call(rbind, x)
}

q_fun <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  as.numeric(quantile(x, p, na.rm = TRUE, names = FALSE))
}

q025 <- function(x) q_fun(x, 0.025)
q25  <- function(x) q_fun(x, 0.25)
q50  <- function(x) q_fun(x, 0.50)
q75  <- function(x) q_fun(x, 0.75)
q975 <- function(x) q_fun(x, 0.975)

mcse_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) <= 1L) return(NA_real_)
  sd(x, na.rm = TRUE) / sqrt(length(x))
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) <= 1L) return(NA_real_)
  sd(x)
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  median(x)
}

safe_prop <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}

get_model_obj <- function(RSLT, model_name) {
  if (is.null(RSLT) || !is.list(RSLT)) return(NULL)
  if (is.null(RSLT[[model_name]])) return(NULL)
  if (!is.list(RSLT[[model_name]])) return(NULL)
  RSLT[[model_name]]
}
normalise_RSLT <- function(RSLT, sid, kk, file_path) {
  
  if (is.null(RSLT) || !is.list(RSLT)) {
    return(list(
      fit_status = list(
        mgwnbr_ok = FALSE,
        svc_ok    = FALSE,
        bar_ok    = FALSE,
        both_ok   = FALSE,
        all_ok    = FALSE
      ),
      mgwnbr_error = "RSLT_not_list",
      svc_error    = "RSLT_not_list",
      bar_error    = "RSLT_not_list"
    ))
  }
  
  if (is.null(RSLT$fit_status) || !is.list(RSLT$fit_status)) {
    RSLT$fit_status <- list(
      mgwnbr_ok = FALSE,
      svc_ok    = FALSE,
      bar_ok    = FALSE,
      both_ok   = FALSE,
      all_ok    = FALSE
    )
  }
  
  for (mn in MODELS) {
    
    err_nm <- paste0(mn, "_error")
    
    if (!is.null(RSLT[[mn]]) && !is.list(RSLT[[mn]])) {
      warning(sprintf(
        "RSLT$%s is atomic; set to NULL | scenario=%s | kk=%s | class=%s | file=%s",
        mn, sid, kk,
        paste(class(RSLT[[mn]]), collapse = ","),
        file_path
      ))
      
      RSLT[[mn]] <- NULL
      RSLT$fit_status[[paste0(mn, "_ok")]] <- FALSE
      RSLT[[err_nm]] <- paste0(mn, "_atomic_or_malformed")
    }
  }
  
  RSLT$fit_status$mgwnbr_ok <- isTRUE(RSLT$fit_status$mgwnbr_ok) &&
    !is.null(get_model_obj(RSLT, "mgwnbr"))
  
  RSLT$fit_status$svc_ok <- isTRUE(RSLT$fit_status$svc_ok) &&
    !is.null(get_model_obj(RSLT, "svc"))
  
  RSLT$fit_status$bar_ok <- isTRUE(RSLT$fit_status$bar_ok) &&
    !is.null(get_model_obj(RSLT, "bar"))
  
  RSLT$fit_status$both_ok <- isTRUE(RSLT$fit_status$mgwnbr_ok) &&
    isTRUE(RSLT$fit_status$svc_ok)
  
  RSLT$fit_status$all_ok <- isTRUE(RSLT$fit_status$mgwnbr_ok) &&
    isTRUE(RSLT$fit_status$svc_ok) &&
    isTRUE(RSLT$fit_status$bar_ok)
  
  RSLT
}

scenario_meta_row <- function(sid) {
  ss <- scenario_table[scenario_table$scenario_id == sid, , drop = FALSE]
  
  if (!nrow(ss)) {
    return(list(
      scenario_family = NA_character_,
      scenario_label  = NA_character_,
      delta           = NA_real_,
      delta_name      = NA_character_,
      tau             = NA_real_,
      nb_size         = NA_real_,
      SNR_b0          = NA_real_,
      SNR_b1          = NA_real_
    ))
  }
  
  list(
    scenario_family = as.character(ss$scenario_family[1]),
    scenario_label  = as.character(ss$scenario_label[1]),
    delta           = as.numeric(ss$delta[1]),
    delta_name      = as.character(ss$delta_name[1]),
    tau             = as.numeric(ss$tau[1]),
    nb_size         = as.numeric(ss$nb_size[1]),
    SNR_b0          = as.numeric(ss$SNR_b0[1]),
    SNR_b1          = as.numeric(ss$SNR_b1[1])
  )
}

make_meta_df <- function(sid, kk) {
  meta <- scenario_meta_row(sid)
  
  data.frame(
    scenario_id     = sid,
    kk              = kk,
    scenario_family = meta$scenario_family,
    scenario_label  = meta$scenario_label,
    delta           = meta$delta,
    delta_name      = meta$delta_name,
    tau             = meta$tau,
    nb_size         = meta$nb_size,
    SNR_b0          = meta$SNR_b0,
    SNR_b1          = meta$SNR_b1,
    stringsAsFactors = FALSE
  )
}

first_meta_from_df <- function(dd) {
  data.frame(
    scenario_id     = dd$scenario_id[1],
    scenario_family = dd$scenario_family[1],
    scenario_label  = dd$scenario_label[1],
    delta           = dd$delta[1],
    delta_name      = dd$delta_name[1],
    tau             = dd$tau[1],
    nb_size         = dd$nb_size[1],
    SNR_b0          = dd$SNR_b0[1],
    SNR_b1          = dd$SNR_b1[1],
    stringsAsFactors = FALSE
  )
}

split_apply <- function(df, group_vars, fun) {
  if (!is.data.frame(df) || !nrow(df)) return(data.frame())
  
  missing_vars <- setdiff(group_vars, names(df))
  if (length(missing_vars)) return(data.frame())
  
  key <- interaction(df[group_vars], drop = TRUE, lex.order = TRUE)
  groups <- split(df, key)
  out <- lapply(groups, fun)
  bind_rows_base(out)
}

# ================================================================
# PART 2: extract 
# ================================================================

extract_fit_status <- function(RSLT, sid, kk, file_path, file_exists = TRUE) {
  
  meta <- make_meta_df(sid, kk)
  mg_obj  <- get_model_obj(RSLT, "mgwnbr")
  svc_obj <- get_model_obj(RSLT, "svc")
  bar_obj <- get_model_obj(RSLT, "bar")
  
  data.frame(
    meta,
    file_path    = file_path,
    file_exists  = file_exists,
    
    mgwnbr_ok    = safe_status(RSLT$fit_status, "mgwnbr_ok"),
    svc_ok       = safe_status(RSLT$fit_status, "svc_ok"),
    bar_ok       = safe_status(RSLT$fit_status, "bar_ok"),
    both_ok      = safe_status(RSLT$fit_status, "both_ok"),
    all_ok       = safe_status(RSLT$fit_status, "all_ok"),
    
    mgwnbr_error = ifelse(is.null(RSLT$mgwnbr_error),
                          NA_character_,
                          as_chr(RSLT$mgwnbr_error)),
    svc_error    = ifelse(is.null(RSLT$svc_error),
                          NA_character_,
                          as_chr(RSLT$svc_error)),
    bar_error    = ifelse(is.null(RSLT$bar_error),
                          NA_character_,
                          as_chr(RSLT$bar_error)),
    
    nb_size_use  = as_num(RSLT$nb_size_use),
    tau_use      = as_num(RSLT$tau_use),
    
    mgwnbr_time  = if (!is.null(mg_obj)) as_num(mg_obj$time) else NA_real_,
    svc_time     = if (!is.null(svc_obj)) as_num(svc_obj$time) else NA_real_,
    bar_time     = if (!is.null(bar_obj)) as_num(bar_obj$time) else NA_real_,
    
    stringsAsFactors = FALSE
  )
}

extract_surface_diag <- function(RSLT, sid, kk) {
  
  if (is.null(RSLT$surface_diag)) {
    return(NULL)
  }
  
  sdg <- RSLT$surface_diag
  meta <- make_meta_df(sid, kk)
  
  data.frame(
    meta,
    nb_size_use = as_num(RSLT$nb_size_use),
    tau_use     = as_num(RSLT$tau_use),
    sd_b0_bg    = safe_value(sdg, "sd_b0_bg"),
    sd_b1_bg    = safe_value(sdg, "sd_b1_bg"),
    sd_b2_bg    = safe_value(sdg, "sd_b2_bg"),
    snr_b0      = safe_value(sdg, "snr_b0"),
    snr_b1      = safe_value(sdg, "snr_b1"),
    stringsAsFactors = FALSE
  )
}

extract_global_metrics_one_model <- function(RSLT, sid, kk, model_name) {
  
  obj <- get_model_obj(RSLT, model_name)
  if (is.null(obj) || is.null(obj$metrics) || !is.list(obj$metrics)) {
    return(NULL)
  }
  
  coefs <- c("b0", "b1", "b2")
  out <- list()
  
  for (cc in coefs) {
    mm <- obj$metrics[[cc]]
    if (is.null(mm) || !is.list(mm)) next
    
    meta <- make_meta_df(sid, kk)
    
    out[[cc]] <- data.frame(
      meta,
      model       = model_name,
      coef        = cc,
      bias        = safe_metric(mm, "bias"),
      sd_err      = safe_metric(mm, "sd_err"),
      rmse        = safe_metric(mm, "rmse"),
      mae         = safe_metric(mm, "mae"),
      r2          = safe_metric(mm, "r2"),
      cov95       = safe_metric(mm, "cov95"),
      ci_width    = safe_metric(mm, "ci_width"),
      calib_ratio = safe_metric(mm, "calib_ratio"),
      stringsAsFactors = FALSE
    )
  }
  
  bind_rows_base(out)
}

extract_ic_one_model <- function(RSLT, sid, kk, model_name) {
  
  obj <- get_model_obj(RSLT, model_name)
  if (is.null(obj) || is.null(obj$ic) || !is.list(obj$ic)) {
    return(NULL)
  }
  
  meta <- make_meta_df(sid, kk)
  
  data.frame(
    meta,
    model = model_name,
    dic   = safe_ic(obj$ic, "dic"),
    waic  = safe_ic(obj$ic, "waic"),
    lcpo  = safe_ic(obj$ic, "lcpo"),
    mlik  = safe_ic(obj$ic, "mlik"),
    stringsAsFactors = FALSE
  )
}
extract_comparison_pair_rmse <- function(RSLT, sid, kk, pair_id, pair_info) {
  
  if (is.null(RSLT$comparison) || !is.list(RSLT$comparison)) {
    return(NULL)
  }
  
  cmp <- RSLT$comparison[[pair_id]]
  if (is.null(cmp) || !is.list(cmp)) {
    return(NULL)
  }
  
  rr <- clean_names(cmp$rmse_ratio)
  rd <- clean_names(cmp$rmse_diff)
  wa <- clean_names(cmp$rmse_win_a)
  
  coefs <- c("b0", "b1", "b2")
  meta <- make_meta_df(sid, kk)
  
  out <- lapply(coefs, function(cc) {
    data.frame(
      meta,
      pair         = pair_id,
      model_a      = pair_info$a,
      model_b      = pair_info$b,
      model_a_name = pair_info$a_name,
      model_b_name = pair_info$b_name,
      coef         = cc,
      rmse_ratio   = safe_value(rr, cc),
      rmse_diff    = safe_value(rd, cc),
      rmse_win_a   = safe_value(wa, cc),
      stringsAsFactors = FALSE
    )
  })
  
  bind_rows_base(out)
}

extract_comparison_pair_ic <- function(RSLT, sid, kk, pair_id, pair_info) {
  
  if (is.null(RSLT$comparison) || !is.list(RSLT$comparison)) {
    return(NULL)
  }
  
  cmp <- RSLT$comparison[[pair_id]]
  if (is.null(cmp) || !is.list(cmp)) {
    return(NULL)
  }
  
  di <- clean_names(cmp$delta_ic)
  wa <- clean_names(cmp$ic_win_a)
  
  criteria <- c("dic", "waic", "lcpo")
  meta <- make_meta_df(sid, kk)
  
  out <- lapply(criteria, function(ic) {
    data.frame(
      meta,
      pair         = pair_id,
      model_a      = pair_info$a,
      model_b      = pair_info$b,
      model_a_name = pair_info$a_name,
      model_b_name = pair_info$b_name,
      criterion    = ic,
      delta_ic     = safe_value(di, ic),
      ic_win_a     = safe_value(wa, ic),
      stringsAsFactors = FALSE
    )
  })
  
  bind_rows_base(out)
}

extract_boundary_profile_one_model <- function(RSLT, sid, kk, model_name) {
  
  obj <- get_model_obj(RSLT, model_name)
  if (is.null(obj) || is.null(obj$bnd_profile) || !is.list(obj$bnd_profile)) {
    return(NULL)
  }
  
  meta <- make_meta_df(sid, kk)
  profile_names <- names(obj$bnd_profile)
  out <- list()
  
  for (pn in profile_names) {
    
    prof <- obj$bnd_profile[[pn]]
    if (is.null(prof)) next
    
    parts <- strsplit(pn, "_")[[1]]
    coef_name <- parts[1]
    boundary_name <- ifelse(length(parts) >= 2L, parts[2], NA_character_)
    
    bins <- names(prof)
    if (is.null(bins) || length(bins) != length(prof)) {
      if (exists("BND_LABELS")) {
        bins <- BND_LABELS[seq_along(prof)]
      } else {
        bins <- paste0("bin", seq_along(prof))
      }
    }
    
    out[[pn]] <- data.frame(
      meta,
      model    = model_name,
      coef     = coef_name,
      boundary = boundary_name,
      bin      = bins,
      rmse     = as.numeric(prof),
      stringsAsFactors = FALSE
    )
  }
  
  bind_rows_base(out)
}

extract_count_diag <- function(RSLT, sid, kk) {
  
  if (is.null(RSLT$count_diag)) {
    return(NULL)
  }
  
  cd <- RSLT$count_diag
  meta <- make_meta_df(sid, kk)
  
  data.frame(
    meta,
    count_mean     = safe_value(cd, "mean"),
    count_var      = safe_value(cd, "var"),
    count_var_mean = safe_value(cd, "var_mean"),
    count_p_zero   = safe_value(cd, "p_zero"),
    count_q50      = safe_value(cd, "q50"),
    count_q90      = safe_value(cd, "q90"),
    count_q95      = safe_value(cd, "q95"),
    count_q99      = safe_value(cd, "q99"),
    count_max      = safe_value(cd, "max"),
    stringsAsFactors = FALSE
  )
}

extract_bandwidth_mgwnbr <- function(RSLT, sid, kk) {
  
  obj <- get_model_obj(RSLT, "mgwnbr")
  if (is.null(obj) || is.null(obj$bandwidth) || !is.list(obj$bandwidth)) {
    return(NULL)
  }
  
  meta <- make_meta_df(sid, kk)
  coefs <- names(obj$bandwidth)
  
  out <- lapply(coefs, function(cc) {
    
    bw <- obj$bandwidth[[cc]]
    if (is.null(bw) || !is.list(bw)) bw <- list()
    
    data.frame(
      meta,
      model   = "mgwnbr",
      coef    = cc,
      k_mean  = safe_value(bw, "k_mean"),
      k_q025  = safe_value(bw, "k_q025"),
      k_q975  = safe_value(bw, "k_q975"),
      bw_mean = safe_value(bw, "bw_mean"),
      stringsAsFactors = FALSE
    )
  })
  
  bind_rows_base(out)
}

extract_spde_hyperpar_one_model <- function(RSLT, sid, kk, model_name) {
  
  obj <- get_model_obj(RSLT, model_name)
  if (is.null(obj) || is.null(obj$hyperpar) || !is.list(obj$hyperpar)) {
    return(NULL)
  }
  
  meta <- make_meta_df(sid, kk)
  coefs <- names(obj$hyperpar)
  
  out <- lapply(coefs, function(cc) {
    
    hp <- obj$hyperpar[[cc]]
    if (is.null(hp) || !is.list(hp)) hp <- list()
    
    data.frame(
      meta,
      model       = model_name,
      coef        = cc,
      range_mean  = safe_value(hp, "range_mean"),
      range_q025  = safe_value(hp, "range_q025"),
      range_q975  = safe_value(hp, "range_q975"),
      sigma_mean  = safe_value(hp, "sigma_mean"),
      sigma_q025  = safe_value(hp, "sigma_q025"),
      sigma_q975  = safe_value(hp, "sigma_q975"),
      stringsAsFactors = FALSE
    )
  })
  
  bind_rows_base(out)
}



# ================================================================
# PART 3: Loop over
# ================================================================

raw_fit_status_list       <- list()
raw_surface_diag_list     <- list()
raw_global_metrics_list   <- list()
raw_ic_by_model_list      <- list()
raw_comparison_rmse_list  <- list()
raw_comparison_ic_list    <- list()
raw_boundary_profile_list <- list()
raw_count_diag_list       <- list()
raw_bandwidth_list        <- list()
raw_spde_hyperpar_list    <- list()

counter <- 1L

mk_empty_RSLT <- function(msg) {
  list(
    fit_status = list(
      mgwnbr_ok = FALSE,
      svc_ok    = FALSE,
      bar_ok    = FALSE,
      both_ok   = FALSE,
      all_ok    = FALSE
    ),
    mgwnbr_error = msg,
    svc_error    = msg,
    bar_error    = msg
  )
}

for (sid in scenario_ids) {
  
  cat(sprintf("[Collect] Scenario: %s\n", sid))
  
  scenario_dir <- file.path(result_root, sid)
  
  if (!dir.exists(scenario_dir)) {
    
    warning(sprintf("Scenario directory does not exist: %s", scenario_dir))
    
    if (RECORD_MISSING_IN_STATUS) {
      for (kk_miss in seq_len(R_expected)) {
        
        missing_file_path <- file.path(
          scenario_dir,
          sprintf("%d.RData", kk_miss)
        )
        
        raw_fit_status_list[[counter]] <- extract_fit_status(
          mk_empty_RSLT("missing_scenario_dir"),
          sid,
          kk_miss,
          missing_file_path,
          file_exists = FALSE
        )
        
        counter <- counter + 1L
      }
    }
    
    next
  }
  
  files_this <- list.files(
    scenario_dir,
    pattern = "^[0-9]+[.]RData$",
    full.names = TRUE
  )
  
  if (length(files_this) == 0L) {
    
    warning(sprintf("No RData files found for scenario: %s", sid))
    
    if (RECORD_MISSING_IN_STATUS) {
      for (kk_miss in seq_len(R_expected)) {
        
        missing_file_path <- file.path(
          scenario_dir,
          sprintf("%d.RData", kk_miss)
        )
        
        raw_fit_status_list[[counter]] <- extract_fit_status(
          mk_empty_RSLT("missing_file"),
          sid,
          kk_miss,
          missing_file_path,
          file_exists = FALSE
        )
        
        counter <- counter + 1L
      }
    }
    
    next
  }
  
  kk_this <- suppressWarnings(
    as.integer(sub("[.]RData$", "", basename(files_this)))
  )
  
  keep <- is.finite(kk_this)
  files_this <- files_this[keep]
  kk_this <- kk_this[keep]
  
  ord <- order(kk_this)
  files_this <- files_this[ord]
  kk_this <- kk_this[ord]
  
  expected_kk <- seq_len(R_expected)
  missing_kk <- setdiff(expected_kk, kk_this)
  
  cat(sprintf(
    "  Existing result files: %d / %d\n",
    length(files_this),
    R_expected
  ))
  
  if (length(missing_kk) > 0L) {
    cat(sprintf(
      "  Missing files: %d. First missing kk: %s\n",
      length(missing_kk),
      paste(head(missing_kk, 20), collapse = ", ")
    ))
  }
  
  if (RECORD_MISSING_IN_STATUS && length(missing_kk) > 0L) {
    
    for (kk_miss in missing_kk) {
      
      missing_file_path <- file.path(
        scenario_dir,
        sprintf("%d.RData", kk_miss)
      )
      
      raw_fit_status_list[[counter]] <- extract_fit_status(
        mk_empty_RSLT("missing_file"),
        sid,
        kk_miss,
        missing_file_path,
        file_exists = FALSE
      )
      
      counter <- counter + 1L
    }
  }
  
  for (ii in seq_along(files_this)) {
    
    kk <- kk_this[ii]
    file_path <- files_this[ii]
    
    cat(sprintf("  Loading existing file: kk=%d | %s\n",
                kk, basename(file_path)))
    
    RSLT <- load_RSLT_safe(file_path)
    
    if (is.null(RSLT)) {
      
      raw_fit_status_list[[counter]] <- extract_fit_status(
        mk_empty_RSLT("load_failed_or_missing_RSLT"),
        sid,
        kk,
        file_path,
        file_exists = TRUE
      )
      
      counter <- counter + 1L
      next
    }
    
    RSLT <- normalise_RSLT(RSLT, sid, kk, file_path)
    
    raw_fit_status_list[[counter]] <- extract_fit_status(
      RSLT,
      sid,
      kk,
      file_path,
      file_exists = TRUE
    )
    
    raw_surface_diag_list[[counter]] <- extract_surface_diag(
      RSLT,
      sid,
      kk
    )
    
    raw_global_metrics_list[[counter]] <- bind_rows_base(
      lapply(MODELS, function(mn) {
        extract_global_metrics_one_model(RSLT, sid, kk, mn)
      })
    )
    
    raw_ic_by_model_list[[counter]] <- bind_rows_base(
      lapply(MODELS, function(mn) {
        extract_ic_one_model(RSLT, sid, kk, mn)
      })
    )
    
    raw_comparison_rmse_list[[counter]] <- bind_rows_base(
      lapply(names(PAIRS), function(pid) {
        extract_comparison_pair_rmse(RSLT, sid, kk, pid, PAIRS[[pid]])
      })
    )
    
    raw_comparison_ic_list[[counter]] <- bind_rows_base(
      lapply(names(PAIRS), function(pid) {
        extract_comparison_pair_ic(RSLT, sid, kk, pid, PAIRS[[pid]])
      })
    )
    
    raw_boundary_profile_list[[counter]] <- bind_rows_base(
      lapply(MODELS, function(mn) {
        extract_boundary_profile_one_model(RSLT, sid, kk, mn)
      })
    )
    
    raw_count_diag_list[[counter]] <- extract_count_diag(
      RSLT,
      sid,
      kk
    )
    
    raw_bandwidth_list[[counter]] <- extract_bandwidth_mgwnbr(
      RSLT,
      sid,
      kk
    )
    
    raw_spde_hyperpar_list[[counter]] <- bind_rows_base(
      lapply(c("svc", "bar"), function(mn) {
        extract_spde_hyperpar_one_model(RSLT, sid, kk, mn)
      })
    )
    
    counter <- counter + 1L
  }
}

# ================================================================
# PART 4: Bind raw objects
# ================================================================

raw_fit_status        <- bind_rows_base(raw_fit_status_list)
raw_surface_diag      <- bind_rows_base(raw_surface_diag_list)
raw_global_metrics    <- bind_rows_base(raw_global_metrics_list)
raw_ic_by_model       <- bind_rows_base(raw_ic_by_model_list)
raw_comparison_rmse   <- bind_rows_base(raw_comparison_rmse_list)
raw_comparison_ic     <- bind_rows_base(raw_comparison_ic_list)
raw_boundary_profile  <- bind_rows_base(raw_boundary_profile_list)
raw_count_diag        <- bind_rows_base(raw_count_diag_list)
raw_bandwidth_mgwnbr  <- bind_rows_base(raw_bandwidth_list)
raw_spde_hyperpar     <- bind_rows_base(raw_spde_hyperpar_list)


# ================================================================
# PART 5: Summary
# ================================================================
summary_fit_status <- split_apply(
  raw_fit_status,
  group_vars = c("scenario_id"),
  fun = function(dd) {
    
    meta <- first_meta_from_df(dd)
    
    data.frame(
      meta,
      n_expected       = R_expected,
      n_files          = sum(dd$file_exists, na.rm = TRUE),
      n_missing        = R_expected - sum(dd$file_exists, na.rm = TRUE),
      n_mgwnbr_ok      = sum(dd$mgwnbr_ok, na.rm = TRUE),
      n_svc_ok         = sum(dd$svc_ok, na.rm = TRUE),
      n_bar_ok         = sum(dd$bar_ok, na.rm = TRUE),
      n_both_ok        = sum(dd$both_ok, na.rm = TRUE),
      n_all_ok         = sum(dd$all_ok, na.rm = TRUE),
      p_file           = sum(dd$file_exists, na.rm = TRUE) / R_expected,
      p_mgwnbr_ok      = sum(dd$mgwnbr_ok, na.rm = TRUE) / R_expected,
      p_svc_ok         = sum(dd$svc_ok, na.rm = TRUE) / R_expected,
      p_bar_ok         = sum(dd$bar_ok, na.rm = TRUE) / R_expected,
      p_all_ok         = sum(dd$all_ok, na.rm = TRUE) / R_expected,
      mean_time_mgwnbr = safe_mean(dd$mgwnbr_time),
      mean_time_svc    = safe_mean(dd$svc_time),
      mean_time_bar    = safe_mean(dd$bar_time),
      stringsAsFactors = FALSE
    )
  }
)


summary_global_metrics <- split_apply(
  raw_global_metrics,
  group_vars = c("scenario_id", "model", "coef"),
  fun = function(dd) {
    
    meta <- first_meta_from_df(dd)
    
    data.frame(
      meta,
      model = dd$model[1],
      coef  = dd$coef[1],
      n     = nrow(dd),
      
      mean_bias   = safe_mean(dd$bias),
      mean_sd_err = safe_mean(dd$sd_err),
      
      mean_rmse   = safe_mean(dd$rmse),
      sd_rmse     = safe_sd(dd$rmse),
      mcse_rmse   = mcse_mean(dd$rmse),
      median_rmse = safe_median(dd$rmse),
      q025_rmse   = q025(dd$rmse),
      q975_rmse   = q975(dd$rmse),
      
      mean_mae = safe_mean(dd$mae),
      mean_r2  = safe_mean(dd$r2),
      
      mean_cov95 = safe_mean(dd$cov95),
      sd_cov95   = safe_sd(dd$cov95),
      mcse_cov95 = mcse_mean(dd$cov95),
      
      mean_ci_width   = safe_mean(dd$ci_width),
      median_ci_width = safe_median(dd$ci_width),
      
      mean_calib_ratio   = safe_mean(dd$calib_ratio),
      median_calib_ratio = safe_median(dd$calib_ratio),
      
      stringsAsFactors = FALSE
    )
  }
)

summary_surface_diag <- split_apply(
  raw_surface_diag,
  group_vars = c("scenario_id"),
  fun = function(dd) {
    
    meta <- first_meta_from_df(dd)
    
    data.frame(
      meta,
      n = nrow(dd),
      
      nb_size_use = dd$nb_size_use[1],
      tau_use     = dd$tau_use[1],
      
      mean_sd_b0_bg = safe_mean(dd$sd_b0_bg),
      sd_sd_b0_bg   = safe_sd(dd$sd_b0_bg),
      mean_sd_b1_bg = safe_mean(dd$sd_b1_bg),
      sd_sd_b1_bg   = safe_sd(dd$sd_b1_bg),
      mean_sd_b2_bg = safe_mean(dd$sd_b2_bg),
      sd_sd_b2_bg   = safe_sd(dd$sd_b2_bg),
      
      mean_snr_b0   = safe_mean(dd$snr_b0),
      sd_snr_b0     = safe_sd(dd$snr_b0),
      mean_snr_b1   = safe_mean(dd$snr_b1),
      sd_snr_b1     = safe_sd(dd$snr_b1),
      
      stringsAsFactors = FALSE
    )
  }
)

summary_rmse_ratio_pair <- split_apply(
  raw_comparison_rmse,
  group_vars = c("scenario_id", "pair", "coef"),
  fun = function(dd) {
    
    meta <- first_meta_from_df(dd)
    
    rr  <- dd$rmse_ratio
    rd  <- dd$rmse_diff
    win <- dd$rmse_win_a
    
    data.frame(
      meta,
      pair         = dd$pair[1],
      model_a      = dd$model_a[1],
      model_b      = dd$model_b[1],
      model_a_name = dd$model_a_name[1],
      model_b_name = dd$model_b_name[1],
      coef         = dd$coef[1],
      
      n_both = sum(is.finite(rr)),
      
      mean_ratio   = safe_mean(rr),
      sd_ratio     = safe_sd(rr),
      mcse_ratio   = mcse_mean(rr),
      median_ratio = safe_median(rr),
      q025_ratio   = q025(rr),
      q25_ratio    = q25(rr),
      q75_ratio    = q75(rr),
      q975_ratio   = q975(rr),
      
      mean_rmse_diff   = safe_mean(rd),
      median_rmse_diff = safe_median(rd),
      
      a_rmse_win_prob = safe_prop(win),
      
      winner_by_mean_ratio = ifelse(is.finite(safe_mean(rr)) &&
                                      safe_mean(rr) < 1,
                                    dd$model_a_name[1],
                                    dd$model_b_name[1]),
      winner_by_median_ratio = ifelse(is.finite(safe_median(rr)) &&
                                        safe_median(rr) < 1,
                                      dd$model_a_name[1],
                                      dd$model_b_name[1]),
      
      stringsAsFactors = FALSE
    )
  }
)

summary_ic_pair <- split_apply(
  raw_comparison_ic,
  group_vars = c("scenario_id", "pair", "criterion"),
  fun = function(dd) {
    
    meta <- first_meta_from_df(dd)
    
    dx  <- dd$delta_ic
    win <- dd$ic_win_a
    
    data.frame(
      meta,
      pair         = dd$pair[1],
      model_a      = dd$model_a[1],
      model_b      = dd$model_b[1],
      model_a_name = dd$model_a_name[1],
      model_b_name = dd$model_b_name[1],
      criterion    = dd$criterion[1],
      
      n_both = sum(is.finite(dx)),
      
      mean_delta_ic   = safe_mean(dx),
      sd_delta_ic     = safe_sd(dx),
      mcse_delta_ic   = mcse_mean(dx),
      median_delta_ic = safe_median(dx),
      q025_delta_ic   = q025(dx),
      q25_delta_ic    = q25(dx),
      q75_delta_ic    = q75(dx),
      q975_delta_ic   = q975(dx),
      
      a_ic_win_prob = safe_prop(win),
      
      winner_by_median_delta = ifelse(is.finite(safe_median(dx)) &&
                                        safe_median(dx) < 0,
                                      dd$model_a_name[1],
                                      dd$model_b_name[1]),
      
      stringsAsFactors = FALSE
    )
  }
)

summary_boundary_profile <- split_apply(
  raw_boundary_profile,
  group_vars = c("scenario_id", "model", "coef", "boundary", "bin"),
  fun = function(dd) {
    
    meta <- first_meta_from_df(dd)
    
    data.frame(
      meta,
      model    = dd$model[1],
      coef     = dd$coef[1],
      boundary = dd$boundary[1],
      bin      = dd$bin[1],
      
      n = sum(is.finite(dd$rmse)),
      
      mean_rmse   = safe_mean(dd$rmse),
      sd_rmse     = safe_sd(dd$rmse),
      mcse_rmse   = mcse_mean(dd$rmse),
      median_rmse = safe_median(dd$rmse),
      
      stringsAsFactors = FALSE
    )
  }
)

meta_keys <- c(
  "scenario_id", "kk",
  "scenario_family", "scenario_label",
  "delta", "delta_name", "tau", "nb_size",
  "SNR_b0", "SNR_b1",
  "coef", "boundary", "bin"
)

make_boundary_ratio_pair <- function(pid, pair_info) {
  
  a_df <- raw_boundary_profile[raw_boundary_profile$model == pair_info$a, ]
  b_df <- raw_boundary_profile[raw_boundary_profile$model == pair_info$b, ]
  
  if (!nrow(a_df) || !nrow(b_df)) {
    return(data.frame())
  }
  
  m <- merge(a_df, b_df, by = meta_keys, suffixes = c("_a", "_b"))
  
  if (!nrow(m)) {
    return(data.frame())
  }
  
  data.frame(
    scenario_id     = m$scenario_id,
    kk              = m$kk,
    scenario_family = m$scenario_family,
    scenario_label  = m$scenario_label,
    delta           = m$delta,
    delta_name      = m$delta_name,
    tau             = m$tau,
    nb_size         = m$nb_size,
    SNR_b0          = m$SNR_b0,
    SNR_b1          = m$SNR_b1,
    pair            = pid,
    model_a         = pair_info$a,
    model_b         = pair_info$b,
    model_a_name    = pair_info$a_name,
    model_b_name    = pair_info$b_name,
    coef            = m$coef,
    boundary        = m$boundary,
    bin             = m$bin,
    rmse_a          = m$rmse_a,
    rmse_b          = m$rmse_b,
    rmse_ratio      = m$rmse_a / pmax(m$rmse_b, 1e-12),
    rmse_diff       = m$rmse_a - m$rmse_b,
    stringsAsFactors = FALSE
  )
}

raw_boundary_ratio_pair <- bind_rows_base(
  lapply(names(PAIRS), function(pid) {
    make_boundary_ratio_pair(pid, PAIRS[[pid]])
  })
)

summary_boundary_ratio_pair <- split_apply(
  raw_boundary_ratio_pair,
  group_vars = c("scenario_id", "pair", "coef", "boundary", "bin"),
  fun = function(dd) {
    
    meta <- first_meta_from_df(dd)
    
    rr <- dd$rmse_ratio
    
    data.frame(
      meta,
      pair         = dd$pair[1],
      model_a      = dd$model_a[1],
      model_b      = dd$model_b[1],
      model_a_name = dd$model_a_name[1],
      model_b_name = dd$model_b_name[1],
      coef         = dd$coef[1],
      boundary     = dd$boundary[1],
      bin          = dd$bin[1],
      
      n = sum(is.finite(rr)),
      
      mean_ratio   = safe_mean(rr),
      sd_ratio     = safe_sd(rr),
      mcse_ratio   = mcse_mean(rr),
      median_ratio = safe_median(rr),
      
      mean_rmse_a = safe_mean(dd$rmse_a),
      mean_rmse_b = safe_mean(dd$rmse_b),
      
      winner_by_mean_ratio = ifelse(is.finite(safe_mean(rr)) &&
                                      safe_mean(rr) < 1,
                                    dd$model_a_name[1],
                                    dd$model_b_name[1]),
      
      stringsAsFactors = FALSE
    )
  }
)

summary_count_diag <- split_apply(
  raw_count_diag,
  group_vars = c("scenario_id"),
  fun = function(dd) {
    
    meta <- first_meta_from_df(dd)
    
    data.frame(
      meta,
      n = nrow(dd),
      
      mean_count_mean   = safe_mean(dd$count_mean),
      mean_count_var    = safe_mean(dd$count_var),
      mean_var_mean     = safe_mean(dd$count_var_mean),
      sd_var_mean       = safe_sd(dd$count_var_mean),
      mean_p_zero       = safe_mean(dd$count_p_zero),
      mean_q50          = safe_mean(dd$count_q50),
      mean_q95          = safe_mean(dd$count_q95),
      mean_max          = safe_mean(dd$count_max),
      
      stringsAsFactors = FALSE
    )
  }
)

summary_bandwidth_mgwnbr <- split_apply(
  raw_bandwidth_mgwnbr,
  group_vars = c("scenario_id", "coef"),
  fun = function(dd) {
    
    meta <- first_meta_from_df(dd)
    
    data.frame(
      meta,
      coef = dd$coef[1],
      n    = nrow(dd),
      
      mean_k_mean  = safe_mean(dd$k_mean),
      sd_k_mean    = safe_sd(dd$k_mean),
      mcse_k_mean  = mcse_mean(dd$k_mean),
      mean_k_q025  = safe_mean(dd$k_q025),
      mean_k_q975  = safe_mean(dd$k_q975),
      mean_bw_mean = safe_mean(dd$bw_mean),
      
      stringsAsFactors = FALSE
    )
  }
)

summary_spde_hyperpar <- split_apply(
  raw_spde_hyperpar,
  group_vars = c("scenario_id", "model", "coef"),
  fun = function(dd) {
    
    meta <- first_meta_from_df(dd)
    
    data.frame(
      meta,
      model = dd$model[1],
      coef  = dd$coef[1],
      n     = nrow(dd),
      
      mean_range_mean  = safe_mean(dd$range_mean),
      sd_range_mean    = safe_sd(dd$range_mean),
      mcse_range_mean  = mcse_mean(dd$range_mean),
      mean_range_q025  = safe_mean(dd$range_q025),
      mean_range_q975  = safe_mean(dd$range_q975),
      
      mean_sigma_mean  = safe_mean(dd$sigma_mean),
      sd_sigma_mean    = safe_sd(dd$sigma_mean),
      mcse_sigma_mean  = mcse_mean(dd$sigma_mean),
      mean_sigma_q025  = safe_mean(dd$sigma_q025),
      mean_sigma_q975  = safe_mean(dd$sigma_q975),
      
      stringsAsFactors = FALSE
    )
  }
)

save(
  scenario_table,
  
  raw_fit_status,
  raw_surface_diag,
  raw_global_metrics,
  raw_ic_by_model,
  raw_comparison_rmse,
  raw_comparison_ic,
  raw_boundary_profile,
  raw_boundary_ratio_pair,
  raw_count_diag,
  raw_bandwidth_mgwnbr,
  raw_spde_hyperpar,
  
  summary_fit_status,
  summary_surface_diag,
  summary_global_metrics,
  summary_rmse_ratio_pair,
  summary_ic_pair,
  summary_boundary_profile,
  summary_boundary_ratio_pair,
  summary_count_diag,
  summary_bandwidth_mgwnbr,
  summary_spde_hyperpar,
  
  file = file.path(summary_dir, "sim_summary_master_v2.RData")
)

# ================================================================
# PART 6: Plots
# ================================================================

coef_labels <- c(
  "b0" = expression(beta[0]),
  "b1" = expression(beta[1]),
  "b2" = expression(beta[2])
)

bin_levels <- c("[0,1)", "[1,2)", "[2,4)", "[4,8)", "[8,Inf)")

core_levels <- c(
  "S_base",
  "T_d05", "T_d10", "T_d15",
  "H_d05", "H_d10", "H_d15", "H_d25"
)

core_labels <- c(
  "S_base" = "Smooth",
  "T_d05"  = "Soft d=0.5",
  "T_d10"  = "Soft d=1.0",
  "T_d15"  = "Soft d=1.5",
  "H_d05"  = "Hard d=0.5",
  "H_d10"  = "Hard d=1.0",
  "H_d15"  = "Hard d=1.5",
  "H_d25"  = "Hard d=2.5"
)

pair_labels <- c(
  "mg_vs_svc"  = "MGWNBR / SVC-NBR",
  "mg_vs_bar"  = "MGWNBR / BAR-NBR",
  "bar_vs_svc" = "BAR-NBR / SVC-NBR"
)

criterion_labels <- c(
  "dic" = "DIC",
  "waic" = "WAIC",
  "lcpo" = "LCPO"
)

model_labels <- c(
  "mgwnbr" = "MGWNBR",
  "svc"    = "SVC-NBR",
  "bar"    = "BAR-NBR"
)

theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = base_size + 1),
      axis.text = element_text(size = base_size),
      strip.text = element_text(size = base_size, face = "bold"),
      strip.background = element_rect(fill = "grey92", colour = "grey30"),
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size - 1),
      plot.title = element_text(size = base_size + 2, face = "bold"),
      plot.subtitle = element_text(size = base_size),
      plot.caption = element_text(size = base_size - 2, hjust = 0),
      plot.margin = margin(8, 8, 8, 8)
    )
}

save_plot <- function(p, name, width = 8, height = 5.5, dpi = 320) {
  
  png_file <- file.path(figure_dir, paste0(name, ".png"))
  pdf_file <- file.path(figure_dir, paste0(name, ".pdf"))
  
  ggsave(filename = png_file, plot = p,
         width = width, height = height, dpi = dpi, bg = "white")
  ggsave(filename = pdf_file, plot = p,
         width = width, height = height, bg = "white")
  
  cat(sprintf("  Saved: %s\n", name))
}

# Ordered levels used by several figures
summary_rmse_ratio_pair$coef <- factor(
  summary_rmse_ratio_pair$coef, levels = c("b0", "b1", "b2")
)
summary_global_metrics$coef <- factor(
  summary_global_metrics$coef, levels = c("b0", "b1", "b2")
)
summary_global_metrics$model <- factor(
  summary_global_metrics$model, levels = c("mgwnbr", "svc", "bar")
)


################ Figure 1 #######################################
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(viridis)
library(sf)
library(grid)
library(scales)

load("sim_fixed_master_v2.RData")

plot_df_list <- lapply(names(beta_true_list), function(sid) {
  bt <- beta_true_list[[sid]]
  data.frame(
    scenario_id = sid,
    scenario_family = bt$scenario_family,
    scenario_label = bt$scenario_label,
    delta = bt$delta,
    delta_name = bt$delta_name,
    unit_id = seq_len(N_LOC),
    east = coords[, 1],
    north = coords[, 2],
    beta0 = bt$beta0,
    beta1 = bt$beta1,
    beta2 = bt$beta2
  )
})

plot_df <- bind_rows(plot_df_list)

# Make ordered scenario labels
plot_df$scenario_id <- factor(
  plot_df$scenario_id,
  levels = scenario_table$scenario_id
)

plot_long <- plot_df %>%
  pivot_longer(
    cols = c(beta0, beta1, beta2),
    names_to = "coef",
    values_to = "value"
  ) %>%
  mutate(
    coef = factor(coef, levels = c("beta0", "beta1", "beta2")),
    scenario_id = factor(scenario_id, levels = scenario_table$scenario_id)
  )

p_true <- ggplot(plot_long, aes(x = east, y = north, fill = value)) +
  geom_raster() +
  facet_grid(coef ~ scenario_id) +
  coord_equal() +
  scale_fill_viridis_c(option = "viridis") +
  labs(
    x = "East",
    y = "North",
    fill = "Value"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text = element_blank(),
    axis.title = element_text(size = 10),
    panel.grid = element_blank(),
    strip.text.x = element_text(size = 9, face = "bold"),
    strip.text.y = element_text(size = 9, face = "bold")
  )

print(p_true)

################ Figure 2 #######################################
load("sim_summary_master_v2.RData")

f3_df <- summary_rmse_ratio_pair[
  summary_rmse_ratio_pair$scenario_id %in% core_levels,
]
f3_df$scenario_label <- factor(
  core_labels[f3_df$scenario_id],
  levels = core_labels[core_levels]
)
f3_df$log2_mean_ratio <- log2(f3_df)
f3_df$ratio_label <- formatC(f3_df$median_ratio, format = "f", digits = 2)
f3_df$pair <- factor(f3_df$pair, levels = c("mg_vs_svc", "mg_vs_bar",
                                            "bar_vs_svc"))

if (nrow(f3_df)) {
  
  p_f3 <- ggplot(
    f3_df,
    aes(x = scenario_label, y = coef, fill = log2_mean_ratio)
  ) +
    geom_tile(color = "white", linewidth = 0.6) +
    geom_text(aes(label = ratio_label), size = 3.2, color = "black") +
    facet_wrap(
      ~ pair, ncol = 1,
      labeller = labeller(pair = pair_labels)
    ) +
    scale_y_discrete(labels = coef_labels) +
    scale_fill_gradient2(
      name = "log2(RMSE ratio)",
      low = "#2166AC", mid = "white", high = "#B2182B",
      midpoint = 0,
      limits = c(
        -max(abs(f3_df$log2_mean_ratio), na.rm = TRUE),
        max(abs(f3_df$log2_mean_ratio), na.rm = TRUE)
      ),
      oob = scales::squish
    ) +
    labs(
      title = "Global coefficient recovery: RMSE ratio",
      subtitle = "Blue favours model A of the pair; red favours model B. Below one favours the numerator model.",
      x = "Scenario",
      y = "Coefficient"
    ) +
    theme_pub(12) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.position = "right"
    )
  
  save_plot(
    p_f3,
    "fig03_global_rmse_ratio_heatmap_pairs",
    width = 9.5, height = 10
  )
}

################ Figure 3 #######################################
f5_df <- summary_ic_pair[
  summary_ic_pair$pair == "mg_vs_svc" &
    summary_ic_pair$scenario_id %in% core_levels,
]
f5_df$scenario_label <- factor(
  core_labels[f5_df$scenario_id],
  levels = core_labels[core_levels]
)
f5_df$criterion <- factor(f5_df$criterion, levels = c("dic", "waic", "lcpo"))
f5_df$cell_label <- formatC(f5_df$median_delta_ic, format = "f", digits = 1)
f5_df$signed_log <- sign(f5_df$median_delta_ic) *
  log10(1 + abs(f5_df$median_delta_ic))

if (nrow(f5_df)) {
  
  p_f5 <- ggplot(
    f5_df,
    aes(x = scenario_label, y = criterion, fill = signed_log)
  ) +
    geom_tile(color = "white", linewidth = 0.6) +
    geom_text(aes(label = cell_label), size = 3.2, color = "black") +
    scale_y_discrete(labels = criterion_labels) +
    scale_fill_gradient2(
      name = "signed log((IC))",
      low = "#2166AC", mid = "white", high = "#B2182B",
      midpoint = 0,
      limits = c(
        -max(abs(f5_df$signed_log), na.rm = TRUE),
        max(abs(f5_df$signed_log), na.rm = TRUE)
      ),
      oob = scales::squish
    ) +
    labs(
      title = "Information-criterion comparison: MGWNBR vs SVC-NBR",
      subtitle = "Median difference IC(MGWNBR) - IC(SVC-NBR); negative values favour MGWNBR",
      x = "Scenario",
      y = "Criterion"
    ) +
    theme_pub(12) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.position = "right"
    )
  
  save_plot(
    p_f5,
    "fig05_ic_heatmap_mg_vs_svc",
    width = 9.5, height = 4.5
  )
}


################ Figure 4 #######################################

summary_boundary_ratio_pair$coef_boundary <- paste(
  summary_boundary_ratio_pair$coef, "/",
  summary_boundary_ratio_pair$boundary
)

f4_df <- summary_boundary_ratio_pair[
  summary_boundary_ratio_pair$scenario_id %in% c("H_d05", "H_d10", "H_d15", "H_d25") &
    summary_boundary_ratio_pair$pair %in% c("mg_vs_svc", "bar_vs_svc") &
    summary_boundary_ratio_pair$coef_boundary %in% c("b0 / vh", "b1 / diag"),
]

if (nrow(f4_df)) {
  
  f4_df$bin <- factor(f4_df$bin, levels = bin_levels)
  f4_df$scenario_label <- factor(
    core_labels[f4_df$scenario_id],
    levels = core_labels[c("H_d05", "H_d10", "H_d15", "H_d25")]
  )
  f4_df$pair <- factor(f4_df$pair,
                       levels = c("mg_vs_svc", "bar_vs_svc"))
  f4_df$coef_boundary_label <- factor(
    ifelse(f4_df$coef_boundary == "b0 / vh",
           "beta0 near vertical/horizontal boundary",
           "beta1 near diagonal boundary"),
    levels = c("beta0 near vertical/horizontal boundary",
               "beta1 near diagonal boundary")
  )
  
  p_f4 <- ggplot(
    f4_df,
    aes(x = bin, y = median_ratio, group = pair, color = pair)
  ) +
    geom_hline(
      yintercept = 1, linetype = "dashed",
      linewidth = 0.6, color = "grey30"
    ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.0) +
    facet_grid(
      coef_boundary_label ~ scenario_label,
      scales = "free_y"
    ) +
    scale_y_continuous(
      trans = "log10",
      breaks = c(0.5, 0.75, 1, 1.25, 1.5, 2, 2.5),
      labels = c("0.5", "0.75", "1", "1.25", "1.5", "2", "2.5")
    ) +
    scale_color_manual(
      name = "Pair",
      values = c("mg_vs_svc" = "#1F78B4",
                 "bar_vs_svc" = "#33A02C"),
      labels = pair_labels
    ) +
    labs(
      title = "Boundary-distance RMSE ratio under hard discontinuities",
      subtitle = "MGWNBR improves recovery near boundaries (below one); BAR-NBR is the oracle-barrier reference",
      x = "Distance to discontinuity boundary",
      y = "Median RMSE ratio"
    ) +
    theme_pub(12) +
    theme(legend.position = "top")
  
  save_plot(
    p_f4,
    "fig04_boundary_ratio_mg_vs_svc_and_bar_vs_svc",
    width = 12, height = 7.5
  )
}

################ Figure A1-A2 #######################################

f7_rep <- "H_d10"
f7_df <- raw_surface_diag[raw_surface_diag$scenario_id == f7_rep, ]

if (nrow(f7_df)) {
  
  sd_stack <- data.frame(
    coef = rep(c("b0", "b1", "b2"), each = nrow(f7_df)),
    value = c(f7_df$sd_b0_bg, f7_df$sd_b1_bg, f7_df$sd_b2_bg)
  )
  snr_stack <- data.frame(
    coef = rep(c("b0", "b1"), each = nrow(f7_df)),
    value = c(f7_df$snr_b0, f7_df$snr_b1)
  )
  
  p_sd <- ggplot(sd_stack, aes(x = coef, y = value)) +
    geom_violin(fill = "grey80", color = "grey30") +
    geom_boxplot(width = 0.2, outlier.size = 0.8) +
    scale_x_discrete(labels = coef_labels) +
    labs(
      title = "Realised background SD across 200 independent draws",
      subtitle = paste0("Scenario ", f7_rep,
                        "; each replicate uses its own Matern realisation"),
      x = "Coefficient",
      y = "sd of background surface"
    ) +
    theme_pub(12)
  
  p_snr <- ggplot(snr_stack, aes(x = coef, y = value)) +
    geom_violin(fill = "grey80", color = "grey30") +
    geom_boxplot(width = 0.2, outlier.size = 0.8) +
    scale_x_discrete(labels = coef_labels) +
    labs(
      title = "Realised SNR across 200 independent draws",
      subtitle = paste0("Scenario ", f7_rep,
                        "; SNR = delta x sd(jump) / sd(background)"),
      x = "Coefficient",
      y = "Signal-to-noise ratio"
    ) +
    theme_pub(12)
  
  save_plot(p_sd, "fig07a_surface_sd_draws", width = 6, height = 4.5)
  save_plot(p_snr, "fig07b_surface_snr_draws", width = 6, height = 4.5)
}

################ Figure B1 #######################################
tau_df <- summary_rmse_ratio_pair[
  summary_rmse_ratio_pair$pair == "bar_vs_svc" &
    summary_rmse_ratio_pair$scenario_id %in%
    c("T_d10_t05", "T_d10", "T_d10_t20", "T_d10_t30"),
]

if (nrow(tau_df)) {
  
  tau_df$coef_label <- coef_labels[as.character(tau_df$coef)]
  
  p_f1 <- ggplot(
    tau_df,
    aes(x = tau, y = mean_ratio, group = coef, color = coef)
  ) +
    geom_hline(
      yintercept = 1, linetype = "dashed",
      linewidth = 0.6, color = "grey30"
    ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.4) +
    geom_errorbar(
      aes(ymin = mean_ratio - 1.96 * mcse_ratio,
          ymax = mean_ratio + 1.96 * mcse_ratio),
      width = 0.12, linewidth = 0.5
    ) +
    scale_x_continuous(
      breaks = c(0.5, 1, 2, 3),
      labels = c("0.5", "1.0", "2.0", "3.0")
    ) +
    scale_color_manual(
      name = "Coefficient",
      values = c("b0" = "#1F78B4", "b1" = "#B2DF8A",
                 "b2" = "#E31A1C"),
      labels = coef_labels
    ) +
    labs(
      title = "Transition-width sensitivity of the barrier-model advantage",
      subtitle = "RMSE ratio of BAR-NBR over SVC-NBR at delta = 1.0; below one favours BAR-NBR",
      x = expression(paste("Transition width ", tau)),
      y = "Mean RMSE ratio: BAR-NBR / SVC-NBR"
    ) +
    theme_pub(12) +
    theme(legend.position = "right")
  
  save_plot(
    p_f1,
    "fig01_tau_sensitivity_bar_vs_svc",
    width = 7.5, height = 5
  )
}


################ Figure B2 #######################################
od_parents <- c("S_base", "T_d10", "H_d10")
od_df <- summary_rmse_ratio_pair[
  summary_rmse_ratio_pair$pair %in% c("mg_vs_svc", "bar_vs_svc") &
    summary_rmse_ratio_pair$scenario_id %in% c(
      od_parents,
      paste0(od_parents, "_s02"),
      paste0(od_parents, "_s16")
    ),
]

if (nrow(od_df)) {
  
  # Parent scenario label without the size suffix
  od_df$parent <- sub("_s02$|_s16$", "", od_df$scenario_id)
  od_df$parent_label <- factor(
    core_labels[od_df$parent],
    levels = core_labels[od_parents]
  )
  od_df$size_f <- factor(
    od_df$nb_size,
    levels = c(2, 8, 16),
    labels = c("size = 2", "size = 8", "size = 16")
  )
  
  p_f2 <- ggplot(
    od_df,
    aes(x = size_f, y = mean_ratio, group = coef, color = coef)
  ) +
    geom_hline(
      yintercept = 1, linetype = "dashed",
      linewidth = 0.5, color = "grey60"
    ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    facet_grid(
      pair ~ parent_label,
      labeller = labeller(pair = pair_labels)
    ) +
    scale_color_manual(
      name = "Coefficient",
      values = c("b0" = "#1F78B4", "b1" = "#B2DF8A",
                 "b2" = "#E31A1C"),
      labels = coef_labels
    ) +
    labs(
      title = "Overdispersion sensitivity of pairwise RMSE ratios",
      subtitle = "Conclusions are stable across NB size 2 (strong), 8 (baseline) and 16 (weak)",
      x = "Negative binomial size",
      y = "Mean RMSE ratio"
    ) +
    theme_pub(12) +
    theme(
      axis.text.x = element_text(angle = 20, hjust = 1),
      legend.position = "right"
    )
  
  save_plot(
    p_f2,
    "fig02_overdispersion_sensitivity",
    width = 10, height = 6.5
  )
}

############## Table C1 ######################

d <- summary_ic_pair

main8 <- c("S_base","T_d05","T_d10","T_d15","H_d05","H_d10","H_d15","H_d25")
lcpo <- d[d$pair == "mg_vs_svc" & d$criterion == "lcpo" &
            d$scenario_id %in% main8,
          c("scenario_id", "median_delta_ic", "a_ic_win_prob")]
lcpo$median_delta_ic <- round(lcpo$median_delta_ic, 3)
lcpo$win_prob        <- round(lcpo$a_ic_win_prob, 2)
print(lcpo[, c("scenario_id", "median_delta_ic", "win_prob")])


########### Table D1 ####################
# 模拟时间：全 17 场景平均
fs <- summary_fit_status
sim <- round(c(
  mgwnbr = mean(fs$mean_time_mgwnbr),
  svc    = mean(fs$mean_time_svc),
  bar    = mean(fs$mean_time_bar)
), 1)


######### Table E1 ##################
g <- summary_global_metrics

g1 <- g[g$scenario_id == "S_base",
        c("model", "coef", "mean_cov95", "mean_ci_width", "mean_calib_ratio")]
g1[, c("mean_cov95","mean_ci_width","mean_calib_ratio")] <-
  round(g1[, c("mean_cov95","mean_ci_width","mean_calib_ratio")], 3)
g1 <- g1[order(g1$model, g1$coef), ]
print(g1)

######### Table E2 ##################
# MGWNBR
bw <- summary_bandwidth_mgwnbr
bw_s <- bw[bw$scenario_id == "S_base", ]
mg <- data.frame(
  coef    = bw_s$coef,
  k_mean  = round(bw_s$mean_k_mean, 1),
  k_q025  = round(bw_s$mean_k_q025, 1),
  k_q975  = round(bw_s$mean_k_q975, 1),
  bw_km   = round(bw_s$mean_bw_mean, 2)
)

# SVC-NBR：range + marginal sigma
hp <- summary_spde_hyperpar
hp_s <- hp[hp$scenario_id == "S_base" & hp$model == "svc", ]
svc <- data.frame(
  coef       = hp_s$coef,
  range_mean = round(hp_s$mean_range_mean, 1),
  range_q025 = round(hp_s$mean_range_q025, 1),
  range_q975 = round(hp_s$mean_range_q975, 1),
  sig_mean   = round(hp_s$mean_sigma_mean, 2),
  sig_q025   = round(hp_s$mean_sigma_q025, 2),
  sig_q975   = round(hp_s$mean_sigma_q975, 2)
)

print(mg)
print(svc)


# ================================================================
# SECTION 4: Prior sensitivity
#  Prior-sensitivity worker for MGWNBR
#
#  ONLY fits MGWNBR, but reuses the exact
#  same data as the v2 base run (same kk + scenario_id -> same
#  surface draws + same observation seed), so any difference vs.
#  base is attributable purely to the prior perturbation.
#
#  Usage:
#    Rscript 02_sim_rep_prior.R <kk> <scenario_id> <prior_variant> <force_rerun>
#
#  prior_variant: base | pc_loose | pc_sharp | k_free | k_sharp
#
#  Output:
#    results_prior/<prior_variant>/<scenario_id>/<kk>.RData
#
#  Perturbations (only MGWNBR spatial prior):
#    pc_loose : LAMBDA_B*  x 0.5   (weaker PC shrinkage on latent SD)
#    pc_sharp : LAMBDA_B*  x 2     (stronger PC shrinkage)
#    k_free   : K_SHAPE x 0.5, K_MIN -> 5/8/4    (looser k prior)
#    k_sharp  : K_SHAPE x 2,   K_MIN -> 30/40/24 (tighter k prior)
#
#  K_RATE is recomputed as K_CTR*(K_SHAPE+1) so the k-prior mode
#  stays at K_CTR for all k variants.
# ================================================================
Sys.setlocale("LC_ALL", "C")

if (dir.exists("~/rlibs")) {
  .libPaths("~/rlibs")
}

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4L) {
  stop("Usage: Rscript 02_sim_rep_prior.R <kk> <scenario_id> <prior_variant> <force_rerun>")
}

kk            <- as.integer(args[1])
scenario_id   <- as.character(args[2])
prior_variant <- as.character(args[3])
force_rerun   <- as.integer(args[4])

VALID_VARIANTS <- c("base", "pc_loose", "pc_sharp", "k_free", "k_sharp")
if (!prior_variant %in% VALID_VARIANTS) {
  stop(sprintf("Invalid prior_variant '%s'. Valid: %s",
               prior_variant, paste(VALID_VARIANTS, collapse = ", ")))
}

suppressPackageStartupMessages({
  library(INLA)
  library(Matrix)
  library(MASS)
})

inla.setOption(num.threads = "4:1")
try(inla.setOption(smtp = "taucs"), silent = TRUE)


setup_file <- "sim_fixed_master_v2.RData"

if (!file.exists(setup_file)) {
  stop(sprintf("Cannot find setup file: %s", setup_file))
}

load(setup_file)

valid_scenarios <- scenario_table$scenario_id
if (!scenario_id %in% valid_scenarios) {
  stop(sprintf("Invalid scenario_id: %s", scenario_id))
}

scenario_info <- scenario_table[scenario_table$scenario_id == scenario_id, ]
beta_true_obj <- beta_true_list[[scenario_id]]

nb_size_use <- if (!is.null(scenario_info$nb_size) &&
                   !is.na(scenario_info$nb_size)) {
  as.numeric(scenario_info$nb_size)
} else {
  NB_SIZE
}

tau_use <- scenario_info$tau

out_root <- "results_prior"
out_dir  <- file.path(out_root, prior_variant, scenario_id)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(out_dir, sprintf("%d.RData", kk))

if (force_rerun == 0L && file.exists(out_file)) {
  cat(sprintf("[Skip] Output exists: %s\n", out_file))
  quit(status = 0L)
}

### Prior perturbation ###
base_prior <- list(
  LAMBDA = c(b0 = LAMBDA_B0, b1 = LAMBDA_B1, b2 = LAMBDA_B2),
  TH1    = c(b0 = TH1_B0,    b1 = TH1_B1,    b2 = TH1_B2),
  KSHAPE = c(b0 = B0_KSHAPE, b1 = B1_KSHAPE, b2 = B2_KSHAPE),
  KMIN   = c(b0 = K_MIN_B0,  b1 = K_MIN_B1,  b2 = K_MIN_B2),
  KCTR   = c(b0 = K0_CTR,    b1 = K1_CTR,    b2 = K2_CTR)
)

if (prior_variant == "pc_loose") {
  LAMBDA_B0 <- LAMBDA_B0 * 0.5
  LAMBDA_B1 <- LAMBDA_B1 * 0.5
  LAMBDA_B2 <- LAMBDA_B2 * 0.5
} else if (prior_variant == "pc_sharp") {
  LAMBDA_B0 <- LAMBDA_B0 * 2
  LAMBDA_B1 <- LAMBDA_B1 * 2
  LAMBDA_B2 <- LAMBDA_B2 * 2
} else if (prior_variant == "k_free") {
  B0_KSHAPE <- B0_KSHAPE * 0.5
  B1_KSHAPE <- B1_KSHAPE * 0.5
  B2_KSHAPE <- B2_KSHAPE * 0.5
  K_MIN_B0 <- 5L
  K_MIN_B1 <- 8L
  K_MIN_B2 <- 4L
} else if (prior_variant == "k_sharp") {
  B0_KSHAPE <- B0_KSHAPE * 2
  B1_KSHAPE <- B1_KSHAPE * 2
  B2_KSHAPE <- B2_KSHAPE * 2
  K_MIN_B0 <- 30L
  K_MIN_B1 <- 40L
  K_MIN_B2 <- 24L
}

# PC prior: TH1 tracks LAMBDA (initial value for log-tau)
TH1_B0 <- 2 * log(LAMBDA_B0)
TH1_B1 <- 2 * log(LAMBDA_B1)
TH1_B2 <- 2 * log(LAMBDA_B2)

# k prior: K_RATE tracks K_SHAPE so prior mode stays at K_CTR
K0_RATE <- K0_CTR * (B0_KSHAPE + 1)
K1_RATE <- K1_CTR * (B1_KSHAPE + 1)
K2_RATE <- K2_CTR * (B2_KSHAPE + 1)

perturbed_prior <- list(
  LAMBDA = c(b0 = LAMBDA_B0, b1 = LAMBDA_B1, b2 = LAMBDA_B2),
  TH1    = c(b0 = TH1_B0,    b1 = TH1_B1,    b2 = TH1_B2),
  KSHAPE = c(b0 = B0_KSHAPE, b1 = B1_KSHAPE, b2 = B2_KSHAPE),
  KMIN   = c(b0 = K_MIN_B0,  b1 = K_MIN_B1,  b2 = K_MIN_B2),
  KCTR   = c(b0 = K0_CTR,    b1 = K1_CTR,    b2 = K2_CTR),
  KRATE  = c(b0 = K0_RATE,   b1 = K1_RATE,   b2 = K2_RATE)
)

### Helper ####
mk_constr_n <- function(nn) {
  list(A = matrix(1, 1, nn), e = 0)
}

safe_fixed_mean <- function(fe, nm) {
  if (is.null(fe) || !nm %in% rownames(fe)) return(0)
  fe[nm, "mean"]
}

calc_metrics <- function(est, true, lo, hi) {
  err <- est - true
  bias   <- mean(err, na.rm = TRUE)
  sd_err <- sd(err, na.rm = TRUE)
  rmse   <- sqrt(mean(err^2, na.rm = TRUE))
  mae    <- mean(abs(err), na.rm = TRUE)
  r2 <- if (var(true, na.rm = TRUE) < 1e-10) NA_real_ else
    1 - sum((est - true)^2, na.rm = TRUE) /
    sum((true - mean(true, na.rm = TRUE))^2, na.rm = TRUE)
  cov95 <- mean(true >= lo & true <= hi, na.rm = TRUE)
  ci_w  <- mean(hi - lo, na.rm = TRUE)
  calib <- if (!is.finite(rmse) || rmse <= 1e-12) NA_real_ else
    mean((hi - lo) / (2 * 1.96), na.rm = TRUE) / rmse
  list(bias = bias, sd_err = sd_err, rmse = rmse, mae = mae, r2 = r2,
       cov95 = cov95, ci_width = ci_w, calib_ratio = calib)
}

bnd_rmse <- function(err_vec, mask) {
  near_rmse <- sqrt(mean(err_vec[mask]^2, na.rm = TRUE))
  far_rmse  <- sqrt(mean(err_vec[!mask]^2, na.rm = TRUE))
  list(near = near_rmse, far = far_rmse,
       ratio = near_rmse / max(far_rmse, 1e-8))
}

bnd_profile <- function(err_vec, dist_vec,
                        breaks = BND_BREAKS, labels = BND_LABELS) {
  cuts <- cut(dist_vec, breaks = breaks, labels = labels,
              right = FALSE, include.lowest = TRUE)
  out <- tapply(err_vec^2, cuts, function(x) sqrt(mean(x, na.rm = TRUE)))
  out_full <- setNames(rep(NA_real_, length(labels)), labels)
  out_full[names(out)] <- as.numeric(out)
  out_full
}

get_theta2 <- function(hp, tag) {
  if (is.null(hp) || nrow(hp) == 0L) {
    return(list(k_mean = NA_real_, k_q025 = NA_real_,
                k_q975 = NA_real_, bw_mean = NA_real_))
  }
  row <- grep(sprintf("Theta2.*%s", tag), rownames(hp), ignore.case = TRUE)
  if (!length(row)) {
    return(list(k_mean = NA_real_, k_q025 = NA_real_,
                k_q975 = NA_real_, bw_mean = NA_real_))
  }
  rr <- row[1]
  k_mean <- exp(hp[rr, "mean"])
  k_q025 <- exp(hp[rr, "0.025quant"])
  k_q975 <- exp(hp[rr, "0.975quant"])
  ki <- max(1L, min(round(k_mean), length(med_bw_at_k_vec)))
  list(k_mean = k_mean, k_q025 = k_q025, k_q975 = k_q975,
       bw_mean = med_bw_at_k_vec[ki])
}

get_lcpo <- function(fit) {
  if (is.null(fit$cpo) || is.null(fit$cpo$cpo)) return(NA_real_)
  cpo_v <- fit$cpo$cpo
  valid <- cpo_v > 0 & is.finite(cpo_v) & !is.na(cpo_v)
  if (!sum(valid)) NA_real_ else -mean(log(cpo_v[valid]))
}

get_nb_size <- function(hp) {
  if (is.null(hp) || nrow(hp) == 0L) return(NA_real_)
  nb_row <- grep("size|nbinom|overdispersion", rownames(hp), ignore.case = TRUE)
  if (!length(nb_row)) NA_real_ else hp[nb_row[1], "mean"]
}

get_ic <- function(fit) {
  list(
    dic  = if (!is.null(fit$dic) && !is.null(fit$dic$dic)) fit$dic$dic else NA_real_,
    waic = if (!is.null(fit$waic) && !is.null(fit$waic$waic)) fit$waic$waic else NA_real_,
    lcpo = get_lcpo(fit),
    mlik = if (!is.null(fit$mlik)) as.numeric(fit$mlik[1, 1]) else NA_real_
  )
}


### MGWNBR ####
inla.rgeneric.mgwnbr.master <- function(
    cmd = c("graph", "Q", "mu", "initial",
            "log.norm.const", "log.prior", "quit"),
    theta = NULL) {
  
  envir <- parent.env(environment())
  
  itp <- function() {
    tau <- exp(max(min(theta[1L], 12.0), -4.0))
    k_raw <- exp(max(min(theta[2L], log(K_MAX)), log(K_MIN)))
    list(tau = tau, k = k_raw)
  }
  
  graph <- function() {
    K_G <- min(K_PRE_G, 60L)
    i_idx <- rep(seq_len(n_g), each = K_G)
    j_idx <- as.vector(t(KNN_IDX_G[, seq_len(K_G)]))
    all_i <- c(i_idx, j_idx, seq_len(n_g))
    all_j <- c(j_idx, i_idx, seq_len(n_g))
    G <- Matrix::sparseMatrix(i = all_i, j = all_j, x = 1.0,
                              dims = c(n_g, n_g), use.last.ij = TRUE)
    as(as(G, "generalMatrix"), "dgCMatrix")
  }
  
  Q <- function() {
    p <- itp()
    k_lo <- min(max(1L, floor(p$k)), K_PRE_G)
    k_hi <- min(max(1L, ceiling(p$k)), K_PRE_G)
    al   <- p$k - k_lo
    bw_lo <- KNN_D_G[k_lo, ]
    bw_hi <- KNN_D_G[k_hi, ]
    b_vec <- pmax((1.0 - al) * bw_lo + al * bw_hi, 1e-4)
    K_USE <- min(K_PRE_G, max(ceiling(p$k) + 8L, 25L))
    i_idx  <- rep(seq_len(n_g), each = K_USE)
    j_idx  <- as.vector(t(KNN_IDX_G[, seq_len(K_USE)]))
    d_vals <- as.vector(t(KNN_D_G[seq_len(K_USE), ]))
    b_src  <- rep(b_vec, each = K_USE)
    w_vals <- exp(-d_vals^2 / (2.0 * b_src^2))
    w_vals[!is.finite(w_vals)] <- 0.0
    w_vals[w_vals < 1e-7]      <- 0.0
    W_sp <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = w_vals,
                                 dims = c(n_g, n_g), use.last.ij = FALSE)
    W_sym <- (W_sp + Matrix::t(W_sp)) / 2.0
    rs <- Matrix::rowSums(W_sym)
    nug <- p$tau * max(rs, 1.0) * 1e-2 + 1e-6
    Q_out <- p$tau * (Matrix::Diagonal(x = rs) - W_sym) +
      nug * Matrix::Diagonal(n_g)
    as(as(Q_out, "CsparseMatrix"), "dgCMatrix")
  }
  
  mu <- function() rep(0.0, n_g)
  
  log.norm.const <- function() numeric(0)
  
  log.prior <- function() {
    tau <- exp(theta[1L])
    if (!is.finite(tau) || tau <= 0) return(-1e10)
    sigma <- 1.0 / sqrt(tau)
    lp_tau <- log(LAMBDA_G / 2) - theta[1L] / 2 - LAMBDA_G * sigma
    lp_k <- -(K_SHAPE_G + 1) * theta[2L] - K_RATE_G * exp(-theta[2L])
    lp <- lp_tau + lp_k
    if (!is.finite(lp)) return(-1e10)
    lp
  }
  
  initial <- function() c(TH1_INIT_G, log(K_CTR_G))
  
  quit <- function() invisible()
  
  if (!length(theta) || is.null(theta)) theta <- initial()
  do.call(match.arg(cmd), args = list())
}

mk_model_mg <- function(th1, k_ctr, k_min, k_shape, k_rate, lam) {
  inla.rgeneric.define(
    inla.rgeneric.mgwnbr.master,
    n_g        = N_LOC,
    KNN_IDX_G  = knn_idx_mat,
    KNN_D_G    = t(D_knn_mat),
    K_PRE_G    = K_PRE,
    TH1_INIT_G = th1,
    K_CTR_G    = k_ctr,
    K_MIN      = k_min,
    K_MAX      = K_MAX,
    K_SHAPE_G  = k_shape,
    K_RATE_G   = k_rate,
    LAMBDA_G   = lam
  )
}

fit_mgwnbr_robust <- function(f, data_df, nb_prior, verbose = FALSE) {
  strategies <- list(
    list(tag = "Gaussian+EB",
         ci  = list(strategy = "gaussian", int.strategy = "eb",
                    diagonal = 1.0, h = 0.01, tolerance = 1e-3),
         full = FALSE),
    list(tag = "SimpLaplace+EB",
         ci  = list(strategy = "simplified.laplace", int.strategy = "eb",
                    diagonal = 1e-2, h = 8e-3, tolerance = 1e-4),
         full = TRUE),
    list(tag = "SimpLaplace+EB_safe",
         ci  = list(strategy = "simplified.laplace", int.strategy = "eb",
                    diagonal = 0.1, h = 0.02, tolerance = 1e-3),
         full = TRUE)
  )
  
  theta_mode <- NULL
  m_final    <- NULL
  fit_log    <- list()
  
  for (s in strategies) {
    cat(sprintf("  -> MGWNBR strategy: %s\n", s$tag))
    ctrl_mode <- if (!is.null(theta_mode)) {
      list(theta = theta_mode, restart = TRUE)
    } else {
      list(result = NULL)
    }
    m_try <- tryCatch(
      inla(f, family = "nbinomial", data = data_df, safe = TRUE,
           control.family = nb_prior,
           control.predictor = list(compute = s$full),
           control.compute = if (s$full) {
             list(dic = TRUE, waic = TRUE, cpo = TRUE, mlik = TRUE)
           } else {
             list(dic = FALSE, waic = FALSE, cpo = FALSE, mlik = FALSE)
           },
           control.mode = ctrl_mode,
           control.inla = s$ci,
           verbose = verbose),
      error = function(e) {
        msg <- conditionMessage(e)
        cat(sprintf("     FAIL: %s\n", substr(msg, 1, 120)))
        fit_log[[s$tag]] <<- list(status = "FAIL", message = msg)
        NULL
      }
    )
    if (!is.null(m_try)) {
      theta_mode <- m_try$mode$theta
      cat(sprintf("     OK | theta=%s\n",
                  paste(round(theta_mode, 3), collapse = ", ")))
      fit_log[[s$tag]] <- list(status = "OK", theta = theta_mode)
      if (s$full) {
        m_final <- m_try
        break
      }
    }
  }
  list(fit = m_final, log = fit_log)
}


### data generation ###
if (isTRUE(SURF_RANDOM)) {
  beta0_bg <- beta0_draws[kk, ]
  beta1_bg <- beta1_draws[kk, ]
  beta2_bg <- beta2_draws[kk, ]
} else {
  beta0_bg <- beta0_smooth
  beta1_bg <- beta1_smooth
  beta2_bg <- beta2_smooth
}

fam <- beta_true_obj$scenario_family

if (fam == "T") {
  tn <- names(TAU_SOFT_GRID)[abs(TAU_SOFT_GRID - tau_use) < 1e-8]
  if (length(tn) == 0L) stop(sprintf("No jump_soft_list entry for tau = %s", tau_use))
  j0 <- jump_soft_list[[tn[1]]]$jump0
  j1 <- jump_soft_list[[tn[1]]]$jump1
} else if (fam == "H") {
  j0 <- jump0_hard
  j1 <- jump1_hard
} else {
  j0 <- rep(0, N_LOC)
  j1 <- rep(0, N_LOC)
}

delta_use <- ifelse(is.na(beta_true_obj$delta), 0, beta_true_obj$delta)

beta0_true <- beta0_bg + delta_use * j0
beta1_true <- beta1_bg + delta_use * j1
beta2_true <- beta2_bg

seed_this <- BASE_SEED + kk
scenario_offset <- match(scenario_id, valid_scenarios) * 100000L
seed_data <- seed_this + scenario_offset

set.seed(seed_data)

x1_rep <- rnorm(N_OBS, 0, 1)
x2_rep <- rnorm(N_OBS, 0, 1)

b0_rep <- rep(beta0_true, each = M_REP)
b1_rep <- rep(beta1_true, each = M_REP)
b2_rep <- rep(beta2_true, each = M_REP)

eta_true <- b0_rep + b1_rep * x1_rep + b2_rep * x2_rep
eta_true_clip <- pmin(pmax(eta_true, -20), 20)
mu_true <- exp(eta_true_clip)
y_rep <- rnbinom(n = N_OBS, size = nb_size_use, mu = mu_true)


### fit the model ###
t0_mg <- proc.time()
m_mg <- NULL
mg_fit_log <- NULL
mgwnbr_error <- NULL

tryCatch({
  model.b0 <- mk_model_mg(TH1_B0, K0_CTR, K_MIN_B0, B0_KSHAPE, K0_RATE, LAMBDA_B0)
  model.b1 <- mk_model_mg(TH1_B1, K1_CTR, K_MIN_B1, B1_KSHAPE, K1_RATE, LAMBDA_B1)
  model.b2 <- mk_model_mg(TH1_B2, K2_CTR, K_MIN_B2, B2_KSHAPE, K2_RATE, LAMBDA_B2)
  
  data_mg <- data.frame(
    y = y_rep, x0 = x0_rep, x1 = x1_rep, x2 = x2_rep,
    idx0 = idx_rep, idx1 = idx_rep, idx2 = idx_rep,
    mu0 = x0_rep, mu1 = x1_rep, mu2 = x2_rep
  )
  
  f_mg <- y ~ -1 + mu0 + mu1 + mu2 +
    f(idx0, x0, model = model.b0, n = N_LOC, extraconstr = mk_constr_n(N_LOC)) +
    f(idx1, x1, model = model.b1, n = N_LOC, extraconstr = mk_constr_n(N_LOC)) +
    f(idx2, x2, model = model.b2, n = N_LOC, extraconstr = mk_constr_n(N_LOC))
  
  nb_prior_mg <- list(hyper = list(theta = list(
    prior = "normal", param = c(log(nb_size_use), 0.15),
    initial = log(nb_size_use))))
  
  mg_fit_obj <- fit_mgwnbr_robust(f = f_mg, data_df = data_mg,
                                  nb_prior = nb_prior_mg, verbose = FALSE)
  m_mg       <- mg_fit_obj$fit
  mg_fit_log <- mg_fit_obj$log
}, error = function(e) {
  mgwnbr_error <<- conditionMessage(e)
  cat(sprintf("[MGWNBR] Outer FAIL: %s\n", substr(conditionMessage(e), 1, 160)))
})

t_mg <- as.numeric((proc.time() - t0_mg)["elapsed"])

mg_ok <- FALSE
mg_res <- NULL

if (!is.null(m_mg)) {
  hp_mg <- m_mg$summary.hyperpar
  fe_mg <- m_mg$summary.fixed
  mu0_mg <- safe_fixed_mean(fe_mg, "mu0")
  mu1_mg <- safe_fixed_mean(fe_mg, "mu1")
  mu2_mg <- safe_fixed_mean(fe_mg, "mu2")
  rnd0_mg <- m_mg$summary.random$idx0
  rnd1_mg <- m_mg$summary.random$idx1
  rnd2_mg <- m_mg$summary.random$idx2
  b0_mg <- mu0_mg + rnd0_mg$mean
  b1_mg <- mu1_mg + rnd1_mg$mean
  b2_mg <- mu2_mg + rnd2_mg$mean
  b0_mg_lo <- mu0_mg + rnd0_mg$`0.025quant`; b0_mg_hi <- mu0_mg + rnd0_mg$`0.975quant`
  b1_mg_lo <- mu1_mg + rnd1_mg$`0.025quant`; b1_mg_hi <- mu1_mg + rnd1_mg$`0.975quant`
  b2_mg_lo <- mu2_mg + rnd2_mg$`0.025quant`; b2_mg_hi <- mu2_mg + rnd2_mg$`0.975quant`
  err0_mg <- b0_mg - beta0_true
  err1_mg <- b1_mg - beta1_true
  err2_mg <- b2_mg - beta2_true
  
  mg_res <- list(
    metrics = list(
      b0 = calc_metrics(b0_mg, beta0_true, b0_mg_lo, b0_mg_hi),
      b1 = calc_metrics(b1_mg, beta1_true, b1_mg_lo, b1_mg_hi),
      b2 = calc_metrics(b2_mg, beta2_true, b2_mg_lo, b2_mg_hi)
    ),
    bnd_rmse = list(
      b0_vh   = bnd_rmse(err0_mg, near_vhbnd),
      b1_diag = bnd_rmse(err1_mg, near_diag),
      b2_vh   = bnd_rmse(err2_mg, near_vhbnd),
      b2_diag = bnd_rmse(err2_mg, near_diag)
    ),
    bnd_profile = list(
      b0_vh   = bnd_profile(err0_mg, dist_to_vh),
      b1_diag = bnd_profile(err1_mg, dist_to_diag),
      b2_vh   = bnd_profile(err2_mg, dist_to_vh),
      b2_diag = bnd_profile(err2_mg, dist_to_diag)
    ),
    bandwidth = list(
      b0 = get_theta2(hp_mg, "idx0"),
      b1 = get_theta2(hp_mg, "idx1"),
      b2 = get_theta2(hp_mg, "idx2")
    ),
    ic = get_ic(m_mg),
    nb_size = get_nb_size(hp_mg),
    time = t_mg,
    fixed_ef = c(mu0 = mu0_mg, mu1 = mu1_mg, mu2 = mu2_mg),
    fit_log = mg_fit_log
  )
  mg_ok <- TRUE
  cat(sprintf("[MGWNBR] OK | time=%.1fs | DIC=%.3f | WAIC=%.3f | LCPO=%.5f\n",
              t_mg, mg_res$ic$dic, mg_res$ic$waic, mg_res$ic$lcpo))
} else {
  if (is.null(mgwnbr_error)) mgwnbr_error <- "all_mgwnbr_strategies_failed"
  cat(sprintf("[MGWNBR] FAIL | time=%.1fs | error=%s\n", t_mg, mgwnbr_error))
}


### save results ###
RSLT <- list(
  kk            = kk,
  seed_data     = seed_data,
  scenario_id   = scenario_id,
  scenario      = as.list(scenario_info),
  prior_variant = prior_variant,
  prior_base    = base_prior,
  prior_perturb = perturbed_prior,
  nb_size_use   = nb_size_use,
  tau_use       = tau_use,
  mgwnbr        = mg_res,
  mgwnbr_error  = mgwnbr_error,
  fit_status    = list(mgwnbr_ok = mg_ok)
)

save(RSLT, file = out_file)


############### Table B1 ######
d <- read.csv("results_prior/summary_prior.csv")

tab <- d[, c("variant", "scenario_id", "rmse_ratio_b0")]
tab_w <- reshape(tab, idvar = "variant", timevar = "scenario_id",
                 direction = "wide")
tab_w <- data.frame(
  variant  = tab_w$variant,
  S_base   = round(tab_w$rmse_ratio_b0.S_base, 3),
  H_d10    = round(tab_w$rmse_ratio_b0.H_d10, 3)
)
print(tab_w)


