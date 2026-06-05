library(survival)
library(pbapply)
library(dplyr)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500

lambda_c1 <- log(2) / 14
lambda_c2 <- log(2) / 10
lambda_c3 <- log(2) / 15
tc1       <- 2
tc2       <- 6

lambda_e1 <- log(2) / 7
lambda_e2 <- log(2) / 15
te1       <- 2

Sc_at_tc1 <- exp(-lambda_c1 * tc1)
Sc_at_tc2 <- Sc_at_tc1 * exp(-lambda_c2 * (tc2 - tc1))
u_c1_star <- 1 - Sc_at_tc1
u_c2_star <- 1 - Sc_at_tc2

Se_at_te1 <- exp(-lambda_e1 * te1)
u_e1_star <- 1 - Se_at_te1

alpha   <- 0.05
n_perm  <- 500
n_simul <- 500
q_cens  <- 0.05 
b       <- 70

p_cens_liste <- c(0.90, 0.80, 0.70)

# ─── Quantiles ────────────────────────────────────────────────────────
F_inv_controle <- function(u) {
  ifelse(u <= u_c1_star, -log(1 - u) / lambda_c1,
         ifelse(u <= u_c2_star, tc1 - (log(1 - u) + lambda_c1 * tc1) / lambda_c2,
                tc2 - (log(1 - u) + lambda_c1 * tc1 + lambda_c2 * (tc2 - tc1)) / lambda_c3))
}

F_inv_exp <- function(u) {
  ifelse(u <= u_e1_star, -log(1 - u) / lambda_e1, te1 - (log(1 - u) + lambda_e1 * te1) / lambda_e2)
}

une_simulation <- function(seed = NULL, p_cens) {
  if (!is.null(seed)) set.seed(seed)
  
  seuil_M1 <- F_inv_exp(p_cens + q_cens)
  seuil_M0 <- F_inv_controle(p_cens - q_cens)
  
  temps_ctrl <- F_inv_controle(runif(n_par_groupe))
  temps_exp  <- F_inv_exp(runif(n_par_groupe))
  
  Y_pot <- c(temps_ctrl, temps_exp)
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  C <- ifelse(Z == 1, seuil_M1, seuil_M0)
  Y_obs <- pmin(Y_pot, C)
  M <- as.integer(Y_pot <= C)
  
  # ── Worst composite ─────────────────────────────────────────────────
  Yg0_wc <- case_when(
    Z == 1 & M == 0 ~ pmin(Y_obs, b),
    M == 1          ~ Y_obs,
    Z == 0 & M == 0 ~ b 
  )
  rangs_wc <- rank(Yg0_wc, ties.method = "random")
  T_obs_wc <- sum(Z * rangs_wc)
  
  T_perm_wc <- replicate(n_perm, {
    Z_perm_wc <- sample(Z)
    C_pwc     <- ifelse(Z_perm_wc == 1, seuil_M1, seuil_M0)
    M_pwc     <- as.integer(Y_pot <= C_pwc)
    Y_obs_pwc <- pmin(Y_pot, C_pwc) 
    
    Yg0_perm_wc <- case_when(
      Z_perm_wc == 1 & M_pwc == 0 ~ pmin(Y_obs_pwc, b),
      M_pwc == 1                  ~ Y_obs_pwc,
      Z_perm_wc == 0 & M_pwc == 0 ~ b
    )
    sum(Z_perm_wc * rank(Yg0_perm_wc, ties.method = "random"))
  })
  p2 <- min(1, 2 * min(mean(T_perm_wc >= T_obs_wc), mean(T_perm_wc <= T_obs_wc)))
  
  c(p_value_wc = p2, tc_glob = mean(M == 0))
}

# ─── Boucle d'exécution ────────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

cat("=== Scénario F — Mono-Censure (Worst Composite) ===\n")
for (p in p_cens_liste) {
  cat(sprintf("\nScénario cible : %.0f%% de censure\n", (1 - p) * 100))
  res <- pbsapply(seeds, une_simulation, p_cens = p)
  cat(sprintf("  Censure observée moyenne : %.1f %%\n", mean(res["tc_glob", ]) * 100))
  cat(sprintf("  Puissance empirique      : %.1f %%\n", mean(res["p_value_wc", ] < alpha) * 100))
}