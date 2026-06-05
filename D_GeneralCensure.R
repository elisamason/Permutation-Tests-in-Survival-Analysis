library(survival)
library(dplyr)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500
# ─── Scénario D : Proportional Hazards ────────────────────────────────
# Contrôle
lambda_c <- log(2) / 15

# Expérimental
lambda_e <- log(2) / 19

# Horizon de temps
t_max <- 36

alpha   <- 0.05
n_perm  <- 1000
n_simul <- 1000

# ─── Quantiles (loi exponentielle simple) ─────────────────────────────
F_inv_controle <- function(u) {
  -log(1 - u) / lambda_c
}

F_inv_exp <- function(u) {
  -log(1 - u) / lambda_e
}

# Seuils pour les deux statistiques
s <- 70    # worst-case control
b <- 70   # worst composite

# ─── Paramètres de censure générale (threshold missingness) ────────────

p_miss <- 0.95   # modifier en 0.90 pour 10% manquant
q_miss <- 0.05   # modifier en 0.10 pour 10% manquant

# ─── Fonction : une simulation → deux p-values ────────────────────────
une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  Y0_ctrl    <- F_inv_controle(runif(n_par_groupe))   # Y_i(0) bras contrôle
  Y0_exp_pot <- F_inv_exp(runif(n_par_groupe))   # Y_i(1) bras expérimental
  
  Y_pot <- c(Y0_ctrl,Y0_exp_pot)
  
  seuil_M1 <- F_inv_controle(p_miss)
  seuil_M0 <- F_inv_controle(p_miss)
  
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  C <- ifelse(Z == 1, seuil_M1, seuil_M0)
  
  Y_obs <- pmin(Y_pot,C)
  M <- as.integer(Y_pot <= C)

  # ── Statistique 1 : Worst-case control potential outcome ──────────────
  Yg0   <- ifelse(M == 0 & Z == 0, s, Y_obs)
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  T_perm <- replicate(n_perm, {
    Z_perm   <- sample(Z)
    
    C_p     <- ifelse(Z_perm == 1, seuil_M1, seuil_M0) 
    M_p     <- as.integer(Y_pot <= C)      #sous H_0, Y_pot reste identique même si on a permuté les traitements           
    Y_obs_p <- pmin(Y_pot,C_p)
    
    Yg0_perm <- ifelse(Z_perm == 0 & M_p == 0, s, Y_obs_p)
    
    rangs_perm <- rank(Yg0_perm, ties.method = "first")
    sum(Z_perm * rangs_perm)
  })
  
  p1 <- mean(T_perm >= T_obs)
  # ── Statistique 2 : Worst composite control potential outcome ─────────
  Yg0_wc <- case_when(
    Z == 1 & M == 1 ~ pmin(Y_obs, b),
    Z == 1 & M == 0 ~ Y_obs,
    Z == 0 & M == 1 ~ Y_obs,
    Z == 0 & M == 0 ~ b
  )
  rangs_wc <- rank(Yg0_wc, ties.method = "first")
  T_obs_wc <- sum(Z * rangs_wc)
  
  T_perm_wc <- replicate(n_perm, {
    Z_perm_wc   <- sample(Z)
    
    C_pwc     <- ifelse(Z_perm_wc == 1, seuil_M1, seuil_M0) 
    M_pwc    <- as.integer(Y_pot <= C_pwc)             
    Y_obs_pwc <- pmin(Y_pot, C_pwc)
    
    Yg0_perm_wc <- case_when(
      Z_perm_wc == 1 & M_pwc == 1 ~ pmin(Y_obs_pwc, b),
      Z_perm_wc == 1 & M_pwc == 0 ~ Y_obs_pwc,
      Z_perm_wc == 0 & M_pwc == 1 ~ Y_obs_pwc,
      Z_perm_wc == 0 & M_pwc == 0 ~ b
    )
    rangs_perm_wc <- rank(Yg0_perm_wc, ties.method = "first")
    sum(Z_perm_wc * rangs_perm_wc)
  })
  
  p2 <- mean(T_perm_wc >= T_obs_wc)
  
  c(p_value = p1, p_value_wc = p2)
}

# ─── n_simul simulations ──────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

resultats   <- pbsapply(seeds, une_simulation)
p_values    <- resultats["p_value",    ]
p_values_wc <- resultats["p_value_wc", ]

# ─── Résultats ────────────────────────────────────────────────────────
pct_miss <- round((1 - p_miss) * 100)
cat(sprintf(
  "=== Censure générale (threshold missingness) — H1 vraie ===\n    p = %.2f, q = %.2f  →  ~%d%% manquant par bras\n\n",
  p_miss, q_miss, pct_miss
))

cat("── Worst-case control (s =", s, ") ──\n")
cat(sprintf("  Taux de rejet : %.1f %%  (attendu ≈ %.0f %% sous H0)\n",
            mean(p_values < alpha) * 100, alpha * 100))
cat(sprintf("  P-values : min=%.3f | médiane=%.3f | max=%.3f\n\n",
            min(p_values), median(p_values), max(p_values)))

cat("── Worst composite (b =", b, ") ──\n")
cat(sprintf("  Taux de rejet : %.1f %%  (attendu ≈ %.0f %% sous H0)\n",
            mean(p_values_wc < alpha) * 100, alpha * 100))
cat(sprintf("  P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
            min(p_values_wc), median(p_values_wc), max(p_values_wc)))

# ─── Visualisation ────────────────────────────────────────────────────
par(mfrow = c(1, 2))

hist(p_values, breaks = 20, freq = FALSE,
     main = sprintf("Worst-case (s=%d) — %d%% manquant", s, pct_miss),
     xlab = "p-value", ylab = "Densité", col = "steelblue")
abline(h = 1, col = "red", lty = 2)

hist(p_values_wc, breaks = 20, freq = FALSE,
     main = sprintf("Worst composite (b=%d) — %d%% manquant", b, pct_miss),
     xlab = "p-value", ylab = "Densité", col = "darkorange")
abline(h = 1, col = "red", lty = 2)

par(mfrow = c(1, 1))