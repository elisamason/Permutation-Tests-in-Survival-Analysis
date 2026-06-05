library(survival)
library(dplyr)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500
n_total      <- 2*n_par_groupe
mediane      <- 15
lambda       <- log(2) / mediane
F_inv        <- function(u, lambda) -log(1 - u) / lambda

alpha   <- 0.05
n_perm  <- 100
n_simul <- 1000

# Seuils pour les deux statistiques
s <- 40    # worst-case control
b <- 50   # worst composite

# ─── Paramètres de censure générale (threshold missingness) ────────────

taux_cible <- 0.10
tau_M0 <- -log(1 - taux_cible) / lambda
tau_M1 <- tau_M0  # même distribution → même tau
cat(sprintf("tau contrôle     : %.2f mois\n", tau_M0))
cat(sprintf("tau expérimental : %.2f mois\n", tau_M1))

# ─── Fonction : une simulation → deux p-values ────────────────────────
une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # 1. Potentiels outcomes
  Y_pot <- F_inv(runif(n_total), lambda)
  
  # 2. Indicateurs de missingness (censure générale / threshold missingness)
  seuil_M1 <- tau_M1
  seuil_M0 <- tau_M0
  
  # 3. Temps de survie sous le traitement assigné (H0 : même loi exp)
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  C <- ifelse(Z == 1, seuil_M1, seuil_M0)
  
  Y_obs <- pmin(Y_pot,C)
  M <- as.integer(Y_pot <= C)
  
  # ── Statistique 1 : Worst-case control potential outcome ──────────────
  Yg0   <- case_when(
    Z == 0 & M == 0 ~ s, 
    Z == 1 & M == 0 ~ tau_M0,
    M == 1          ~ Y_obs
  )
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  T_perm <- replicate(n_perm, {
    Z_perm   <- sample(Z)
    
    C_p     <- ifelse(Z_perm == 1, seuil_M1, seuil_M0)       
    Y_obs_p <- pmin(Y_pot,C_p)
    M_p     <- as.integer(Y_pot <= C_p) 
    
    Yg0_perm <- case_when(
      Z_perm == 0 & M_p == 0 ~ s, 
      Z_perm == 1 & M_p == 0 ~ tau_M0,
      M_p == 1               ~ Y_obs_p
    )
    
    rangs_perm <- rank(Yg0_perm, ties.method = "first")
    sum(Z_perm * rangs_perm)
  })
  
  p1 <- min(1, 2 * min(mean(T_perm >= T_obs), mean(T_perm <= T_obs)))
  
  # ── Statistique 2 : Worst composite control potential outcome ─────────
  Yg0_wc <- case_when(
    M == 1 ~ Y_obs,
    M == 0 ~ b
  )
  
  rangs_wc <- rank(Yg0_wc, ties.method = "random")
  T_obs_wc <- sum(Z * rangs_wc)
  
  T_perm_wc <- replicate(n_perm, {
    Z_perm_wc   <- sample(Z)
    
    C_pwc     <- ifelse(Z_perm_wc == 1, seuil_M1, seuil_M0) 
    M_pwc    <- as.integer(Y_pot <= C_pwc)             
    Y_obs_pwc <- pmin(Y_pot, C_pwc)
    
    Yg0_perm_wc <- case_when(
      M_pwc == 1 ~ Y_obs_pwc,
      M_pwc == 0 ~ b
    )
    rangs_perm_wc <- rank(Yg0_perm_wc, ties.method = "random")
    sum(Z_perm_wc * rangs_perm_wc)
  })
  
  p2 <- min(1, 2 * min(mean(T_perm_wc >= T_obs_wc), mean(T_perm_wc <= T_obs_wc)))
  
  # ─── Log Rank test ────────────────
  delta_lr  <- as.integer(Y_pot <= C)
  p_lr <- survdiff(Surv(Y_obs, delta_lr) ~ Z)
  p_logrank <- 1 - pchisq(p_lr$chisq, df = 1)
  
  c(p_value = p1, p_value_wc = p2, p_log = p_logrank)
}

# ─── n_simul simulations ──────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

resultats   <- pbsapply(seeds, une_simulation)
p_values    <- resultats["p_value",    ]
p_values_wc <- resultats["p_value_wc", ]
p_logrank   <- resultats["p_log", ]

# ─── Résultats ────────────────────────────────────────────────────────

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
cat("Log-rank test: ", mean(p_logrank < alpha)*100, "%")

# ─── Visualisation ────────────────────────────────────────────────────
par(mfrow = c(1, 2))

hist(p_values, breaks = 20, freq = FALSE,
     main = sprintf("Worst-case (s=%d) — %.0f%% manquant", s, taux_cible * 100),
     xlab = "p-value", ylab = "Densité", col = "steelblue")
abline(h = 1, col = "red", lty = 2)

hist(p_values_wc, breaks = 20, freq = FALSE,
     main = sprintf("Worst-case (s=%d) — %.0f%% manquant", s, taux_cible * 100),
     xlab = "p-value", ylab = "Densité", col = "darkorange")
abline(h = 1, col = "red", lty = 2)

par(mfrow = c(1, 1))