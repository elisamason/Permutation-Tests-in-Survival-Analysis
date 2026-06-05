library(survival)
library(dplyr)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500
n_total      <- n_par_groupe*2
mediane      <- 15
lambda       <- log(2) / mediane
F_inv        <- function(u, lambda) -log(1 - u) / lambda

delta  <- 0
alpha  <- 0.05
n_perm <- 1000
n_simul <- 100

# Seuils pour les deux statistiques
s <- 70    # worst-case control
b <- 70    # worst-case composite

# Paramètres de censure monotone
p_cens <- 0.9    # ~ 10% manquants sous contrôle  (1 - (p-q) = 1 - 0.85)
q_cens <- 0.05   # écart entre les deux seuils
#F_inv(p_cense+q_cens,lambda) #pour vérifier les seuils

# ─── Fonction : une simulation ────────────────────────
une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # 1. Outcomes potentiels sous H0 (même loi exponentielle)
  Y_pot <- F_inv(runif(n_total), lambda)
  
  # 2. Indicateurs d'observation (M=1 => observé, M=0 => censuré)
  seuil_M1 <- F_inv(p_cens + q_cens,lambda)
  seuil_M0 <- F_inv(p_cens - q_cens,lambda)
  
  # 3. Assignation aléatoire
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  C <- ifelse(Z == 1, seuil_M1, seuil_M0)
  
  # 4. Outcomes et indicateurs observés selon l'assignation
  Y_obs <- pmin(Y_pot, C)
  M <- as.integer(Y_pot <= C)
  
  # ── Statistique 1 : Worst-case control potential outcome ────────────
  Yg0   <- ifelse(Z == 0 & M == 0, s, Y_obs)
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  T_perm <- replicate(n_perm, {
    Z_perm   <- sample(Z)
    
    C_p     <- ifelse(Z_perm == 1, seuil_M1, seuil_M0) 
    M_p     <- as.integer(Y_pot <= C_p) #sous H_0, Y_pot reste identique même si on a permuté les traitements           
    Y_obs_p <- pmin(Y_pot, C_p) 
    
    Yg0_perm <- ifelse(Z_perm == 0 & M_p == 0, s, Y_obs_p)
    rangs_perm <- rank(Yg0_perm, ties.method = "first")
    sum(Z_perm * rangs_perm)
  })
  
  p1 <- min(1, 2 * min(mean(T_perm >= T_obs), mean(T_perm <= T_obs)))
  
  # ── Statistique 2 : Worst composite control potential outcome ───────
  Yg0_wc <- case_when(
    Z == 1 & M == 1 ~ pmin(Y_obs, b),
    Z == 0 & M == 1 ~ Y_obs,
    M == 0          ~ b
  )
  rangs_wc <- rank(Yg0_wc, ties.method = "average")
  T_obs_wc <- sum(Z * rangs_wc)
  
  T_perm_wc <- replicate(n_perm, {
    Z_perm_wc   <- sample(Z)
    
    C_pwc     <- ifelse(Z_perm_wc == 1, seuil_M1, seuil_M0) 
    M_pwc    <- as.integer(Y_pot <= C_pwc )                
    Y_obs_pwc <- pmin(Y_pot, C_pwc) 
    
    Yg0_perm_wc <- case_when(
      Z_perm_wc == 1 & M_pwc == 1 ~ pmin(Y_obs_pwc, b),
      Z_perm_wc == 0 & M_pwc == 1 ~ Y_obs_pwc,
      M_pwc == 0                  ~ b
    )
    
    rangs_perm_wc <- rank(Yg0_perm_wc, ties.method = "average")
    sum(Z_perm_wc * rangs_perm_wc)
  })
  
  p2 <- min(1, 2 * min(mean(T_perm_wc >= T_obs_wc), mean(T_perm_wc <= T_obs_wc)))
  
  # Log-rank avec censure à droite administrative
  C_admin <- F_inv(p_cens, lambda)
  Y_obs_lr <- pmin(Y_pot, C_admin)
  delta_lr  <- as.integer(Y_pot <= C_admin)
  p_lr <- survdiff(Surv(Y_obs_lr, delta_lr) ~ Z)
  p_logrank <- 1 - pchisq(p_lr$chisq, df = 1)
  
  # Calcul des taux de censure observés dans cette simulation
  tc_perm_ctrl <- mean(M[Z == 0] == 0)
  tc_perm_trt  <- mean(M[Z == 1] == 0)
  tc_lr        <- mean(delta_lr == 0)
  
  c(p_value = p1, p_value_wc = p2, p_logrank = p_logrank,
    tc_ctrl = tc_perm_ctrl, tc_trt = tc_perm_trt, tc_lr = tc_lr)
}

# ─── Simulations ──────────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

resultats   <- pbsapply(seeds, une_simulation)
p_values    <- resultats["p_value",    ]
p_values_wc <- resultats["p_value_wc", ]
p_logranks  <- resultats["p_logrank",  ]
taux_cens_ctrl_moy <- mean(resultats["tc_ctrl", ])
taux_cens_trt_moy  <- mean(resultats["tc_trt", ])
taux_cens_lr_moy   <- mean(resultats["tc_lr", ])

# Affichage des taux de censure réels constatés
cat("\n── Taux de censure moyens observés ──\n")
cat(sprintf("  Statistiques Permutation : Contrôle = %.1f%% | Traitement = %.1f%%\n", 
            taux_cens_ctrl_moy * 100, taux_cens_trt_moy * 100))
cat(sprintf("  Log-Rank                 : Global    = %.1f%%\n", 
            taux_cens_lr_moy * 100))

# ─── Résultats ────────────────────────────────────────────────────────
cat("=== Scénario H0 avec censure monotone (seuils quantiles) ===\n\n")
cat(sprintf("Mécanisme : p=%.2f, q=%.2f  =>  ~%.0f%% manquants sous contrôle, ~%.0f%% sous traitement\n\n",
            p_cens, q_cens,
            (1 - (p_cens - q_cens)) * 100,
            (1 - (p_cens + q_cens)) * 100))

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

cat("taux de rejet log rank ", mean(p_logranks < alpha) * 100)

# ─── Visualisation ────────────────────────────────────────────────────
par(mfrow = c(1, 2))

hist(p_values, breaks = 20, freq = FALSE,
     main = sprintf("Worst-case (s=%d)", s),
     xlab = "p-value", ylab = "Densité", col = "steelblue")
abline(h = 1, col = "red", lty = 2)

hist(p_values_wc, breaks = 20, freq = FALSE,
     main = sprintf("Worst composite (b=%d)", b),
     xlab = "p-value", ylab = "Densité", col = "darkorange")
abline(h = 1, col = "red", lty = 2)

par(mfrow = c(1, 1))