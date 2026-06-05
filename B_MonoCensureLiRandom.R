library(survival)
library(dplyr)
library(pbapply)

# ─── Paramètres globaux fixes ──────────────────────────────────────────
n_par_groupe <- 500
n_total      <- n_par_groupe * 2
mediane      <- 15
lambda       <- log(2) / mediane
F_inv        <- function(u, lambda) -log(1 - u) / lambda

alpha   <- 0.05
n_perm  <- 500
n_simul <- 500

s <- 70    # worst-case control
b <- 70    # worst composite
q_cens <- 0.05   # Écart fixe entre les deux seuils

# Liste des p_cens à tester pour cibler 10%, 20% et 30% de censure globale
p_cens_liste <- c(0.90, 0.80, 0.70)

# ─── Fonction modifiée (accepte p_cens en paramètre) ───────────────────
une_simulation <- function(seed = NULL, p_cens) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # 1. Outcomes potentiels sous H0
  Y_pot <- F_inv(runif(n_total), lambda)
  
  # 2. Indicateurs d'observation
  seuil_M1 <- F_inv(p_cens + q_cens, lambda)
  seuil_M0 <- F_inv(p_cens - q_cens, lambda)
  
  # 3. Assignation aléatoire
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  C <- ifelse(Z == 1, seuil_M1, seuil_M0)
  
  # 4. Outcomes et indicateurs observés
  Y_obs <- pmin(Y_pot, C)
  M <- as.integer(Y_pot <= C)
  
  # ── Statistique 1 : Worst-case control ──────────────────────────────
  Yg0   <- ifelse(Z == 0 & M == 0, s, Y_obs)
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  T_perm <- replicate(n_perm, {
    Z_perm   <- sample(Z)
    C_p      <- ifelse(Z_perm == 1, seuil_M1, seuil_M0) 
    M_p      <- as.integer(Y_pot <= C_p)          
    Y_obs_p  <- pmin(Y_pot, C_p) 
    
    Yg0_perm <- ifelse(Z_perm == 0 & M_p == 0, s, Y_obs_p)
    rangs_perm <- rank(Yg0_perm, ties.method = "first")
    sum(Z_perm * rangs_perm)
  })
  p1 <- min(1, 2 * min(mean(T_perm >= T_obs), mean(T_perm <= T_obs)))
  
  # ── Statistique 2 : Worst composite ─────────────────────────────────
  Yg0_wc <- case_when(
    Z == 1 & M == 1 ~ pmin(Y_obs, b),
    Z == 0 & M == 1 ~ Y_obs,
    M == 0          ~ b
  )
  rangs_wc <- rank(Yg0_wc, ties.method = "average")
  T_obs_wc <- sum(Z * rangs_wc)
  
  T_perm_wc <- replicate(n_perm, {
    Z_perm_wc   <- sample(Z)
    C_pwc       <- ifelse(Z_perm_wc == 1, seuil_M1, seuil_M0) 
    M_pwc       <- as.integer(Y_pot <= C_pwc)                
    Y_obs_pwc   <- pmin(Y_pot, C_pwc) 
    
    Yg0_perm_wc <- case_when(
      Z_perm_wc == 1 & M_pwc == 1 ~ pmin(Y_obs_pwc, b),
      Z_perm_wc == 0 & M_pwc == 1 ~ Y_obs_pwc,
      M_pwc == 0                  ~ b
    )
    rangs_perm_wc <- rank(Yg0_perm_wc, ties.method = "average")
    sum(Z_perm_wc * rangs_perm_wc)
  })
  p2 <- min(1, 2 * min(mean(T_perm_wc >= T_obs_wc), mean(T_perm_wc <= T_obs_wc)))
  
  # Log-rank
  C_admin <- F_inv(p_cens, lambda)
  Y_obs_lr <- pmin(Y_pot, C_admin)
  delta_lr  <- as.integer(Y_pot <= C_admin)
  p_lr <- survdiff(Surv(Y_obs_lr, delta_lr) ~ Z)
  p_logrank <- 1 - pchisq(p_lr$chisq, df = 1)
  
  # Taux de censure observés
  tc_perm_ctrl <- mean(M[Z == 0] == 0)
  tc_perm_trt  <- mean(M[Z == 1] == 0)
  tc_perm_glob <- mean(M == 0)  
  tc_lr        <- mean(delta_lr == 0)
  
  c(p_value = p1, p_value_wc = p2, p_logrank = p_logrank,
    tc_ctrl = tc_perm_ctrl, tc_trt = tc_perm_trt, tc_glob = tc_perm_glob, tc_lr = tc_lr)
}

# ─── Boucle sur les différents taux de censure ─────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

cat("=== Lancement des simulations pour 10%, 20% et 30% de censure ===\n")

for (p in p_cens_liste) {
  
  cible_cens <- (1 - p) * 100
  cat(sprintf("\n\n================ SCÉNARIO CIBLE : %.0f%% DE CENSURE ================\n", cible_cens))
  
  # Exécution des simulations pour le p_cens actuel
  resultats <- pbsapply(seeds, une_simulation, p_cens = p)
  
  # Extraction
  p_values_wc        <- resultats["p_value_wc", ]
  taux_cens_ctrl_moy <- mean(resultats["tc_ctrl", ])
  taux_cens_trt_moy  <- mean(resultats["tc_trt", ])
  taux_cens_glob_moy <- mean(resultats["tc_glob", ])
  
  # Affichage des taux de censure réels constatés pour le 2e test
  cat("\n── Taux de censure moyens observés (Worst Composite) ──\n")
  cat(sprintf("  Global attendu : %.0f%%  =>  Observé : %.1f%%\n", cible_cens, taux_cens_glob_moy * 100))
  cat(sprintf("  Détail par groupe     : Contrôle = %.1f%% | Traitement = %.1f%%\n\n", 
              taux_cens_ctrl_moy * 100, taux_cens_trt_moy * 100))
  
  # Résultats du test Worst Composite
  cat("── Résultats : Worst composite (b =", b, ") ──\n")
  cat(sprintf("  Taux de rejet : %.1f %%  (attendu ≈ %.0f %% sous H0)\n",
              mean(p_values_wc < alpha) * 100, alpha * 100))
  cat(sprintf("  P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
              min(p_values_wc), median(p_values_wc), max(p_values_wc)))
}