# Other rank used with random selection in case of tie
library(survival)
library(dplyr)
library(pbapply)

# ─── Paramètres globaux fixes ──────────────────────────────────────────
n_par_groupe <- 500
n_total      <- n_par_groupe * 2
lambda_c     <- log(2) / 15
lambda1      <- log(2) / 15
lambda2      <- log(2) / 21
t_charniere  <- 6
u_star       <- 1 - exp(-lambda1 * t_charniere)

s     <- 70     # seuil worst-case control
b     <- 170    # seuil worst composite
alpha  <- 0.05
n_perm <- 500
n_simul <- 500

# ─── Quantiles ────────────────────────────────────────────────────────
F_inv_controle <- function(u) -log(1 - u) / lambda_c

F_inv_exp <- function(u) {
  ifelse(
    u <= u_star,
    -log(1 - u) / lambda1,
    t_charniere - (log(1 - u) + lambda1 * t_charniere) / lambda2
  )
}

q_cens <- 0.05 

# Liste des p_cens à tester pour cibler 10%, 20% et 30% de censure globale
p_cens_liste <- c(0.90, 0.80, 0.70)

# ─── Fonction modifiée (accepte p_cens en paramètre) ───────────────────
une_simulation <- function(seed = NULL, p_cens) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # 1. Temps de survie (effet tardif sous H1)
  Y_ctr_pot     <- F_inv_controle(runif(n_par_groupe))
  Y_trt_pot     <- F_inv_exp(runif(n_par_groupe))
  
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  Y_pot <- c(Y_ctr_pot, Y_trt_pot)
  
  seuil_M1 <- F_inv_controle(p_cens + q_cens)
  seuil_M0 <- F_inv_controle(p_cens - q_cens)
  
  C <- ifelse(Z == 1, seuil_M1, seuil_M0)
  
  Y_obs <- pmin(Y_pot, C)
  M <- as.integer(Y_pot <= C)
  
  # ── Statistique 1 : Worst-case control ──────────────────────────────
  Yg0   <- ifelse(Z == 0 & M == 0, s, Y_obs)
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  T_perm <- replicate(n_perm, {
    Z_perm <- sample(Z)
    
    C_p     <- ifelse(Z_perm == 1, seuil_M1, seuil_M0) 
    M_p     <- as.integer(Y_pot <= C_p)
    Y_obs_p <- pmin(Y_pot, C_p) 
    
    Yg0_perm <- ifelse(Z_perm == 0 & M_p == 0, s, Y_obs_p)
    rangs_perm <- rank(Yg0_perm, ties.method = "first")
    
    sum(Z_perm * rangs_perm)
  })
  p1 <- mean(T_perm >= T_obs)
  
  # ── Statistique 2 : Worst composite ─────────────────────────────────
  Yg0_wc <- case_when(
    Z == 1 & M == 1 ~ pmin(Y_obs, b),
    Z == 0 & M == 1 ~ Y_obs,
    M == 0          ~ b 
  )
  
  rangs_wc <- rank(Yg0_wc, ties.method = "random")
  T_obs_wc <- sum(Z * rangs_wc)
  
  T_perm_wc <- replicate(n_perm, {
    Z_perm_wc <- sample(Z)
    
    C_pwc     <- ifelse(Z_perm_wc == 1, seuil_M1, seuil_M0)
    M_pwc    <- as.integer(Y_pot <= C_pwc )
    Y_obs_pwc <- pmin(Y_pot, C_pwc) 
    
    Yg0_perm_wc <- case_when(
      Z_perm_wc == 1 & M_pwc == 1 ~ pmin(Y_obs_pwc, b),
      Z_perm_wc == 0 & M_pwc == 1 ~ Y_obs_pwc,
      M_pwc == 0                  ~ b
    )
    rangs_perm_wc <- rank(Yg0_perm_wc, ties.method = "random")
    sum(Z_perm_wc * rangs_perm_wc)
  })
  p2 <- mean(T_perm_wc >= T_obs_wc)
  
  # Log-rank
  delta_lr  <- as.integer(Y_pot <= C)
  p_lr <- survdiff(Surv(Y_obs, delta_lr) ~ Z)
  p_logrank <- 1 - pchisq(p_lr$chisq, df = 1)
  
  # Calcul des taux de censure observés dans cette simulation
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

cat("=== Simulations sous H1 (Delayed Effect) pour 10%, 20% et 30% de censure ===\n")

for (p in p_cens_liste) {
  
  cible_cens <- (1 - p) * 100
  cat(sprintf("\n\n================ SCÉNARIO CIBLE : %.0f%% DE CENSURE ================\n", cible_cens))
  
  # Exécution des simulations pour le p_cens actuel
  resultats <- pbsapply(seeds, une_simulation, p_cens = p)
  
  # Extraction des p-values et des taux observés
  p_values_wc        <- resultats["p_value_wc", ]
  p_logranks         <- resultats["p_logrank",  ]
  taux_cens_ctrl_moy <- mean(resultats["tc_ctrl", ])
  taux_cens_trt_moy  <- mean(resultats["tc_trt", ])
  taux_cens_glob_moy <- mean(resultats["tc_glob", ])
  taux_cens_lr_moy   <- mean(resultats["tc_lr", ])
  
  # Affichage des taux de censure réels constatés
  cat("\n── Taux de censure moyens observés (Worst Composite) ──\n")
  cat(sprintf("  Global attendu : %.0f%%  =>  Observé en moyenne : %.1f%%\n", cible_cens, taux_cens_glob_moy * 100))
  cat(sprintf("  Détail par groupe     : Contrôle (Z=0) = %.1f%% | Traitement (Z=1) = %.1f%%\n\n", 
              taux_cens_ctrl_moy * 100, taux_cens_trt_moy * 100))
  
  # Résultats de la puissance pour le test Worst Composite
  cat("── Puissance : Worst composite (b =", b, ") ──\n")
  cat(sprintf("  Puissance empirique : %.1f %%\n", mean(p_values_wc < alpha) * 100))
  cat(sprintf("  P-values : min=%.3f | médiane=%.3f | max=%.3f\n\n",
              min(p_values_wc), median(p_values_wc), max(p_values_wc)))
  
  # Résultats de la puissance pour le Log-Rank à titre de comparaison
  cat("── Puissance : Log-Rank classique ──\n")
  cat(sprintf("  Taux de censure LR  : %.1f %%\n", taux_cens_lr_moy * 100))
  cat(sprintf("  Puissance empirique : %.1f %%\n", mean(p_logranks < alpha) * 100))
}