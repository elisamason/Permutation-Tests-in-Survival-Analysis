# First implementation to have the 6 tables
library(survival)
library(dplyr)
library(pbapply)

# ─── Paramètres immuables ─────────────────────────────────────────────
mediane <- 15
lambda  <- log(2) / mediane
F_inv   <- function(u, lambda) -log(1 - u) / lambda

delta   <- 0       # H0
alpha   <- 0.05
n_perm  <- 1000
n_simul <- 1000

# Seuils fixes pour les statistiques
s   <- 70    # worst-case control
b   <- 70    # worst composite
b2  <- 0 
tau <- 30
q_cens <- 0.05   # Écart fixe pour le mécanisme monotone

# ═════════════════════════════════════════════════════════
# ─── DEFINITION DE LA FONCTION DE SIMULATION ─────────────
# ═════════════════════════════════════════════════════════
# On lui passe explicitement n_par_groupe et p_cens en arguments
une_simulation <- function(n_par_groupe, p_cens, seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  n_total <- n_par_groupe * 2
  Y_pot   <- F_inv(runif(n_total), lambda)
  Z       <- rep(c(0L, 1L), each = n_par_groupe)
  
  Yg0   <- ifelse(Z == 1, Y_pot - delta, Y_pot)
  rangs <- rank(Yg0, ties.method = "first")
  T_o   <- sum(Z * rangs)
  
  T_p <- replicate(n_perm, {
    Z_perm <- sample(Z)
    sum(Z_perm * rangs) 
  })
  
  p_droite <- mean(T_p >= T_o)
  p_gauche <- mean(T_p <= T_o)
  p <- min(1, 2 * min(p_droite, p_gauche))
  
  seuil_M1 <- F_inv(p_cens + q_cens, lambda)
  seuil_M0 <- F_inv(p_cens - q_cens, lambda)
  
  C     <- ifelse(Z == 1, seuil_M1, seuil_M0)
  Y_obs <- pmin(Y_pot, C)
  M     <- as.integer(Y_pot <= C)
  
  # Monotone 1
  Yg0_1   <- ifelse(Z == 0 & M == 0, s, Y_obs)
  T_obs_1 <- sum(Z * rank(Yg0_1, ties.method = "first"))
  T_perm_1 <- replicate(n_perm, {
    Z_perm   <- sample(Z)
    C_p      <- ifelse(Z_perm == 1, seuil_M1, seuil_M0) 
    M_p      <- as.integer(Y_pot <= C_p)                     
    Y_obs_p  <- pmin(Y_pot, C_p) 
    Yg0_perm <- ifelse(Z_perm == 0 & M_p == 0, s, Y_obs_p)
    sum(Z_perm * rank(Yg0_perm, ties.method = "first"))
  })
  p1 <- min(1, 2 * min(mean(T_perm_1 >= T_obs_1), mean(T_perm_1 <= T_obs_1)))
  
  Yg0_wc <- case_when(Z == 1 & M == 1 ~ pmin(Y_obs, b), Z == 0 & M == 1 ~ Y_obs, M == 0 ~ b)
  T_obs_wc <- sum(Z * rank(Yg0_wc, ties.method = "first"))
  T_perm_wc <- replicate(n_perm, {
    Z_perm_wc   <- sample(Z)
    C_pwc       <- ifelse(Z_perm_wc == 1, seuil_M1, seuil_M0) 
    M_pwc       <- as.integer(Y_pot <= C_pwc)                
    Y_obs_pwc   <- pmin(Y_pot, C_pwc) 
    Yg0_perm_wc <- case_when(Z_perm_wc == 1 & M_pwc == 1 ~ pmin(Y_obs_pwc, b), Z_perm_wc == 0 & M_pwc == 1 ~ Y_obs_pwc, M_pwc == 0 ~ b)
    sum(Z_perm_wc * rank(Yg0_perm_wc, ties.method = "first"))
  })
  p2 <- min(1, 2 * min(mean(T_perm_wc >= T_obs_wc), mean(T_perm_wc <= T_obs_wc)))
  
  delta_lr  <- as.integer(Y_pot <= C)
  p_lr      <- survdiff(Surv(Y_obs, delta_lr) ~ Z)
  p_logrank <- 1 - pchisq(p_lr$chisq, df = 1)
  
  # Monotone 2
  seuil_M1_2 <- F_inv(p_cens - q_cens, lambda)
  seuil_M0_2 <- F_inv(p_cens + q_cens, lambda)
  C_2    <- ifelse(Z == 1, seuil_M1_2, seuil_M0_2)
  Y_obs2 <- pmin(Y_pot, C_2)
  M2     <- as.integer(Y_pot <= C_2)
  
  Yg02    <- ifelse(Z == 0 & M2 == 0, s, Y_obs2)
  T_obs2  <- sum(Z * rank(Yg02, ties.method = "first"))
  T_perm2 <- replicate(n_perm, {
    Z_perm2   <- sample(Z)
    C_p2      <- ifelse(Z_perm2 == 1, seuil_M1_2, seuil_M0_2) 
    M_p2      <- as.integer(Y_pot <= C_p2)                    
    Y_obs_p2  <- pmin(Y_pot, C_p2) 
    Yg0_perm2 <- ifelse(Z_perm2 == 0 & M_p2 == 0, s, Y_obs_p2)
    sum(Z_perm2 * rank(Yg0_perm2, ties.method = "first"))
  })
  p3 <- min(1, 2 * min(mean(T_perm2 >= T_obs2), mean(T_perm2 <= T_obs2)))
  
  Yg0_wc2   <- case_when(Z == 1 & M2 == 0 ~ pmin(Y_obs2, b2), M2 == 1 ~ Y_obs2, Z == 0 & M2 == 0 ~ b2)
  T_obs_wc2 <- sum(Z * rank(Yg0_wc2, ties.method = "first"))
  T_perm_wc2 <- replicate(n_perm, {
    Z_perm_wc2   <- sample(Z)
    C_pwc2       <- ifelse(Z_perm_wc2 == 1, seuil_M1_2, seuil_M0_2) 
    M_pwc2       <- as.integer(Y_pot <= C_pwc2)                
    Y_obs_pwc2   <- pmin(Y_pot, C_pwc2) 
    Yg0_perm_wc2 <- case_when(Z_perm_wc2 == 1 & M_pwc2 == 0 ~ pmin(Y_obs_pwc2, b2), M_pwc2 == 1 ~ Y_obs_pwc2, Z_perm_wc2 == 0 & M_pwc2 == 0 ~ b2)
    sum(Z_perm_wc2 * rank(Yg0_perm_wc2, ties.method = "first"))
  })
  p4 <- min(1, 2 * min(mean(T_perm_wc2 >= T_obs_wc2), mean(T_perm_wc2 <= T_obs_wc2)))
  
  # Censure Générale
  s_M1 <- F_inv(p_cens, lambda)
  s_M0 <- F_inv(p_cens, lambda)
  Cg      <- ifelse(Z == 1, s_M1, s_M0)
  Y_obs_g <- pmin(Y_pot, Cg)
  Mg      <- as.integer(Y_pot <= Cg)
  
  Yg0_g   <- ifelse(Mg == 0 & Z == 0, s, Y_obs_g)
  T_obs_g <- sum(Z * rank(Yg0_g, ties.method = "first"))
  T_perm_g <- replicate(n_perm, {
    Z_perm_g   <- sample(Z)
    C_p_g      <- ifelse(Z_perm_g == 1, s_M1, s_M0) 
    M_p_g      <- as.integer(Y_pot <= C_p_g)                    
    Y_obs_p_g  <- pmin(Y_pot, C_p_g)
    Yg0_perm_g <- ifelse(Z_perm_g == 0 & M_p_g == 0, s, Y_obs_p_g)
    sum(Z_perm_g * rank(Yg0_perm_g, ties.method = "first"))
  })
  p5 <- min(1, 2 * min(mean(T_perm_g >= T_obs_g), mean(T_perm_g <= T_obs_g)))
  
  Yg0_wc_g <- case_when(Z == 1 & Mg == 1 ~ pmin(Y_obs_g, b), Z == 1 & Mg == 0 ~ Y_obs_g, Z == 0 & Mg == 1 ~ Y_obs_g, Z == 0 & Mg == 0 ~ b)
  T_obs_wc_g <- sum(Z * rank(Yg0_wc_g, ties.method = "first"))
  T_perm_wc_g <- replicate(n_perm, {
    Z_perm_wc_g   <- sample(Z)
    C_pwc_g       <- ifelse(Z_perm_wc_g == 1, s_M1, s_M0) 
    M_pwc_g       <- as.integer(Y_pot <= C_pwc_g)            
    Y_obs_pwc_g   <- pmin(Y_pot, C_pwc_g)
    Yg0_perm_wc_g <- case_when(Z_perm_wc_g == 1 & M_pwc_g == 1 ~ pmin(Y_obs_pwc_g, b), Z_perm_wc_g == 1 & M_pwc_g == 0 ~ Y_obs_pwc_g, Z_perm_wc_g == 0 & M_pwc_g == 1 ~ Y_obs_pwc_g, Z_perm_wc_g == 0 & M_pwc_g == 0 ~ b)
    sum(Z_perm_wc_g * rank(Yg0_perm_wc_g, ties.method = "first"))
  })
  p2_g <- min(1, 2 * min(mean(T_perm_wc_g >= T_obs_wc_g), mean(T_perm_wc_g <= T_obs_wc_g)))
  
  # Censure Administrative
  C_a     <- ifelse(Z == 1, tau, tau)
  Y_obs_a <- pmin(Y_pot, C_a)
  M_a     <- as.integer(Y_pot <= C_a)
  
  Yg0_a <- case_when(Z == 0 & M_a == 0 ~ s, Z == 1 & M_a == 0 ~ tau, M_a == 1 ~ Y_obs_a)
  T_obs_a <- sum(Z * rank(Yg0_a, ties.method = "first"))
  T_perm_a <- replicate(n_perm, {
    Z_perm_a   <- sample(Z)
    C_p_a      <- ifelse(Z_perm_a == 1, tau, tau)       
    Y_obs_p_a  <- pmin(Y_pot, C_p_a)
    M_p_a      <- as.integer(Y_pot <= C_p_a) 
    Yg0_perm_a <- case_when(Z_perm_a == 0 & M_p_a == 0 ~ s, Z_perm_a == 1 & M_p_a == 0 ~ tau, M_p_a == 1 ~ Y_obs_p_a)
    sum(Z_perm_a * rank(Yg0_perm_a, ties.method = "first"))
  })
  p6 <- min(1, 2 * min(mean(T_perm_a >= T_obs_a), mean(T_perm_a <= T_obs_a)))
  
  Yg0_wc_a <- case_when(Z == 1 ~ pmin(Y_obs_a, b), Z == 0 & M_a == 1 ~ Y_obs_a, Z == 0 & M_a == 0 ~ b)
  T_obs_wc_a <- sum(Z * rank(Yg0_wc_a, ties.method = "first"))
  T_perm_wc_a <- replicate(n_perm, {
    Z_perm_wc_a   <- sample(Z)
    C_pwc_a       <- ifelse(Z_perm_wc_a == 1, tau, tau) 
    M_pwc_a       <- as.integer(Y_pot <= C_pwc_a)            
    Y_obs_pwc_a   <- pmin(Y_pot, C_pwc_a)
    Yg0_perm_wc_a <- case_when(Z_perm_wc_a == 1 ~ pmin(Y_obs_pwc_a, b), Z_perm_wc_a == 0 & M_pwc_a == 1 ~ Y_obs_pwc_a, Z_perm_wc_a == 0 & M_pwc_a == 0 ~ b)
    sum(Z_perm_wc_a * rank(Yg0_perm_wc_a, ties.method = "first"))
  })
  p7 <- min(1, 2 * min(mean(T_perm_wc_a >= T_obs_wc_a), mean(T_perm_wc_a <= T_obs_wc_a)))
  
  return(c(p, p1, p2, p_logrank, p3, p4, p5, p2_g, p6, p7))
}

# ═════════════════════════════════════════════════════════════════════
# ─── BOUCLE AUTOMATIQUE SUR LES 6 CONFIGURATIONS ──────────────────────
# ═════════════════════════════════════════════════════════════════════

tailles_N     <- c(500, 250)
taux_censure  <- c(0.10, 0.20, 0.30) 

# Liste pour stocker nos 6 tableaux finaux
tous_les_tableaux <- list()

for (N in tailles_N) {
  for (tc in taux_censure) {
    
    # Étape 1 : Convertir le taux de censure ciblé en probabilité de quantile p_cens
    p_cens_actuel <- 1 - tc
    
    cat(sprintf("\n=== RUNNING: N = %d par groupe | Censure = %d%% (p_cens = %.2f) ===\n", 
                N, tc * 100, p_cens_actuel))
    
    # Étape 2 : Générer les graines stables
    set.seed(2025)
    seeds <- sample.int(1e6, n_simul)
    
    nb_coeurs <- parallel::detectCores() - 1
    
    cat("Calcul en cours sur", nb_coeurs, "cœurs...\n")
    resultats_list <- parallel::mclapply(seeds, function(s) {
      une_simulation(n_par_groupe = N, p_cens = p_cens_actuel, seed = s)
    }, mc.cores = nb_coeurs)
    
    # Re-transformer la liste en matrice
    resultats <- do.call(cbind, resultats_list)
    
    # SÉCURITÉ : Réassigner le nom des lignes
    rownames(resultats) <- c("p_nocensure", "p_value", "p_value_wc", "p_logrank", 
                             "p2_value", "p_value_wc2", "p_general", "p_general_wc", 
                             "p_admin", "p_admin_wc")
    
    # Étape 4 : Calculer les taux de rejets (en %)
    taux_rejets <- rowMeans(resultats < alpha) * 100
    
    # Étape 5 : Organiser les résultats dans un dataframe propre
    df_tableau <- data.frame(
      Scénario             = c("Sans censure (Réf)", 
                               "Monotone 1", "Monotone 1 Composite", 
                               "Log-Rank", 
                               "Monotone 2", "Monotone 2 Composite", 
                               "Générale", "Générale Composite", 
                               "Administrative", "Administrative Composite"),
      Taux_de_rejet_pct    = round(taux_rejets, 2)
    )
    
    # Nom unique pour identifier la configuration
    nom_config <- paste0("N", N, "_Censure", tc * 100)
    tous_les_tableaux[[nom_config]] <- df_tableau
  }
}

# ═════════════════════════════════════════════════════════════════════
# ─── AFFICHAGE FINAL DES 6 TABLEAUX ──────────────────────────────────
# ═════════════════════════════════════════════════════════════════════
cat("\n\n========================================================\n")
cat("               RÉSULTATS DES 6 TABLEAUX                  \n")
cat("========================================================\n")

for (nom in names(tous_les_tableaux)) {
  cat("\n--------------------------------------------------------\n")
  cat(" Configuration :", nom, "\n")
  cat("--------------------------------------------------------\n")
  print(tous_les_tableaux[[nom]], row.names = FALSE)
}