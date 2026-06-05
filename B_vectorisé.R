# All the mechanisms for scenario B, with the two population sizes and the different censoring rates. 
# Note that although the log-rank test was performed here on the data under monotone censoring 1, 
# the results shown in the report correspond to the log-rank test under administrative censoring, 
# as the test was repeated in the B_AdminCensure file. 
library(survival)
library(dplyr)
library(parallel)

# ─── Paramètres ─────────────────────────────────────────────
mediane <- 15
lambda  <- log(2) / mediane
F_inv   <- function(u, lambda) -log(1 - u) / lambda

delta   <- 0       # H0
alpha   <- 0.05
n_perm  <- 500     # Réduit de 1000
n_simul <- 500     # Réduit de 1000

s   <- 70
b   <- 70
b2  <- 0
tau <- 30

q_cens <- 0.05
q_miss <- 0.05

# ═════════════════════════════════════════════════════════════════════
# ─── HELPER : permutation vectorisée ─────────────────────────────────
# ═════════════════════════════════════════════════════════════════════

perm_wilcoxon <- function(Z, Y_imputed, n_perm) {
  r       <- rank(Y_imputed, ties.method = "first")
  Z_perms <- replicate(n_perm, sample(Z))          
  colSums(Z_perms * r)                            
}

perm_wilcoxon_fn <- function(Z, Y_pot, n_perm, impute_fn, ...) {
  Z_perms <- replicate(n_perm, sample(Z)) 
  T_perms <- apply(Z_perms, 2, function(z) {
    y_imp <- impute_fn(z, Y_pot, ...)
    sum(z * rank(y_imp, ties.method = "first"))
  })
  T_perms
}

p_valeur <- function(T_obs, T_perms) {
  min(1, 2 * min(mean(T_perms >= T_obs), mean(T_perms <= T_obs)))
}

# ═════════════════════════════════════════════════════════════════════
# ─── FONCTION DE SIMULATION VECTORISÉE ───────────────────────────────
# ═════════════════════════════════════════════════════════════════════

une_simulation <- function(n_par_groupe, p_cens, seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  n_total <- n_par_groupe * 2
  Z       <- rep(c(0L, 1L), each = n_par_groupe)
  Y_pot   <- F_inv(runif(n_total), lambda)
  
  # ─── SCÉNARIO 1 : Sans censure ──────────────────────────────────────
  Yg0_nocens <- ifelse(Z == 1, Y_pot - delta, Y_pot)
  T_obs      <- sum(Z * rank(Yg0_nocens, ties.method = "first"))
  T_perms    <- perm_wilcoxon(Z, Yg0_nocens, n_perm)
  p_nocensure <- p_valeur(T_obs, T_perms)
  
  # ─── SCÉNARIO 2 : Monotone 1 ────────────────────────────────────────
  seuil_M1 <- F_inv(p_cens + q_cens, lambda)
  seuil_M0 <- F_inv(p_cens - q_cens, lambda)
  C_m1     <- ifelse(Z == 1, seuil_M1, seuil_M0)
  Y_obs_m1 <- pmin(Y_pot, C_m1)
  M_m1     <- as.integer(Y_pot <= C_m1)
  
  # Worst-case control
  Yg0_m1  <- ifelse(Z == 0 & M_m1 == 0, s, Y_obs_m1)
  T_obs   <- sum(Z * rank(Yg0_m1, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    C_p <- ifelse(z == 1, seuil_M1, seuil_M0)
    M_p <- as.integer(yp <= C_p)
    ifelse(z == 0 & M_p == 0, s, pmin(yp, C_p))
  })
  p_m1 <- p_valeur(T_obs, T_perms)
  
  # Worst composite
  Yg0_wc_m1 <- case_when(
    Z == 1 & M_m1 == 1 ~ pmin(Y_obs_m1, b),
    Z == 0 & M_m1 == 1 ~ Y_obs_m1,
    M_m1 == 0          ~ b
  )
  T_obs   <- sum(Z * rank(Yg0_wc_m1, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    C_p   <- ifelse(z == 1, seuil_M1, seuil_M0)
    M_p   <- as.integer(yp <= C_p)
    Y_o_p <- pmin(yp, C_p)
    case_when(
      z == 1 & M_p == 1 ~ pmin(Y_o_p, b),
      z == 0 & M_p == 1 ~ Y_o_p,
      M_p == 0          ~ b
    )
  })
  p_m1_wc <- p_valeur(T_obs, T_perms)
  
  # Log-Rank
  p_lr      <- survdiff(Surv(Y_obs_m1, M_m1) ~ Z)
  p_logrank <- 1 - pchisq(p_lr$chisq, df = 1)
  
  # ─── SCÉNARIO 3 : Monotone 2 ────────────────────────────────────────
  seuil_M1_m2 <- F_inv(p_cens - q_cens, lambda)
  seuil_M0_m2 <- F_inv(p_cens + q_cens, lambda)
  C_m2        <- ifelse(Z == 1, seuil_M1_m2, seuil_M0_m2)
  Y_obs_m2    <- pmin(Y_pot, C_m2)
  M_m2        <- as.integer(Y_pot <= C_m2)
  
  # Worst-case control
  Yg0_m2  <- ifelse(Z == 0 & M_m2 == 0, s, Y_obs_m2)
  T_obs   <- sum(Z * rank(Yg0_m2, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    C_p <- ifelse(z == 1, seuil_M1_m2, seuil_M0_m2)
    M_p <- as.integer(yp <= C_p)
    ifelse(z == 0 & M_p == 0, s, pmin(yp, C_p))
  })
  p_m2 <- p_valeur(T_obs, T_perms)
  
  # Worst composite (b2)
  Yg0_wc_m2 <- case_when(
    Z == 1 & M_m2 == 0 ~ pmin(Y_obs_m2, b2),
    M_m2 == 1          ~ Y_obs_m2,
    Z == 0 & M_m2 == 0 ~ b2
  )
  T_obs   <- sum(Z * rank(Yg0_wc_m2, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    C_p   <- ifelse(z == 1, seuil_M1_m2, seuil_M0_m2)
    M_p   <- as.integer(yp <= C_p)
    Y_o_p <- pmin(yp, C_p)
    case_when(
      z == 1 & M_p == 0 ~ pmin(Y_o_p, b2),
      M_p == 1          ~ Y_o_p,
      z == 0 & M_p == 0 ~ b2
    )
  })
  p_m2_wc <- p_valeur(T_obs, T_perms)
  
  # ─── SCÉNARIO 4 : Censure Générale ──────────────────────────────────
  seuil_g  <- F_inv(p_cens, lambda)
  C_g      <- seuil_g                         
  Y_obs_g  <- pmin(Y_pot, C_g)
  M_g      <- as.integer(Y_pot <= C_g)
  
  # Worst-case control
  Yg0_g   <- ifelse(M_g == 0 & Z == 0, s, Y_obs_g)
  T_obs   <- sum(Z * rank(Yg0_g, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    M_p <- as.integer(yp <= seuil_g)
    ifelse(M_p == 0 & z == 0, s, pmin(yp, seuil_g))
  })
  p_g <- p_valeur(T_obs, T_perms)
  
  # Worst composite
  Yg0_wc_g <- case_when(
    Z == 1 & M_g == 1 ~ pmin(Y_obs_g, b),
    Z == 1 & M_g == 0 ~ Y_obs_g,
    Z == 0 & M_g == 1 ~ Y_obs_g,
    Z == 0 & M_g == 0 ~ b
  )
  T_obs   <- sum(Z * rank(Yg0_wc_g, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    M_p   <- as.integer(yp <= seuil_g)
    Y_o_p <- pmin(yp, seuil_g)
    case_when(
      z == 1 & M_p == 1 ~ pmin(Y_o_p, b),
      z == 1 & M_p == 0 ~ Y_o_p,
      z == 0 & M_p == 1 ~ Y_o_p,
      z == 0 & M_p == 0 ~ b
    )
  })
  p_g_wc <- p_valeur(T_obs, T_perms)
  
  # ─── SCÉNARIO 5 : Censure Administrative ────────────────────────────
  Y_obs_a <- pmin(Y_pot, tau)
  M_a     <- as.integer(Y_pot <= tau)
  
  # Worst-case control
  Yg0_a   <- case_when(
    Z == 0 & M_a == 0 ~ s,
    Z == 1 & M_a == 0 ~ as.double(tau),
    M_a == 1          ~ Y_obs_a
  )
  T_obs   <- sum(Z * rank(Yg0_a, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    M_p   <- as.integer(yp <= tau)
    Y_o_p <- pmin(yp, tau)
    case_when(
      z == 0 & M_p == 0 ~ s,
      z == 1 & M_p == 0 ~ as.double(tau),
      M_p == 1          ~ Y_o_p
    )
  })
  p_a <- p_valeur(T_obs, T_perms)
  
  # Worst composite
  Yg0_wc_a <- case_when(
    Z == 1          ~ pmin(Y_obs_a, b),
    Z == 0 & M_a == 1 ~ Y_obs_a,
    Z == 0 & M_a == 0 ~ b
  )
  T_obs   <- sum(Z * rank(Yg0_wc_a, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    M_p   <- as.integer(yp <= tau)
    Y_o_p <- pmin(yp, tau)
    case_when(
      z == 1          ~ pmin(Y_o_p, b),
      z == 0 & M_p == 1 ~ Y_o_p,
      z == 0 & M_p == 0 ~ b
    )
  })
  p_a_wc <- p_valeur(T_obs, T_perms)
  
  return(c(p_nocensure, p_m1, p_m1_wc, p_logrank,
           p_m2, p_m2_wc, p_g, p_g_wc, p_a, p_a_wc))
}
# ═══════════════════════════════════════════════════════
# ─── TEST DE TEMPS SUR 1 SIMULATION ────────────────────
# ═══════════════════════════════════════════════════════
cat("Test de durée sur 1 simulation...\n")
t <- system.time(
  une_simulation(n_par_groupe = 500, p_cens = 0.90, seed = 1)
)
cat(sprintf("1 simulation : %.1f secondes\n", t["elapsed"]))
cat(sprintf("Temps total estimé : %.1f minutes\n", 
            t["elapsed"] * n_simul / 7 * 6 / 60))

# ═════════════════════════════════════════════════════════════════════
# ─── BOUCLE PRINCIPALE ───────────────────────────────────────────────
# ═════════════════════════════════════════════════════════════════════

tailles_N    <- c(500, 250)
taux_censure <- c(0.10, 0.20, 0.30)

tous_les_tableaux <- list()

for (N in tailles_N) {
  for (tc in taux_censure) {
    
    p_cens_actuel <- 1 - tc
    cat(sprintf("\n=== RUNNING: N = %d par groupe | Censure = %d%% ===\n",
                N, tc * 100))
    
    set.seed(2025)
    seeds     <- sample.int(1e6, n_simul)
    nb_coeurs <- parallel::detectCores() - 1
    cat("Calcul en cours sur", nb_coeurs, "cœurs...\n")
    
    resultats_list <- parallel::mclapply(seeds, function(s) {
      une_simulation(n_par_groupe = N, p_cens = p_cens_actuel, seed = s)
    }, mc.cores = nb_coeurs)
    
    cat(sprintf("  -> %d simulations terminées\n", length(resultats_list)))
    
    erreurs <- sapply(resultats_list, inherits, "try-error")
    if (any(erreurs)) stop("Erreur sur un cœur : ", resultats_list[erreurs][[1]])
    
    resultats <- do.call(cbind, resultats_list)
    rownames(resultats) <- c("p_nocensure", "p_m1", "p_m1_wc", "p_logrank",
                             "p_m2", "p_m2_wc", "p_g", "p_g_wc", "p_a", "p_a_wc")
    
    taux_rejets <- rowMeans(resultats < alpha) * 100
    
    df_tableau <- data.frame(
      Scénario = c("Sans censure (Réf)",
                   "Monotone 1", "Monotone 1 Composite",
                   "Log-Rank",
                   "Monotone 2", "Monotone 2 Composite",
                   "Générale", "Générale Composite",
                   "Administrative", "Administrative Composite"),
      Taux_de_rejet_pct = round(taux_rejets, 2)
    )
    
    nom_config <- paste0("N", N, "_Censure", tc * 100)
    tous_les_tableaux[[nom_config]] <- df_tableau
    
    saveRDS(tous_les_tableaux, "resultats_partiel.rds")
  }
}

# ═════════════════════════════════════════════════════════════════════
# ─── AFFICHAGE ────────────────────────────────────────────────────────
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