# All the mechanisms for scenario A, with the two population sizes and the different censoring rates. 
# Note that although the log-rank test was performed here on the data under monotone censoring 1, 
# the results shown in the report correspond to the log-rank test under administrative censoring, 
# as the test was repeated in the A_AdminCensure file. 
# ────────────────────────────────────────────────────────────
library(survival)
library(dplyr)
library(parallel)

# ─── Paramètres ─────────────────────────────────────────────
lambda_c    <- log(2) / 15
lambda1     <- log(2) / 15
lambda2     <- log(2) / 21
t_charniere <- 6
u_star      <- 1 - exp(-lambda1 * t_charniere)

# Loi contrôle : exponentielle simple
F_inv_controle <- function(u) -log(1 - u) / lambda_c

# Loi traitement : exponentielle par morceaux (effet tardif)
F_inv_exp <- function(u) {
  ifelse(
    u <= u_star,
    -log(1 - u) / lambda1,
    t_charniere - (log(1 - u) + lambda1 * t_charniere) / lambda2
  )
}

alpha   <- 0.05
n_perm  <- 500    
n_simul <- 500  

# Paramètres des statistiques (spécifiques à chaque scénario)
s_m1  <- 70  ; b_m1  <- 170   # Monotone 1
s_m2  <- 90  ; b_m2  <- 70    # Monotone 2
s_g   <- 70  ; b_g   <- 70    # Générale
s_a   <- 90  ; b_a   <- 100   # Administrative
tau   <- 30                   # Seuil administratif

q_cens <- 0.05

# ═════════════════════════════════════════════════════════════════════
# ─── HELPERS VECTORISÉS ──────────────────────────────────────────────
# ═════════════════════════════════════════════════════════════════════

# Permutations où Y imputé ne dépend PAS de Z_perm (sans censure)
perm_wilcoxon <- function(Z, Y_imputed, n_perm) {
  r       <- rank(Y_imputed, ties.method = "first")
  Z_perms <- replicate(n_perm, sample(Z)) 
  colSums(Z_perms * r)    
}

# Permutations où Y imputé DÉPEND de Z_perm
perm_wilcoxon_fn <- function(Z, Y_pot, n_perm, impute_fn, ...) {
  Z_perms <- replicate(n_perm, sample(Z))
  apply(Z_perms, 2, function(z) {
    y_imp <- impute_fn(z, Y_pot, ...)
    sum(z * rank(y_imp, ties.method = "first"))
  })
}

# p-valeur bilatérale
p_valeur <- function(T_obs, T_perms) {
  min(1, 2 * min(mean(T_perms >= T_obs), mean(T_perms <= T_obs)))
}

# ═════════════════════════════════════════════════════════════════════
# ─── FONCTION DE SIMULATION ──────────────────────────────────────────
# ═════════════════════════════════════════════════════════════════════

une_simulation <- function(n_par_groupe, p_cens, seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  n_total <- n_par_groupe * 2
  Z       <- rep(c(0L, 1L), each = n_par_groupe)
  
  Y_pot <- c(F_inv_controle(runif(n_par_groupe)),
             F_inv_exp(runif(n_par_groupe)))
  
  # ─── SCÉNARIO 1 : Sans censure ──────────────────────────────────────
  T_obs   <- sum(Z * rank(Y_pot, ties.method = "first"))
  T_perms <- perm_wilcoxon(Z, Y_pot, n_perm)
  p_nocensure <- p_valeur(T_obs, T_perms)
  
  # ─── SCÉNARIO 2 : Monotone 1 ────────────────────────────────────────
  seuil_M1 <- F_inv_controle(p_cens + q_cens)
  seuil_M0 <- F_inv_controle(p_cens - q_cens)
  C_m1     <- ifelse(Z == 1, seuil_M1, seuil_M0)
  Y_obs_m1 <- pmin(Y_pot, C_m1)
  M_m1     <- as.integer(Y_pot <= C_m1)
  
  # test 1
  Yg0_m1  <- ifelse(Z == 0 & M_m1 == 0, s_m1, Y_obs_m1)
  T_obs   <- sum(Z * rank(Yg0_m1, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    C_p <- ifelse(z == 1, seuil_M1, seuil_M0)
    M_p <- as.integer(yp <= C_p)
    ifelse(z == 0 & M_p == 0, s_m1, pmin(yp, C_p))
  })
  p_m1 <- p_valeur(T_obs, T_perms)
  
  # test 2 composite
  Yg0_wc_m1 <- case_when(
    Z == 1 & M_m1 == 1 ~ pmin(Y_obs_m1, b_m1),
    Z == 0 & M_m1 == 1 ~ Y_obs_m1,
    M_m1 == 0          ~ b_m1
  )
  T_obs   <- sum(Z * rank(Yg0_wc_m1, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    C_p   <- ifelse(z == 1, seuil_M1, seuil_M0)
    M_p   <- as.integer(yp <= C_p)
    Y_o_p <- pmin(yp, C_p)
    case_when(
      z == 1 & M_p == 1 ~ pmin(Y_o_p, b_m1),
      z == 0 & M_p == 1 ~ Y_o_p,
      M_p == 0          ~ b_m1
    )
  })
  p_m1_wc <- p_valeur(T_obs, T_perms)
  
  # Log-Rank
  p_lr      <- survdiff(Surv(Y_obs_m1, M_m1) ~ Z)
  p_logrank <- 1 - pchisq(p_lr$chisq, df = 1)
  
  # ─── SCÉNARIO 3 : Monotone 2 ────────────────────────────────────────
  seuil_M1_m2 <- F_inv_controle(p_cens - q_cens)
  seuil_M0_m2 <- F_inv_controle(p_cens + q_cens)
  C_m2        <- ifelse(Z == 1, seuil_M1_m2, seuil_M0_m2)
  Y_obs_m2    <- pmin(Y_pot, C_m2)
  M_m2        <- as.integer(Y_pot <= C_m2)
  
  # test 1
  Yg0_m2  <- ifelse(Z == 0 & M_m2 == 0, s_m2, Y_obs_m2)
  T_obs   <- sum(Z * rank(Yg0_m2, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    C_p <- ifelse(z == 1, seuil_M1_m2, seuil_M0_m2)
    M_p <- as.integer(yp <= C_p)
    ifelse(z == 0 & M_p == 0, s_m2, pmin(yp, C_p))
  })
  p_m2 <- p_valeur(T_obs, T_perms)
  
  # test 2 composite
  Yg0_wc_m2 <- case_when(
    Z == 1 & M_m2 == 0 ~ pmin(Y_obs_m2, b_m2),
    M_m2 == 1          ~ Y_obs_m2,
    Z == 0 & M_m2 == 0 ~ b_m2
  )
  T_obs   <- sum(Z * rank(Yg0_wc_m2, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    C_p   <- ifelse(z == 1, seuil_M1_m2, seuil_M0_m2)
    M_p   <- as.integer(yp <= C_p)
    Y_o_p <- pmin(yp, C_p)
    case_when(
      z == 1 & M_p == 0 ~ pmin(Y_o_p, b_m2),
      M_p == 1          ~ Y_o_p,
      z == 0 & M_p == 0 ~ b_m2
    )
  })
  p_m2_wc <- p_valeur(T_obs, T_perms)
  
  # ─── SCÉNARIO 4 : Censure Générale ──────────────────────────────────
  seuil_g  <- F_inv_controle(p_cens)
  Y_obs_g  <- pmin(Y_pot, seuil_g)
  M_g      <- as.integer(Y_pot <= seuil_g)
  
  # test 1
  Yg0_g   <- ifelse(M_g == 0 & Z == 0, s_g, Y_obs_g)
  T_obs   <- sum(Z * rank(Yg0_g, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    M_p <- as.integer(yp <= seuil_g)
    ifelse(M_p == 0 & z == 0, s_g, pmin(yp, seuil_g))
  })
  p_g <- p_valeur(T_obs, T_perms)
  
  # test 2 composite
  Yg0_wc_g <- case_when(
    Z == 1 & M_g == 1 ~ pmin(Y_obs_g, b_g),
    Z == 1 & M_g == 0 ~ Y_obs_g,
    Z == 0 & M_g == 1 ~ Y_obs_g,
    Z == 0 & M_g == 0 ~ b_g
  )
  T_obs   <- sum(Z * rank(Yg0_wc_g, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    M_p   <- as.integer(yp <= seuil_g)
    Y_o_p <- pmin(yp, seuil_g)
    case_when(
      z == 1 & M_p == 1 ~ pmin(Y_o_p, b_g),
      z == 1 & M_p == 0 ~ Y_o_p,
      z == 0 & M_p == 1 ~ Y_o_p,
      z == 0 & M_p == 0 ~ b_g
    )
  })
  p_g_wc <- p_valeur(T_obs, T_perms)
  
  # ─── SCÉNARIO 5 : Censure Administrative ────────────────────────────
  Y_obs_a <- pmin(Y_pot, tau)
  M_a     <- as.integer(Y_pot <= tau)
  
  # test 1
  Yg0_a   <- case_when(
    Z == 0 & M_a == 0 ~ s_a,
    Z == 1 & M_a == 0 ~ as.double(tau),
    M_a == 1          ~ Y_obs_a
  )
  T_obs   <- sum(Z * rank(Yg0_a, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    M_p   <- as.integer(yp <= tau)
    Y_o_p <- pmin(yp, tau)
    case_when(
      z == 0 & M_p == 0 ~ s_a,
      z == 1 & M_p == 0 ~ as.double(tau),
      M_p == 1          ~ Y_o_p
    )
  })
  p_a <- p_valeur(T_obs, T_perms)
  
  # test 2 composite
  Yg0_wc_a <- case_when(
    Z == 1            ~ pmin(Y_obs_a, b_a),
    Z == 0 & M_a == 1 ~ Y_obs_a,
    Z == 0 & M_a == 0 ~ b_a
  )
  T_obs   <- sum(Z * rank(Yg0_wc_a, ties.method = "first"))
  T_perms <- perm_wilcoxon_fn(Z, Y_pot, n_perm, function(z, yp) {
    M_p   <- as.integer(yp <= tau)
    Y_o_p <- pmin(yp, tau)
    case_when(
      z == 1            ~ pmin(Y_o_p, b_a),
      z == 0 & M_p == 1 ~ Y_o_p,
      z == 0 & M_p == 0 ~ b_a
    )
  })
  p_a_wc <- p_valeur(T_obs, T_perms)
  
  return(c(p_nocensure, p_m1, p_m1_wc, p_logrank,
           p_m2, p_m2_wc, p_g, p_g_wc, p_a, p_a_wc))
}

# ═════════════════════════════════════════════════════════════════════
# ─── TEST DE DURÉE ───────────────────────────────────────────────────
# ═════════════════════════════════════════════════════════════════════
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
    
    # Puissance empirique = taux de rejet sous H1
    puissance <- rowMeans(resultats < alpha) * 100
    
    df_tableau <- data.frame(
      Scénario = c("Sans censure (Réf)",
                   "Monotone 1", "Monotone 1 Composite",
                   "Log-Rank",
                   "Monotone 2", "Monotone 2 Composite",
                   "Générale", "Générale Composite",
                   "Administrative", "Administrative Composite"),
      Puissance_pct = round(puissance, 2)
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
cat("         PUISSANCE EMPIRIQUE — SCÉNARIO A (H1)           \n")
cat("         Effet tardif | lambda2 = log(2)/21              \n")
cat("========================================================\n")

for (nom in names(tous_les_tableaux)) {
  cat("\n--------------------------------------------------------\n")
  cat(" Configuration :", nom, "\n")
  cat("--------------------------------------------------------\n")
  print(tous_les_tableaux[[nom]], row.names = FALSE)
}