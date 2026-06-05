library(survival)
library(dplyr)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500
n_total      <- n_par_groupe*2
mediane      <- 15
lambda       <- log(2) / mediane
F_inv        <- function(u, lambda) -log(1 - u) / lambda

delta  <- 0       # H0
alpha  <- 0.05
n_perm <- 1000
n_simul <- 1000

# Seuils pour les deux statistiques
s <- 70    # worst-case control
b <- 70    # worst composite
b2 <- 0 
tau <- 30
#F_inv(0.9+0.05,lambda)

# Paramètres de censure monotone
p_cens <- 0.9    # ~ 10% manquants sous contrôle  (1 - (p-q) = 1 - 0.85)
q_cens <- 0.05   # écart entre les deux seuils

# ─── Fonction : une simulation → deux p-values ────────────────────────
une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  Y_pot <- F_inv(runif(n_total), lambda)
  
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  
  Yg0  <- ifelse(Z == 1, Y_pot - delta, Y_pot)
  rangs <- rank(Yg0, ties.method = "first")
  T_o <- sum(Z * rangs)
  
  # 3. Distribution de permutation
  T_p <- replicate(n_perm, {
    Z_perm <- sample(Z)
    sum(Z_perm * rangs) # pas besoin de recalculer le rang car delta = 0 donc YgO ne change pas 
  })
  
  # 4. P-value
  p_droite <- mean(T_p >= T_o)
  p_gauche <- mean(T_p <= T_o)
  
  p <- min(1, 2 * min(p_droite, p_gauche))
  
  seuil_M1 <- F_inv(p_cens + q_cens,lambda)
  seuil_M0 <- F_inv(p_cens - q_cens,lambda)
  
  C <- ifelse(Z == 1, seuil_M1, seuil_M0)
  
  Y_obs <- pmin(Y_pot, C)
  M <- as.integer(Y_pot <= C)
  
  # ── Statistique 1 : Worst-case control potential outcome ────────────
  Yg0   <- ifelse(Z == 0 & M == 0, s, Y_obs)
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  T_perm <- replicate(n_perm, {
    Z_perm   <- sample(Z)
    
    C_p     <- ifelse(Z_perm == 1, seuil_M1, seuil_M0) 
    M_p     <- as.integer(Y_pot <= C_p)       #sous H_0, Y_pot reste identique même si on a permuté les traitements           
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
  rangs_wc <- rank(Yg0_wc, ties.method = "first")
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
    rangs_perm_wc <- rank(Yg0_perm_wc, ties.method = "first")
    sum(Z_perm_wc * rangs_perm_wc)
  })
  
  p2 <- min(1, 2 * min(mean(T_perm_wc >= T_obs_wc), mean(T_perm_wc <= T_obs_wc)))
  
  # Log-rank test
  delta_lr  <- as.integer(Y_pot <= C)
  p_lr <- survdiff(Surv(Y_obs, delta_lr) ~ Z)
  p_logrank <- 1 - pchisq(p_lr$chisq, df = 1)
  
  #_____________MONO CENSURE 2______________
  
  seuil_M1_2 <- F_inv(p_cens - q_cens,lambda)
  seuil_M0_2 <- F_inv(p_cens + q_cens,lambda)
  
  C_2 <- ifelse(Z == 1, seuil_M1_2, seuil_M0_2)
  
  Y_obs2 <- pmin(Y_pot, C_2)
  M2 <- as.integer(Y_pot <= C_2)
  
  # ── Statistique 1 : Worst-case control potential outcome ────────────
  Yg02   <- ifelse(Z == 0 & M2 == 0, s, Y_obs2)
  rangs2 <- rank(Yg02, ties.method = "first")
  T_obs2 <- sum(Z * rangs2)
  
  T_perm2 <- replicate(n_perm, {
    Z_perm2   <- sample(Z)
    
    C_p2     <- ifelse(Z_perm2 == 1, seuil_M1_2, seuil_M0_2) 
    M_p2    <- as.integer(Y_pot <= C_p2)       #sous H_0, Y_pot reste identique même si on a permuté les traitements           
    Y_obs_p2 <- pmin(Y_pot, C_p2) 
    
    Yg0_perm2 <- ifelse(Z_perm2 == 0 & M_p2 == 0, s, Y_obs_p2)
    rangs_perm2 <- rank(Yg0_perm2, ties.method = "first")
    sum(Z_perm2 * rangs_perm2)
  })
  
  p3 <- min(1, 2 * min(mean(T_perm2 >= T_obs2), mean(T_perm2 <= T_obs2)))
  
  # ── Statistique 2 : Worst composite control potential outcome ───────
  Yg0_wc2 <- case_when(
    Z == 1 & M2 == 0 ~ pmin(Y_obs2, b2),
    M2 == 1          ~ Y_obs2,
    Z == 0 & M2 == 0 ~ b2
  )
  rangs_wc2 <- rank(Yg0_wc2, ties.method = "first")
  T_obs_wc2 <- sum(Z * rangs_wc2)
  
  T_perm_wc2 <- replicate(n_perm, {
    Z_perm_wc2   <- sample(Z)
    
    C_pwc2     <- ifelse(Z_perm_wc2 == 1, seuil_M1_2, seuil_M0_2) 
    M_pwc2   <- as.integer(Y_pot <= C_pwc2)                
    Y_obs_pwc2 <- pmin(Y_pot, C_pwc2) 
    
    Yg0_perm_wc2 <- case_when(
      Z_perm_wc2 == 1 & M_pwc2 == 0 ~ pmin(Y_obs_pwc2, b2),
      M_pwc2 == 1                  ~ Y_obs_pwc2,
      Z_perm_wc2 == 0 & M_pwc2 == 0 ~ b2
    )
    rangs_perm_wc2 <- rank(Yg0_perm_wc2, ties.method = "first")
    sum(Z_perm_wc2 * rangs_perm_wc2)
  })
  
  p4 <- min(1, 2 * min(mean(T_perm_wc2 >= T_obs_wc2), mean(T_perm_wc2 <= T_obs_wc2)))
  
  #__________________General Censure____________________
  
  s_M1 <- F_inv(p_cens,lambda)
  s_M0 <- F_inv(p_cens,lambda)
  
  Cg <- ifelse(Z == 1, s_M1, s_M0)
  
  Y_obs_g <- pmin(Y_pot,Cg)
  Mg <- as.integer(Y_pot <= Cg)
  
  # ── Statistique 1 : Worst-case control potential outcome ──────────────
  Yg0_g   <- ifelse(Mg == 0 & Z == 0, s, Y_obs_g)
  rangs_g <- rank(Yg0_g, ties.method = "first")
  T_obs_g <- sum(Z * rangs_g)
  
  T_perm_g <- replicate(n_perm, {
    Z_perm_g   <- sample(Z)
    
    C_p_g     <- ifelse(Z_perm_g == 1, s_M1, s_M0) 
    M_p_g     <- as.integer(Y_pot <= C_p_g)      #sous H_0, Y_pot reste identique même si on a permuté les traitements           
    Y_obs_p_g <- pmin(Y_pot,C_p_g)
    
    Yg0_perm_g <- ifelse(Z_perm_g == 0 & M_p_g == 0, s, Y_obs_p_g)
    
    rangs_perm_g <- rank(Yg0_perm_g, ties.method = "first")
    sum(Z_perm_g * rangs_perm_g)
  })
  
  p5 <- min(1, 2 * min(mean(T_perm_g >= T_obs_g), mean(T_perm_g <= T_obs_g)))
  
  # ── Statistique 2 : Worst composite control potential outcome ─────────
  Yg0_wc_g <- case_when(
    Z == 1 & Mg == 1 ~ pmin(Y_obs_g, b),
    Z == 1 & Mg == 0 ~ Y_obs_g,
    Z == 0 & Mg == 1 ~ Y_obs_g,
    Z == 0 & Mg == 0 ~ b
  )
  rangs_wc_g <- rank(Yg0_wc_g, ties.method = "first")
  T_obs_wc_g <- sum(Z * rangs_wc_g)
  
  T_perm_wc_g <- replicate(n_perm, {
    Z_perm_wc_g   <- sample(Z)
    
    C_pwc_g     <- ifelse(Z_perm_wc_g == 1, s_M1, s_M0) 
    M_pwc_g    <- as.integer(Y_pot <= C_pwc_g)             
    Y_obs_pwc_g <- pmin(Y_pot, C_pwc_g)
    
    Yg0_perm_wc_g <- case_when(
      Z_perm_wc_g == 1 & M_pwc_g == 1 ~ pmin(Y_obs_pwc_g, b),
      Z_perm_wc_g == 1 & M_pwc_g == 0 ~ Y_obs_pwc_g,
      Z_perm_wc_g == 0 & M_pwc_g == 1 ~ Y_obs_pwc_g,
      Z_perm_wc_g == 0 & M_pwc_g == 0 ~ b
    )
    rangs_perm_wc_g <- rank(Yg0_perm_wc_g, ties.method = "first")
    sum(Z_perm_wc_g * rangs_perm_wc_g)
  })
  
  p2_g <- min(1, 2 * min(mean(T_perm_wc_g >= T_obs_wc_g), mean(T_perm_wc_g <= T_obs_wc_g)))
  
  #---------------Censure Administrative------------------
  
  C_a <- ifelse(Z == 1, tau, tau)
  Y_obs_a <- pmin(Y_pot,C_a)
  M_a <- as.integer(Y_pot <= C_a)
  
  # ── Statistique 1 : Worst-case control potential outcome ──────────────
  Yg0_a   <- case_when(
    Z == 0 & M_a == 0 ~ s, 
    Z == 1 & M_a == 0 ~ tau,
    M_a == 1          ~ Y_obs_a
  )
  
  rangs_a <- rank(Yg0_a, ties.method = "first")
  T_obs_a <- sum(Z * rangs_a)
  
  T_perm_a <- replicate(n_perm, {
    Z_perm_a   <- sample(Z)
    
    C_p_a     <- ifelse(Z_perm_a == 1, tau, tau)       
    Y_obs_p_a <- pmin(Y_pot,C_p_a)
    M_p_a     <- as.integer(Y_pot <= C_p_a) 
    
    Yg0_perm_a <- case_when(
      Z_perm_a == 0 & M_p_a == 0 ~ s, 
      Z_perm_a == 1 & M_p_a == 0 ~ tau,
      M_p_a == 1               ~ Y_obs_p_a
    )
    
    rangs_perm_a <- rank(Yg0_perm_a, ties.method = "first")
    sum(Z_perm_a * rangs_perm_a)
  })
  
  p6 <- min(1, 2 * min(mean(T_perm_a >= T_obs_a), mean(T_perm_a <= T_obs_a)))
  
  # ── Statistique 2 : Worst composite control potential outcome ─────────
  Yg0_wc_a <- case_when(
    Z == 1          ~ pmin(Y_obs_a, b),
    Z == 0 & M_a == 1 ~ Y_obs_a,
    Z == 0 & M_a == 0 ~ b
  )
  
  rangs_wc_a <- rank(Yg0_wc_a, ties.method = "first")
  T_obs_wc_a <- sum(Z * rangs_wc_a)
  
  T_perm_wc_a <- replicate(n_perm, {
    Z_perm_wc_a   <- sample(Z)
    
    C_pwc_a     <- ifelse(Z_perm_wc_a == 1, tau, tau) 
    M_pwc_a    <- as.integer(Y_pot <= C_pwc_a)             
    Y_obs_pwc_a <- pmin(Y_pot, C_pwc_a)
    
    Yg0_perm_wc_a <- case_when(
      Z_perm_wc_a == 1             ~ pmin(Y_obs_pwc_a, b),
      Z_perm_wc_a == 0 & M_pwc_a == 1 ~ Y_obs_pwc_a,
      Z_perm_wc_a == 0 & M_pwc_a == 0 ~ b
    )
    rangs_perm_wc_a <- rank(Yg0_perm_wc_a, ties.method = "first")
    sum(Z_perm_wc_a * rangs_perm_wc_a)
  })
  
  p7 <- min(1, 2 * min(mean(T_perm_wc_a >= T_obs_wc_a), mean(T_perm_wc_a <= T_obs_wc_a)))
  
  #______________________________________________________
  
  c(p_nocensure = p, 
    p_value = p1, 
    p_value_wc = p2,
    p_logrank = p_logrank, 
    p2_value = p3,
    p_value_wc2 = p4,
    p_general = p5,
    p_general_wc = p2_g,
    p_admin = p6,
    p_admin_wc = p7)
}

# ─── Simulations ──────────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

resultats   <- pbsapply(seeds, une_simulation)
p           <- resultats["p_nocensure", ]
p_values    <- resultats["p_value",    ]
p_values_wc <- resultats["p_value_wc", ]
p_logranks  <- resultats["p_logrank",  ]
p_mono      <- resultats["p2_value", ]
p_mono_wc   <- resultats["p_value_wc2", ]
p_general   <- resultats["p_general", ]
p_general_wc <- resultats["p_general_wc", ]
p_admin     <- resultats["p_admin", ]
p_admin_wc  <- resultats["p_admin_wc", ]


# ─── Résultats ────────────────────────────────────────────────────────

cat("=== Scénario B - H0 holds ===\n")
cat("Taux de rejet sans censure :", mean(p < alpha) * 100)

cat("Taux de rejet censure monotone :", mean(p_values < alpha) * 100)
cat("Taux de rejet censure monotone composite : ", mean(p_values_wc < alpha) * 100)

cat("Taux de rejet du log rank : ", mean(p_logranks < alpha) * 100)
cat("Taux de rejet censure monotone 2 : ", mean(p_mono < alpha) * 100)
cat("Taux de rejet censure monotone 2 composite : ", mean(p_mono_wc < alpha) * 100)

cat("Taux de rejet censure generale : ", mean(p_general < alpha) * 100)
cat("Taux de rejet censure generale composite : ", mean(p_general_wc < alpha) * 100)

cat("Taux de rejet censure admin : ", mean(p_admin < alpha) * 100)
cat("Taux de rejet censure admin composite : ", mean(p_admin_wc < alpha) * 100)