library(survival)
library(dplyr)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 250
s     <- 70
b     <- 70
alpha <- 0.05
n_perm <- 500
n_simul <- 500
tau  <- 30
# Contrôle : exponentielle simple (médiane = 15 mois)
lambda_c <- log(2) / 15

# Expérimental : three-piece exponential
lambda_e1 <- log(2) / 25   # piece 1 : médiane 25
lambda_e2 <- log(2) / 18   # piece 2 : médiane 18
lambda_e3 <- log(2) / 13   # piece 3 : médiane 13
t_e1      <- 9              # 1er point de changement
t_e2      <- 18             # 2e point de changement

# Points charnières dans l'espace des U
S_e_at_t1 <- exp(-lambda_e1 * t_e1)
S_e_at_t2 <- S_e_at_t1 * exp(-lambda_e2 * (t_e2 - t_e1))
u_e1_star  <- 1 - S_e_at_t1
u_e2_star  <- 1 - S_e_at_t2

# Horizon de temps
t_max <- 36

# ─── Quantiles ────────────────────────────────────────────────────────
F_inv_controle <- function(u) {
  -log(1 - u) / lambda_c   # exponentielle simple
}

F_inv_exp <- function(u) {
  ifelse(
    u <= u_e1_star,
    -log(1 - u) / lambda_e1,
    ifelse(
      u <= u_e2_star,
      t_e1 - (log(1 - u) + lambda_e1 * t_e1) / lambda_e2,
      t_e2 - (log(1 - u) + lambda_e1 * t_e1 +
                lambda_e2 * (t_e2 - t_e1)) / lambda_e3
    )
  )
}

taux_censure <- 0.30
u_grid <- seq(1e-6, 1 - 1e-6, length.out = 1e6)
tau_M0 <- -log(taux_censure) / lambda_c
tau_M1 <- uniroot(function(t) mean(F_inv_exp(u_grid) > t) - taux_censure,
                  interval = c(1, 200))$root
cat(sprintf("tau_M0 : %.2f mois\n", tau_M0))
cat(sprintf("tau_M1 : %.2f mois\n", tau_M1))

# Vérification manuelle
cat(mean(F_inv_exp(u_grid) > tau_M1))   # doit être 0.10
cat(mean(F_inv_controle(u_grid) > tau_M0))  # doit être 0.10

# ─── Vérification rapide des médianes ─────────────────────────────────
cat(sprintf("Médiane contrôle    : %.2f mois\n", F_inv_controle(0.5)))
cat(sprintf("Médiane expérimental: %.2f mois\n", F_inv_exp(0.5)))

# ─── Graphique des courbes de survie ──────────────────────────────────
t_seq <- seq(0, 72, by = 0.1)
S_c   <- exp(-lambda_c * t_seq)
S_e   <- ifelse(
  t_seq <= t_e1,
  exp(-lambda_e1 * t_seq),
  ifelse(
    t_seq <= t_e2,
    S_e_at_t1 * exp(-lambda_e2 * (t_seq - t_e1)),
    S_e_at_t2 * exp(-lambda_e3 * (t_seq - t_e2))
  )
)

plot(t_seq, S_c, type = "l", col = "steelblue", lwd = 2,
     ylim = c(0, 1), xlab = "Temps (mois)", ylab = "S(t)",
     main = "Courbes de survie théoriques")
lines(t_seq, S_e, col = "firebrick", lwd = 2, lty = 2)
abline(v = c(t_e1, t_e2), col = "gray60", lty = 3)
abline(h = 0.5, col = "gray40", lty = 3)
legend("topright",
       legend = c("Contrôle — Exp(méd. 15)",
                  "Expérimental — 3-piece Exp",
                  "Points de changement (9, 18 mois)"),
       col    = c("steelblue", "firebrick", "gray60"),
       lwd    = c(2, 2, 1), lty = c(1, 2, 3))

une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  Y_controle     <- F_inv_controle(runif(n_par_groupe))
  Y_experimental <- F_inv_exp(runif(n_par_groupe))
  
  Y_pot <- c(Y_controle,Y_experimental)
  
  seuil_M1 <- tau_M1
  seuil_M0 <- tau_M0
  
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  C <- ifelse(Z == 1, seuil_M1, seuil_M0)
  
  Y_obs <- pmin(Y_pot,C)
  M <- as.integer(Y_pot <= C)
  
  # ── Statistique 1 : Worst-case control ──────────────────────────────
  Yg0   <- case_when(
    Z == 0 & M == 0 ~ s, 
    Z == 1 & M == 0 ~ tau_M1,
    M == 1          ~ Y_obs
  )
  
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  T_perm <- replicate(n_perm, {
    Z_perm   <- sample(Z)
    
    C_p     <- ifelse(Z_perm == 1, seuil_M1, seuil_M0)       
    Y_obs_p <- pmin(Y_pot,C_p)
    M_p     <- as.integer(Y_pot <= C) 
    
    Yg0_perm <- case_when(
      Z_perm == 0 & M_p == 0 ~ s, 
      Z_perm == 1 & M_p == 0 ~ tau_M1,
      M_p == 1               ~ Y_obs_p
    )
    
    rangs_perm <- rank(Yg0_perm, ties.method = "first")
    sum(Z_perm * rangs_perm)
  })
  
  p1 <- min(1, 2 * min(mean(T_perm >= T_obs), mean(T_perm <= T_obs)))
  
  # ── Statistique 2 : Worst composite ─────────────────────────────────
  Yg0_wc <- case_when(
    Z == 1          ~ pmin(Y_obs, b),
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
      Z_perm_wc == 1             ~ pmin(Y_obs_pwc, b),
      Z_perm_wc == 0 & M_pwc == 1 ~ Y_obs_pwc,
      Z_perm_wc == 0 & M_pwc == 0 ~ b
    )
    rangs_perm_wc <- rank(Yg0_perm_wc, ties.method = "first")
    sum(Z_perm_wc * rangs_perm_wc)
  })
  
  p2 <- min(1, 2 * min(mean(T_perm_wc >= T_obs_wc), mean(T_perm_wc <= T_obs_wc)))
  
  delta_lr  <- as.integer(Y_pot <= C)
  p_lr <- survdiff(Surv(Y_obs, delta_lr) ~ Z)
  p_logrank <- 1 - pchisq(p_lr$chisq, df = 1)
  
  c(p_value = p1, p_value_wc = p2, p_log = p_logrank)
}

# ─── 100 simulations ──────────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

resultats   <- pbsapply(seeds, une_simulation)
p_values    <- resultats["p_value",    ]
p_values_wc <- resultats["p_value_wc", ]
p_logrank   <- resultats["p_log", ]

# ─── Résultats ────────────────────────────────────────────────────────
cat("=== Scénario E — Censure Administrative (H1 vraie) ===\n\n")

cat("── Worst-case control (s =", s, ") ──\n")
cat(sprintf("  Puissance empirique : %.1f %%\n", mean(p_values < alpha) * 100))
cat(sprintf("  P-values : min=%.3f | médiane=%.3f | max=%.3f\n\n",
            min(p_values), median(p_values), max(p_values)))

cat("── Worst composite (b =", b, ") ──\n")
cat(sprintf("  Puissance empirique : %.1f %%\n", mean(p_values_wc < alpha) * 100))
cat(sprintf("  P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
            min(p_values_wc), median(p_values_wc), max(p_values_wc)))
cat("Log-rank test: ", mean(p_logrank < alpha)*100,"%")

# ─── Visualisation ────────────────────────────────────────────────────
par(mfrow = c(1, 2))

hist(p_values, breaks = 20, freq = FALSE,
     main = sprintf("Worst-case (s=%d)", s),
     xlab = "p-value", ylab = "Densité", col = "steelblue")
abline(h = 1,     col = "red",        lty = 2)
abline(v = alpha, col = "darkorange", lty = 2)

hist(p_values_wc, breaks = 20, freq = FALSE,
     main = sprintf("Worst composite (b=%d)", b),
     xlab = "p-value", ylab = "Densité", col = "darkorange")
abline(h = 1,     col = "red",        lty = 2)
abline(v = alpha, col = "darkorange", lty = 2)

par(mfrow = c(1, 1))