# First attempt at merging the various censoring mechanisms for Scenario A
library(survival)
library(dplyr)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500
lambda_c     <- log(2) / 15
lambda1      <- log(2) / 15
lambda2      <- log(2) / 21
t_charniere  <- 6
u_star       <- 1 - exp(-lambda1 * t_charniere)

s     <- 70     # seuil worst-case control
b     <- 170    # seuil worst composite
alpha  <- 0.05
n_perm <- 100
n_simul <- 100

# ─── Quantiles ────────────────────────────────────────────────────────
F_inv_controle <- function(u) -log(1 - u) / lambda_c

F_inv_exp <- function(u) {
  ifelse(
    u <= u_star,
    -log(1 - u) / lambda1,
    t_charniere - (log(1 - u) + lambda1 * t_charniere) / lambda2
  )
}

p_cens <- 0.9    # ~ 10% manquants sous contrôle  (1 - (p-q) = 1 - 0.85)
q_cens <- 0.05 

# ─── Fonction : une simulation → deux p-values ────────────────────────
une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # 2. Temps de survie (effet tardif sous H1)
  Y_ctr_pot     <- F_inv_controle(runif(n_par_groupe))
  Y_trt_pot     <- F_inv_exp(runif(n_par_groupe))
  
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  Y_pot <- c(Y_ctr_pot, Y_trt_pot)
  
  seuil_M1 <- F_inv_controle(p_cens + q_cens)
  seuil_M0 <- F_inv_controle(p_cens - q_cens)
  
  C <- ifelse(Z == 1, seuil_M1, seuil_M0)
  
  Y_obs <- pmin(Y_pot, C)
  M <- as.integer(Y_pot <= C)
  
  Yg0   <- ifelse(Z == 1, Y_pot - 0, Y_pot)   # delta = 0 sous H0
  Yg0
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  # 3. Distribution de permutation
  T_perm <- replicate(n_perm, {
    Z_perm <- sample(Z)
    sum(Z_perm * rangs)
  })
  
  p <- mean(T_perm >= T_obs)
  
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
  
  rangs_wc <- rank(Yg0_wc, ties.method = "first")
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
    rangs_perm_wc <- rank(Yg0_perm_wc, ties.method = "first")
    sum(Z_perm_wc * rangs_perm_wc)
  })
  
  p2 <- mean(T_perm_wc >= T_obs_wc)
  
  delta_lr  <- as.integer(Y_pot <= C)
  p_lr <- survdiff(Surv(Y_obs, delta_lr) ~ Z)
  p_logrank <- 1 - pchisq(p_lr$chisq, df = 1)
  
  c(p_nocensure = p, p_value = p1, p_value_wc = p2,p_logrank = p_logrank)
}

# ─── 100 simulations ──────────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

resultats   <- pbsapply(seeds, une_simulation)  
p           <- resultats["p_nocensure", ]
p_values    <- resultats["p_value",    ]
p_values_wc <- resultats["p_value_wc", ]
p_logranks  <- resultats["p_logrank",  ]

# ─── Résultats ────────────────────────────────────────────────────────

taux_rejet <- mean(p_values < alpha)

cat("=== Scénario Delayed Effect — H1 vraie ===\n")
cat(sprintf("Simulations   : %d\n", n_simul))
cat(sprintf("Taux de rejet : %.1f %%  (= puissance empirique du test)\n",
            taux_rejet * 100))
cat(sprintf("P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
            min(p_values), median(p_values), max(p_values)))

cat("=== Scénario A — Delayed Effect + Censure Monotone (H1 vraie) ===\n\n")
cat("── Worst-case control (s =", s, ") ──\n")
cat(sprintf("  Puissance empirique : %.1f %%\n", mean(p_values < alpha) * 100))
cat(sprintf("  P-values : min=%.3f | médiane=%.3f | max=%.3f\n\n",
            min(p_values), median(p_values), max(p_values)))

cat("── Worst composite (b =", b, ") ──\n")
cat(sprintf("  Puissance empirique : %.1f %%\n", mean(p_values_wc < alpha) * 100))
cat(sprintf("  P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
            min(p_values_wc), median(p_values_wc), max(p_values_wc)))

cat("taux de rejet log rank ", mean(p_logranks < alpha) * 100)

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