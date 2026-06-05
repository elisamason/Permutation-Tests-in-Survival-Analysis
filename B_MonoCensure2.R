# This was the very first implementation;
# not presented in the report, one should rather refer to the file with ‘Li’ in the title. 
library(survival)
library(dplyr)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500
mediane      <- 15
lambda       <- log(2) / mediane
lambda_cens  <- 1/10
F_inv        <- function(u, lambda) -log(1 - u) / lambda

delta  <- 0       # H0
alpha  <- 0.05
n_perm <- 1000
n_simul <- 1000

# Seuils pour les deux statistiques
s <- 60    # worst-case control
b <- 10   # worst composite

# ─── Fonction : une simulation → deux p-values ────────────────────────
une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # 1. Censure monotone inversée : C_exp <= C_ctrl
  C_experimental <- rexp(n_par_groupe, rate = lambda_cens)
  delta_cens     <- rexp(n_par_groupe, rate = lambda_cens)
  C_controle     <- C_experimental + delta_cens
  
  # 2. Temps de survie sous H0 (même loi)
  temps_controle     <- F_inv(runif(n_par_groupe), lambda)
  temps_experimental <- F_inv(runif(n_par_groupe), lambda)
  
  # 3. Temps observés + indicateur d'événement
  donnees <- data.frame(
    time  = c(pmin(temps_controle,     C_controle),
              pmin(temps_experimental, C_experimental)),
    event = c(as.integer(temps_controle     <= C_controle),
              as.integer(temps_experimental <= C_experimental)),
    group = rep(c("control", "experimental"), each = n_par_groupe)
  )
  
  Z <- as.integer(donnees$group == "experimental")
  Y <- donnees$time
  M <- donnees$event
  
  # ── Statistique 1 : Worst-case control potential outcome ────────────
  Yg0   <- ifelse(Z == 0 & M == 0, s, Y)
  rangs <- rank(Yg0, ties.method = "random")
  T_obs <- sum(Z * rangs)
  
  T_perm <- replicate(n_perm, {
    Z_perm <- sample(Z)
    Yg0_perm <- ifelse(Z_perm == 0 & M == 0, s, Y)
    rangs_perm <- rank(Yg0_perm, ties.method = "random")
    sum(Z_perm * rangs_perm)
  })
  
  p1 <- mean(T_perm >= T_obs)
  
  # ── Statistique 2 : Worst composite control potential outcome ───────
  Yg0_wc <- case_when(
    Z == 1 & M == 0 ~ pmin(Y, b),
    M == 1          ~ Y,
    Z == 0 & M == 0 ~ b
  )
  rangs_wc <- rank(Yg0_wc, ties.method = "random")
  T_obs_wc <- sum(Z * rangs_wc)
  
  T_perm_wc <- replicate(n_perm, {
    Z_perm_wc <- sample(Z)
    Yg0_perm_wc <- case_when(
      Z_perm_wc == 1 & M == 0 ~ pmin(Y, b),
      M == 1          ~ Y,
      Z_perm_wc == 0 & M == 0 ~ b
    )
    rangs_perm_wc <- rank(Yg0_perm_wc, ties.method = "random")
    sum(Z_perm_wc * rangs_perm_wc)
  })
  
  p2 <- mean(T_perm_wc >= T_obs_wc)
  
  c(p_value = p1, p_value_wc = p2)
}

# ─── 100 simulations ──────────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

resultats <- sapply(seeds, une_simulation)  
p_values    <- resultats["p_value",    ]
p_values_wc <- resultats["p_value_wc", ]

# ─── Résultats ────────────────────────────────────────────────────────
cat("=== Scénario avec censure monotone inversée — C_exp ≤ C_ctrl — H0 vraie ===\n\n")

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