library(survival)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500

# Contrôle : three-piece exponential (cp: 2, 6 mois)
lambda_c1 <- log(2) / 14
lambda_c2 <- log(2) / 10
lambda_c3 <- log(2) / 15
tc1       <- 2
tc2       <- 6

# Expérimental : two-piece exponential (cp: 2 mois)
lambda_e1 <- log(2) / 7
lambda_e2 <- log(2) / 15
te1       <- 2

# Points charnières dans l'espace des U
Sc_at_tc1 <- exp(-lambda_c1 * tc1)
Sc_at_tc2 <- Sc_at_tc1 * exp(-lambda_c2 * (tc2 - tc1))
u_c1_star <- 1 - Sc_at_tc1
u_c2_star <- 1 - Sc_at_tc2

Se_at_te1 <- exp(-lambda_e1 * te1)
u_e1_star <- 1 - Se_at_te1

alpha   <- 0.05
n_perm  <- 1000
n_simul <- 10000

# ─── Quantiles ────────────────────────────────────────────────────────
F_inv_controle <- function(u) {
  ifelse(
    u <= u_c1_star,
    -log(1 - u) / lambda_c1,
    ifelse(
      u <= u_c2_star,
      tc1 - (log(1 - u) + lambda_c1 * tc1) / lambda_c2,
      tc2 - (log(1 - u) + lambda_c1 * tc1 +
               lambda_c2 * (tc2 - tc1)) / lambda_c3
    )
  )
}

F_inv_exp <- function(u) {
  ifelse(
    u <= u_e1_star,
    -log(1 - u) / lambda_e1,
    te1 - (log(1 - u) + lambda_e1 * te1) / lambda_e2
  )
}

# ─── Vérification rapide ───────────────────────────────────────────────
cat(sprintf("S_c(2) = %.4f  |  S_c(6) = %.4f\n", Sc_at_tc1, Sc_at_tc2))
cat(sprintf("S_e(2) = %.4f\n", Se_at_te1))
cat(sprintf("Médiane contrôle    : %.2f mois\n", F_inv_controle(0.5)))
cat(sprintf("Médiane expérimental: %.2f mois\n", F_inv_exp(0.5)))

# ─── Graphique des courbes de survie ──────────────────────────────────
t_seq <- seq(0, 60, by = 0.1)

S_c <- ifelse(
  t_seq <= tc1,
  exp(-lambda_c1 * t_seq),
  ifelse(
    t_seq <= tc2,
    Sc_at_tc1 * exp(-lambda_c2 * (t_seq - tc1)),
    Sc_at_tc2 * exp(-lambda_c3 * (t_seq - tc2))
  )
)

S_e <- ifelse(
  t_seq <= te1,
  exp(-lambda_e1 * t_seq),
  Se_at_te1 * exp(-lambda_e2 * (t_seq - te1))
)

plot(t_seq, S_c, type = "l", col = "steelblue", lwd = 2,
     ylim = c(0, 1), xlab = "Temps (mois)", ylab = "S(t)",
     main = "Courbes de survie théoriques")
lines(t_seq, S_e, col = "firebrick", lwd = 2, lty = 2)
abline(v = c(tc1, tc2), col = "gray60", lty = 3)
abline(h = 0.5,          col = "gray40", lty = 3)
legend("topright",
       legend = c("Contrôle — 3-piece Exp (cp: 2, 6)",
                  "Expérimental — 2-piece Exp (cp: 2)",
                  "Points de changement (2, 6 mois)"),
       col = c("steelblue", "firebrick", "gray60"),
       lwd = c(2, 2, 1), lty = c(1, 2, 3))

# ─── Fonction : une simulation → une p-value ──────────────────────────
une_simulation <- function(seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  temps_controle     <- F_inv_controle(runif(n_par_groupe))
  temps_experimental <- F_inv_exp(runif(n_par_groupe))
  
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  Y <- c(temps_controle, temps_experimental)
  
  rangs <- rank(Y, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  T_perm <- replicate(n_perm, {
    Z_perm <- sample(Z)
    sum(Z_perm * rangs)
  })
  
  # p-value
  mean(T_perm >= T_obs)
}

# ─── 1000 simulations ──────────────────────────────────────────────────
set.seed(2025)
seeds    <- sample.int(1e6, n_simul)
p_values <- pbsapply(seeds, une_simulation)

# ─── Résultats ────────────────────────────────────────────────────────
taux_rejet <- mean(p_values < alpha)
cat("\n=== Scénario F No Censure ===\n")
cat(sprintf("Simulations         : %d\n",     n_simul))
cat(sprintf("Puissance empirique : %.1f %%\n", taux_rejet * 100))
cat(sprintf("P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
            min(p_values), median(p_values), max(p_values)))

# ─── Visualisation des p-values ───────────────────────────────────────
hist(p_values,
     breaks = 20, freq = FALSE,
     main   = "Distribution des p-values — Hazard initial élevé (expérimental)",
     xlab   = "p-value", ylab = "Densité",
     col    = "steelblue")
abline(h = 1,     col = "red",        lty = 2)
abline(v = alpha, col = "darkorange", lty = 2)
legend("topright",
       c("Uniforme(0,1)", sprintf("α = %.2f", alpha)),
       col = c("red", "darkorange"), lty = 2)