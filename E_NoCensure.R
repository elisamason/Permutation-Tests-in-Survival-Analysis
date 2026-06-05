library(survival)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500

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

alpha   <- 0.05
n_perm  <- 1000
n_simul <- 1000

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

# ─── Fonction : une simulation → une p-value ──────────────────────────
une_simulation <- function(seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  # 1. Générer les données (pas de censure)
  temps_controle     <- F_inv_controle(runif(n_par_groupe))
  temps_experimental <- F_inv_exp(runif(n_par_groupe))
  
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  Y_pot <- c(temps_controle, temps_experimental)
  
  rangs  <- rank(Y_pot, ties.method = "first")
  T_obs  <- sum(Z * rangs)
  
  T_perm <- replicate(n_perm, {
    Z_perm <- sample(Z)
    sum(Z_perm * rangs)
  })
  
  p <- mean(T_perm >= T_obs)
}

# ─── 100 simulations ──────────────────────────────────────────────────
set.seed(2025)
seeds    <- sample.int(1e6, n_simul)
p_values <- pbsapply(seeds, une_simulation)

# ─── Résultats ────────────────────────────────────────────────────────
taux_rejet <- mean(p_values < alpha)
cat("\n=== Scénario E - No Censure ===\n")
cat(sprintf("Simulations         : %d\n",     n_simul))
cat(sprintf("Puissance empirique : %.1f %%\n", taux_rejet * 100))
cat(sprintf("P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
            min(p_values), median(p_values), max(p_values)))

# ─── Visualisation des p-values ───────────────────────────────────────
hist(p_values,
     breaks = 20, freq = FALSE,
     main   = "Distribution des p-values — Hazards croisés",
     xlab   = "p-value", ylab = "Densité",
     col    = "steelblue")
abline(h = 1,     col = "red",        lty = 2)
abline(v = alpha, col = "darkorange", lty = 2)
legend("topright",
       c("Uniforme(0,1)", sprintf("α = %.2f", alpha)),
       col = c("red", "darkorange"), lty = 2)