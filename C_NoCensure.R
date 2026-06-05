library(survival)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500

# Contrôle (2 morceaux)
lambda_c1 <- log(2) / 15
lambda_c2 <- log(2) / 25
t_c       <- 27

# Expérimental (3 morceaux)
lambda_e1 <- log(2) / 11
lambda_e2 <- log(2) / 17
lambda_e3 <- log(2) / 25
t_e1      <- 7
t_e2      <- 27

# Points charnières dans l'espace des U
u_c_star  <- 1 - exp(-lambda_c1 * t_c)
u_e1_star <- 1 - exp(-lambda_e1 * t_e1)
S_e1      <- exp(-lambda_e1 * t_e1)
u_e2_star <- 1 - S_e1 * exp(-lambda_e2 * (t_e2 - t_e1))

alpha   <- 0.05
n_perm  <- 1000
n_simul <- 1000

# ─── Quantiles ────────────────────────────────────────────────────────
F_inv_controle <- function(u) {
  ifelse(
    u <= u_c_star,
    -log(1 - u) / lambda_c1,
    t_c - (log(1 - u) + lambda_c1 * t_c) / lambda_c2
  )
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

# ─── Fonction : une simulation → une p-value ──────────────────────────
une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # 1. Générer les données (pas de censure)
  temps_controle     <- F_inv_controle(runif(n_par_groupe))
  temps_experimental <- F_inv_exp(runif(n_par_groupe))
  
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  Y <- c(temps_controle, temps_experimental)
  
  # 2. Statistique observée
  Yg0   <- Y   # delta = 0, pas de censure
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  # 3. Distribution de permutation
  T_perm <- replicate(n_perm, {
    Z_perm <- sample(Z)
    sum(Z_perm * rangs)
  })
  
  mean(T_perm <= T_obs)
}

# ─── 100 simulations ──────────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

p_values <- pbsapply(seeds, une_simulation)

# ─── Résultats ────────────────────────────────────────────────────────
taux_rejet <- mean(p_values < alpha)

cat("=== Scénario Treatment Worse Than Control (H1 vraie) ===\n")
cat(sprintf("Simulations         : %d\n",   n_simul))
cat(sprintf("Puissance empirique : %.1f %%\n", taux_rejet * 100))
cat(sprintf("P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
            min(p_values), median(p_values), max(p_values)))

# ─── Visualisation ────────────────────────────────────────────────────
hist(p_values,
     breaks = 20, freq = FALSE,
     main   = "Distribution des p-values — Treatment Worse (H1 vraie)",
     xlab   = "p-value", ylab = "Densité",
     col    = "steelblue")
abline(h = 1,     col = "red",        lty = 2)
abline(v = alpha, col = "darkorange", lty = 2)
legend("topright",
       c("Uniforme(0,1)", sprintf("α = %.2f", alpha)),
       col = c("red", "darkorange"), lty = 2)