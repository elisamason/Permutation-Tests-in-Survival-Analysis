library(survival)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500
lambda_c     <- log(2) / 15
lambda1      <- log(2) / 15
lambda2      <- log(2) / 21
t_charniere  <- 6
u_star       <- 1 - exp(-lambda1 * t_charniere)

alpha  <- 0.05
n_perm <- 1000
n_simul <- 1000

# ─── Quantiles ────────────────────────────────────────────────────────
F_inv_controle <- function(u) -log(1 - u) / lambda_c

F_inv_exp <- function(u) {
  ifelse(
    u <= u_star,
    -log(1 - u) / lambda1,
    t_charniere - (log(1 - u) + lambda1 * t_charniere) / lambda2
  )
}

# ─── Fonction : une simulation → une p-value ──────────────────────────
une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # 1. Générer les données (effet tardif, pas de censure)
  Y_ctr_pot     <- F_inv_controle(runif(n_par_groupe))
  Y_trt_pot     <- F_inv_exp(runif(n_par_groupe))
  
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  Y_obs <- c(Y_ctr_pot, Y_trt_pot)
  
  # 2. Statistique observée
  Yg0   <- ifelse(Z == 1, Y_obs - 0, Y_obs)   # delta = 0 sous H0
  Yg0
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  T_obs
  # 3. Distribution de permutation
  T_perm <- replicate(n_perm, {
    Z_perm <- sample(Z)
    Z_perm
    sum(Z_perm * rangs)
  })
  
  mean(T_perm >= T_obs)
}

# ─── 100 simulations ──────────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

p_values <- pbsapply(seeds, une_simulation)

# ─── Résultats ────────────────────────────────────────────────────────
taux_rejet <- mean(p_values < alpha)

cat("=== Scénario Delayed Effect — H1 vraie ===\n")
cat(sprintf("Simulations   : %d\n", n_simul))
cat(sprintf("Taux de rejet : %.1f %%  (= puissance empirique du test)\n",
            taux_rejet * 100))
cat(sprintf("P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
            min(p_values), median(p_values), max(p_values)))

# ─── Visualisation ────────────────────────────────────────────────────
hist(p_values,
     breaks = 20, freq = FALSE,
     main   = "Distribution des p-values — Delayed Effect (H1 vraie)",
     xlab   = "p-value", ylab  = "Densité",
     col    = "steelblue")
abline(h = 1,     col = "red",        lty = 2)   # référence Uniforme(0,1)
abline(v = alpha, col = "darkorange", lty = 2)   # seuil alpha
legend("topright",
       c("Uniforme(0,1)", sprintf("α = %.2f", alpha)),
       col = c("red", "darkorange"), lty = 2)