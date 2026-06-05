library(survival)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500

# ─── Scénario D : Proportional Hazards ────────────────────────────────
# Contrôle
lambda_c <- log(2) / 15

# Expérimental
lambda_e <- log(2) / 19

# Horizon de temps
t_max <- 36

alpha   <- 0.05
n_perm  <- 1000
n_simul <- 1000

# ─── Quantiles (loi exponentielle simple) ─────────────────────────────
F_inv_controle <- function(u) {
  -log(1 - u) / lambda_c
}

F_inv_exp <- function(u) {
  -log(1 - u) / lambda_e
}

# ─── Fonction : une simulation → une p-value ──────────────────────────
une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # 1. Génération des données (sans censure)
  temps_controle     <- F_inv_controle(runif(n_par_groupe))
  temps_experimental <- F_inv_exp(runif(n_par_groupe))
  
  Z <- rep(c(0L, 1L), each = n_par_groupe)
  Y <- c(temps_controle, temps_experimental)
  
  # ─── Graphique des courbes de survie (Kaplan-Meier) ────────────────────
  # Création d'un objet survie pour la dernière simulation générée
  surv_obj <- survfit(Surv(Y, rep(1, length(Y))) ~ Z)
  
  plot(surv_obj, 
       col = c("black", "blue"), 
       lty = 1:2, 
       lwd = 2,
       main = "Courbes de Survie - Scénario D (Proportional Hazards)",
       xlab = "Temps (mois)", 
       ylab = "Probabilité de survie")
  
  # Ajout des médianes théoriques pour référence
  abline(v = 15, col = "black", lty = 3)
  abline(v = 19, col = "blue", lty = 3)
  
  legend("topright", 
         legend = c("Contrôle (médiane 15)", "Expérimental (médiane 19)"), 
         col = c("black", "blue"), 
         lty = 1:2, 
         lwd = 2)
  
  # 2. Statistique observée
  rangs <- rank(Y, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  # 3. Distribution de permutation
  T_perm <- replicate(n_perm, {
    Z_perm <- sample(Z)
    sum(Z_perm * rangs)
  })
  
  # p-value unilatérale gauche
  mean(T_perm >= T_obs)
}

# ─── 100 simulations ──────────────────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul)

p_values <- pbsapply(seeds, une_simulation)

# ─── Résultats ────────────────────────────────────────────────────────
taux_rejet <- mean(p_values < alpha)

cat("=== Scénario D : Proportional Hazards ===\n")
cat(sprintf("Simulations         : %d\n", n_simul))
cat(sprintf("Puissance empirique : %.1f %%\n", taux_rejet * 100))
cat(sprintf("P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
            min(p_values), median(p_values), max(p_values)))

# ─── Visualisation ────────────────────────────────────────────────────
hist(p_values,
     breaks = 20,
     freq   = FALSE,
     main   = "Distribution des p-values — Scenario D",
     xlab   = "p-value",
     ylab   = "Densité",
     col    = "steelblue")

abline(h = 1,     col = "red",        lty = 2)
abline(v = alpha, col = "darkorange", lty = 2)

legend("topright",
       c("Uniforme(0,1)", sprintf("α = %.2f", alpha)),
       col = c("red", "darkorange"),
       lty = 2)