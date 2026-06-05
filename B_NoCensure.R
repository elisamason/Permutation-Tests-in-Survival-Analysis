library(survival)
library(pbapply)

# ─── Paramètres globaux ────────────────────────────────────────────────
n_par_groupe <- 500
mediane      <- 15
lambda       <- log(2) / mediane
F_inv        <- function(u, lambda) -log(1 - u) / lambda
delta        <- 0          # H0 : pas d'effet individuel
alpha        <- 0.05       # seuil de rejet
n_perm       <- 100       # permutations par simulation
n_simul      <- 100       # nombre de répétitions

# ─── Fonction : une simulation → une p-value ──────────────────────────
une_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed) 
  
  # 1. Générer les données
  U_controle     <- runif(n_par_groupe) 
  U_experimental <- runif(n_par_groupe)
  
  temps_controle     <- F_inv(U_controle,     lambda) # 500 personnes controles
  temps_experimental <- F_inv(U_experimental, lambda) # 500 personnes traités 
  
  
  donnees <- data.frame(
    time  = c(temps_controle, temps_experimental),
    event = 1,
    group = rep(c("control", "experimental"), each = n_par_groupe)
  )
  
  # 2. Construire la statistique observée
  Z    <- as.integer(donnees$group == "experimental")
  Y    <- donnees$time
  
  Yg0  <- ifelse(Z == 1, Y - delta, Y)
  rangs <- rank(Yg0, ties.method = "first")
  T_obs <- sum(Z * rangs)
  
  # 3. Distribution de permutation
  T_perm <- replicate(n_perm, {
    Z_perm <- sample(Z)
    Yg0_perm  <- ifelse(Z_perm == 1, Y - delta, Y)
    rangs_perm <- rank(Yg0_perm, ties.method = "last")
    sum(Z_perm * rangs_perm) 
  })
  
  # 4. P-value
  mean(T_perm >= T_obs)
}

# ─── Lancer les 100 simulations ───────────────────────────────────────
set.seed(2025)
seeds <- sample.int(1e6, n_simul) 

p_values <- pbsapply(seeds, une_simulation)

# ─── Résultats ────────────────────────────────────────────────────────
taux_rejet <- mean(p_values < alpha)

cat("=== Scénario B — H0 vraie (groupes identiques) ===\n")
cat(sprintf("Simulations     : %d\n",   n_simul))
cat(sprintf("Taux de rejet   : %.1f %%  (attendu ≈ %.0f %% sous H0)\n",
            taux_rejet * 100, alpha * 100))
cat(sprintf("P-values : min=%.3f | médiane=%.3f | max=%.3f\n",
            min(p_values), median(p_values), max(p_values)))

# Distribution des p-values (doit être ~uniforme sous H0)
hist(p_values,
     breaks = 20, freq = FALSE,
     main   = "Distribution des p-values — Scénario B (H0 vraie)",
     xlab   = "p-value", ylab = "Densité")
abline(h = 1, col = "red", lty = 2)   # référence Uniforme(0,1)