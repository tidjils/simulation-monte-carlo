# =============================================================================
#  Estimation d'intégrales par la méthode de Monte-Carlo
#  et réduction de variance par variables antithétiques
# =============================================================================

# --- Installation automatique des packages manquants ------------------------
packages <- c("ggplot2")
manquants <- packages[!packages %in% rownames(installed.packages())]
if (length(manquants) > 0) install.packages(manquants)

library(ggplot2)

dir.create("figures", showWarnings = FALSE)
sauver <- function(graphe, nom, largeur = 8, hauteur = 5) {
  ggsave(file.path("figures", paste0(nom, ".png")), graphe,
         width = largeur, height = hauteur, dpi = 150)
  print(graphe)
}

set.seed(42)   # reproductibilité
z <- qnorm(0.975)   # 1,96 : quantile pour un intervalle de confiance à 95 %


# =============================================================================
# Exercice 1 : I1 = intégrale de 0 à 4 de 1 / (2 + cos x)^2 dx
# =============================================================================
# Si U ~ U(0, 4), de densité 1/4 sur [0, 4] :
#   I1 = 4 * E[ f(U) ] = E[ h(U) ]   avec h = 4 f
# On estime donc I1 par la moyenne de h(U_1), ..., h(U_n).

f <- function(x) 1 / (2 + cos(x))^2
h <- function(u) 4 * f(u)

# Valeur de référence (intégration numérique déterministe)
I1_exact <- integrate(f, 0, 4)$value
cat("Valeur de référence de I1 :", I1_exact, "\n")

# 1.1 Taille d'échantillon pour une précision de 1e-2 à 95 %
# Par le TCL, l'intervalle de confiance à 95 % a pour demi-largeur
# z * sigma / sqrt(n). On veut z * sigma / sqrt(n) <= epsilon, donc
#   n >= (z * sigma / epsilon)^2
# sigma est inconnu : on l'estime sur un petit échantillon pilote.
epsilon   <- 1e-2
pilote    <- h(runif(1000, 0, 4))
sigma_est <- sd(pilote)
n1 <- ceiling((z * sigma_est / epsilon)^2)
cat("Écart-type estimé de h(U) :", round(sigma_est, 4), "\n")
cat("Taille d'échantillon nécessaire : n =", n1, "\n")

# 1.2 Estimation finale
valeurs <- h(runif(n1, 0, 4))
I1_est  <- mean(valeurs)
demi_largeur <- z * sd(valeurs) / sqrt(n1)

cat(sprintf("Estimation de I1 : %.4f   IC 95 %% : [%.4f ; %.4f]   (demi-largeur %.4f)\n",
            I1_est, I1_est - demi_largeur, I1_est + demi_largeur, demi_largeur))
cat("Écart à la valeur de référence :", round(abs(I1_est - I1_exact), 4), "\n")

# 1.3 Convergence de l'estimateur
k <- seq_len(n1)
conv1 <- data.frame(n = k, estimation = cumsum(valeurs) / k)
conv1$demi <- z * sd(valeurs) / sqrt(conv1$n)
conv1 <- conv1[unique(round(exp(seq(log(50), log(n1), length.out = 400)))), ]

sauver(
  ggplot(conv1, aes(n, estimation)) +
    geom_ribbon(aes(ymin = estimation - demi, ymax = estimation + demi),
                fill = "steelblue", alpha = 0.25) +
    geom_line(color = "steelblue") +
    geom_hline(yintercept = I1_exact, color = "red", linetype = "dashed") +
    scale_x_log10() +
    labs(title = "Exercice 1 : convergence de l'estimateur de I1",
         subtitle = "Bande : IC à 95 %  |  pointillés : valeur de référence",
         x = "Taille de l'échantillon n (échelle log)", y = "Estimation de I1") +
    theme_minimal(),
  "1_convergence_I1"
)


# =============================================================================
# Exercice 2 : I2 = E[ (-2 ln U)^(1/4) ],  U ~ U(0, 1)
# =============================================================================
# -2 ln U suit une loi exponentielle de moyenne 2, d'où la valeur exacte :
#   I2 = 2^(1/4) * Gamma(5/4)

g <- function(u) (-2 * log(u))^(1/4)
I2_exact <- 2^(1/4) * gamma(5/4)
cat("\nValeur exacte de I2 :", I2_exact, "\n")

n2 <- 1e4

# 2.1 Estimateur classique
U <- runif(n2)
X <- g(U)
I2_classique   <- mean(X)
var_classique  <- var(X) / n2
cat(sprintf("Estimateur classique   : %.5f   variance %.3e   écart-type %.5f\n",
            I2_classique, var_classique, sqrt(var_classique)))

# 2.2 Estimateur antithétique
# On associe à chaque U son « opposé » 1 - U, qui suit la même loi.
# g est décroissante : g(U) et g(1 - U) sont négativement corrélés,
# leurs erreurs se compensent dans la moyenne (g(U) + g(1 - U)) / 2.
Y <- g(1 - U)
paires <- (X + Y) / 2
I2_antithetique  <- mean(paires)
var_antithetique <- var(paires) / n2
cat(sprintf("Estimateur antithétique: %.5f   variance %.3e   écart-type %.5f\n",
            I2_antithetique, var_antithetique, sqrt(var_antithetique)))
cat("Corrélation entre g(U) et g(1 - U) :", round(cor(X, Y), 4), "\n")

# 2.3 Comparaison équitable
# L'antithétique évalue g 2n fois (n paires). À coût égal, il faut le
# comparer à l'estimateur classique sur 2n tirages : variance var(X) / (2n).
var_classique_2n <- var(X) / (2 * n2)
cat("Gain de variance affiché naïvement (même n)      :",
    round(var_classique / var_antithetique), "\n")
cat("Gain de variance à coût égal (2n évaluations)    :",
    round(var_classique_2n / var_antithetique), "\n")

# 2.4 Visualisations
# Convergence des deux estimateurs, à nombre d'évaluations de g égal
U2 <- runif(n2)
X2 <- g(c(U, U2))                      # 2n tirages indépendants
k2 <- seq_len(n2)
conv2 <- rbind(
  data.frame(evaluations = 2 * k2, estimation = cumsum(X2)[2 * k2] / (2 * k2),
             methode = "Classique"),
  data.frame(evaluations = 2 * k2, estimation = cumsum(paires) / k2,
             methode = "Antithétique")
)
conv2 <- conv2[conv2$evaluations >= 20, ]

sauver(
  ggplot(conv2, aes(evaluations, estimation, color = methode)) +
    geom_line() +
    geom_hline(yintercept = I2_exact, linetype = "dashed") +
    scale_x_log10() +
    scale_color_manual(NULL, values = c("Classique" = "grey50", "Antithétique" = "firebrick")) +
    labs(title = "Exercice 2 : convergence à coût égal",
         subtitle = "Pointillés : valeur exacte 2^(1/4) Γ(5/4)",
         x = "Nombre d'évaluations de g (échelle log)", y = "Estimation de I2") +
    theme_minimal() + theme(legend.position = "bottom"),
  "2_convergence_I2"
)

# Pourquoi ça marche : g(U) et g(1 - U) varient en sens opposé
idx <- sample(n2, 2000)
sauver(
  ggplot(data.frame(X = X[idx], Y = Y[idx]), aes(X, Y)) +
    geom_point(alpha = 0.3, color = "firebrick") +
    labs(title = sprintf("g(U) contre g(1 - U) : corrélation = %.3f", cor(X, Y)),
         x = "g(U)", y = "g(1 - U)") +
    coord_equal() +
    theme_minimal(),
  "2_correlation_antithetique", 6, 6
)
