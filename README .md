# Méthode de Monte-Carlo et variables antithétiques

Projet de simulation en R. On estime deux intégrales par la méthode de Monte-Carlo, on choisit la taille d'échantillon nécessaire pour atteindre une précision donnée, puis on réduit la variance de l'estimateur grâce aux **variables antithétiques**.

## Principe

Une intégrale peut s'écrire comme une espérance. Si U suit une loi uniforme sur [a, b], alors

> ∫ₐᵇ f(x) dx = (b − a) · E[f(U)]

On estime cette espérance par la moyenne de f sur n tirages aléatoires (loi des grands nombres). Le théorème central limite donne la précision : l'erreur est de l'ordre de σ/√n, et l'intervalle de confiance à 95 % a pour demi-largeur 1,96 · σ/√n.

## Exercice 1 : I₁ = ∫₀⁴ 1/(2 + cos x)² dx

- On écrit I₁ = E[h(U)] avec U ~ U(0, 4) et h = 4f.
- On estime σ, l'écart-type de h(U), sur un petit échantillon pilote de 1 000 tirages.
- Pour une précision de 10⁻² à 95 %, il faut n ≥ (1,96 · σ / 10⁻²)², soit **environ 64 000 tirages** (σ ≈ 1,29).
- On compare l'estimation à la valeur de référence obtenue par intégration numérique : **I₁ ≈ 1,9125**.

**Deux erreurs classiques à éviter :**
- oublier le facteur 4 dans σ : l'estimateur porte sur 4·f(U), pas sur f(U) ;
- utiliser n = (σ/ε)², qui rend l'erreur *standard* égale à ε, ce qui ne garantit qu'environ 68 % de confiance au lieu de 95 %.

Ensemble, ces deux oublis donnent un n environ 60 fois trop petit (environ 1 000 au lieu de 64 000).

## Exercice 2 : I₂ = E[(−2 ln U)^{1/4}], U ~ U(0, 1)

- **Valeur exacte** : −2 ln U suit une loi exponentielle de moyenne 2, donc I₂ = 2^{1/4} · Γ(5/4) ≈ **1,0779**.
- **Estimateur classique** : la moyenne de g(Uᵢ) sur n = 10 000 tirages.
- **Estimateur antithétique** : on associe à chaque tirage U son « opposé » 1 − U, qui suit la même loi, et on fait la moyenne de (g(U) + g(1 − U)) / 2.

**Pourquoi ça marche.** g est décroissante, donc g(U) et g(1 − U) varient en sens opposé. Ici, leur corrélation vaut environ **−0,999**. Leurs erreurs se compensent presque entièrement dans la moyenne.

**Comparaison équitable.** La méthode antithétique évalue g 2n fois (n paires). Il faut donc la comparer à l'estimateur classique sur 2n tirages, et non sur n, sinon le gain est surestimé d'un facteur 2. Même à coût égal, la variance est divisée par **plusieurs centaines** (environ 800).

## Structure

```
.
├── monte_carlo.R   # script complet
└── figures/        # graphiques générés par le script
```

## Exécution

Ouvrez R à la racine du projet (dans RStudio : *Session → Set Working Directory → To Source File Location*), puis lancez :

```r
source("monte_carlo.R")
```

Le script installe ggplot2 s'il manque. Les valeurs simulées varient légèrement selon la graine, fixée à 42.

## Aperçu

| Exercice 1 : convergence vers I₁ | Exercice 2 : classique vs antithétique |
|---|---|
| ![](figures/1_convergence_I1.png) | ![](figures/2_convergence_I2.png) |

![](figures/2_correlation_antithetique.png)
