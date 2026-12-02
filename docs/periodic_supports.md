# Périodicités des supports de blocs

Les deux méthodes partent des mêmes groupes de supports $G_\alpha$. Un groupe
contient le bitmap logique creux, la forme réelle du bloc et les coordonnées
des blocs associés. Les coefficients non nuls peuvent avoir des valeurs
différentes. Les scans couvrent toute la grille de blocs. Les anciens rapports de supports répétés portent sur le triangle
supérieur.

Chaque combinaison groupe, direction et ligne forme une séquence. Les
coordonnées sont indexées à partir de 1. Pour une diagonale d'offset
$d = j-i$, la position $t$ correspond à $(t,t+d)$. Les scans n'ayant
aucune occurrence sont implicites. Un bloc peut être couvert dans plusieurs
directions. Les couvertures restent donc propres à chaque direction.

## Exécution

Depuis la racine du dépôt, dans MATLAB ou GNU Octave

```matlab
addpath('scripts');
test_periodic_supports;

A = read_matrix_market(fullfile('data', 'raw', 'HB', 'bcsstk14.mtx'));
opts = {'PointCost', 1, 'RuleCost', 5, 'MinRepetitions', 3};
holes = mine_periodic_supports_holes(A, 2, opts{:}, 'HoleCost', 1);
exact = mine_periodic_supports_exact(A, 2, opts{:});

% Exemple sur une seule séquence, avec trois trous internes
T = setdiff(1:103, [21 42 63]);
h = greedy_periodic_with_holes(T, [1 103], 'MaxPeriod', 1);
e = greedy_periodic_exact(T, [1 103], 'MaxPeriod', 1);

% Comparatif complet sur les couples déjà analysés dans results/HB
compare_periodic_supports(fullfile(tempdir, 'periodic_comparison.csv'));

% Sous-ensemble avec les mêmes paramètres
compare_periodic_supports(fullfile(tempdir, 'bcsstk16_periodic.csv'), {'bcsstk16'});
```

La méthode avec trous explore par défaut toutes les périodes admissibles.
Le nombre minimal d'occurrences et leur étendue déterminent les périodes
possibles sur chaque séquence. `MaxPeriod` permet d'ajouter un plafond
facultatif. L'option `'PeriodStrategy', 'pair_differences'` utilise
les écarts entre paires observées. Elle peut manquer une période si toutes
les paires observées sont séparées par un multiple supérieur de cette
période. Pour chaque classe de congruence, la recherche des bornes est
linéaire en nombre d'occurrences grâce aux sommes préfixes. La recherche
récalcule le meilleur gain après chaque sélection. `RuleCost` peut être une
constante ou une fonction de la période.

La méthode exacte sépare chaque classe de congruence en suites maximales
d'espacement constant. Elle conserve tous les candidats dans
`sequence.selection.candidates`, y compris ceux dont la sélection
n'améliore pas le coût. `RuleCost` peut être une constante ou une fonction
de l'intervalle candidat, dont les champs incluent `period`, `residue`,
`first`, `last` et `repetitions`.

Les deux méthodes s'arrêtent lorsque le meilleur gain marginal est nul ou
négatif. Les résultats détaillent les intervalles retenus, les nouvelles
occurrences, les chevauchements, les résidus et les coûts. Un candidat
exact se reconstruit avec `first:period:last`. Une règle avec trous se
reconstruit avec la même progression en excluant les positions dans
`holes`. Les rapports matriciels donnent aussi les coordonnées des blocs
couverts, des trous et des résidus. Les coûts sont les coûts provisoires
des règles, exceptions et points résiduels.

## Comparaison sans plafond de période

Le [CSV complet](../results/periodic_supports_comparison.csv) couvre tous
les couples matrice et taille de bloc des rapports `results/HB/*/block_sizes.csv`.
Le réglage commun fixe le coût d'un point à 1, celui d'une règle à 5 et celui
d'un trou à 1, avec au moins 3 occurrences réelles par intervalle.
La colonne `max_period` vaut `Inf` pour indiquer l'absence de plafond
configuré. Les colonnes `*_max_selected_period` donnent les plus grandes
périodes effectivement retenues. Les colonnes `*_rules_above_12` comptent
les règles qui dépassent l'ancien plafond.

Les 14 matrices donnent 292 couples matrice et taille de bloc et 876
comparaisons au réglage commun. Le coût le plus bas se répartit ainsi.

| Direction | Avec trous | Exacte | Égalité |
| --- | ---: | ---: | ---: |
| Lignes | 14 | 0 | 278 |
| Colonnes | 14 | 0 | 278 |
| Diagonales | 62 | 8 | 222 |
| Total | 90 | 8 | 778 |

Les plus grandes périodes retenues sont 197 avec trous et 348 en mode
exact, toutes deux sur les diagonales de `bcsstk15` à taille 2.

Sur les diagonales de `bcsstk16` à taille 2, le plus grand groupe réunit
54 369 blocs de même support. La méthode avec trous en couvre 53 915 et
la méthode exacte 54 122. Le coût de l'ensemble de la direction évolue
de 57 165 à 25 898 avec trous, et de 68 216 à 21 558 en mode exact, quand
on retire le plafond de période 12.

Sur `bcsstk14` à taille 2, la méthode exacte retient notamment une règle de
période 159 sur la diagonale d'offset `+2`. Elle couvre 6 blocs, du rang
91 au rang 886 sur cette diagonale, dans un groupe de 1 066 blocs de même
support. Avec le plafond précédent, le coût total de cette direction était
de 15 534 pour la méthode exacte. Il est de 15 264 sans plafond.

Le coût inclut les règles, les trous et les résidus de la direction
considérée. Puisque les méthodes sont gloutonnes, une meilleure couverture
peut s'accompagner d'un coût plus élevé. Sur les diagonales de `bcsstk10`
à taille 2, la méthode avec trous couvre 8 965 blocs pour un coût de 2 297.
La méthode exacte en couvre 8 953 pour un coût de 1 073.

Le CSV inclut aussi un essai à coût de règle 2 sur `bcsstk01`, taille 6.
Les deux méthodes retrouvent l'intervalle de période 1 qui couvre
`(1,5), (2,6), (3,7), (4,8)` sur la diagonale `+4`, décrit dans
[l'analyse existante](bcsstk01.md#2-exact-block-repetitions-and-transpose-relationships).

Le test de référence à 100 occurrences et trois trous internes fixe la
période à 1 pour isoler l'effet des trous. Chaque méthode couvre 100 blocs.
Le coût est de 8 avec trous et de 20 avec quatre intervalles exacts.
