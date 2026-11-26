# Modèle à blocs stochastiques multicouches pour l'étude du devenir fonctionnel de gènes dupliqués chez *Arabidopsis thaliana*

Ce dépôt Github rassemble le code d'un stage de Master 2 Data Science en bioinformatique. L'objectif est d'étudier le devenir fonctionnel des **paires de gènes** de la plante *Arabidopsis thaliana* après duplication. Dans un second temps, il va être question de classer les paires de gènes selon leur devenir fonctionnel : **redondantes** (`0`) ou **divergentes** (`1`).

La méthode principale de cette étude est **mimiSBM** (*Mixture of Multilayer Integrator Stochastic Block Model*), une méthode de **co-clustering non supervisé**, appliqué à des matrices d'adjacence construites par K-means sur des descripteurs biologiques. Cette méthode a été développé par des chercheurs du LaMME provenant de cette recherche De Santiago *et al.* (2024).

Dans un second temps, une courte étude de **classification semi-supervisée** avec un **SVM laplacien (LapSVM)**a été faite. Appliqué à un jeu de paires étiquetées (`labeled_pairs.csv`), où le graphe est construit à partir des familles de gènes.

---

## Table des matières

1. [Aperçu de la pipeline](#1-aperçu-du-pipeline)
2. [Structure du dépôt](#2-structure-du-dépôt)
3. [Installation et environnement virtuel](#3-installation-et-environnement-virtuel)
4. [Données attendues](#4-données-attendues)
5. [Comment lancer le projet](#5-comment-lancer-le-projet)
6. [Description des variables](#6-description-des-variables)
7. [Méthodologie](#7-méthodologie)
8. [Le jeu `labeled_pairs.csv`](#8-le-jeu-labeled_pairscsv)
9. [Catalogue des notebooks](#9-catalogue-des-notebooks)
10. [Catalogue des fonctions](#10-catalogue-des-fonctions)
11. [Sorties et figures](#11-sorties-et-figures)
12. [Reproductibilité et points d'attention](#12-reproductibilité-et-points-dattention)
13. [Références](#13-références)

---

## 1. Aperçu du pipeline

```text
lamme_training.csv / lamme_prediction.csv          (données brutes, non publiées)
        │
        ▼  cleaning_variables.py
X_train_clean.csv, Y_train_clean.csv, X_pred_clean.csv
        │
        ├──► t_SNE/            exploration (PCA, t-SNE, UMAP)
        │
        ▼  LDA/              LDA (choix des descripteurs) + K-means (1 partition par descripteur)
Données/adjacency/**/adjacency_matrix_{silh|bic}_<descripteur>.csv
        │
        ▼  mimisbm/          tenseur N×N×V  →  mimiSBM  →  sélection de (K, Q)
partitions de paires (K clusters) + composantes de descripteurs (Q)
        │
        ├──► mimisbm/ (simulations)      robustesse, sélection de modèle, bruit
        ├──► ratio redondant / divergent par cluster
        └──► implication_genes/          effet du partage d'un gène entre paires

labeled_pairs.csv ──► lapsvm_v2.ipynb, svm_laplacien*.ipynb   (SVM laplacien)
```

---

## 2. Structure du dépôt

```text
mimiSBM/
├── README.md
├── README-labeled-pairs.md        # documentation détaillée de labeled_pairs.csv
├── requirements.txt
├── cleaning_variables.py          # nettoyage des données brutes → X/Y propres
├── labeled_pairs.csv              # 651 paires étiquetées (Ezoe, Meinke, Bolle) + descripteurs
├── lapsvm_v2.ipynb                # LapSVM (classe LapSVM, validation groupée transductive)
├── svm_laplacien.ipynb            # version initiale du SVM laplacien (validation croisée)
├── svm_laplacien_train_test.ipynb # SVM laplacien, split train/test par familles
│
├── LDA/                           # sélection de descripteurs (LDA) + K-means → matrices d'adjacence
├── t_SNE/                         # PCA / t-SNE : exploration globale et par famille
├── implication_genes/             # fréquence des gènes dans les paires, gènes partagés vs clusters
├── mimisbm/                       # pipelines mimiSBM, simulations, ratios redondant/divergent
│   ├── simulation_ka_distance/    # sorties de simu_ka_distance.ipynb
│   ├── simulation_ka_dist_v2/     # sorties de simu_ka_dist_v2.ipynb
│   ├── simulations_mimisbm/       # 23 jeux simulés « Famille_globale_simXX.csv »
│   ├── selection_modele_bruit0.0/ # grilles (K, Q) par réplicat, figures de sélection
│   └── ratio_redondant_divergent/ # tableaux et figures du ratio par cluster
└── Plots/                         # figures, tenseurs d'adjacence (.npy/.rds) et modèle (.pkl)
    ├── kmeans/ (family/, lda/)    ├── t_SNE_family/    ├── t_SNE_global/
    ├── train/, train_num/, train_family/, lamme_training/
    └── adjacency_tensor_*.npy, adjacency_tensor_from_python.rds, mimiSBM_model_from_python.pkl
```

> Les dossiers `Données/` et `mimisbm_main/` **ne sont pas versionnés** : voir [§4](#4-données-attendues) et [§3](#3-installation-et-environnement-virtuel).

---

## 3. Installation et environnement virtuel

### 3.1 Prérequis

- **Python ≥ 3.11** (le paquet Python `mimisbm` utilise `typing.Self`).
- `git`, et Jupyter (installé via `requirements.txt`).
- *Optionnel* : R et le paquet [`mimiSBM`](https://github.com/Kdesantiago/mimiSBM) uniquement si l'on veut refaire les comparaisons R / Python (`mimisbm_simulation_r_vs_python.ipynb` porte en Python des simulations décrites côté R, il n'exécute pas de code R).

### 3.2 Création de l'environnement

```bash
git clone https://github.com/ThomasHucorne/mimiSBM.git
cd mimiSBM

python3.11 -m venv .venv
source .venv/bin/activate            # Linux / macOS / WSL
# .venv\Scripts\activate             # Windows (PowerShell)

python -m pip install --upgrade pip
pip install -r requirements.txt

# Rendre l'environnement visible dans Jupyter
python -m ipykernel install --user --name mimisbm --display-name "Python (mimisbm)"
```

### 3.3 Le modèle `MimiSBM` (important)

Les notebooks du dossier `mimisbm/` font :

```python
from mimisbm_main.mimisbm._base import MimiSBM
```

et cherchent, en remontant l'arborescence depuis le dossier courant, un répertoire contenant `mimisbm_main/mimisbm/_base.py`. **Ce dossier `mimisbm_main/` n'est pas dans le dépôt** : il s'agit d'une copie locale de l'implémentation Python de MimiSBM. Deux options :

**Option A : reproduire la configuration d'origine.** Placer le code source du paquet Python dans `mimisbm_main/` à la racine du dépôt, de sorte que `mimisbm_main/mimisbm/_base.py` existe.

**Option B : utiliser le paquet PyPI.** Il expose la même classe sous un autre chemin d'import :

```bash
pip install mimisbm
```

```python
from mimisbm import MimiSBM        # à la place de mimisbm_main.mimisbm._base
```

Dans ce cas, remplacer la ligne d'import (et supprimer le bloc `repo_root = next(...)` / `sys.path.insert(...)` dans les notebooks qui le contiennent).

Interface de la classe (paquet `mimisbm` 0.3.x) : `MimiSBM(n_clusters, n_components, ...)` puis `.fit(A)` avec `A` de forme `(N, N, V)`, `.predict()` qui renvoie `(labels_individus, labels_vues)`, et les attributs `elbo_`, `cluster_responsibilities_`, `component_responsibilities_`, `converged_`.

### 3.4 Dépendances

Le `requirements.txt` d'origine ne listait que `pandas, numpy, matplotlib, seaborn, scikit-learn, jupyter, notebook`. Or les notebooks importent aussi `scipy`, `joblib`, `threadpoolctl`, `networkx`, `umap-learn` et `IPython`, et `MimiSBM` requiert `fastkmeanspp`. Le fichier `requirements.txt` fourni avec ce README est complété en conséquence :

| Paquet | Utilisé pour |
| --- | --- |
| `numpy`, `pandas` | tenseurs, tableaux, E/S CSV |
| `scipy` | `entr`, `betaln`/`digamma` (VEM), `optimize.minimize` (SLSQP du LapSVM), `linear_sum_assignment`, `chi2_contingency`, `csgraph`, `cluster.hierarchy` |
| `scikit-learn` (≥ 1.6) | `KMeans`, `LinearDiscriminantAnalysis`, `PCA`, `TSNE`, `StandardScaler`, `SimpleImputer`, `StratifiedGroupKFold`, `SVC`, métriques (silhouette, ARI, …) |
| `matplotlib`, `seaborn` | figures et heatmaps |
| `networkx` | graphe des gènes (`implication_genes`) |
| `umap-learn` | projections UMAP (`t_SNE_family`) |
| `joblib`, `threadpoolctl` | parallélisation des réplicats de simulation |
| `fastkmeanspp` | initialisation de `MimiSBM` |
| `jupyter`, `notebook`, `ipykernel`, `ipython` | exécution des notebooks |

> Les bornes de versions du `requirements.txt` sont des minima raisonnables déduits des imports, **non testés** sur l'ensemble des notebooks. Une fois l'environnement validé, figer les versions avec `pip freeze > requirements.lock.txt`.

---

## 4. Données attendues

Les données brutes **ne sont pas publiées** dans ce dépôt : elles appartiennent à une publication scientifique (Ezoe *et al.*, 2021). Seul `labeled_pairs.csv` est fourni. Pour exécuter la chaîne complète, il faut fournir les fichiers suivants dans un dossier `Données/` :

```text
Données/
├── lamme_training.csv                 # entrée de cleaning_variables.py
├── lamme_prediction.csv               # entrée de cleaning_variables.py
├── X_train_clean.csv                  # produit par cleaning_variables.py
├── Y_train_clean.csv                  # produit par cleaning_variables.py (colonne Classification)
├── X_pred_clean.csv                   # produit par cleaning_variables.py
└── adjacency/                         # produit par les notebooks LDA/
    ├── lda/adjacency_matrix_{silh|bic}_<descripteur>.csv
    ├── lda/family/adjacency_matrix_silh_{Ka,Ks,Distance,Ka_Ks,…}.csv
    ├── Ks_et_Ka/…
    └── recouvrement/A_{Ka,Ks}_{ref,permut}.csv
```

**Où placer `Données/` ?** Les conventions de chemins diffèrent selon les notebooks :

| Notebooks | Chemin utilisé |
| --- | --- |
| `cleaning_variables.py`, `LDA/k_means_lda*.ipynb`, `t_SNE/t_SNE.ipynb` | `Données/…` (relatif au dossier de lancement) |
| `LDA/lda_*.ipynb`, `t_SNE/t_SNE_family.ipynb`, `t_SNE/t_SNE_global.ipynb` | `../Données/…` (ou `../../Données/…`) |
| `mimisbm/simu_*.ipynb`, `mimisbm/ratio_red_div_K_majoritaires.ipynb`, `mimisbm/simulation_ge.ipynb` | `repo_root.parent / "Données"`, où `repo_root` est le dossier qui contient `mimisbm_main/` |
| `mimisbm/mimisbm_pipeline_generic.ipynb`, `mimisbm_kaks.ipynb`, … | chemins configurés dans la cellule de paramètres (certains sont **absolus**, style `/mnt/c/Users/.../Stage 3A/Données/...`) |

Astuce pour tout faire fonctionner sans éditer chaque notebook : mettre `Données/` à la racine du dépôt et créer un lien symbolique dans le dossier parent.

```bash
mkdir -p Données
ln -s "$PWD/Données" ../Données      # Linux / macOS / WSL
```

Dans tous les cas, **vérifier la cellule de paramètres en tête de chaque notebook** et adapter `ADJACENCY_PATHS`, `MATRIX_PATHS`, `OUTPUT_DIR`, etc.

---

## 5. Comment lancer le projet

Toutes les commandes se lancent depuis la racine du dépôt, environnement virtuel activé.

### Étape 0 : nettoyage des données (script)

```bash
python cleaning_variables.py
```

Lit `Données/lamme_training.csv` et `Données/lamme_prediction.csv`, écrit `X_train_clean.csv`, `X_pred_clean.csv` et `Y_train_clean.csv` dans `Données/`.

### Étapes 1 à 6 : notebooks

```bash
jupyter lab        # ou : jupyter notebook
```

Ouvrir chaque notebook, choisir le noyau « Python (mimisbm) » et exécuter les cellules **dans l'ordre**.

| # | Étape | Notebook(s) | Produit |
| --- | --- | --- | --- |
| 1 | Exploration (optionnelle) | `t_SNE/t_SNE.ipynb`, `t_SNE_global.ipynb`, `t_SNE_family.ipynb` | figures dans `Plots/t_SNE_*`, `Plots/train*` |
| 2 | LDA + K-means → matrices d'adjacence | `LDA/k_means_lda_silh.ipynb` (critère silhouette) ou `LDA/k_means_lda_bic.ipynb` (critère BIC) ; `LDA/lda_{kaks,pfam,ppi,te}.ipynb` pour chaque famille | `Données/adjacency/**/adjacency_matrix_*.csv` |
| 3 | mimiSBM sur les données réelles | `mimisbm/mimisbm_pipeline_generic.ipynb` (configurable) ; `mimisbm_pipeline_criteria.ipynb` (3 critères) ; `mimisbm_kaks.ipynb` (Ka/Ks) ; `mimisbm_gene_expression.ipynb` (famille GE) | `Plots/mimiSBM/…` (tenseur `.npy`, modèle `.pkl`) |
| 4 | Simulations et robustesse | `mimisbm/simulation_ge.ipynb`, `simu_ge_kaks.ipynb`, `simu_ka_distance.ipynb`, `simu_ka_dist_v2.ipynb`, `recouvrement_kaks.ipynb`, `mimisbm_simulation_package_python.ipynb`, `mimisbm_simulation_r_vs_python.ipynb` | CSV et PNG dans `mimisbm/simulation*/`, `mimisbm/selection_modele_bruit0.0/` |
| 5 | Ratio redondant / divergent | `mimisbm/ratio_red_div_K_majoritaires.ipynb` | `mimisbm/ratio_redondant_divergent/` |
| 6 | Gènes partagés entre paires | `implication_genes/analyse_implication_genes.ipynb`, `compter_paires_te_zero.ipynb` | `Plots/graph_genes.png`, `Distribution_occurrences_genes.png` |

### Étape 7 : SVM laplacien (indépendant des étapes 1 à 6)

Ces notebooks n'ont besoin que de `labeled_pairs.csv`, présent à la racine :

```bash
jupyter lab lapsvm_v2.ipynb
```

Ordre conseillé : `svm_laplacien.ipynb` → `svm_laplacien_train_test.ipynb` → `lapsvm_v2.ipynb`.

> Les simulations (étape 4) sont longues : la grille complète est `K ∈ [2, 15]` × `Q ∈ [1, 10]` avec 50 réplicats. Les notebooks parallélisent via `joblib` (`N_JOBS = nb_cœurs − 1`). Pour un test rapide, réduire `N_SIMULATIONS`, `K_CANDIDATS`, `Q_CANDIDATS` et `N_INIT_SIM` dans la cellule de paramètres.

---

## 6. Description des variables

### Features numériques (données brutes)

| Famille | Variables |
| --- | --- |
| Interactions protéine-protéine (**PPI**) | `PPI_Interactant_G1`, `PPI_Interactant_G2`, `PPI_Intersection`, `PPI_Union`, `PPI_Jaccard` |
| Domaines protéiques (**Pfam**) | `Pfam_G1`, `Pfam_G2`, `Pfam_Inter`, `Pfam_Union`, `Pfam_Jaccard` |
| Évolution / expression (**GE**) | `Ks`, `Ka`, `Ka/Ks`, `Distance` (distance entre profils d'expression) |
| Éléments transposables (**TE**) | `TE_Coverage_*`, `TE_Density_*`, `TE_Number_*` (G1/G2 → `_Asymmetry` et `_Mean`) |

### Variable cible

`Classification` : `0` = redondant fonctionnellement, `1` = divergent fonctionnellement.

### Transformations de `cleaning_variables.py`

- **Par gène → par paire.** Pour `TE_Coverage`, `TE_Number`, `PPI_Interactant`, `Pfam` : `X_Asymmetry = |X_G1 − X_G2|` et `X_Mean = (X_G1 + X_G2) / 2`.
- **`TE_Density`** : mêmes transformations après `log1p`.
- **Variables catégorielles** `*_G1` / `*_G2` : remplacées par un indicateur `*_Match` (1 si identiques).
- **Valeurs manquantes** : `PPI_Jaccard` et `Pfam_Jaccard` → 0 ; indicateur `Expression_Data_Missing` = 1 si `Distance` est manquante ; autres numériques → **médiane du jeu d'entraînement** (réutilisée sur le jeu de prédiction) ; catégorielles → `"Missing"`.
- **Encodage** one-hot (`pd.get_dummies`) puis alignement des colonnes de `X_pred` sur celles de `X_train`.

---

## 7. Méthodologie

### 7.1 Sélection des descripteurs (LDA)

Une **analyse discriminante linéaire** est entraînée sur les descripteurs standardisés avec `Classification` comme cible. Les descripteurs sont classés par valeur absolue de leur coefficient discriminant, et les plus discriminants (5 dans les notebooks `k_means_lda*`) sont conservés. Sont exclues de la LDA : `Ka_SD`, `Ks_SD`, `Expression_Data_Missing` (et, dans `k_means_lda_v2.ipynb`, les descripteurs finissant par `_Mean`).

### 7.2 K-means par descripteur et matrices d'adjacence

Pour chaque descripteur retenu :

1. K-means sur la variable standardisée, pour une plage de `K` ;
2. choix de `K` via un tableau récapitulatif : inertie, **silhouette**, **BIC** (approximation gaussienne sphérique de type X-means, fonction `compute_bic`), **stabilité** (ARI moyen/médian entre plusieurs graines, `kmeans_stability`), taille minimale et maximale des clusters (`min_cluster_size`, `max_cluster_frac`) ;
3. construction de la **matrice d'adjacence binaire** (co-appartenance) :

   `A_ij = 1` si les paires `i` et `j` sont dans le même cluster, `0` sinon (symétrique, diagonale nulle).

Cas particulier des descripteurs `_Asymmetry` (variantes `k_means_lda_bic` et `k_means_lda_v2`) : les lignes où l'asymétrie **et** la moyenne associée valent 0 forment d'abord un cluster déterministe ; le K-means n'est appliqué qu'aux lignes restantes.

Le suffixe du fichier indique le critère : `adjacency_matrix_silh_*.csv` (silhouette) ou `adjacency_matrix_bic_*.csv` (BIC).

### 7.3 Le modèle mimiSBM

mimiSBM modélise un **réseau multicouche** : `V` matrices d'adjacence `N × N` empilées en un tenseur `A` de forme `(N, N, V)` (ici `N` = 444 paires de gènes, `V` = nombre de descripteurs ou de familles). Le modèle :

- regroupe les **individus** (paires de gènes) en `K` clusters ;
- regroupe les **couches** (descripteurs) en `Q` **composantes** : les couches d'une même composante partagent la même structure en blocs (un SBM) ;
- est estimé par un algorithme **EM variationnel (VEM)** *mean-field*, avec priors de Dirichlet (proportions de clusters et de composantes) et de Beta (probabilités de connexion), par défaut **Jeffreys (1/2)**.

**Initialisations multiples.** L'implémentation Python n'a pas de `n_init` natif : `fit_best_of_n_init` relance `MimiSBM` avec `random_state = base_seed + i` et retient le meilleur **ELBO**, pour reproduire le comportement multi-restart de l'implémentation R.

**Sélection de `(K, Q)`** sur une grille, via trois critères :

| Critère | Définition (code) |
| --- | --- |
| `ILVB` | ELBO du VEM (`model.elbo_`) |
| `ICL_variationnel` | ELBO − (entropie des responsabilités des clusters + entropie des responsabilités des composantes) |
| `ICL_approx` | ELBO − pénalité : `½·(K(K+1)/2·Q)·log(V·N(N−1)/2) + ½·(K−1)·log N + ½·(Q−1)·log V` |

**Stabilité.** `stability_test` relance le modèle avec des graines différentes pour un `(K, Q)` fixé et renvoie les **ARI** deux à deux entre les partitions d'individus (`ari_z`) et de couches (`ari_w`).

**Paramètres par défaut** (cellule de paramètres des notebooks) :

| Paramètre | Pipelines sur données réelles | Simulations |
| --- | --- | --- |
| `K_VALUES` | `range(2, 11)` | `range(2, 16)` (ou `range(2, 11)`) |
| `Q_VALUES` | `range(1, 6)` ou `range(1, 5)` | `range(1, 11)` (ou `range(1, 5)`) |
| `N_INIT` | 10 | 10 (grille) / 2–3 (réplicats) |
| `PRIORS` | `"jeffreys"` | `"jeffreys"` |
| `MAX_ITER`, `TOL` | 100, `1e-4` à `1e-6` | 100, `1e-6` |

### 7.4 Simulations et évaluation de la robustesse

| Notebook | Protocole |
| --- | --- |
| `mimisbm_simulation_package_python.ipynb` | simule des réseaux multicouches de structure connue, ajuste la classe Python, compare partitions estimées / simulées |
| `mimisbm_simulation_r_vs_python.ipynb` | portage Python des simulateurs R (`rMSBM`, `rSMB_partition`) ; *label switching* d'une fraction `p_out` des individus |
| `simulation_ge.ipynb`, `simu_ge_kaks.ipynb` | protocole de De Santiago *et al.* (2024) : jusqu'à 50 jeux simulés, `K ∈ [2, 15]`, `Q ∈ [1, 10]`, vrais paramètres `K = 10, Q = 3` (familles) et `K = 6, Q = 2` (Ka, Ks) ; tenseurs observés dupliqués jusqu'à `V = max(Q)` ; bruit par permutation de labels à 0, 1, 2, 3 et 5 % |
| `simu_ka_distance.ipynb`, `simu_ka_dist_v2.ipynb` | 5 matrices simulées par descripteur (Ka et Distance), perturbées au niveau des clusters (0,5 %) ; mimiSBM doit retrouver les clusters finaux = couples de clusters liés |
| `recouvrement_kaks.ipynb` | taux de recouvrement des clusters Ka/Ks (`S = A1 + A2`), robustesse à ~5 % de bruit (bruit gaussien puis re-clustering, ou permutation de labels) |

### 7.5 Ratio redondant / divergent

`ratio_red_div_K_majoritaires.ipynb` retient, parmi les réplicats de simulation, le `K` **majoritaire** (puis le `Q` le plus fréquent pour ce `K`), réajuste le modèle, aligne les labels sur l'ordre des paires, puis calcule pour chaque cluster la proportion de paires redondantes et divergentes (étiquettes de `Y_train_clean.csv`), avec un test du χ² (`chi2_contingency`).

### 7.6 Gènes partagés entre paires

`analyse_implication_genes.ipynb` mesure si deux paires partageant un gène ont plus de chances d'être dans le même cluster : K-means par famille de descripteurs (`build_family_adjacency_matrices`), puis comparaison pour chaque famille (`analyze_shared_gene_effect`, tests du χ² et ratios).

### 7.7 SVM laplacien (LapSVM)

**Idée.** Un SVM classique ignore que les paires d'une même famille de gènes ne sont pas indépendantes. LapSVM ajoute une **régularisation de variété** : deux observations reliées dans un graphe doivent recevoir des prédictions proches.

**Graphe construit au niveau des paires.** Deux paires sont voisines si elles appartiennent au même `group_SL` (composante connexe du graphe des gènes ; voir §8) :

```text
W_ij = ω(n_f)   si group_SL_i = group_SL_j et i ≠ j
W_ij = 0        sinon
L    = D − W,   avec D = diag(W·1),  puis L ← L / trace(L)
```

`n_f` est `family_n_genes`. Trois pondérations sont comparées (heuristiques, pas des probabilités d'interaction) :

| `weighting` | `ω` |
| --- | --- |
| `binary` / `raw` | 1 |
| `inverse_family` | `1 / max(n_f − 1, 1)` |
| `log_family` | `1 / log(1 + n_f)` |

Les groupes à une seule observation n'ajoutent aucune arête. **`group_SL` n'est jamais utilisé comme variable prédictive** : il sert uniquement à construire le graphe et à regrouper les observations dans les découpages.

**Résolution.** Noyau `rbf` (ou `linear`), calcul de `almost_alpha` et de `Q`, résolution du dual en `β` (contrainte `yᵀβ = 0`, `0 ≤ βᵢ ≤ 1/l`, `y ∈ {−1, +1}`) par `SLSQP`, seuil de décision choisi par `balanced_accuracy`. Hyperparamètres `lambda_k ∈ {0.01, 0.1, 1}` et `lambda_u ∈ {0.01, 0.1, 1, 10}` dans `lapsvm_v2.ipynb` ; `C` et `gamma_lap` sur une grille logarithmique de `10⁻³` à `10³` dans `svm_laplacien_train_test.ipynb`.

**Validation.**

- **`lapsvm_v2.ipynb`** : `StratifiedGroupKFold` (5 plis) **groupé par `group_SL`**, évaluation **transductive** : les variables et `group_SL` du pli test servent à construire le graphe (observations non étiquetées), jamais ses étiquettes. Imputation médiane et standardisation ajustées sur le train uniquement.
- **`svm_laplacien_train_test.ipynb`** : séparation train/test par **familles entières** ; sélection des hyperparamètres par validation croisée groupée sur le train ; le test n'est utilisé qu'à la fin et comparé à deux références : le même modèle sans graphe (`gamma_lap = 0`) et le `SVC` linéaire de scikit-learn. Seuls `ka`, `ks`, `ka_ks` sont utilisés comme prédicteurs.

Les paires avec `L-final = −1` (étiquettes contradictoires) sont exclues.

---

## 8. Le jeu `labeled_pairs.csv`

651 lignes, une par paire étiquetée connue, 39 colonnes. Documentation complète dans [`README-labeled-pairs.md`](README-labeled-pairs.md) ; résumé ci-dessous.

### 8.1 Sources et étiquettes

| Source | Paires | Étiquettes |
| --- | ---: | --- |
| Ezoe *et al.* (2021), table S1 | 574 | 463 divergentes, 111 redondantes (phénotypes de Lloyd & Meinke 2012, TAIR10 ou Hanada *et al.* 2009) |
| Meinke (2020) | 51 | redondantes |
| Bolle *et al.* (2013) | 50 | redondantes |

Une paire peut figurer dans plusieurs sources (24 chevauchements). Quand Ezoe *et al.* disent « divergente » et Meinke ou Bolle « redondante », la paire est **contradictoire** (`L-final = −1`, 9 paires).

Conventions : `1` = divergente (*high diversified*), `0` = redondante (*low diversified*), `−1` = contradictoire ; valeurs manquantes écrites `NA` ; `pair_id` = les deux identifiants AGI en ordre alphabétique séparés par `|` (clé de jointure) ; `gene1`/`gene2` suivent l'orientation de la source.

### 8.2 Ensembles de paires

| Colonne | Définition | Paires | Red. | Div. | Contrad. |
| --- | --- | ---: | ---: | ---: | ---: |
| `SE` | jeu étiqueté d'Ezoe *et al.* | 574 | 111 | 454 | 9 |
| `SEF` | paires de `SE` présentes dans le catalogue FTAG-Finder | 373 | 111 | 254 | 8 |
| `SL` | catalogue avec `L-final ≥ 0` : `SEF` sans les contradictoires, plus 71 paires de Meinke ou Bolle | 436 | 182 | 254 | 0 |
| `SLX` | paires de `SL` avec `expr_distance` renseignée | 374 | 170 | 204 | 0 |
| `SU` | paires contradictoires du catalogue, rangées parmi les paires sans étiquette | 8 | 0 | 0 | 8 |

Les colonnes `SEF_exit_cause`, `SL_exit_cause`, `SLX_missing_cause` expliquent pourquoi une paire sort de chaque ensemble.

### 8.3 Familles et groupes de dépendance

- **`family_id`, `family_n_genes`** : composante connexe de la paire dans le graphe des gènes dont les arêtes sont les paires du catalogue FTAG-Finder (75 631 paires, 5 473 familles, annotation TAIR10 / Araport11, Ensembl Plants release 60). Ces composantes sont exactement les familles MCL.
- **`group_SE`, `group_SEF`, `group_SL`, `group_SLX`** : groupes de dépendance, c'est-à-dire composantes connexes du graphe des gènes avec comme arêtes les paires du catalogue **et** les paires de l'ensemble considéré. Un groupe qui coïncide avec une famille garde son identifiant `FAM…`, les autres reçoivent `GRPSE_…`. **Ce sont ces groupes qu'il faut utiliser pour tout découpage train/test** afin d'éviter les fuites entre paires dépendantes.

### 8.4 Descripteurs

| Colonnes | Description |
| --- | --- |
| `hist_ka`, `hist_ks`, `hist_ka_ks`, `hist_re`, `hist_re_ks` | descripteurs **publiés** par Ezoe *et al.* (2021), table S1 ; `R_e` = corrélation de Spearman entre profils sur 634 conditions de puces |
| `ka`, `ks`, `ka_ks` | taux de substitution non synonymes / synonymes et leur rapport, estimés par `yn00` (PAML ; Yang & Nielsen, 2000) |
| `expr_distance` | distance de variation totale entre profils d'expression RNA-seq, `d = ½ Σₖ |e₁ₖ/Σe₁ − e₂ₖ/Σe₂|`, comprise entre 0 et 1 (appelée « distance de Manhattan » dans les rapports d'origine) ; fastp + kallisto, 5 projets CatDB |
| `ka_ks_missing_cause` | `absent_from_yn00_output`, `ks_saturated_yn00` (valeur sentinelle Ks = 99 remplacée par NA), `ks_zero` |

Une distance est absente quand un gène est absent de la table d'expression ou a moins de 7 valeurs non nulles.

### 8.5 Fichiers cités mais absents de ce dépôt

`README-labeled-pairs.md` renvoie à `README-catalogue-unlabeled.md`, `catalogue-unlabeled.csv`, `NOTE-family-n-genes.md` et au script `input/build_clean_datasets.py` (régénération des deux fichiers). Ils ne sont pas versionnés ici.

---

## 9. Catalogue des notebooks

### `LDA/` : LDA et K-means

| Notebook | Rôle |
| --- | --- |
| `lda_kaks.ipynb`, `lda_pfam.ipynb`, `lda_ppi.ipynb`, `lda_te.ipynb` | LDA puis K-means sur une famille de descripteurs (GE, Pfam, PPI, TE) ; matrices d'adjacence `…/lda/family/` |
| `k_means_lda.ipynb`, `k_means_lda_clr.ipynb` | classe les descripteurs par LDA, K-means sur les retenus, compare plusieurs critères, étude dans l'espace t-SNE |
| `k_means_lda_silh.ipynb` | variante à critère **silhouette** (`adjacency_matrix_silh_*`) |
| `k_means_lda_bic.ipynb` | variante à critère **BIC** (`adjacency_matrix_bic_*`), traitement à part des zéros des `_Asymmetry` |
| `k_means_lda_v2.ipynb` | tableau de synthèse K-means par descripteur (Inertie, Silhouette, ARI moyen/médian, tailles min/max, partition non triviale ?, BIC) |

### `t_SNE/` : réduction de dimension

| Notebook | Rôle |
| --- | --- |
| `t_SNE.ipynb` | exploration du jeu d'entraînement, PCA puis t-SNE |
| `t_SNE_family.ipynb` | t-SNE par famille de descripteurs, avec et sans PCA, UMAP par famille |
| `t_SNE_global.ipynb` | t-SNE global des variables nettoyées, sensibilité à la perplexité |

### `implication_genes/`

| Notebook | Rôle |
| --- | --- |
| `analyse_implication_genes.ipynb` | fréquence d'apparition des gènes, paires d'un même gène, réseau, lien avec les clusters |
| `compter_paires_te_zero.ipynb` | compte les paires dont les deux gènes ont une valeur TE nulle |

### `mimisbm/`

| Notebook | Rôle |
| --- | --- |
| `mimisbm_pipeline.ipynb` | tenseur par **familles** de descripteurs + ajustement mimiSBM |
| `mimisbm_pipeline_descriptors.ipynb` | une couche par **descripteur** individuel |
| `mimisbm_pipeline_bic_descriptors.ipynb` | pipeline par descripteur sur les matrices issues du critère BIC |
| `mimisbm_pipeline_criteria.ipynb` | grille `(K, Q)` évaluée par ILvb, ICL variationnel, ICL approché |
| `mimisbm_pipeline_criteria copy.ipynb` | copie de travail du précédent (doublon) |
| `mimisbm_pipeline_generic.ipynb` | version configurable (dictionnaire de chemins, grille, stabilité, simulation de contrôle) |
| `mimisbm_kaks.ipynb`, `mimisbm_gene_expression.ipynb` | application à la famille Ka/Ks et à la famille GE |
| `simulation_ge.ipynb`, `simu_ge_kaks.ipynb` | sélection de modèle sur simulations (bruit 0 à 5 %) |
| `simu_ka_distance.ipynb`, `simu_ka_dist_v2.ipynb` | simulation Ka × Distance |
| `recouvrement_kaks.ipynb` | recouvrement Ka/Ks et robustesse au bruit |
| `mimisbm_simulation_package_python.ipynb`, `mimisbm_simulation_r_vs_python.ipynb` | validation de la classe Python sur réseaux simulés ; comparaison R / Python |
| `ratio_red_div_K_majoritaires.ipynb` | ratio redondant/divergent par cluster pour les `K` majoritaires |

### Racine : SVM laplacien

| Notebook | Rôle |
| --- | --- |
| `svm_laplacien.ipynb` | version initiale du SVM laplacien (validation croisée) |
| `svm_laplacien_train_test.ipynb` | split train/test par familles, grille `C` × `gamma_lap` × pondération, comparaison aux références |
| `lapsvm_v2.ipynb` | classe `LapSVM` (noyau, graphe, dual), validation groupée transductive |

---

## 10. Catalogue des fonctions

### `cleaning_variables.py`

| Fonction | Rôle |
| --- | --- |
| `transform_pair_metrics(df)` | passe de métriques par gène à des variables de paire (`_Asymmetry`, `_Mean`, `_Match`) |
| `clean_dataset(df, is_train=True, train_medians=None)` | imputation (médianes du train), indicateur `Expression_Data_Missing`, `"Missing"` pour les catégorielles ; renvoie `(df, medians)` |

### Pipeline mimiSBM (`mimisbm/*.ipynb`)

| Fonction | Rôle |
| --- | --- |
| `load_adjacency_matrices(paths)` | charge et valide des matrices binaires `{nom_de_vue: chemin}` (erreur si valeurs hors {0, 1} ou tailles différentes) |
| `build_tensor(adj_dict)` | empile les matrices en tenseur `(N, N, V)` ; renvoie `(A, names)` |
| `fit_best_of_n_init(A, K, Q, n_init, priors, max_iter, tol, base_seed)` | `n_init` ajustements de `MimiSBM`, retient le meilleur ELBO ; renvoie `(best_model, best_seed)` |
| `grid_search(A, K_values, Q_values, …)` | meilleure ELBO par couple `(K, Q)` et meilleur global ; renvoie `(results_df, best)` |
| `variational_icl(model)` | ICL variationnel = ELBO − entropies |
| `approximate_icl(model, N, V)` | ICL approché = ELBO − pénalité de type BIC |
| `grid_search_all_criteria(A, K_values, Q_values, …)` | grille évaluée selon `ILVB`, `ICL_variationnel`, `ICL_approx` ; renvoie `(results_df, bests)` |
| `stability_test(A, K, Q, n_init, …)` | ARI entre runs : `(ari_z, ari_w)` |
| `simulate_mimisbm_tensor(N, V, K, Q, seed)` | tenseur simulé selon le modèle génératif ; renvoie `(A_sim, z_true, w_true)` |

### Simulations et analyses (`mimisbm/`)

| Fonction | Rôle |
| --- | --- |
| `charger_matrice`, `charger_tenseur(paths)` | lecture d'une matrice binaire symétrique à diagonale nulle ; assemblage en tenseur avec index des paires |
| `adjacence_vers_labels`, `labels_vers_adjacence` | conversion matrice d'adjacence ↔ labels de clusters |
| `perturber_labels(labels, taux, rng)`, `permute_adjacency_labels(adjacency, rate, rng)` | réaffecte aléatoirement une fraction des individus dans un autre cluster |
| `simuler_tenseur(...)` | tenseur de `n_copies` matrices perturbées (Ka × Distance) ou simulé selon un MimiSBM (`N, V, K, Q, seed`) |
| `dupliquer_vues(A, v_cible)` | répète cycliquement les vues (une copie reste dans la composante de l'original) |
| `bruiter(A, taux, rng)` | retourne chaque arête avec probabilité `taux`, symétriquement |
| `calculer_scores(model, N, V)` | calcule ILVB, ICL variationnel et ICL approché |
| `ajuster_modele(A, K, Q, seed)`, `ajuster_meilleur_elbo(...)` | meilleur ELBO sur plusieurs initialisations |
| `executer_replicat(...)`, `selectionner(grilles)` | un réplicat de simulation ; sélection de `(K, Q)` par critère |
| `majoritaire(g)`, `ajuster(tenseur, k, q)`, `labels_alignes(ids)` | `K`/`Q` majoritaires, réajustement, alignement des labels sur les paires |
| `compute_adjacency(labels)`, `kmeans_adjacency(values, k, …)`, `overlap_stats(A1, A2)` | co-appartenance, K-means 1D standardisé, statistiques de recouvrement (`n0/n1/n2`) |
| `gaussian_noise_recluster(...)`, `permute_labels(...)` | deux mécanismes de bruit pour la robustesse Ka/Ks |
| `lab_switching`, `partition_K_barre`, `mat_lien_alpha`, `rMSBM`, `rSMB_partition` | portage Python des simulateurs R de mimiSBM |

### LDA / K-means (`LDA/*.ipynb`, `implication_genes/`)

| Fonction | Rôle |
| --- | --- |
| `compute_bic(X, labels, centers)` | BIC gaussien sphérique d'un K-means |
| `kmeans_stability(X, k, n_runs, base_seed, n_init)` | ARI deux à deux entre runs K-means |
| `kmeans_grid_summary(X, k_values, …)` | tableau Inertie / Silhouette / ARI / BIC par `K` |
| `prepare_descriptor_data`, `evaluate_descriptor`, `rank_k_values` | préparation, évaluation et classement des `K` par descripteur (`k_means_lda_v2`) |
| `inertia_k1`, `run_kmeans_subsample`, `ari_on_common_indices`, `stability_by_ari`, `build_final_selection_table` | stabilité par sous-échantillonnage et table de sélection finale (`k_means_lda`, `k_means_lda_clr`) |
| `build_family_adjacency_matrices(X_scaled, descriptor_families, …)` | K-means par famille de descripteurs → matrices d'adjacence |
| `analyze_shared_gene_effect(pairs_df, family_adjacency_matrices)` | partage d'un gène vs même cluster, par famille |

### SVM laplacien

| Fonction / méthode | Rôle |
| --- | --- |
| `build_group_adjacency(group_ids, family_n_genes, weighting)` / `build_weighted_adjacency(...)` / `build_adjacency(...)` | matrice `W` à partir des groupes |
| `graph_laplacian(W, normalize_trace=True)` | `L = D − W`, normalisé par la trace |
| `make_kernel(kernel_name, gamma)` | noyau `rbf` ou `linear` |
| `class LapSVM` : `fit`, `decision_function`, `predict`, `accuracy`, `_select_threshold` | modèle semi-supervisé (étiquetés + non étiquetés) |
| `fit_laplacian_svm(X, y01, L, C, gamma_lap, maxiter)` / `predict_laplacian_svm(model, X)` | SVM primal à hinge quadratique + pénalité laplacienne |
| `preprocess(X_fit_raw, X_other_raw)` | imputation médiane + standardisation ajustées sur le fit uniquement |
| `compute_metrics(y_true, pred, scores)`, `fit_eval_lapsvm(weighting, gamma, C)` | métriques (accuracy, balanced accuracy, F1, précision, rappel, AUC) et évaluation d'une configuration |

---

## 11. Sorties et figures

| Dossier | Contenu |
| --- | --- |
| `Plots/kmeans/family/`, `Plots/kmeans/lda/` | stabilité, silhouette/BIC, heatmaps de comparaison de clusters, matrices ordonnées |
| `Plots/t_SNE_global/`, `Plots/t_SNE_family/` | t-SNE avec / sans PCA, perplexités 5, 15, 30, 50, surcouches par descripteur, UMAP |
| `Plots/train*/`, `Plots/lamme_training/` | PCA, corrélations, distribution de la taille des familles |
| `Plots/adjacency_tensor_*.npy`, `adjacency_tensor_from_python.rds` | tenseurs d'adjacence exportés (Python / R) |
| `Plots/mimiSBM_model_from_python.pkl` | modèle mimiSBM ajusté (sérialisé avec `pickle`) |
| `mimisbm/simulation_ka_distance/`, `simulation_ka_dist_v2/` | grilles, sélections, ARI des réplicats, ratios redondant/divergent |
| `mimisbm/selection_modele_bruit0.0/` | grilles par réplicat (`Familles_repXX.csv`, `Ka_et_Ks_repXX.csv`), `simulation_selection_K_Q.csv` |
| `mimisbm/ratio_redondant_divergent/` | `ratio_par_cluster.csv`, `resume_ratio.csv`, `k_majoritaires.csv`, `affectations_K_majoritaires.csv` |
| racine | `lapsvm_groupSL_cv_results.csv`, `svm_laplacien_cv_results.csv`, `svm_laplacien_test_results.csv` (générés à l'exécution des notebooks SVM) |

---

## 12. Reproductibilité et points d'attention

- **Graines.** `BASE_SEED = 0` pour les ajustements mimiSBM ; `random_state = 42` par défaut dans `build_family_adjacency_matrices` et dans les notebooks LapSVM (découpages) ; `stability_test` utilise les graines `1000 + i`.
- **Chemins.** Plusieurs notebooks contiennent des chemins absolus (`/mnt/c/Users/…`, environnement Windows via WSL) : à adapter avant exécution.
- **`mimisbm_main/` absent** : voir §3.3.
- **`requirements.txt`** : l'ancienne version était incomplète ; utiliser celle fournie et la figer une fois validée.
- **Données non publiées** : seule la partie `labeled_pairs.csv` (LapSVM) s'exécute de bout en bout sans données externes.
- **Doublon** : `mimisbm_pipeline_criteria copy.ipynb` est une copie de `mimisbm_pipeline_criteria.ipynb`.
- **Variantes de nommage** : certains noms de fichiers contiennent des accents (`Données`, `stabilité_*.png`) ; sous Windows ou sur un dépôt zippé, vérifier l'encodage en UTF-8.
- **Temps de calcul** : les simulations avec grille complète sont coûteuses ; paralléliser et réduire la grille pour les essais.

---

## 13. Références

- De Santiago, K., Szafranski, M., Ambroise, C. (2024). *Mixture of Multilayer Integrator Stochastic Block Models* (mimiSBM). Paquet R : <https://github.com/Kdesantiago/mimiSBM>.
- Ezoe, A. *et al.* (2021). Jeu de paires de gènes dupliqués d'*Arabidopsis thaliana* étiquetées (table S1).
- Côme, E., Latouche, P. (2015). Model selection and clustering in stochastic block models based on the exact integrated complete data likelihood.
- Belkin, M., Niyogi, P., Sindhwani, V. (2006). Manifold regularization: a geometric framework for learning from labeled and unlabeled examples. *JMLR*.
- Lloyd, J., Meinke, D. (2012) ; Hanada, K. *et al.* (2009) ; Meinke, D. (2020) ; Bolle, C. *et al.* (2013) : sources des étiquettes de `labeled_pairs.csv`.
- Yang, Z., Nielsen, R. (2000). Estimating synonymous and nonsynonymous substitution rates under realistic evolutionary models (`yn00`, PAML).
- von Luxburg, U. (2007). A tutorial on spectral clustering.
