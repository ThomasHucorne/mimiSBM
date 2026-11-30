# `labeled-pairs.csv`

*7 novembre 2026. 651 lignes, une par paire étiquetée connue. Voir aussi `README-catalogue-unlabeled.md`.*

## Sources

| Source | Paires | Étiquettes |
| --- | ---: | --- |
| Ezoe et al. (2021), table S1 | 574 | 463 divergentes, 111 redondantes. Phénotypes tirés de Lloyd et Meinke (2012), TAIR10 ou Hanada et al. (2009) |
| Meinke (2020) | 51 | Redondantes |
| Bolle et al. (2013) | 50 | Redondantes |

Une paire peut figurer dans plusieurs sources : 23 paires d'Ezoe et al. sont aussi chez Meinke ou Bolle, et une paire est chez Meinke et chez Bolle. Les 651 paires se répartissent ainsi :

| Ezoe | Meinke | Bolle | Red. | Div. | Contradictoires | Total |
| :---: | :---: | :---: | ---: | ---: | ---: | ---: |
| oui | non | non | 97 | 454 | 0 | 551 |
| oui | oui | non | 12 | 0 | 5 | 17 |
| oui | non | oui | 2 | 0 | 4 | 6 |
| non | oui | non | 33 | 0 | 0 | 33 |
| non | non | oui | 43 | 0 | 0 | 43 |
| non | oui | oui | 1 | 0 | 0 | 1 |

## Colonnes

### Sources et étiquettes

| Colonne | Valeurs | Description |
| --- | --- | --- |
| `pair_id`, `gene1`, `gene2` | | Voir les conventions |
| `S1-E` | 1 / 0 | Paire du jeu étiqueté d'Ezoe et al. (table S1) |
| `S1-EL`, `S1-EH`, `S1-ET` | 1 / 0 | Référence citée par Ezoe et al. pour le phénotype : Lloyd et Meinke (2012), Hanada et al. (2009), TAIR10. Exactement une vaut 1 si `S1-E` = 1, toutes valent 0 sinon |
| `S2-M`, `S3-B` | 1 / 0 | Paire de Meinke (2020) / de Bolle et al. (2013) |
| `L1-E` | 0 / 1 / NA | Étiquette d'Ezoe et al. ; NA si la paire n'est pas dans leur table S1 |
| `L2-M`, `L3-B` | 0 / NA | Étiquette de Meinke / de Bolle : toujours redondante ; NA si la paire n'y figure pas |
| `L-final` | 0 / 1 / -1 | Étiquette retenue : celle des sources quand elles concordent, -1 quand Ezoe et al. disent divergente et Meinke ou Bolle redondante (9 paires) |

### Ensembles

| Colonne | Définition | Paires | Red. | Div. | Contradictoires |
| --- | --- | ---: | ---: | ---: | ---: |
| `SE` | Jeu étiqueté d'Ezoe et al. (= `S1-E`) | 574 | 111 | 454 | 9 |
| `SEF` | Paire de SE présente dans le catalogue FTAG-Finder | 373 | 111 | 254 | 8 |
| `SL` | Paire du catalogue avec `L-final` ≥ 0 : SEF sans les contradictoires, plus 71 paires de Meinke ou Bolle | 436 | 182 | 254 | 0 |
| `SLX` | Paire de SL avec `expr_distance` renseignée | 374 | 170 | 204 | 0 |
| `SU` | Paire contradictoire du catalogue, rangée parmi les paires sans étiquette | 8 | 0 | 0 | 8 |

| Colonne | Renseignée pour | Valeurs |
| --- | --- | --- |
| `SEF_exit_cause` | Paires de SE hors de SEF | `genes_in_different_families` (les deux gènes sont dans le catalogue, dans des familles différentes ; 172), `gene_without_retained_duplicate` (au moins un gène est hors du catalogue ; 29) |
| `SL_exit_cause` | Paires hors de SL | Cause du filtre (173 et 34), sinon `contradictory_labels` (8). Le filtre est appliqué en premier : la neuvième paire contradictoire, hors du catalogue, a une cause de filtre |
| `SLX_missing_cause` | Paires de SL sans distance | `one_gene_without_profile` (44), `no_gene_with_profile` (18) |

### Familles et groupes de dépendance

| Colonne | Description |
| --- | --- |
| `family_id`, `family_g1`, `family_g2`, `family_n_genes` | Voir le catalogue ci-dessous. `family_id` est vide pour une paire hors du catalogue ; `family_g1`, `family_g2` sont vides pour un gène hors du catalogue |
| `group_SE` | Groupe de dépendance de la paire dans SE : composante connexe du graphe des gènes dont les arêtes sont les paires du catalogue et les paires de SE. Un groupe qui correspond exactement à une famille garde son identifiant `FAM…`, les autres reçoivent un identifiant `GRPSE_…`. Un groupe `GRPSE_…` peut réunir plusieurs familles : sa taille n'est alors pas `family_n_genes` |
| `group_SEF`, `group_SL`, `group_SLX` | Même définition. Ces ensembles sont inclus dans le catalogue : le groupe est la famille. Vide hors de l'ensemble |

### Descripteurs

| Colonne | Description |
| --- | --- |
| `hist_ka`, `hist_ks`, `hist_ka_ks`, `hist_re`, `hist_re_ks` | Descripteurs publiés par Ezoe et al. (2021), table S1 : Ka, Ks, Ka/Ks (yn00), $R_e$ (corrélation de Spearman entre profils sur 634 conditions de puces) et $R_e/K_s$. Vides pour les 77 paires hors de leur jeu |
| `ka`, `ks`, `ka_ks`, `expr_distance`, `ka_ks_missing_cause` | Descripteurs actuels, calculés par le même pipeline que pour le catalogue (voir ci-dessous) |

Deux paires, toutes deux hors de SL, ont des Ka/Ks absents : AT1G08810\|AT5G61420 (`ks_saturated_yn00`) et AT3G16857\|AT4G16110 (`absent_from_yn00_output`).

## Conventions communes aux deux fichiers

- Format CSV, séparateur virgule, valeurs manquantes écrites `NA`.
- **`pair_id`** : les deux identifiants de gènes (AGI, *Arabidopsis thaliana*) en ordre alphabétique, séparés par `|`. C'est la clé de jointure entre les deux fichiers.
- **`gene1`, `gene2`** : l'orientation de la source. Les colonnes suffixées `_g1` et `_g2` la suivent.
- **Étiquettes** : 1 = divergente (*high diversified* chez Ezoe et al.), 0 = redondante (*low diversified*), -1 = contradictoire.
- **Indicateurs** : 1 / 0.

## Catalogue et descripteurs actuels

- **Catalogue FTAG-Finder** : 75 631 paires de gènes dupliqués réparties en 5 473 familles, obtenues par le pipeline FTAG-Finder (port Snakemake) sur les fichiers TAIR10 d'Ensembl Plants, release 60 (annotation Araport11). Les 89 paires de la sortie de FTAG-Finder qui contiennent un gène du chloroplaste ou de la mitochondrie en sont retirées. `family_id` est la famille de la paire ; `family_g1`, `family_g2` celles de chaque gène. Les identifiants `FAM…` sont numérotés par taille décroissante.
- **`family_id`, `family_n_genes`** : `family_id` est la composante connexe de la paire dans le graphe des gènes dont les arêtes sont les paires du catalogue. FTAG-Finder regroupe les gènes en familles par MCL, à partir du graphe d'homologie issu de BLASTP, puis liste toutes les paires de gènes de chaque famille : ces composantes sont donc exactement les familles MCL, ce que nous avons vérifié sur la sortie de MCL (chaque famille correspond à une seule classe MCL et inversement). `family_n_genes` est leur nombre de gènes. Chaque gène appartient à une seule famille, ce qui donne `family_g1` et `family_g2` aussi pour les paires hors du catalogue. Pour six familles (FAM0479, FAM0665, FAM2317, FAM2668, FAM3046, FAM5371 ; 33 paires), `family_n_genes` compte un gène de moins que la sortie de FTAG-Finder : le gène retiré est chaque fois un gène du chloroplaste.
NOTE-family-n-genes.md.
- **`ka`, `ks`, `ka_ks`** : taux de substitution non synonymes et synonymes et leur rapport, estimés par yn00 (PAML ; Yang et Nielsen, 2000).
- **`ka_ks_missing_cause`** : `absent_from_yn00_output` (paire absente de la sortie de yn00 : `ka`, `ks` et `ka_ks` manquent), `ks_saturated_yn00` (yn00 renvoie la valeur sentinelle `Ks` = 99, remplacée par NA), `ks_zero` (`Ks` = 0 : `ka_ks` n'est pas défini).
- **`expr_distance`** : distance de variation totale entre profils d'expression RNA-seq, $d = \frac{1}{2}\sum_k \left| e_{1k}/\sum_i e_{1i} - e_{2k}/\sum_i e_{2i} \right|$, comprise entre 0 et 1 (appelée « distance de Manhattan » dans les rapports d'origine). Lectures paired-end de cinq projets de CatDB, prétraitées par fastp et quantifiées par kallisto sur une isoforme par gène, la plus longue.
- **Distances absentes** : le programme de calcul ne renvoie pas de distance quand un gène est absent de la table d'expression ou a moins de 7 valeurs non nulles. Un gène est dit *avec profil* s'il figure dans au moins une paire qui a une distance, dans l'un ou l'autre fichier : il a passé ce seuil. Causes : `one_gene_without_profile`, `no_gene_with_profile`, `both_genes_with_profile_unexplained` (aucune explication par le seuil). On ne peut pas distinguer, faute de la table d'expression, un gène absent d'un gène sous le seuil ; certains gènes ont peut-être un profil sans qu'on puisse le voir, si aucun de leurs partenaires n'en a.

## Paires contradictoires

Huit paires du catalogue sont divergentes chez Ezoe et al. (2021) et redondantes chez Meinke (2020) ou Bolle et al. (2013). Faute d'étiquette fiable, elles sont exclues de l'ensemble étiqueté analysé et rangées parmi les paires sans étiquette. Elles figurent donc dans les deux fichiers : dans `labeled-pairs.csv` avec `L-final` = -1 et `SU` = 1, dans `catalogue-unlabeled.csv` comme les autres paires. Leur information d'étiquette ne doit servir ni à l'apprentissage ni à l'évaluation. Le catalogue se partage exactement entre les 436 paires de SL et les 75 195 paires de `catalogue-unlabeled.csv`.

## Reproduction

Les deux fichiers sont produits par `input/build_clean_datasets.py` (Python 3, pandas), à partir des fichiers du dossier `input/` : les tables de référence du projet et les sorties du pipeline de calcul des descripteurs (voir `input/README.md`). Le script vérifie que les étiquettes, les appartenances aux sources et les descripteurs concordent entre ces fichiers. Pour régénérer : `python3 input/build_clean_datasets.py`.
