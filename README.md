# SamReader

Authors: Gaetan Besson & Milena Daher (M1 Bioinformatique, UE HAI724I)


## Objectif

SamReader lit un fichier d'alignement au format SAM et répond à quatre questions :

1. Combien de reads sont mappés ?
2. Comment les reads et les paires de reads sont-ils mappés (répartition par FLAG) ?
3. Où les reads sont-ils mappés, et l'alignement est-il homogène le long de la référence ?
4. Avec quelle qualité (MAPQ) les reads sont-ils mappés ?

Le script est écrit en Python 3, sans bibliothèque externe et sans samtools.

## Prérequis

- Python 3 (testé avec Python 3.12)
- Aucune bibliothèque à installer

## Installation

```
git clone https://github.com/GaetanBesson/Projet_Mapping_HAI724I.git
cd Projet_Mapping_HAI724I
```

Placer le fichier `mapping.sam` dans le dossier `data/`. Il n'est pas versionné, car il est trop volumineux (99 Mo).

## Utilisation

```
./SamReader.py -h                                         # aide
./SamReader.py -i data/test.sam                           # rapport affiché dans le terminal
./SamReader.py -i data/mapping.sam -o results/rapport.txt # rapport écrit dans un fichier
```

| Option | Rôle |
|---|---|
| `-i`, `--input` | fichier SAM à analyser (obligatoire) |
| `-o`, `--output` | fichier où écrire le rapport (facultatif ; sinon affichage dans le terminal) |
| `-h`, `--help` | affiche l'aide |
| `--min-mapq N` | garder seulement les reads avec MAPQ ≥ N (défaut : 0) |
| `--max-mapq N` | garder seulement les reads avec MAPQ ≤ N (défaut : 255) |
| `--fully-mapped` | garder seulement les reads entièrement mappés |
| `--proper-pair` | garder seulement les reads en paire correcte (bit 2) |

Le script s'arrête avec un message d'erreur si le fichier d'entrée n'existe pas, est vide ou n'est pas au format SAM.

## Contenu du dépôt

- `SamReader.py` : le script
- `data/test.sam` : petit fichier de test (les 1000 premiers alignements de `mapping.sam`, 20 reads non mappés et 3 paires rares : un seul read mappé, soft-clipping, indel)
- `.gitignore` : exclut les gros fichiers SAM, les résultats (`results/`) et les fichiers temporaires

## Organisation du code

Le fichier SAM est lu **une seule fois**, ligne par ligne. Chaque ligne d'alignement est transformée en dictionnaire `record` :

```
record = {"qname", "flag", "rname", "pos", "mapq", "cigar", "rnext", "seq"}
```

`flag`, `pos` et `mapq` sont convertis en entiers.

Chaque question est traitée par un module de trois fonctions :

- `init_xxx(stats)` : crée ses compteurs dans le dictionnaire `stats`
- `update_xxx(stats, record, args)` : met à jour ses compteurs pour une ligne
- `report_xxx(stats, args)` : renvoie les lignes de texte de sa section du rapport

Pour ajouter un module, il suffit d'écrire ces trois fonctions et de les appeler dans `analyse_sam` et `write_report`.


## Choix d'analyse

- **Reads comptés** : seules les lignes principales sont comptées comme des reads ; les alignements secondaires (FLAG 256) et supplémentaires (FLAG 2048) sont comptés à part.
- **Paires** : chaque paire est comptée une seule fois, depuis son premier read (FLAG 64).
- **Entièrement mappé** : CIGAR composé uniquement de `M`, `=` ou `X`, donc sans clipping, insertion ni délétion.
- **Fenêtres (Q3)** : 10 000 pb, positions en base 1. La longueur de la référence est lue dans l'en-tête (`@SQ LN:`), ce qui permet d'afficher les fenêtres sans aucun read.
- **Homogénéité (Q3)** : le coefficient de variation observé (écart-type / moyenne) est comparé à celui d'une répartition aléatoire uniforme (loi de Poisson : 1 / racine de la moyenne).
- **MAPQ 255 (Q4)** : signifie « qualité non disponible » dans la spécification SAM ; ces reads sont comptés à part et exclus du MAPQ moyen.
- **Filtres** : appliqués avant toute analyse ; un read filtré n'apparaît dans aucune section du rapport. Les filtres MAPQ portent sur la colonne MAPQ telle qu'elle est écrite : un read non mappé a un MAPQ de 0, donc `--max-mapq 29` le conserve et `--min-mapq 1` (ou plus) l'exclut.


## Avancement

- [x] Lecture et vérification du fichier, options `-i`, `-o`, `-h`
- [x] Q1 : reads mappés et non mappés, paires
- [x] Q2 : répartition par FLAG, écriture binaire et traduction des bits
- [x] Q3 : répartition le long de la référence
- [x] Q4 : qualité de mapping (MAPQ)
- [x] Analyse des CIGAR
- [x] Filtres (`--min-mapq`, `--max-mapq`, `--fully-mapped`, `--proper-pair`)