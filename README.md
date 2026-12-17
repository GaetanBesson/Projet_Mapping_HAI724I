# SamReader

Authors: Gaetan Besson & Milena Daher (M1 Bioinformatique, UE HAI724I)


## Objectif

SamReader lit un fichier d'alignement au format SAM et répond à quatre questions :

1. Combien de reads sont mappés ?
2. Comment les paires de reads sont-elles mappées (situation de chaque paire, brin d'origine des fragments) ?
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

Le script analyse n'importe quel fichier SAM, où qu'il se trouve : il suffit de donner son chemin avec `-i`.

## Utilisation

```
./SamReader.py -h                                         # aide
./SamReader.py -i data/test.sam                           # rapport affiché dans le terminal
./SamReader.py -i ~/donnees/alignement.sam                # n'importe quel chemin vers un fichier SAM
./SamReader.py -i data/test.sam -o results/rapport.txt    # rapport écrit dans un fichier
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
- `data/test.sam` : petit fichier de test (1000 alignements, 20 reads non mappés et 3 paires rares : un seul read mappé, soft-clipping, indel)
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

- **Reads comptés (Q1)** : seules les lignes principales sont comptées comme des reads ; les alignements secondaires (FLAG 256) et supplémentaires (FLAG 2048) sont comptés à part.
- **Paires (Q1, Q2)** : chaque paire est comptée une seule fois, depuis son premier read (FLAG 64).
- **Situation des paires (Q2)** : le rapport ne montre pas les valeurs de FLAG, illisibles pour un biologiste, mais les traduit. Chaque paire est classée dans une seule situation, à partir du FLAG de son premier read, qui décrit aussi l'état de son mate : paire correcte, paire discordante (les deux reads sont mappés, mais à une distance ou dans une orientation inattendue : variant structural possible), un seul read mappé, aucun read mappé. Les pourcentages de ces situations font 100 % des paires.
- **Brin d'origine (Q2)** : donné par le brin du premier read (bit 16), pour les paires correctes seulement. Pour une paire discordante, les deux reads peuvent être sur le même brin : le brin du fragment n'a pas de sens. Le pourcentage par brin est calculé sur les seules paires correctes, et comparé au 50/50 attendu pour une librairie non orientée.
- **Entièrement mappé (analyse des CIGAR, `--fully-mapped`)** : CIGAR composé uniquement de `M`, `=` ou `X`, donc sans clipping, insertion ni délétion.
- **Fenêtres (Q3)** : 10 000 pb, positions en base 1. La longueur de la référence est lue dans l'en-tête (`@SQ LN:`), ce qui permet d'afficher les fenêtres sans aucun read.
- **Homogénéité (Q3)** : le coefficient de variation observé (écart-type / moyenne) est comparé à celui d'une répartition aléatoire uniforme (loi de Poisson : 1 / racine de la moyenne).
- **Classes de MAPQ (Q4)** : `< 1 (multi-mappés)`, `1-29`, `30-59`, `60-254`. Le MAPQ 0 a sa propre classe : il signale un read qui s'aligne aussi bien à plusieurs endroits du génome (régions répétées). Les reads non mappés, qui ont aussi un MAPQ de 0, sont exclus de Q4.
- **MAPQ 255 (Q4)** : signifie « qualité non disponible » dans la spécification SAM ; ces reads sont comptés à part et exclus du MAPQ moyen.
- **Filtres (toutes les sections)** : appliqués avant toute analyse ; un read filtré n'apparaît dans aucune section du rapport. Les filtres MAPQ portent sur la colonne MAPQ telle qu'elle est écrite : un read non mappé a un MAPQ de 0, donc `--max-mapq 29` le conserve et `--min-mapq 1` (ou plus) l'exclut.


## Critique

### Utilisation de l'IA

Le script a été écrit avec l'aide d'une IA (Claude, d'Anthropic). Le code atteint un niveau plus avancé que ce que nous aurions écrit seuls. Nous avons travaillé étape par étape, en faisant expliquer chaque ligne, en testant le script sur des fichiers SAM et en décidant nous-mêmes des modifications à apporter.

### Parties complexes

Certaines écritures sont plus compactes que lisibles pour un débutant, par exemple :

- `sorted(counts, key=counts.get, reverse=True)` pour trier un dictionnaire selon ses valeurs ;
- `sum(c for m, c in counts.items() if low <= m <= high)` pour compter une classe de MAPQ ;
- l'ensemble `{op for n, op in ...}` et le test d'inclusion `ops <= {"M", "=", "X"}` dans `mapping_status` ;
- l'expression régulière de `parse_cigar`.

L'organisation en modules (`init`, `update`, `report`) rend le script facile à étendre, mais elle est plus abstraite qu'un script qui traiterait les questions l'une après l'autre.

### Passage à de gros fichiers SAM

Le script fonctionne sur des fichiers de quelques centaines de milliers de lignes, mais il serait moins adapté à un fichier SAM de plusieurs dizaines de millions de lignes :

- **Traitement question par question.** Chaque question a son propre module (`init`, `update`, `report`). `init` et `report` ne sont exécutés qu'une fois, mais `update` l'est pour **chaque ligne et chaque question** : une ligne du fichier déclenche cinq appels de fonction, et chaque fonction refait ses propres tests sur le même FLAG (secondaire, supplémentaire, non mappé). Le CIGAR est aussi découpé deux fois par read (dans `mapping_status`, puis dans `update_cigar`), et trois fois avec `--fully-mapped`. Avec une seule fonction qui traite toutes les questions à la fois pour chaque ligne, ces tests et ce découpage ne seraient faits qu'une fois. Le script serait plus rapide sur un gros fichier, mais moins facile à étendre.
- **Mémoire des paires dans l'analyse des CIGAR.** Le dictionnaire `pending_mates` garde chaque read en attente de son mate. Quand un mate n'arrive jamais (mate filtré par `--min-mapq`, par exemple), son entrée reste en mémoire jusqu'à la fin. Sur un gros fichier filtré, ce dictionnaire peut contenir des millions d'entrées.
- **Taille du rapport Q3.** Le script écrit une ligne par fenêtre de 10 kb. Pour un génome humain (environ 3,1 Gb), cela ferait environ 310 000 lignes, illisibles. Il faudrait des fenêtres plus grandes sur les longues références, ou n'afficher que le résumé et les fenêtres anormales.

### Choix biologiques

- **Duplicats PCR** : non analysés. Le bit 1024 n'est rempli que si le fichier a été traité par un outil de marquage des duplicats ; sur un fichier non traité, afficher « 0 duplicat » serait trompeur.
- **Q3** compte les reads selon leur position de **début**, et non la couverture base par base.
- **Le brin d'origine** suppose une librairie Illumina classique (reads face à face). Pour une librairie orientée (RNA-seq stranded), le 50/50 attendu ne s'applique pas.
- **« Variant structural possible »** : une paire discordante isolée est plus souvent une erreur d'alignement qu'un vrai variant. Seul un groupe de paires discordantes au même endroit serait un indice sérieux.


## Avancement

- [x] Lecture et vérification du fichier, options `-i`, `-o`, `-h`
- [x] Q1 : reads mappés et non mappés, paires
- [x] Q2 : situation biologique de chaque paire et brin d'origine des fragments
- [x] Q3 : répartition le long de la référence
- [x] Q4 : qualité de mapping (MAPQ)
- [x] Analyse des CIGAR
- [x] Filtres (`--min-mapq`, `--max-mapq`, `--fully-mapped`, `--proper-pair`)
