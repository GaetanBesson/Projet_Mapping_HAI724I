#!/usr/bin/python3


__authors__ = ("Gaetan Besson", "Milena Daher")
__contact__ = ("gaetan.besson@etu.umontpellier.fr", "milena-martina.daher-correia@etu.umontpellier.fr")
__version__ = "1.0.0"
__date__ = "2026-12-14"


import sys
import argparse
import os
import re



def parse_arguments(argv):
    # Définition des options acceptées par le script (-h est ajouté automatiquement)
    parser = argparse.ArgumentParser(
        description="Analyse un fichier d'alignement SAM et produit un rapport de statistiques.")
    parser.add_argument("-i", "--input", required=True,
                        help="fichier SAM à analyser")
    parser.add_argument("-o", "--output",
                        help="fichier où écrire le rapport (par défaut : affichage dans le terminal)")
    parser.add_argument("--min-mapq", type=int, default=0,
                        help="garder seulement les reads avec MAPQ >= cette valeur (défaut : 0)")
    parser.add_argument("--max-mapq", type=int, default=255,
                        help="garder seulement les reads avec MAPQ <= cette valeur (défaut : 255)")
    parser.add_argument("--fully-mapped", action="store_true",
                        help="garder seulement les reads entièrement mappés (CIGAR sans S, H, I, D...)")
    parser.add_argument("--proper-pair", action="store_true",
                        help="garder seulement les reads en paire correcte (bit 2 du FLAG)")
    args = parser.parse_args(argv)

    # Vérification des valeurs de MAPQ (entre 0 et 255, min <= max)
    if not 0 <= args.min_mapq <= 255 or not 0 <= args.max_mapq <= 255:
        parser.error("--min-mapq et --max-mapq doivent être entre 0 et 255")
    if args.min_mapq > args.max_mapq:
        parser.error("--min-mapq ne peut pas être plus grand que --max-mapq")
    return args


def check_input_file(path):
    # Vérification que le chemin désigne un fichier existant et non vide
    if not os.path.isfile(path):
        sys.exit(f"Erreur : '{path}' n'existe pas ou n'est pas un fichier.")
    if os.path.getsize(path) == 0:
        sys.exit(f"Erreur : le fichier '{path}' est vide.")

    # Vérification du format SAM sur la première ligne d'alignement
    with open(path) as sam_file:
        for line in sam_file:
            if line.startswith("@"):
                continue
            columns = line.rstrip("\n").split("\t")
            if len(columns) < 11:
                sys.exit(f"Erreur : '{path}' n'est pas au format SAM (moins de 11 colonnes).")
                # break : on sort de la boucle dès la 1re ligne d'alignement vérifiée.
                # Sans lui, la boucle continuerait jusqu'à la fin du fichier et lirait
                # toutes les lignes pour rien, alors qu'analyse_sam les relit ensuite.
                # Une seule ligne suffit pour vérifier le format : gain de temps sur les gros fichiers.
            break


def parse_sam_line(line):
    # Découpage de la ligne en colonnes (séparateur : tabulation)
    columns = line.rstrip("\n").split("\t")

    # Construction du record partagé par tous les modules d'analyse
    record = {
        "qname": columns[0],
        "flag": int(columns[1]),
        "rname": columns[2],
        "pos": int(columns[3]),
        "mapq": int(columns[4]),
        "cigar": columns[5],
        "rnext": columns[6],
        "seq": columns[9],
    }
    return record


def init_q1(stats):
    # Q1 : compteurs des types de lignes et des reads mappés / non mappés
    stats["nb_lines"] = 0
    stats["nb_secondary"] = 0
    stats["nb_supplementary"] = 0
    stats["nb_reads"] = 0
    stats["nb_mapped"] = 0
    stats["nb_unmapped"] = 0
    stats["nb_pairs"] = 0
    stats["nb_pairs_both_mapped"] = 0
    stats["nb_proper_pairs"] = 0
    stats["nb_pairs_one_mapped"] = 0
    stats["nb_pairs_none_mapped"] = 0


def update_q1(stats, record, args):
    flag = record["flag"]

    # Comptage de chaque ligne ; les lignes secondaires et supplémentaires sont mises à part
    stats["nb_lines"] += 1
    if flag & 256:
        stats["nb_secondary"] += 1
        return
    if flag & 2048:
        stats["nb_supplementary"] += 1
        return

    # Ligne principale : un read unique, mappé ou non (bit 4)
    stats["nb_reads"] += 1
    if flag & 4:
        stats["nb_unmapped"] += 1
    else:
        stats["nb_mapped"] += 1

    # Paires : chaque paire est comptée une seule fois, depuis son premier read (bit 64)
    if flag & 1 and flag & 64:
        stats["nb_pairs"] += 1
        read_unmapped = flag & 4
        mate_unmapped = flag & 8
        if not read_unmapped and not mate_unmapped:
            stats["nb_pairs_both_mapped"] += 1
            if flag & 2:
                stats["nb_proper_pairs"] += 1
        elif read_unmapped and mate_unmapped:
            stats["nb_pairs_none_mapped"] += 1
        else:
            stats["nb_pairs_one_mapped"] += 1


def percent(part, total):
    # Pourcentage arrondi à 4 décimales, protégé contre la division par zéro
    if total == 0:
        return 0.0
    return round(100 * part / total, 4)


def report_q1(stats, args):
    # Q1 : section du rapport
    reads = stats["nb_reads"]
    pairs = stats["nb_pairs"]
    return [
        "=== Q1 : combien de reads sont mappés ? ===",
        f"Lignes d'alignement lues : {stats['nb_lines']}",
        f"  dont secondaires (256) : {stats['nb_secondary']}",
        f"  dont supplémentaires (2048) : {stats['nb_supplementary']}",
        f"Reads (lignes principales) : {reads}",
        f"  mappés : {stats['nb_mapped']} ({percent(stats['nb_mapped'], reads)} %)",
        f"  non mappés : {stats['nb_unmapped']} ({percent(stats['nb_unmapped'], reads)} %)",
        "--- Paires ---",
        f"Paires de reads : {pairs}",
        f"  les deux reads mappés : {stats['nb_pairs_both_mapped']} ({percent(stats['nb_pairs_both_mapped'], pairs)} %)",
        f"    dont paires correctes (bit 2) : {stats['nb_proper_pairs']} ({percent(stats['nb_proper_pairs'], pairs)} %)",
        f"  un seul read mappé : {stats['nb_pairs_one_mapped']} ({percent(stats['nb_pairs_one_mapped'], pairs)} %)",
        f"  aucun read mappé : {stats['nb_pairs_none_mapped']} ({percent(stats['nb_pairs_none_mapped'], pairs)} %)",
    ]


def init_q2(stats):
    # Q2 : compteur situation de la paire -> nombre de paires
    stats["pair_situations"] = {}


def pair_situation(flag):
    # Traduction du FLAG du 1er read en situation biologique de la paire
    read_unmapped = flag & 4
    mate_unmapped = flag & 8
    if read_unmapped and mate_unmapped:
        return "aucun read mappé"
    if read_unmapped or mate_unmapped:
        return "un seul read mappé"
    if not flag & 2:
        return "paire discordante (variant structural possible)"
    strand = "brin -" if flag & 16 else "brin +"
    return f"paire correcte, fragment issu du {strand}"


def update_q2(stats, record, args):
    # Chaque paire est comptée une seule fois, depuis son 1er read (bits 1 et 64),
    # sur les lignes principales seulement (comme en Q1)
    flag = record["flag"]
    if flag & 256 or flag & 2048:
        return
    if not (flag & 1 and flag & 64):
        return
    situation = pair_situation(flag)
    stats["pair_situations"][situation] = stats["pair_situations"].get(situation, 0) + 1


def report_q2(stats, args):
    # Q2 : situations des paires, de la plus fréquente à la moins fréquente
    counts = stats["pair_situations"]
    total = sum(counts.values())
    lines = ["=== Q2 : comment les paires de reads sont-elles mappées ? ==="]
    for situation in sorted(counts, key=counts.get, reverse=True):
        lines.append(f"{situation} : {counts[situation]} ({percent(counts[situation], total)} %)")

    # Brin d'origine des paires correctes : environ 50/50 attendu
    plus = counts.get("paire correcte, fragment issu du brin +", 0)
    minus = counts.get("paire correcte, fragment issu du brin -", 0)
    lines.append(f"Brin d'origine, sur les {plus + minus} paires correctes seulement : "
                 f"{percent(plus, plus + minus)} % brin +, "
                 f"{percent(minus, plus + minus)} % brin -, attendu environ 50/50")
    return lines


# Q3 : taille des fenêtres le long de la référence, en paires de bases
WINDOW = 10000


def parse_header_line(line, stats):
    # Ligne @SQ : nom (SN) et longueur (LN) d'une séquence de référence
    if not line.startswith("@SQ"):
        return
    name = None
    length = None
    for field in line.rstrip("\n").split("\t")[1:]:
        if field.startswith("SN:"):
            name = field[3:]
        elif field.startswith("LN:"):
            length = int(field[3:])
    if name is not None and length is not None:
        stats["ref_lengths"][name] = length


def init_q3(stats):
    # Q3 : compteur (référence, numéro de fenêtre) -> nombre de reads
    stats["window_counts"] = {}
    # Q3 : longueur de chaque référence, lue dans l'en-tête (@SQ)
    stats["ref_lengths"] = {}


def update_q3(stats, record, args):
    # On ignore les reads non mappés (pas de position) et les lignes secondaires / supplémentaires
    if record["flag"] & 4 or record["flag"] & 256 or record["flag"] & 2048:
        return
    key = (record["rname"], (record["pos"] - 1) // WINDOW)
    stats["window_counts"][key] = stats["window_counts"].get(key, 0) + 1


def report_q3(stats, args):
    # Q3 : nombre de reads par fenêtre, fenêtres vides comprises, puis résumé d'homogénéité
    counts = stats["window_counts"]
    lines = ["=== Q3 : où les reads sont-ils mappés ? ===",
             f"Taille des fenêtres : {WINDOW} pb"]

    # Longueur de chaque référence : celle de l'en-tête (@SQ) ; sinon, faute de mieux,
    # la fin de la dernière fenêtre où un read est tombé
    lengths = dict(stats["ref_lengths"])
    for rname, w in counts:
        if rname not in stats["ref_lengths"]:
            lengths[rname] = max(lengths.get(rname, 0), (w + 1) * WINDOW)

    for rname, length in lengths.items():
        # Nombre de fenêtres arrondi au supérieur : la dernière peut être plus courte
        nb_windows = (length + WINDOW - 1) // WINDOW
        values = [counts.get((rname, w), 0) for w in range(nb_windows)]
        total = sum(values)

        lines.append(f"--- {rname} ({length} pb) : {total} reads ---")
        lines.append("début\tfin\tnombre")
        for w in range(nb_windows):
            end = min((w + 1) * WINDOW, length)
            lines.append(f"{w * WINDOW + 1}\t{end}\t{values[w]}")

        # Homogénéité : dispersion du nombre de reads entre fenêtres
        mean = total / nb_windows
        std = (sum((v - mean) ** 2 for v in values) / nb_windows) ** 0.5
        lines.append(f"Fenêtres : {nb_windows}, dont vides : {values.count(0)}")
        lines.append(f"Reads par fenêtre : min {min(values)}, max {max(values)}, "
                     f"moyenne {round(mean, 2)}, écart-type {round(std, 2)}")
        lines.append(f"Coefficient de variation (écart-type / moyenne) : {percent(std, mean)} %")
        lines.append(f"CV attendu si les reads tombaient au hasard (1 / racine de la moyenne) : "
                     f"{percent(1, mean ** 0.5)} %")
    return lines

# Q4 : classes de MAPQ (borne basse, borne haute, libellé), bornes incluses
MAPQ_CLASSES = [
    (0, 0, "< 1 (multi-mappés)"),
    (1, 29, "1-29"),
    (30, 59, "30-59"),
    (60, 254, "60-254"),
]


def init_q4(stats):
    # Q4 : compteur MAPQ -> nombre de reads, et somme pour la moyenne
    stats["mapq_counts"] = {}
    stats["mapq_sum"] = 0
    stats["mapq_n"] = 0


def update_q4(stats, record, args):
    # Seulement les lignes principales mappées (le MAPQ d'un read non mappé n'a pas de sens)
    if record["flag"] & 4 or record["flag"] & 256 or record["flag"] & 2048:
        return
    mapq = record["mapq"]
    stats["mapq_counts"][mapq] = stats["mapq_counts"].get(mapq, 0) + 1

    # MAPQ 255 = qualité non disponible (spec SAM) : exclu de la moyenne
    if mapq != 255:
        stats["mapq_sum"] += mapq
        stats["mapq_n"] += 1


def report_q4(stats, args):
    # Q4 : MAPQ moyen puis répartition par classe
    counts = stats["mapq_counts"]
    total = sum(counts.values())   # tous les reads mappés, 255 compris
    n = stats["mapq_n"]            # reads dont le MAPQ est disponible
    lines = ["=== Q4 : avec quelle qualité les reads sont-ils mappés ? ===",
             f"Reads mappés pris en compte : {total}"]
    if n:
        lines.append(f"MAPQ moyen (hors 255) : {round(stats['mapq_sum'] / n, 2)}")
        lines.append("classe MAPQ\tnombre\t%")
    for low, high, label in MAPQ_CLASSES:
        nb = sum(c for m, c in counts.items() if low <= m <= high)
        lines.append(f"{label}\t{nb}\t{percent(nb, total)}")

    # Ligne à part pour MAPQ 255, même si elle vaut 0 : on montre qu'on l'a vérifié
    nb_255 = counts.get(255, 0)
    lines.append(f"255 (non disponible)\t{nb_255}\t{percent(nb_255, total)}")
    return lines


def parse_cigar(cigar):
    # "5S95M" -> [(5, "S"), (95, "M")]
    return [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]


def mapping_status(record):
    # Statut d'un read selon son FLAG et son CIGAR
    if record["flag"] & 4 or record["cigar"] == "*":
        return "non mappé"
    ops = {op for n, op in parse_cigar(record["cigar"])}
    # Entièrement mappé : uniquement des M, = ou X (aucun clipping, aucune insertion ni délétion)
    if ops <= {"M", "=", "X"}:
        return "entièrement mappé"
    return "partiellement mappé"


def init_cigar(stats):
    stats["status_counts"] = {"entièrement mappé": 0, "partiellement mappé": 0, "non mappé": 0}
    stats["cigar_ops"] = {}            # opération CIGAR -> nombre total de bases
    stats["pending_mates"] = {}        # qname -> statut du 1er read vu, en attente de son mate
    stats["pair_status_counts"] = {}   # "statut read A / statut read B" -> nombre de paires


def update_cigar(stats, record, args):
    # Seulement les lignes principales (un read = une ligne)
    if record["flag"] & 256 or record["flag"] & 2048:
        return
    status = mapping_status(record)
    stats["status_counts"][status] += 1

    # Total des bases pour chaque opération CIGAR
    if status != "non mappé":
        for n, op in parse_cigar(record["cigar"]):
            stats["cigar_ops"][op] = stats["cigar_ops"].get(op, 0) + n

    # Paires : les deux reads ont le même qname. On garde le statut du premier vu,
    # et quand le second arrive on compte la combinaison des deux statuts.
    if record["flag"] & 1:
        name = record["qname"]
        if name in stats["pending_mates"]:
            other = stats["pending_mates"].pop(name)
            pair = " / ".join(sorted([status, other]))
            stats["pair_status_counts"][pair] = stats["pair_status_counts"].get(pair, 0) + 1
        else:
            stats["pending_mates"][name] = status


def report_cigar(stats, args):
    reads = sum(stats["status_counts"].values())
    lines = ["=== Analyse des CIGAR : reads mal mappés ==="]
    for status, nb in stats["status_counts"].items():
        lines.append(f"{status} : {nb} ({percent(nb, reads)} %)")

    lines.append("Bases par opération CIGAR :")
    total = sum(stats["cigar_ops"].values())
    for op in sorted(stats["cigar_ops"]):
        nb = stats["cigar_ops"][op]
        lines.append(f"  {op} : {nb} ({percent(nb, total)} %)")

    lines.append("--- Paires par statut des deux reads ---")
    pairs = sum(stats["pair_status_counts"].values())
    for pair in sorted(stats["pair_status_counts"]):
        nb = stats["pair_status_counts"][pair]
        lines.append(f"{pair} : {nb} ({percent(nb, pairs)} %)")
    if stats["pending_mates"]:
        lines.append(f"Reads dont le mate est absent ou filtré : {len(stats['pending_mates'])}")
    return lines


def passes_filters(record, args):
    # Filtres de sélection : renvoie False si la ligne doit être ignorée
    if record["mapq"] < args.min_mapq:
        return False
    if record["mapq"] > args.max_mapq:
        return False
    if args.proper_pair and not record["flag"] & 2:
        return False
    if args.fully_mapped and mapping_status(record) != "entièrement mappé":
        return False
    return True


def report_filters(args):
    # Rappel des filtres actifs en tête du rapport
    return ["=== Filtres appliqués ===",
            f"MAPQ entre {args.min_mapq} et {args.max_mapq}",
            f"Reads entièrement mappés seulement : {'oui' if args.fully_mapped else 'non'}",
            f"Paires correctes seulement : {'oui' if args.proper_pair else 'non'}"]


def analyse_sam(path, args):
    # Création des compteurs de chaque module d'analyse
    stats = {}
    init_q1(stats)
    init_q2(stats)
    init_q3(stats)
    init_q4(stats)
    init_cigar(stats)

    # Parcours unique du fichier : chaque record est transmis à chaque module
    with open(path) as sam_file:
        for line in sam_file:
            if line.startswith("@"):
                parse_header_line(line, stats)
                continue
            record = parse_sam_line(line)
            if not passes_filters(record, args):
                continue
            update_q1(stats, record, args)
            update_q2(stats, record, args)
            update_q3(stats, record, args)
            update_q4(stats, record, args)
            update_cigar(stats, record, args)
    return stats


def write_report(stats, args):
    # Assemblage des sections du rapport
    lines = []
    lines += report_filters(args)
    lines += report_q1(stats, args)
    lines += report_q2(stats, args)
    lines += report_q3(stats, args)
    lines += report_q4(stats, args)
    lines += report_cigar(stats, args)
    text = "\n".join(lines) + "\n"

    # Affichage dans le terminal, ou écriture dans le fichier demandé par -o
    if args.output is None:
        print(text, end="")
    else:
        out_dir = os.path.dirname(args.output)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        with open(args.output, "w") as out_file:
            out_file.write(text)


def main(argv):
    # Lecture des options et vérification du fichier d'entrée
    args = parse_arguments(argv)
    check_input_file(args.input)

    # Analyse du fichier puis production du rapport
    stats = analyse_sam(args.input, args)
    write_report(stats, args)


if __name__ == "__main__":
    main(sys.argv[1:])


