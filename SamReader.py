#!/usr/bin/python3

__authors__ = ("Gaetan Besson", "Milena Daher")
__contact__ = ("gaetan.besson@etu.umontpellier.fr", "milena-martina.daher-correia@etu.umontpellier.fr")
__version__ = "0.1.0"
__date__ = "2026-12-08"

import sys
import argparse
import os


def parse_arguments(argv):
    # Définition des options acceptées par le script (-h est ajouté automatiquement)
    parser = argparse.ArgumentParser(
        description="Analyse un fichier d'alignement SAM et produit un rapport de statistiques.")
    parser.add_argument("-i", "--input", required=True,
                        help="fichier SAM à analyser")
    parser.add_argument("-o", "--output",
                        help="fichier où écrire le rapport (par défaut : affichage dans le terminal)")
    return parser.parse_args(argv)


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
    # Q1 : création des compteurs (pour l'instant : nombre total de lignes)
    stats["nb_lines"] = 0


def update_q1(stats, record, args):
    # Q1 : mise à jour des compteurs pour un record
    stats["nb_lines"] += 1


def report_q1(stats, args):
    # Q1 : lignes de texte de la section du rapport
    return ["Lignes d'alignement analysées : " + str(stats["nb_lines"])]


def passes_filters(record, args):
    # Filtres de sélection (version provisoire : tout est accepté, à remplacer par Milena)
    return True


def analyse_sam(path, args):
    # Création des compteurs de chaque module d'analyse
    stats = {}
    init_q1(stats)

    # Parcours unique du fichier : chaque record est transmis à chaque module
    with open(path) as sam_file:
        for line in sam_file:
            if line.startswith("@"):
                continue
            record = parse_sam_line(line)
            if not passes_filters(record, args):
                continue
            update_q1(stats, record, args)
    return stats


def write_report(stats, args):
    # Assemblage des sections du rapport
    lines = []
    lines += report_q1(stats, args)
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


