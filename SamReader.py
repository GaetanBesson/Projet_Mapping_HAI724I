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
        

def main(argv):
    # Lecture des options de la ligne de commande
    args = parse_arguments(argv)
        # Vérification du fichier d'entrée
    check_input_file(args.input)
    print("Fichier valide :", args.input)

if __name__ == "__main__":
    main(sys.argv[1:])
