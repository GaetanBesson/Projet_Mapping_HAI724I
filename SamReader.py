#!/usr/bin/python3

__authors__ = ("Gaetan Besson", "Milena Daher")
__contact__ = ("gaetan.besson@etu.umontpellier.fr", "milena-martina.daher-correia@etu.umontpellier.fr")
__version__ = "0.1.0"
__date__ = "2026-12-08"

import sys
import argparse


def parse_arguments(argv):
    # Définition des options acceptées par le script (-h est ajouté automatiquement)
    parser = argparse.ArgumentParser(
        description="Analyse un fichier d'alignement SAM et produit un rapport de statistiques.")
    parser.add_argument("-i", "--input", required=True,
                        help="fichier SAM à analyser")
    parser.add_argument("-o", "--output",
                        help="fichier où écrire le rapport (par défaut : affichage dans le terminal)")
    return parser.parse_args(argv)


def main(argv):
    # Lecture des options de la ligne de commande
    args = parse_arguments(argv)
    print("Entrée :", args.input)
    print("Sortie :", args.output)

if __name__ == "__main__":
    main(sys.argv[1:])
