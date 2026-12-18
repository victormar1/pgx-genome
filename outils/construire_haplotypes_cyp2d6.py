# -*- coding: utf-8 -*-
"""Construit ressources/haplotypes_cyp2d6.json : les haplotypes de CYP2D6 que
l'interpreteur sait nommer.

L'interpreteur n'additionne pas les copies d'un haplotype : il cherche son nom
entier dans sa table de fonctions, et rend « indetermine » sur un nom qu'il n'y
trouve pas. L'etage des appels externes a donc besoin de cette liste de noms
pour ecrire un haplotype comme l'interpreteur l'attend.

La liste est lue dans l'archive de l'interpreteur, pas saisie a la main : elle
change avec sa version.

Usage : python3 outils/construire_haplotypes_cyp2d6.py pharmcat.jar [dossier_ressources]
        (l'archive est dans l'image de l'interpreteur, /pharmcat/pharmcat.jar)
"""
import io
import json
import os
import sys
import zipfile

MEMBRE = "org/pharmgkb/pharmcat/phenotype/CYP2D6.json"


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    res = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ressources")
    with zipfile.ZipFile(sys.argv[1]) as z:
        table = json.load(io.TextIOWrapper(z.open(MEMBRE), encoding="utf-8"))
    noms = sorted(table["haplotypes"])
    if not noms:
        sys.exit("aucun haplotype dans %s" % MEMBRE)
    with open(os.path.join(res, "haplotypes_cyp2d6.json"), "w", encoding="utf-8",
              newline="\n") as fh:
        json.dump({"source": "archive de l'interpreteur, " + MEMBRE,
                   "version_table": table.get("version", ""),
                   "haplotypes": noms}, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    print("%d haplotypes -> haplotypes_cyp2d6.json" % len(noms))


if __name__ == "__main__":
    main()
