#!/bin/bash
# Traitement d'un lot d'echantillons, avec tableau de bord.
#
#   pgx_lot.sh --manifeste liste.tsv --sortie DOSSIER [--parallele N] [--reprise]
#
# Le manifeste porte trois colonnes separees par des tabulations :
#   identifiant   chemin de l'alignement   chemin du fichier de variants
#
# Chaque echantillon est traite independamment. Un echec n'arrete pas le lot ;
# le bilan garde une ligne par demande, refus compris. Code 0 si le lot
# entier a reussi, 1 si incomplet ou vide, 2 si invalide, 3 si deja en cours.

set -uo pipefail
RACINE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

MAN=""; SORTIE=""; PAR="${PGX_PARALLELE:-4}"; REPRISE=""
while [ $# -gt 0 ]; do
  case "$1" in
    --manifeste) MAN="$2"; shift 2;;
    --sortie) SORTIE="$2"; shift 2;;
    --parallele) PAR="$2"; shift 2;;
    --reprise) REPRISE="--reprise"; shift;;
    -h|--help) sed -n '2,12p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0;;
    *) echo "option inconnue : $1" >&2; exit 2;;
  esac
done
[ -n "$MAN" ] && [ -n "$SORTIE" ] || {
  echo "usage : pgx_lot.sh --manifeste liste.tsv --sortie DOSSIER [--parallele N]" >&2; exit 2; }
[ -f "$MAN" ] || { echo "manifeste introuvable : $MAN" >&2; exit 2; }
[[ "$PAR" =~ ^[1-9][0-9]*$ ]] || { echo "parallelisme invalide : $PAR" >&2; exit 2; }
mkdir -p "$SORTIE" || exit 2
exec python3 "$RACINE/bin/lot.py" lancer "$MAN" "$SORTIE" "$PAR" "$REPRISE"
