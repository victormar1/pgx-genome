# -*- coding: utf-8 -*-
"""Recevabilite, execution et bilan communs aux lanceurs de lots."""
import collections
import concurrent.futures
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import uuid

from provenance import ATTENDUS, complet, ecrire_json, lire_json, sha256

RESERVES = {"lot.log", "tableau_de_bord.tsv", "bilan.tsv", "manifeste_verifie.tsv",
            "manifeste_refuse.txt", "tentatives.json"}


# Le typage complementaire est optionnel : il figure au tableau de bord mais ne
# compte pas dans la reussite, et son absence n est pas un manque.
OPTIONNELS = ["pypgx"]


def motif_refus(ech, cram, vcf, sortie=None, unitaire=False):
    """Le meme controle avant toute ecriture, seul, par lot ou sous Nextflow."""
    nom = ech.lower()
    # En commande unitaire, le controle de colonne doit tracer les noms
    # que bcftools lirait comme une exclusion (^) ou une liste (,).
    format_nom = r"[A-Za-z0-9._^,-]{1,64}" if unitaire else r"[A-Za-z0-9._-]{1,64}"
    if (not re.fullmatch(format_nom, ech)
            or nom in RESERVES or nom.endswith((".", ".lancement.log", ".lancement.tmp"))
            or (sortie and (Path(sortie) / ech).is_symlink())):
        return "identifiant inutilisable comme nom de dossier : %r" % ech
    for fichier, role in ((cram, "alignement"), (vcf, "fichier de variants")):
        try:
            if os.path.isfile(fichier) and os.path.getsize(fichier):
                continue
        except OSError:
            pass
        return "%s introuvable : %s" % (role, fichier)
    return ""


def manifeste(chemin, sortie=None):
    """Conserver aussi les refus, dans l'ordre et avec le numero d'origine."""
    vus = set()
    with open(chemin, encoding="utf-8-sig") as fh:
        for i, texte in enumerate(fh, 1):
            if not texte.strip() or texte.lstrip().startswith("#"):
                continue
            c = texte.rstrip("\n").split("\t")
            ech, cram, vcf = (x.strip() for x in (c + ["", ""])[:3])
            nom = ech.lower()
            if len(c) < 3:
                motif = "moins de trois colonnes"
            elif nom in vus:
                motif = "identifiant en double : " + ech
            else:
                motif = motif_refus(ech, cram, vcf, sortie)
                if not motif:
                    vus.add(nom)
            yield dict(ligne=i, echantillon=ech, cram=cram, vcf=vcf, motif=motif)


def trier(entrees):
    ok, refus = [], []
    for t in entrees:
        if t["motif"]:
            refus.append("ligne %d : %s" % (t["ligne"], t["motif"]))
        else:
            ok.append((t["echantillon"], t["cram"], t["vcf"]))
    return ok, refus


def verifier(chemin):
    return trier(manifeste(chemin))


def ligne_bilan(sortie, t):
    """Un refus ne lit jamais le dossier, meme s'il contient un ancien succes."""
    ech = t["echantillon"]
    motif = t.get("motif", "")
    code = t.get("code")
    trace = Path(sortie) / ech / "sortie" / "provenance.json"
    d = {} if motif else lire_json(trace)
    if "tentative" in t and not motif:
        if (d.get("echantillon") != ech or d.get("tentative") != t["tentative"]
                or (t.get("empreinte") and sha256(trace) != t["empreinte"])):
            d = {}
            motif = "trace absente ou etrangere a cette tentative"
        elif code != 0:
            motif = {None: "traitement interrompu", 2: "genome refuse",
                     3: "dossier occupe"}.get(code, "echec du traitement")
        elif not complet(trace):
            motif = "resultat incomplet ou altere"
    ligne = dict(echantillon=ech, reussite_complete=not motif and d.get("reussite_complete") is True,
                 date=d.get("date", ""), ligne=t.get("ligne", ""), code="" if code is None else code,
                 motif=motif, etages_en_echec=",".join(d.get("etages_en_echec") or []))
    for e in ATTENDUS + OPTIONNELS:
        v = d.get("etages", {}).get(e)
        ligne[e] = v["etat"] if v else ("ABSENT" if d else "AUCUNE SORTIE")
        ligne[e + "_s"] = v["secondes"] if v else ""
    return ligne


def tableau(sortie):
    p = Path(sortie) / "tentatives.json"
    if p.exists():
        with p.open(encoding="utf-8") as fh:
            tentatives = json.load(fh)
    else:
        # Lecture des anciens lots, qui ne distinguaient pas les tentatives.
        with (Path(sortie) / "manifeste_verifie.tsv").open(encoding="utf-8") as fh:
            tentatives = [dict(echantillon=l.split("\t")[0]) for l in fh if l.strip()]
    return [ligne_bilan(sortie, t) for t in tentatives]


def ecrire(sortie, lignes):
    cols = (["echantillon", "reussite_complete", "date"]
            + [x for e in ATTENDUS + OPTIONNELS for x in (e, e + "_s")]
            + ["ligne", "code", "motif"])
    p = os.path.join(sortie, "tableau_de_bord.tsv")
    with open(p, "w", newline="\n", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(lignes)
    return p


def resume(lignes):
    """Ce que l exploitant lit en fin de lot : qui a failli, et a quel etage."""
    def cites(noms):
        return "%s%s" % (" ".join(noms[:8]), " …" if len(noms) > 8 else "")

    ok = sum(1 for l in lignes if l["reussite_complete"])
    out = ["echantillons du manifeste : %d, reussite complete : %d" % (len(lignes), ok)]
    for e in ATTENDUS:
        ko = [l["echantillon"] for l in lignes if l.get(e) not in ("OK", "SANS_RESULTAT")]
        sr = [l["echantillon"] for l in lignes if l.get(e) == "SANS_RESULTAT"]
        if ko:
            out.append("  etage %-13s en echec chez %d : %s" % (e, len(ko), cites(ko)))
        if sr:
            # l etage a tourne jusqu au bout sans rien conclure : le gene est
            # rendu non analyse, le module n a pas failli
            out.append("  etage %-13s sans resultat chez %d : %s" % (e, len(sr), cites(sr)))
    for e in OPTIONNELS:
        c = collections.Counter(l.get(e) for l in lignes)
        out.append("  etage %-13s (optionnel) : %s"
                   % (e, ", ".join("%s chez %d" % (k, v) for k, v in sorted(c.items()))))
    return out


def bilan(sortie):
    lignes = tableau(sortie)
    chemin = ecrire(sortie, lignes)
    for l in resume(lignes):
        print(l)
    print("tableau de bord :", chemin)
    return 0 if lignes and all(l["reussite_complete"] for l in lignes) else 1


def traiter(sortie, t, reprise):
    ech = t["echantillon"]
    tmp = sortie / (ech + ".lancement.tmp")
    trace = sortie / ech / "sortie" / "provenance.json"
    cmd = ["bash", Path(__file__).with_name("pgx_genome.sh"), "--cram", t["cram"],
           "--vcf", t["vcf"], "--sortie", sortie / ech, "--echantillon", ech,
           "--si-incomplet"]
    if reprise:
        cmd.append("--reprise")
    try:
        if tmp.is_symlink():
            raise OSError("lien symbolique refuse : %s" % tmp)
        with tmp.open("w+b") as fh:
            rc = subprocess.run(cmd, env=dict(os.environ, PGX_TENTATIVE=t["tentative"]),
                                stdout=fh, stderr=subprocess.STDOUT).returncode
            fh.seek(0)
            saute = rc == 0 and fh.read(12) == b"deja complet"
        t["code"] = rc
        if saute:
            # Le module vient de verifier la signature et les cinq fichiers.
            # Conserver son journal et attacher cette trace precise au bilan.
            t["empreinte"] = sha256(trace)
            t["tentative"] = lire_json(trace).get("tentative", "")
            tmp.unlink()
            return "deja complet, saute"
        tmp.replace(sortie / (ech + ".lancement.log"))
        return "code %d" % rc
    except OSError as exc:
        t["motif"] = "lancement impossible : %s" % exc
        return t["motif"]


def lancer(chemin, sortie, parallele, reprise):
    import fcntl
    if sortie.is_symlink() or any((sortie / nom).is_symlink() for nom in RESERVES):
        print("lien symbolique refuse dans les sorties du lot", file=sys.stderr)
        return 2
    entrees = list(manifeste(chemin, sortie))
    ok, refus = trier(entrees)
    with (sortie / "lot.log").open("a", encoding="utf-8") as journal:
        try:
            fcntl.flock(journal, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print("un lot travaille deja dans ce dossier", file=sys.stderr)
            return 3

        def noter(texte):
            print("[%s] %s" % (time.strftime("%H:%M"), texte), file=journal, flush=True)

        for t in entrees:
            t["tentative"] = uuid.uuid4().hex
        suivi = sortie / "tentatives.json"
        ecrire_json(suivi, entrees)
        ecrire(sortie, tableau(sortie))
        with (sortie / "manifeste_verifie.tsv").open("w", encoding="utf-8") as fh:
            for r in ok:
                print(*r, sep="\t", file=fh)
        with (sortie / "manifeste_refuse.txt").open("w", encoding="utf-8") as fh:
            for r in refus:
                print(r, file=fh)
                noter(r)
                print(r, file=sys.stderr)
        texte = "manifeste : %d recevables, %d refuses, %d en parallele" % (
            len(ok), len(refus), parallele)
        noter(texte)
        print(texte, flush=True)
        with concurrent.futures.ThreadPoolExecutor(parallele) as pool:
            travaux = {pool.submit(traiter, sortie, t, reprise): t
                       for t in entrees if not t["motif"]}
            for travail in concurrent.futures.as_completed(travaux):
                noter("[%s] %s" % (travaux[travail]["echantillon"], travail.result()))
        ecrire_json(suivi, entrees)
        return bilan(sortie)


def bilan_nextflow(sortie, entrees, termines, tentative):
    # Le dernier processus n'est atteint que par les genomes non refuses.
    # Une trace d'une autre execution ne peut donc pas valoir succes.
    termines = set(termines)
    lignes = [ligne_bilan(sortie, dict(t, tentative=tentative,
                                     code=0 if t["echantillon"] in termines else 2))
              for t in entrees]
    sortie.mkdir(exist_ok=True, parents=True)
    with (sortie / "bilan.tsv").open("w", encoding="utf-8", newline="") as fh:
        cols = ["echantillon", "reussite_complete", "etages_en_echec", "ligne", "motif"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(lignes)
    return 0 if lignes and all(l["reussite_complete"] for l in lignes) else 1


def main():
    if len(sys.argv) == 5 and sys.argv[1] == "entree":
        motif = motif_refus(*sys.argv[2:], unitaire=True)
        if motif:
            print(motif, file=sys.stderr)
            return 2
        return 0
    if len(sys.argv) == 4 and sys.argv[1] == "nextflow":
        entrees = list(manifeste(sys.argv[2], sys.argv[3]))
        for t in entrees:
            for cle in ("cram", "vcf"):
                t[cle] = os.path.abspath(t[cle]) if not t["motif"] else ""
        json.dump(entrees, sys.stdout)
        return 0
    if len(sys.argv) == 3 and sys.argv[1] == "bilan-nextflow":
        return bilan_nextflow(Path(sys.argv[2]), *json.load(sys.stdin))
    if len(sys.argv) == 6 and sys.argv[1] == "lancer":
        return lancer(sys.argv[2], Path(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
    if len(sys.argv) == 3 and sys.argv[1] == "tableau":
        return bilan(sys.argv[2])
    if len(sys.argv) == 3 and sys.argv[1] == "manifeste":
        recevables, refus = verifier(sys.argv[2])
        for r in recevables:
            print("\t".join(r))
        for r in refus:
            print(r, file=sys.stderr)
        return 0 if recevables and not refus else 1
    sys.stderr.write("usage : lot.py manifeste FICHIER | lot.py tableau DOSSIER\n")
    return 2


if __name__ == "__main__":
    sys.exit(main())
