# -*- coding: utf-8 -*-
"""Provenance d une execution : de quoi la rejouer a l identique.

Enregistre les entrees et leur empreinte, la reference, les ressources qui
definissent le perimetre, les versions des outils telles qu ils les declarent
eux-memes, les seuils, et l etat de chaque etage.

`reussite_complete` est faux des qu un etage manque ou echoue. Un dictionnaire
d etages vide donne faux, jamais vrai.
"""
import argparse, datetime, hashlib, json, os, re, subprocess, sys, tempfile

from qc_perimetre import EQUILIBRE_MIN


# Les etages sans lesquels un genome n est pas rendu. Le typage complementaire
# n y figure pas : il est optionnel. Le tableau de bord du lot lit cette liste.
ATTENDUS = ["recevabilite", "filtre", "tranche", "qc", "cyp2d6", "hla",
            "appels", "pharmcat", "rendu"]


def sha256(chemin, limite=None):
    if not chemin or not os.path.exists(chemin):
        return ""
    h = hashlib.sha256()
    lu = 0
    with open(chemin, "rb") as f:
        while True:
            b = f.read(1 << 20)
            if not b:
                break
            h.update(b)
            lu += len(b)
            if limite and lu >= limite:
                return h.hexdigest() + "+partiel:%d" % limite
    return h.hexdigest()


def version_image(image, moteur="docker"):
    """Identifiant immuable de l image, pas seulement son etiquette.

    Sous Docker, l empreinte de depot ou l identifiant local. Sous Apptainer,
    l empreinte d un fichier .sif ; une image de depot n a pas d identifiant
    stable ici, et son etiquette est rendue telle quelle."""
    if moteur != "docker":
        if os.path.isfile(image):
            return "sha256:" + sha256(image)
        return image
    try:
        out = subprocess.run(["docker", "image", "inspect", image, "--format", "{{index .RepoDigests 0}}"],
                             capture_output=True, text=True, timeout=60)
        d = out.stdout.strip()
        if d:
            return d
        out = subprocess.run(["docker", "image", "inspect", image, "--format", "{{.Id}}"],
                             capture_output=True, text=True, timeout=60)
        return out.stdout.strip() or image
    except Exception:
        return image


def version_pypgx(cmd):
    """La commande du typeur complementaire, telle que l etage l a lancee, et la
    version qu elle annonce : celle de son image ou de l installation de l hote."""
    if not cmd:
        return {}
    try:
        out = subprocess.run(cmd.split() + ["--version"], capture_output=True, text=True, timeout=120)
        v = (out.stdout or out.stderr).strip().splitlines()
        return {"commande": cmd, "version": v[-1] if v else ""}
    except Exception:
        return {"commande": cmd, "version": ""}


def version_module(racine):
    """La version du module lui-meme. Le fichier VERSION fait foi : une copie
    deployee n'est pas forcement un depot git. Le commit s'y ajoute quand il
    est disponible, ce qui leve l'ambiguite entre deux etats portant la meme
    version pendant le developpement."""
    d = {"version": "", "commit": ""}
    f = os.path.join(racine, "VERSION")
    if os.path.exists(f):
        with open(f, encoding="utf-8") as fh:
            d["version"] = fh.read().strip()
    d["commit"] = version_git(racine)
    return d


def version_git(chemin):
    if not chemin or not os.path.isdir(chemin):
        return ""
    try:
        out = subprocess.run(["git", "-C", chemin, "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, timeout=30)
        return out.stdout.strip()
    except Exception:
        return ""


def contigs_renommes(sortie):
    """Les contigs que les entrees nomment autrement que le module, tels que la
    recevabilite les a releves : nom dans le fichier, nom du module. Vide pour
    une entree deja en « chr1 », ou si la recevabilite n'a rien etabli."""
    d = {}
    for cle, nom in (("alignement", "contigs_alignement.tsv"),
                     ("variants", "contigs_variants.tsv")):
        paires = {}
        chemin = os.path.join(sortie, "travail", nom)
        if os.path.isfile(chemin):
            with open(chemin, encoding="utf-8") as fh:
                for l in fh:
                    c = l.rstrip("\n").split("\t")
                    if len(c) == 2 and c[0] != c[1]:
                        paires[c[0]] = c[1]
        d[cle] = paires
    return d


def empreinte_entrees(cram, vcf, fasta, cyrius, bundle, *options):
    """Inclure les index et la configuration dans la cle des intermediaires.

    Pour les gros fichiers, taille, dates fines et premier Mio. Cette cle
    rapide n'est pas une somme de controle integrale des donnees.
    """
    valeurs = list(options)
    for fichier in (cram, vcf, fasta):
        valeurs.append(os.path.realpath(fichier) if fichier else "")
        if fichier and os.path.isfile(fichier):
            st = os.stat(fichier)
            valeurs.extend((st.st_size, st.st_mtime_ns, st.st_ctime_ns, sha256(fichier, 1 << 20)))
    for index in (cram + ".crai", cram + ".bai", os.path.splitext(cram)[0] + ".bai",
                  os.path.splitext(cram)[0] + ".crai", cram + ".csi",
                  vcf + ".tbi", vcf + ".csi", fasta + ".fai" if fasta else ""):
        valeurs.append(sha256(index))
    for dossier, nom in ((cyrius, "star_caller.py"), (bundle, "VERSION")):
        valeurs.extend((dossier, version_git(dossier),
                        sha256(os.path.join(dossier, nom)) if dossier else ""))
    return hashlib.sha256(json.dumps(valeurs).encode()).hexdigest()


def ecrire_json(chemin, contenu):
    """Un lecteur ne rencontre jamais une trace en cours d'ecriture."""
    tmp = tempfile.NamedTemporaryFile("w", dir=os.path.dirname(chemin),
                                      delete=False, encoding="utf-8")
    try:
        with tmp:
            json.dump(contenu, tmp, ensure_ascii=False, indent=1)
        os.replace(tmp.name, chemin)
    finally:
        if os.path.exists(tmp.name):
            os.unlink(tmp.name)


def empreintes_livrables(dossier, ech):
    """Les cinq fichiers du rendu, controles avant publication et avant reprise."""
    if not isinstance(ech, str) or not ech or os.path.basename(ech) != ech:
        return {}
    noms = ["CR_%s.pdf" % ech, ech + ".report.json"]
    noms.extend(ech + "." + role + ".tsv" for role in ("genotypes", "annotations", "variants"))
    resultats = {}
    for nom in noms:
        chemin = os.path.join(dossier, nom)
        if os.path.islink(chemin) or not os.path.isfile(chemin) or not os.path.getsize(chemin):
            return {}
        resultats[nom] = sha256(chemin)
    return resultats


def lire_json(chemin):
    try:
        with open(chemin, encoding="utf-8") as fh:
            d = json.load(fh)
        return d if isinstance(d, dict) else {}
    except (OSError, ValueError):
        return {}


def livraison_valide(dossier, ech, livraison):
    if not isinstance(livraison, dict) or not livraison.get("fichiers"):
        return False
    try:
        return livraison["fichiers"] == empreintes_livrables(dossier, ech)
    except OSError:
        return False


def complet(chemin, signature=None):
    """Sans signature, verifie le rendu courant. Avec, autorise ou non son remploi."""
    d = lire_json(chemin)
    if d.get("reussite_complete") is not True:
        return False
    livraison = d.get("livraison")
    if not livraison_valide(os.path.dirname(chemin), d.get("echantillon"), livraison):
        return False
    if signature is None:
        return True
    # Une identite ou un contexte ne sont jamais mis en cache. Aucun nom,
    # date de naissance ou hash d'identite dans la signature du calcul.
    if d.get("signature") != signature or livraison.get("personnalise") is not False:
        return False
    outils = d.get("outils")
    if not isinstance(outils, dict) or not outils:
        return False
    for image, version in outils.items():
        if not version or (version == image and not re.search(r"@sha256:[0-9a-f]{64}$", image)):
            return False
        if version_image(image, d.get("moteur")) != version:
            return False
    return True


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "--complet":
        return 0 if complet(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None) else 1
    if sys.argv[1:2] == ["--empreinte"]:
        print(empreinte_entrees(*sys.argv[2:]))
        return 0
    if sys.argv[1:2] == ["--livrer"]:
        sortie, ech, mode = sys.argv[2:]
        fichiers = empreintes_livrables(os.path.join(sortie, "sortie"), ech)
        if not fichiers:
            return 1
        ecrire_json(os.path.join(sortie, "travail", "livraison.json"),
                    {"fichiers": fichiers, "personnalise": mode != "prototype"})
        return 0
    p = argparse.ArgumentParser()
    p.add_argument("--sortie", required=True)
    p.add_argument("--echantillon", required=True)
    p.add_argument("--cram", required=True)
    p.add_argument("--vcf", required=True)
    p.add_argument("--colonne", default="",
                   help="colonne lue dans un fichier de variants a plusieurs echantillons")
    p.add_argument("--fasta", default="")
    p.add_argument("--ressources", required=True)
    p.add_argument("--gq", type=int, required=True)
    p.add_argument("--profondeur", type=int, required=True)
    p.add_argument("--couverture-min", type=int, default=0, dest="couv_min")
    p.add_argument("--couverture", default="",
                   help="couverture mediane mesuree sur le perimetre")
    p.add_argument("--melange-max", type=float, default=0.0, dest="melange_max")
    p.add_argument("--melange", default="",
                   help="part d'heterozygotes desequilibres mesuree")
    p.add_argument("--images", default="")
    p.add_argument("--moteur", default="docker",
                   help="moteur de conteneurs : commande comment les images sont identifiees")
    p.add_argument("--cyrius", default="")
    p.add_argument("--pypgx", default="")
    p.add_argument("--filtre", default="respecte",
                   help="respecte ou ignore : traitement du filtrage de l appelant")
    p.add_argument("--perimetre-clinique", default="", dest="perimetre_clinique")
    p.add_argument("--signature", default="",
                   help="signature des entrees, des options et de la version")
    a = p.parse_args()

    # Un etage lance seul peut etre relance apres un echec : la table d'etats
    # porte alors plusieurs lignes pour lui. La derniere fait foi, l'ordre reste
    # celui de la premiere execution, et le nombre de tentatives est trace.
    etats, ordre, tentatives = {}, [], {}
    pe = os.path.join(a.sortie, "travail", "etats.tsv")
    if os.path.exists(pe):
        for i, l in enumerate(open(pe, encoding="utf-8")):
            if i == 0:
                continue
            c = l.rstrip("\n").split("\t")
            if len(c) >= 4:
                etats[c[0]] = {"etat": c[1], "secondes": int(c[2] or 0), "detail": c[3]}
                tentatives[c[0]] = tentatives.get(c[0], 0) + 1
                if c[0] not in ordre:
                    ordre.append(c[0])
    for e, n in tentatives.items():
        if n > 1:
            etats[e]["tentatives"] = n

    manquants = [e for e in ATTENDUS if e not in etats]
    # SANS_RESULTAT : l etage a tourne jusqu au bout et n a rien conclu. Un
    # CYP2D6 que l outil ne resout pas n est pas une defaillance du module, et
    # le compte rendu rend alors le gene non analyse.
    # IGNORE : l etage est optionnel et n est pas active sur cette plateforme ;
    # c est le cas du typage complementaire sans PGX_IMG_PYPGX ni PGX_PYPGX.
    echecs = [e for e, v in etats.items()
              if v["etat"] not in ("OK", "SANS_RESULTAT", "IGNORE")]
    sans = [e for e, v in etats.items() if v["etat"] == "SANS_RESULTAT"]
    ignores = [e for e, v in etats.items() if v["etat"] == "IGNORE"]
    livraison = lire_json(os.path.join(a.sortie, "travail", "livraison.json"))
    if etats.get("rendu", {}).get("etat") == "OK" and not livraison_valide(
            os.path.join(a.sortie, "sortie"), a.echantillon, livraison):
        etats["rendu"].update(etat="ECHEC", detail="livraison absente ou alteree")
        echecs.append("rendu")
    reussite = bool(etats) and not manquants and not echecs

    ressources = {}
    for f in sorted(os.listdir(a.ressources)):
        chemin = os.path.join(a.ressources, f)
        if os.path.isfile(chemin):
            ressources[f] = sha256(chemin)[:32]

    d = {
        "echantillon": a.echantillon,
        "tentative": os.environ.get("PGX_TENTATIVE", ""),
        # Ce qui permet de dire, plus tard, que ce resultat est bien celui de
        # ces entrees : pgx_genome.sh --si-incomplet la compare a la sienne.
        "signature": a.signature,
        "livraison": livraison,
        "date": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "entrees": {
            "alignement": os.path.abspath(a.cram),
            "empreinte_alignement": sha256(a.cram, limite=512 << 20),
            "variants": os.path.abspath(a.vcf),
            "empreinte_variants": sha256(a.vcf),
            # Vide quand le fichier ne porte qu'un echantillon : rien n'en a
            # ete extrait. Sinon, l'empreinte ci-dessus est celle du fichier de
            # tous les individus, et seul ce nom dit lequel a ete lu.
            "colonne_variants": a.colonne,
            "reference": os.path.abspath(a.fasta) if a.fasta else "",
            "empreinte_reference": sha256(a.fasta, limite=64 << 20) if a.fasta else "",
            # Le hash du FASTA s'arrete a 64 Mo, communs a deux GRCh38 avec ou sans
            # sequences decoy ; l'index, lui, decrit tous les contigs et leur longueur.
            "empreinte_index_reference": sha256(a.fasta + ".fai")
            if a.fasta and os.path.isfile(a.fasta + ".fai") else "",
            # Ce que le module a du renommer pour lire ces entrees.
            "contigs_renommes": contigs_renommes(a.sortie),
        },
        "module": version_module(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
        "ressources": ressources,
        "outils": {img: version_image(img, a.moteur) for img in a.images.split(",") if img},
        "moteur": a.moteur,
        "cyrius": {"chemin": a.cyrius, "version": version_git(a.cyrius)} if a.cyrius else {},
        "pypgx": version_pypgx(a.pypgx),
        "seuils": {"GQ": a.gq, "profondeur": a.profondeur,
                   "equilibre_allelique_min": EQUILIBRE_MIN, "filtre_appelant": a.filtre,
                   "couverture_mediane_min": a.couv_min,
                   "melange_part_max": a.melange_max},
        "couverture_mediane_perimetre": a.couverture,
        "melange_part": a.melange,
        "perimetre_clinique": a.perimetre_clinique,
        "etages": etats,
        "ordre_des_etages": ordre,
        "etages_manquants": manquants,
        "etages_en_echec": echecs,
        "etages_sans_resultat": sans,
        "etages_ignores": ignores,
        "reussite_complete": reussite,
    }
    os.makedirs(os.path.join(a.sortie, "sortie"), exist_ok=True)
    ecrire_json(os.path.join(a.sortie, "sortie", "provenance.json"), d)
    print("provenance ecrite, reussite complete :", reussite,
          ("| manquants : " + ",".join(manquants)) if manquants else "",
          ("| echecs : " + ",".join(echecs)) if echecs else "")
    return 0


if __name__ == "__main__":
    sys.exit(main())
