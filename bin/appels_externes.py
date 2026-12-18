# -*- coding: utf-8 -*-
"""Etage 5 : met les appels dedies au format attendu par l interpreteur.

CYP2D6, HLA et MT-RNR1 ne sortent pas du fichier de variants tel que
l interpreteur le lit. Les outils dedies rendent chacun leur format ; cet etage
les traduit, et refuse de produire une ligne qu il ne peut pas justifier.

Le plus d un tandem CYP2D6 doit porter des espaces : sans eux l interpreteur
rend un resultat indetermine et ne leve aucune erreur.

MT-RNR1 est haploide : l interpreteur attend un allele seul, pas une paire. Ses
vingt-quatre noms d alleles sont ceux de PyPGx, a l identique.
"""
import argparse, csv, itertools, json, os, re, sys

TABLE_D6 = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "ressources", "haplotypes_cyp2d6.json")


def sans_diplotype(chemin):
    """A quelle etape Cyrius s est arrete, lu dans le detail qu il depose a cote
    de son tableau. Il renonce a quatre endroits, dans cet ordre : la profondeur
    de reference, le nombre de copies, le type de remaniement, puis le nom des
    alleles. Le motif va a la trace, qui suffit alors au diagnostic. Un detail
    absent ou illisible ne dit rien : aucune cause n est supposee."""
    try:
        with open(chemin, encoding="utf-8") as fh:
            appel = next(iter(json.load(fh).values()))
        brut, copies = appel.get("Total_CN_raw"), appel.get("Total_CN")
        if not {"Total_CN_raw", "Total_CN", "Variants_called"} <= set(appel):
            return ""
    except (OSError, ValueError, AttributeError, StopIteration):
        return ""
    if brut is None:
        return "aucune lecture comptee sur les regions de normalisation"
    if copies is None:
        return "nombre de copies non tranche (valeur brute %s, dispersion de la profondeur %s)" % (
            brut, appel.get("Coverage_MAD"))
    groupe = appel.get("CNV_group")
    if appel["Variants_called"] is None:
        return "remaniement non reconnu (%s copies%s)" % (
            copies, ", groupe %s" % groupe if groupe else "")
    return "aucune combinaison d'alleles repertories ne correspond (%s copies, groupe %s)" % (
        copies, groupe)


def haplotypes_connus(chemin=TABLE_D6):
    """Les noms d haplotypes de CYP2D6 que l interpreteur sait lire. Une table
    absente ou vide arrete l etage : sans elle tout partirait tel quel, et le
    defaut qu elle corrige reviendrait sans bruit."""
    with open(chemin, encoding="utf-8") as fh:
        noms = frozenset(json.load(fh)["haplotypes"])
    if not noms:
        raise ValueError("aucun haplotype dans %s" % chemin)
    return noms


def ecriture(hap, connus):
    """(ecriture a transmettre, connue de l interpreteur ?) pour un haplotype.

    L interpreteur cherche le nom entier dans sa table : il ne retire pas un
    sous-allele, n additionne pas les copies, ne les reordonne pas. On essaie
    donc les ecritures du meme haplotype, et on ne retient que celle que la
    table porte. Faute d en trouver une, l haplotype part tel qu il a ete lu :
    le rapprocher d un voisin serait lui preter une fonction."""
    tel_quel = re.sub(r"\s*\+\s*", " + ", hap.strip())
    if tel_quel in connus:
        return tel_quel, True
    copies = {}
    for part in tel_quel.split(" + "):
        m = re.match(r"^(\*\d+)(?:\.\d+)?(?:x(\d+))?$", part)
        if not m:
            return tel_quel, False
        copies[m.group(1)] = copies.get(m.group(1), 0) + int(m.group(2) or 1)
    if len(copies) > 4:
        return tel_quel, False
    # L ecriture exacte d abord : « *41x3 » a sa propre fonction, qu un « x≥3 »
    # n aurait pas. L ecriture ouverte ne sert que lorsqu elle est seule.
    for ouverte in (False, True):
        for ordre in itertools.permutations(sorted(copies)):
            nom = " + ".join(
                a if copies[a] == 1
                else "%sx≥3" % a if ouverte and copies[a] >= 3
                else "%sx%d" % (a, copies[a])
                for a in ordre)
            if nom in connus:
                return nom, True
    return tel_quel, False


def juger(chemin, connus=None):
    """(diplotype a transmettre, motif du refus, note pour la trace)."""
    if not os.path.exists(chemin):
        return None, "fichier absent", ""
    with open(chemin, encoding="utf-8") as fh:
        lignes = list(csv.DictReader(fh, delimiter="\t"))
    if not lignes:
        return None, "fichier vide", ""
    g = (lignes[0].get("Genotype") or "").strip()
    if not g or g == "None":
        motif = sans_diplotype(os.path.splitext(chemin)[0] + ".json")
        return None, "aucun diplotype rendu" + (" : " + motif if motif else ""), ""
    # Une paire, et une seule. Cyrius separe par un point-virgule les lectures
    # entre lesquelles il n a pas tranche ; l interpreteur s arrete sur une
    # telle ligne, et en choisir une serait affirmer ce que l outil n a pas dit.
    if ";" in g or "," in g or g.count("/") > 1:
        return None, "plusieurs diplotypes possibles : " + g, ""
    if "/" not in g:
        return None, "diplotype illisible : " + g, ""
    # Cyrius rend un diplotype meme quand il ne le valide pas, par exemple sur
    # un nombre de copies eleve et mal etabli. Seul celui qu il valide passe.
    filtre = (lignes[0].get("Filter") or "").strip()
    if filtre != "PASS":
        return None, "diplotype %s non valide par le filtre de Cyrius (%s)" % (
            g, filtre or "absent"), ""
    if connus is None:
        connus = haplotypes_connus()
    ecrits = [ecriture(h, connus) for h in g.split("/")]
    transmis = "/".join(e for e, _ in ecrits)
    notes = []
    # Des espaces ajoutes autour du plus ne font pas une autre ecriture.
    if transmis.replace(" ", "") != g.replace(" ", ""):
        notes.append("ecrit %s par Cyrius" % g)
    for e, connu in ecrits:
        if not connu:
            notes.append("haplotype %s sans ecriture connue de l'interpreteur" % e)
    return transmis, None, " ; ".join(notes)


def cyp2d6(chemin, connus=None):
    """(diplotype a transmettre, motif du refus)."""
    return juger(chemin, connus)[:2]


def hla(chemin):
    if not os.path.exists(chemin):
        return {}, "fichier absent"
    with open(chemin, encoding="utf-8") as fh:
        lignes = list(csv.DictReader(fh, delimiter="\t"))
    if not lignes:
        return {}, "fichier vide"
    r = lignes[0]
    quatre = lambda x: (lambda m: "*" + m.group(1) if m else None)(re.search(r"\*(\d+:\d+)", x or ""))
    out, manque = {}, []
    for gene, k1, k2 in (("HLA-A", "A1", "A2"), ("HLA-B", "B1", "B2")):
        a, b = quatre(r.get(k1, "")), quatre(r.get(k2, ""))
        if a and b:
            out[gene] = "%s/%s" % (a, b)
        else:
            manque.append(gene)
    return out, ("alleles illisibles pour " + ", ".join(manque)) if manque else None


def mtrnr1(chemin):
    """L etage de typage complementaire a deja tranche la recevabilite : on ne
    reprend que les lignes qu il a marquees rendues."""
    if not os.path.exists(chemin):
        return None, "fichier absent"
    with open(chemin, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("gene") != "MT-RNR1":
                continue
            if r.get("statut") != "rendu":
                return None, r.get("motif") or "non conclusif"
            a = (r.get("allele_externe") or "").strip()
            return (a, None) if a else (None, "aucun allele")
    return None, "gene absent du typage complementaire"


def dire(texte):
    """En octets : « ≥ » ne passe pas par la sortie d un poste regle sur un jeu
    de caracteres etroit, et l etage planterait sur ces diplotypes."""
    sys.stdout.flush()
    sys.stdout.buffer.write((texte + "\n").encode("utf-8"))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--travail")
    p.add_argument("--sortie")
    p.add_argument("--cyp2d6", help="juge le seul fichier de Cyrius : imprime le diplotype "
                                    "transmissible (code 0) ou le motif de son refus (code 3)")
    a = p.parse_args()
    if a.cyp2d6:
        d6, err, note = juger(a.cyp2d6)
        dire(d6 + " (PASS)" + (", " + note if note else "") if d6 else err)
        # 3 et non 1 : Python sort en 1 sur toute exception, et un plantage
        # ne doit pas se lire comme « l outil n a rien conclu ».
        return 0 if d6 else 3
    if not (a.travail and a.sortie):
        p.error("--travail et --sortie, ou --cyp2d6")

    lignes, notes = [], []
    d6, err, note = juger(os.path.join(a.travail, "cyp2d6.tsv"))
    if d6:
        lignes.append("CYP2D6\t" + d6)
        if note:
            notes.append("CYP2D6 : " + note)
    else:
        notes.append("CYP2D6 : " + err)
    h, err = hla(os.path.join(a.travail, "hla.tsv"))
    for gene in ("HLA-A", "HLA-B"):
        if gene in h:
            lignes.append("%s\t%s" % (gene, h[gene]))
    if err:
        notes.append("HLA : " + err)
    # Le typage complementaire est optionnel : absent, le module se comporte
    # exactement comme avant.
    tsv = os.path.join(a.travail, "pypgx.tsv")
    if os.path.exists(tsv):
        m, err = mtrnr1(tsv)
        if m:
            lignes.append("MT-RNR1\t" + m)
        else:
            notes.append("MT-RNR1 : " + err)

    with open(a.sortie, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("\n".join(lignes) + ("\n" if lignes else ""))
    for n in notes:
        dire("  note : " + n)
    dire("appels externes ecrits : %d" % len(lignes))
    return 0


if __name__ == "__main__":
    sys.exit(main())
