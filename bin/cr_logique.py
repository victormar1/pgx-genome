# -*- coding: utf-8 -*-
"""Logique du compte rendu, sans mise en page.

Ce module ne contient que ce qui decide : quels genes sont rendus, comment un
diplotype se lit en francais, quelles recommandations sont restituees et
laquelle l'emporte quand plusieurs portent sur le meme medicament. La mise en
page reste dans `compte_rendu.py`.

La separation rend cette logique testable : le module de rendu lit ses
arguments et ses ressources a l'import, et aucune de ses fonctions ne peut
etre appelee par un test. C'est ici qu'une recommandation peut disparaitre du
document ; c'est donc ici que portent les tests.
"""
import html
import re

# ------------------------------------------------------------------ libelles
PHENO_FR = {
    "Normal Metabolizer": "métaboliseur normal",
    "Intermediate Metabolizer": "métaboliseur intermédiaire",
    "Poor Metabolizer": "métaboliseur lent",
    "Rapid Metabolizer": "métaboliseur rapide",
    "Ultrarapid Metabolizer": "métaboliseur ultrarapide",
    "Likely Intermediate Metabolizer": "métaboliseur intermédiaire probable",
    "Likely Poor Metabolizer": "métaboliseur lent probable",
    "Normal Function": "fonction normale",
    "Decreased Function": "fonction diminuée",
    "Possible Decreased Function": "fonction possiblement diminuée",
    "Poor Function": "fonction faible",
    "Increased Function": "fonction augmentée",
    "Indeterminate": "non interprétable",
    "No Result": "non appelé", "n/a": "—",
    # MT-RNR1 : l'interpreteur rend un niveau de risque, pas un metabolisme.
    "normal risk of aminoglycoside-induced hearing loss":
        "risque normal de surdité sous aminoside",
    "uncertain risk of aminoglycoside-induced hearing loss":
        "risque incertain de surdité sous aminoside",
    "increased risk of aminoglycoside-induced hearing loss":
        "risque augmenté de surdité sous aminoside",
}
CYP3A5_EXPR = {"Normal Metabolizer": "expresseur",
               "Intermediate Metabolizer": "expresseur",
               "Poor Metabolizer": "non-expresseur"}
FORCE_FR = {"Strong": "forte", "Moderate": "modérée"}
RESTITUES = {"contre-indication": 0, "éviter": 1, "adaptation": 2, "vigilance": 3}
STATINES = {"simvastatin", "atorvastatin", "rosuvastatin", "pravastatin",
            "fluvastatin"}
# Les onze aminosides de la recommandation MT-RNR1 portent la meme consigne :
# les nommer un par un remplirait la page sans rien ajouter.
AMINOSIDES = {"amikacin", "dibekacin", "gentamicin", "kanamycin", "neomycin",
              "netilmicin", "paromomycin", "plazomicin", "ribostamycin",
              "streptomycin", "tobramycin"}
NORMAUX = {"Normal Metabolizer", "Normal Function",
           "normal risk of aminoglycoside-induced hearing loss"}


def e_(t):
    return html.escape(str(t), quote=False)


def norm(t):
    return re.sub(r"\s+", " ", html.unescape(str(t))).strip()


# ------------------------------------------------------------------ perimetre
def couverture(meta, minimum=0):
    """La couverture mediane du perimetre est la condition d emploi du module :
    sous le seuil valide, un allele variant peut etre lu comme reference. La
    valeur affichee est celle sur laquelle l etage de controle a statue, et non
    une seconde copie de la regle de choix."""
    c = meta.get("couverture_mediane_retenue")
    if c is None:
        return ""
    t = "Couverture m\u00e9diane du p\u00e9rim\u00e8tre : %s \u00d7" % c
    if minimum:
        t += " (domaine valid\u00e9 \u00e0 partir de %d \u00d7)" % minimum
    return t + ". "


def perimetre(rapport, meta):
    """Croise ce que le controle qualite a mesure et ce que l'interpreteur a rendu.

      complet  toutes les positions diagnostiques lues -> rendu sans reserve
      partiel  au moins une position non lue           -> rendu avec reserve
      absent   aucune position lue, ou aucun diplotype -> non rendu

    Les genes venus d'un outil dedie (Cyrius, OptiType, typage complementaire)
    ont le perimetre de cet outil : leur appel ne vient pas du fichier de
    variants, et le juger sur les positions de celui-ci le refuserait a tort.
    """
    qc = meta.get("genes", {})
    clinique = set(meta.get("perimetre_clinique") or [])
    hors_interpreteur = list(meta.get("perimetre_clinique_hors_interpreteur") or [])
    rendus, reserves, absents = [], {}, []
    for sym, e in rapport.get("genes", {}).items():
        if clinique and sym not in clinique:
            continue
        dips = e.get("recommendationDiplotypes") or e.get("sourceDiplotypes") or []
        lab = ";".join(sorted({x.get("label", "") for x in dips if x.get("label")}))
        appele = bool(lab) and "Unknown" not in lab
        v = qc.get(sym)
        statut = (v or {}).get("statut")
        if not appele:
            absents.append((sym, "aucun diplotype rendu" if v
                            else "non appelable depuis le fichier de variants"))
        elif e.get("callSource") == "OUTSIDE" or statut == "complet":
            rendus.append(sym)
        elif v is None:
            # Appele depuis le fichier de variants sans que le controle qualite
            # ait mesure ses positions : rien ne dit qu'elles ont ete lues.
            absents.append((sym, "non mesuré par le contrôle qualité"))
        elif statut == "partiel":
            rendus.append(sym)
            # La reserve porte son denominateur : perdre quatre positions sur
            # sept n'est pas perdre trois positions sur quarante-six, et c'est
            # la proportion qui dit si le diplotype est utilisable.
            reserves[sym] = (v.get("positions_perdues"),
                             v.get("positions_attendues"))
        else:
            absents.append((sym, "aucune position lue"))
    for sym in sorted(clinique - set(rapport.get("genes", {}))):
        absents.append((sym, "gène absent des tables de l'interpréteur"
                        if sym in hors_interpreteur
                        else "non rendu par l'interpréteur"))
    return sorted(rendus), sorted(absents), reserves


def interpretables(rapport, meta):
    """Combien de genes du perimetre l'interpreteur sait rendre.

    C'est le denominateur porte en tete du compte rendu. Il se lit dans les
    donnees : ecrit en dur, il s'eloigne du perimetre des qu'un gene y entre,
    et le document annonce un compte faux sans que rien ne le signale. Un gene
    du perimetre que l'interpreteur ne connait pas - POR, qui n'a aucune table
    clinique - ne peut pas etre rendu : le compter ferait lire une perte la ou
    il n'y en a pas.
    """
    clinique = set(meta.get("perimetre_clinique") or [])
    return len(clinique & set(rapport.get("genes") or {}))


# ------------------------------------------------------------- lecture d'un gene
def diplotypes(genes, sym):
    e = genes.get(sym) or {}
    dips = e.get("recommendationDiplotypes") or e.get("sourceDiplotypes") or []
    labs = sorted({x.get("label", "") for x in dips if x.get("label")})
    phen = sorted({p for x in dips for p in (x.get("phenotypes") or [])})
    return labs, phen


def libelle(genes, sym):
    labs, _ = diplotypes(genes, sym)
    out = []
    for lab in labs:
        # ABCG2 : l'interpreteur nomme le rsID par allele, pas le diplotype.
        m = re.findall(r"(rs\d+) (?:reference|variant) \((\w+)\)", lab)
        if m and len(m) == 2:
            lab = "%s %s/%s" % (m[0][0], m[0][1], m[1][1])
        lab = lab.replace("Reference", "référence").replace("Unknown", "non déterminé")
        out.append(lab)
    if len(out) > 1:
        return "ambigu : " + " ou ".join(out)
    return out[0] if out else "—"


def phenotype(genes, sym):
    _, phen = diplotypes(genes, sym)
    if sym.startswith("HLA-"):
        pos = [p.replace(" positive", "") for p in phen if p.endswith("positive")]
        neg = [p.replace(" negative", "") for p in phen if p.endswith("negative")]
        if pos:
            return ", ".join("%s présent" % a for a in pos)
        if neg:
            return ", ".join(neg) + (" absents" if len(neg) > 1 else " absent")
        return "—"
    fr = []
    for p in phen:
        t = PHENO_FR.get(p, p)
        if sym == "CYP3A5" and p in CYP3A5_EXPR:
            t += " (%s)" % CYP3A5_EXPR[p]
        fr.append(t)
    return ", ".join(fr) or "—"


def ambigus(genes, mesures):
    return {s for s in mesures if len(diplotypes(genes, s)[0]) > 1}


def gene_normal(genes, sym):
    """Phenotype normal, ou aucun allele HLA a risque : ce gene ne declenche pas
    la consigne. La cle de l'interpreteur porte parfois un score d'activite,
    d'ou ce jugement sur le phenotype et non sur le nom du diplotype."""
    ph = diplotypes(genes, sym)[1]
    return bool(ph) and all(p in NORMAUX or p.endswith("negative") for p in ph)


# -------------------------------------------------------- recommandations
def recommandations(rep, genes, mesures, les_ambigus, tr, meds):
    """Les consignes restituees, sous forme brute et triable.

    Une consigne n'est retenue que si elle est forte ou moderee, qu'elle porte
    sur un medicament du perimetre, et que tous les genes de sa cle sont rendus
    et non ambigus : un diplotype ambigu ne declenche aucune conduite.
    """
    brutes = []
    # La cle absente signale un rapport d'un autre format : le lire comme
    # « aucune recommandation » rendrait un document rassurant et faux.
    cpic = (rep.get("drugs") or {}).get("CPIC Guideline Annotation")
    if cpic is None:
        raise ValueError("rapport sans annotations CPIC : format inattendu")
    for nom, m in cpic.items():
        if nom not in meds:
            continue
        cites = sorted(m.get("citations") or [], key=lambda c: c.get("year") or 0)
        # PharmCAT ecrit parfois "pmid": null ; une valeur nulle n'est pas une
        # reference, et rendue telle quelle elle afficherait « PMID None ».
        pmid = (cites[-1].get("pmid") or "") if cites else ""
        for gl in m.get("guidelines") or []:
            for a in gl.get("annotations") or []:
                cl = a.get("classification")
                if cl not in FORCE_FR:
                    continue
                cle = [(g, str(v)) for d in (a.get("lookupKey") or [])
                       for g, v in d.items()]
                if not cle or any(g not in mesures or g in les_ambigus
                                  for g, _ in cle):
                    continue
                # le resultat qui declenche la consigne : pas un gene normal,
                # pas un allele absent
                gcle = [g for g, v in cle
                        if not gene_normal(genes, g) and not v.endswith("negative")] \
                    or [g for g, _ in cle]
                src = norm(a.get("drugRecommendation", ""))
                if not src:
                    continue
                t = tr["traductions"].get(src)
                if t:
                    fr, ty, ok = t["fr"], t["type"], True
                else:
                    # Texte inconnu de la ressource : rendu tel quel, jamais tu.
                    # Sans traduction, rien ne dit qu'il s'agit d'une dose
                    # standard, et c'est la seule categorie qui se tait.
                    fr, ty, ok = src, "adaptation", False
                if ty in RESTITUES:
                    brutes.append((RESTITUES[ty], nom, fr, ty,
                                   "CPIC, %s" % FORCE_FR[cl],
                                   tuple(sorted(gcle)), pmid, ok))

    # alleles de classe 1 du RNPGx que l'interpreteur n'evalue pas
    regles = {k: v for k, v in (tr.get("regles_hla_rnpgx") or {}).items()
              if k.startswith("HLA-")}
    for cle, r in regles.items():
        g, allele = cle.split("*", 1)
        if g in mesures and g not in les_ambigus \
           and ("*" + allele) in " ".join(diplotypes(genes, g)[0]):
            for nom in r["medicaments"]:
                brutes.append((RESTITUES[r["type"]], nom, r["fr"], r["type"],
                               r["source"], (g,), "", True))
    return brutes


# ------------------------------------------------------------- en-tete du CR
def identite(fournie, contenu):
    """(patient, date de naissance, mention prototype).

    Un document etabli pour un patient identifie n'est pas un prototype : la
    mention tombe avec le fichier d'identite, sans option a ajouter, qui serait
    une option oubliee. Un fichier qui ne nomme personne est une entree cassee :
    il leverait la mention sur un document attribuable a n'importe qui."""
    if not fournie:
        return "", "", True
    patient = str(contenu.get("patient") or "").strip()
    if not patient:
        raise ValueError("fichier d'identite sans patient")
    return patient, str(contenu.get("naissance") or "").strip(), False


def mention_prototype(prototype):
    """(suffixe de la ligne « Prelevement », mention de pied de page).

    Le module ne sait pas d'ou vient le genome qu'on lui confie. La mention dit
    donc ce qu'il constate, l'absence d'identite, et rien sur l'origine du
    prelevement : « genome public » serait faux des qu'un laboratoire lance
    l'un des siens sans fichier d'identite."""
    if not prototype:
        return "", ""
    return (" — prototype, identité non fournie",
            "<b>PROTOTYPE.</b> Établi sans identité de patient, à des fins de mise au point. "
            "Ce document n'est pas un compte rendu de biologie médicale.")


def contexte(identite, argument):
    """La preindication vient du fichier d'identite, comme le patient ; un
    argument explicite reste possible et l'emporte sur un fichier qui n'en
    porte pas."""
    return (identite or {}).get("contexte", "") or argument or ""


def par_medicament(brutes):
    """Un medicament, la consigne la plus severe. A severite egale, les textes
    distincts s'additionnent plutot que de s'ecraser : deux genes peuvent
    concourir au meme medicament pour des raisons differentes, et n'en garder
    qu'une retirerait une conduite du compte rendu.
    """
    par_med = {}
    for b in sorted(brutes):
        s, nom = b[0], b[1]
        cur = par_med.get(nom)
        if cur is None or s < cur["sev"]:
            par_med[nom] = {"sev": s, "fr": [b[2]], "type": b[3],
                            "source": [b[4]], "genes": set(b[5]),
                            "pmid": {b[6]} - {""}, "ok": b[7]}
        elif s == cur["sev"]:
            if b[2] not in cur["fr"]:
                cur["fr"].append(b[2])
            if b[4] not in cur["source"]:
                cur["source"].append(b[4])
            cur["genes"] |= set(b[5])
            cur["pmid"] |= {b[6]} - {""}
            cur["ok"] &= b[7]
    # Un texte non traduit n'a pas de severite connue : range par defaut, il
    # serait efface par une consigne traduite du meme medicament. Il la rejoint.
    for b in sorted(brutes):
        cur = par_med[b[1]]
        if not b[7] and b[2] not in cur["fr"]:
            cur["fr"].append(b[2])
            cur["genes"] |= set(b[5])
            cur["ok"] = False
    return par_med


def regrouper(par_med, meds):
    """Les lignes du tableau des medicaments, sans mise en page.

    Les statines et les aminosides partagent une ligne quand ils sont plusieurs ;
    seul de sa classe, un medicament garde la sienne, donc son nom. Les autres
    se regroupent quand ils portent la meme consigne, pour les memes genes et
    de la meme source. L'ordre est celui du document : le plus severe d'abord.

    Chaque groupe porte `tete`, le medicament dont la consigne fait foi pour
    la ligne, et `meds`, dans l'ordre ou ils sont cites.
    """
    ordre = lambda n: (par_med[n]["sev"], meds[n])
    cite = lambda n: (n == "fosphenytoin", meds[n])   # phenytoine d'abord
    classes = (("statines", STATINES, ordre), ("aminosides", AMINOSIDES, meds.get))
    groupes, vus = [], set()
    for nom in sorted(par_med, key=ordre):
        if nom in vus:
            continue
        d = par_med[nom]
        for classe, membres, tri in classes:
            grp = sorted((n for n in par_med if n in membres), key=tri)
            if nom in membres and len(grp) > 1:
                groupes.append({
                    "classe": classe, "tete": nom, "meds": grp,
                    "sev": min(par_med[n]["sev"] for n in grp),
                    "genes": set().union(*(par_med[n]["genes"] for n in grp)),
                    "pmid": set().union(*(par_med[n]["pmid"] for n in grp)),
                    "ok": all(par_med[n]["ok"] for n in grp)})
                break
        else:
            # Les classes groupees sont exclues des freres, pas le medicament
            # lui-meme : seul de sa classe, il garde sa ligne et son nom.
            grp = sorted((n for n, x in par_med.items() if n not in vus
                          and (n == nom or (n not in STATINES and n not in AMINOSIDES))
                          and x["fr"] == d["fr"] and x["genes"] == d["genes"]
                          and x["source"] == d["source"]), key=cite)
            groupes.append({
                "classe": None, "tete": nom, "meds": grp, "sev": d["sev"],
                "genes": d["genes"],
                "pmid": set().union(*(par_med[n]["pmid"] for n in grp)),
                "ok": d["ok"]})
        vus |= set(grp)
    return groupes
