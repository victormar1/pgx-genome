# -*- coding: utf-8 -*-
"""Nommage des contigs : le module travaille en « chr1 », les entrees non.

Une meme reference GRCh38 se distribue sous deux nommages : « chr1 … chrM »
et « 1 … MT ». Les ressources du module, Cyrius, PyPGx et l'interpreteur
attendent le premier. Plutot que d'exiger de la plateforme une copie renommee
de ses fichiers, le module etablit a la recevabilite, pour l'alignement et pour
le fichier de variants, la table qui relie chaque contig vise au nom qu'il
porte dans le fichier. Les regions sont traduites vers ce nom avant
l'extraction, et ce qui est extrait est rendu au nommage du module : tous les
intermediaires, et donc tout ce qui est valide, restent en « chr1 ».

Un nommage sans prefixe est aussi celui de GRCh37 (b37, hs37d5). Accepter le
nom sans verifier l'assemblage rendrait des genotypes lus aux mauvaises
coordonnees, sans erreur : chaque contig vise doit donc avoir, dans
l'alignement, la longueur qu'il a en GRCh38 (GRCH38, plus bas).

  contigs.py alignement --entete E --requis BED --vises BED… [--fai FAI]
                        --sortie TABLE                 ecrit la table, dit les ecarts
  contigs.py variants   --noms LISTE --entete E --requis BED --vises BED… --sortie TABLE
  contigs.py regions-cyrius --donnees DOSSIER          regions lues par Cyrius
  contigs.py bed    --table TABLE   regions du module  -> noms du fichier
  contigs.py vcf    --table TABLE   VCF du fichier     -> noms du module
  contigs.py entete --table TABLE   en-tete SAM        -> noms du module
  contigs.py noms   --table TABLE   liste de contigs   -> noms du module

Les quatre dernieres commandes lisent l'entree standard. La table porte deux
colonnes, nom dans le fichier puis nom du module ; un contig qui n'y figure pas
passe inchange.
"""
import argparse
import os
import re
import sys

# Longueur des contigs primaires de GRCh38, la meme dans toutes ses
# distributions : avec ou sans prefixe, avec ou sans sequences alternatives.
GRCH38 = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
    "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
    "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
    "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
    "chrM": 16569,
}

# Au plus trois ecarts dans un message de refus : un mauvais assemblage les
# porte tous, et la ligne d'etat doit rester lisible.
ECARTS_MAX = 3


class Ambigu(Exception):
    """Un contig du module designe par plusieurs noms dans le meme fichier."""


def variantes(canonique):
    """Les noms sans prefixe d'un contig du module. Le mitochondrial en a deux :
    « MT » (Ensembl, b37) et « M »."""
    if canonique == "chrM":
        return ["MT", "M"]
    if canonique.startswith("chr"):
        return [canonique[3:]]
    return []


def natif(canonique, presents):
    """Le nom que porte le fichier pour ce contig, ou None s'il ne l'a pas.

    Le nom du module l'emporte quand il est present : un fichier deja en
    « chr1 » se lit comme il s'est toujours lu."""
    if canonique in presents:
        return canonique
    trouves = [v for v in variantes(canonique) if v in presents]
    if len(trouves) > 1:
        raise Ambigu("%s designe par plusieurs noms (%s)"
                     % (canonique, ", ".join(trouves)))
    return trouves[0] if trouves else None


def contigs_bed(chemins):
    """Les contigs des regions visees, dans l'ordre de premiere rencontre."""
    vus = []
    for chemin in chemins:
        if not os.path.isfile(chemin):
            continue
        with open(chemin, encoding="utf-8") as fh:
            for l in fh:
                c = l.split("\t")[0].strip()
                if c and not c.startswith("#") and c not in vus:
                    vus.append(c)
    return vus


def lire_entete(chemin):
    """Nom et longueur de chaque contig d'un en-tete SAM."""
    longueurs = {}
    with open(chemin, encoding="utf-8", errors="replace") as fh:
        for l in fh:
            if not l.startswith("@SQ"):
                continue
            sn = ln = ""
            for champ in l.rstrip("\n").split("\t"):
                if champ.startswith("SN:"):
                    sn = champ[3:]
                elif champ.startswith("LN:"):
                    ln = champ[3:]
            if sn:
                longueurs[sn] = ln
    return longueurs


def lire_longueurs(chemin):
    """Contig et longueur, les deux premieres colonnes de l'index d'une
    reference."""
    d = {}
    with open(chemin, encoding="utf-8") as fh:
        for l in fh:
            c = l.rstrip("\n").split("\t")
            if len(c) >= 2 and not l.startswith("#"):
                d[c[0]] = c[1]
    return d


def ecarts_alignement(entete, requis, vises, fai=None):
    """(table, ecarts). La table relie chaque contig vise present a son nom
    dans l'alignement ; les ecarts, vides si l'alignement est recevable, disent
    ce qui le fait refuser.

    Un contig requis absent est un refus. Un contig vise sans etre requis — le
    mitochondrial — peut manquer : ses positions sortiront « profondeur
    inconnue ». Present, il doit avoir la longueur de GRCh38 comme les autres.

    Les autres contigs primaires sont relies eux aussi : Cyrius normalise sur
    trois mille regions reparties sur tous les autosomes, bien au-dela des
    contigs que visent les ressources du module."""
    table, ecarts = {}, []
    for c in list(vises) + [c for c in GRCH38 if c not in vises]:
        try:
            n = natif(c, entete)
        except Ambigu as e:
            ecarts.append(str(e))
            continue
        if n is None:
            if c in requis:
                ecarts.append("%s absent de l alignement" % c)
            continue
        table[c] = n
        mesure, attendu = entete[n], GRCH38.get(c)
        if attendu is not None and str(mesure) != str(attendu):
            ecarts.append("%s mesure %s dans l alignement et %s en GRCh38"
                          % (c, mesure, attendu))
        elif fai is not None and n in fai and str(mesure) != str(fai[n]):
            ecarts.append("%s mesure %s dans l alignement et %s dans la reference"
                          % (c, mesure, fai[n]))
    return table, ecarts


def controler_variants(entete, index, requis, vises):
    """L'index prouve la presence d'enregistrements, l'en-tete donne les longueurs.

    Un index sans statistiques reste utilisable si l'en-tete nomme les
    chromosomes requis. Le mitochondrial n'est pas requis par PharmCAT.
    """
    longueurs = {}
    for ligne in entete:
        if not ligne.startswith("##contig=<"):
            continue
        champs = dict(re.findall(r'(?:<|,)(ID|length)=([^,>]+)', ligne))
        if "ID" in champs:
            longueurs[champs["ID"]] = champs.get("length")
    table, ecarts = table_variants(set(longueurs) | (index or set()), vises)
    for c in vises:
        nom = table.get(c)
        if c in requis and (not nom or (index is not None and nom not in index)):
            ecarts.append("%s absent ou sans enregistrement dans le VCF" % c)
        n = longueurs.get(nom)
        if n is not None and c in GRCH38 and n != str(GRCH38[c]):
            ecarts.append("%s mesure %s dans le VCF et %s en GRCh38" % (c, n, GRCH38[c]))
    return table, ecarts


def table_variants(presents, vises):
    """(table, ecarts) pour le fichier de variants. Un contig vise que le
    fichier ne nomme pas n'entre pas dans la table : aucune ligne n'en sortira,
    et c'est aux etages qui le lisent de dire qu'il n'a pas ete appele."""
    table, ecarts = {}, []
    for c in vises:
        try:
            n = natif(c, presents)
        except Ambigu as e:
            ecarts.append(str(e))
            continue
        if n is not None:
            table[c] = n
    return table, ecarts


def ecrire_table(chemin, table, ordre):
    with open(chemin, "w", encoding="utf-8", newline="\n") as fh:
        for c in ordre:
            if c in table:
                fh.write("%s\t%s\n" % (table[c], c))


def lire_table(chemin):
    """(vers le module, vers le fichier)."""
    vers_module, vers_fichier = {}, {}
    with open(chemin, encoding="utf-8") as fh:
        for l in fh:
            c = l.rstrip("\n").split("\t")
            if len(c) == 2 and c[0] and c[1]:
                vers_module[c[0]] = c[1]
                vers_fichier[c[1]] = c[0]
    return vers_module, vers_fichier


def renomme(table):
    """Vrai si au moins un contig porte dans le fichier un autre nom que celui
    du module."""
    return any(natif_ != canonique for canonique, natif_ in table.items())


def traduire_bed(lignes, vers_fichier):
    for l in lignes:
        c = l.split("\t", 1)
        if c[0] in vers_fichier:
            c[0] = vers_fichier[c[0]]
        yield "\t".join(c)


def traduire_vcf(lignes, vers_module):
    """Rend un VCF au nommage du module : la premiere colonne et les
    declarations de contig de l'en-tete, rien d'autre."""
    for l in lignes:
        if l.startswith("##contig=<"):
            debut = l.find("ID=")
            if debut >= 0:
                fin = debut + 3
                while fin < len(l) and l[fin] not in ",>":
                    fin += 1
                nom = l[debut + 3:fin]
                l = l[:debut + 3] + vers_module.get(nom, nom) + l[fin:]
        elif not l.startswith("#"):
            c = l.split("\t", 1)
            if len(c) == 2 and c[0] in vers_module:
                l = vers_module[c[0]] + "\t" + c[1]
        yield l


def traduire_entete(lignes, vers_module):
    for l in lignes:
        if l.startswith("@SQ"):
            champs = l.rstrip("\n").split("\t")
            for i, champ in enumerate(champs):
                if champ.startswith("SN:") and champ[3:] in vers_module:
                    champs[i] = "SN:" + vers_module[champ[3:]]
            l = "\t".join(champs) + "\n"
        yield l


def traduire_noms(lignes, vers_module):
    for l in lignes:
        nom = l.rstrip("\n")
        yield vers_module.get(nom, nom) + "\n"


# Marge autour des positions que Cyrius interroge une a une : une lecture qui
# chevauche la position la plus externe doit etre dans l'extraction.
MARGE_CYRIUS = 2000


def regions_cyrius(donnees, genome="38"):
    """Les regions de l'alignement que Cyrius lit, au nommage du module.

    Ses regions de comptage — CYP2D6, CYP2D7, l'espaceur et les trois mille
    regions de normalisation — viennent de son fichier de regions. Ses
    positions de variants s'interrogent une a une : elles sont couvertes par
    l'enveloppe de toutes les positions de ses tables, marge comprise."""
    regions = []
    with open(os.path.join(donnees, "CYP2D6_region_%s.bed" % genome),
              encoding="utf-8") as fh:
        for l in fh:
            c = l.split()
            if len(c) >= 3:
                regions.append((c[0], int(c[1]), int(c[2])))
    bornes = {}
    for nom in ("CYP2D6_SNP_%s.txt", "CYP2D6_target_variant_%s.txt",
                "CYP2D6_target_variant_homology_region_%s.txt",
                "CYP2D6_haplotype_%s.txt"):
        with open(os.path.join(donnees, nom % genome), encoding="utf-8") as fh:
            for l in fh:
                c = l.split()
                if len(c) < 4 or l.startswith("#"):
                    continue
                for champ in (c[1], c[3]):
                    if champ.isdigit():
                        lo, hi = bornes.get(c[0], (int(champ), int(champ)))
                        bornes[c[0]] = (min(lo, int(champ)), max(hi, int(champ)))
    for contig, (lo, hi) in sorted(bornes.items()):
        regions.append((contig, max(0, lo - MARGE_CYRIUS), hi + MARGE_CYRIUS))
    return regions


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = p.add_subparsers(dest="commande", required=True)
    al = sp.add_parser("alignement")
    al.add_argument("--entete", required=True)
    al.add_argument("--requis", required=True)
    al.add_argument("--vises", nargs="+", required=True)
    al.add_argument("--fai", default="")
    al.add_argument("--sortie", required=True)
    va = sp.add_parser("variants")
    va.add_argument("--noms", default="")
    va.add_argument("--entete", required=True)
    va.add_argument("--requis", required=True)
    va.add_argument("--vises", nargs="+", required=True)
    va.add_argument("--sortie", required=True)
    cy = sp.add_parser("regions-cyrius")
    cy.add_argument("--donnees", required=True)
    for nom in ("bed", "vcf", "entete", "noms"):
        sp.add_parser(nom).add_argument("--table", required=True)
    a = p.parse_args(argv)

    if a.commande == "alignement":
        entete = lire_entete(a.entete)
        if not entete:
            sys.stdout.write("en-tete illisible")
            return 0
        vises = contigs_bed([a.requis] + a.vises)
        fai = lire_longueurs(a.fai) if a.fai and os.path.isfile(a.fai) else None
        table, ecarts = ecarts_alignement(
            entete, set(contigs_bed([a.requis])), vises, fai)
        ecrire_table(a.sortie, table, vises + [c for c in GRCH38 if c not in vises])
        sys.stdout.write("".join(e + " ; " for e in ecarts[:ECARTS_MAX]))
        return 0
    if a.commande == "variants":
        index = None
        if a.noms:
            with open(a.noms, encoding="utf-8") as fh:
                index = {l.strip() for l in fh if l.strip()}
        vises = contigs_bed(a.vises)
        with open(a.entete, encoding="utf-8") as fh:
            table, ecarts = controler_variants(fh, index, set(contigs_bed([a.requis])), vises)
        ecrire_table(a.sortie, table, vises)
        sys.stdout.write("".join(e + " ; " for e in ecarts[:ECARTS_MAX]))
        return 0
    if a.commande == "regions-cyrius":
        for contig, debut, fin in regions_cyrius(a.donnees):
            sys.stdout.write("%s\t%d\t%d\n" % (contig, debut, fin))
        return 0
    vers_module, vers_fichier = lire_table(a.table)
    traduire = {"bed": lambda f: traduire_bed(f, vers_fichier),
                "vcf": lambda f: traduire_vcf(f, vers_module),
                "entete": lambda f: traduire_entete(f, vers_module),
                "noms": lambda f: traduire_noms(f, vers_module)}[a.commande]
    for l in traduire(sys.stdin):
        sys.stdout.write(l)
    return 0


if __name__ == "__main__":
    sys.exit(main())
