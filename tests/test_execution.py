# -*- coding: utf-8 -*-
"""La chaine executee de bout en bout, sur des doublures des outils externes.

Les autres tests du decoupage lisent le texte du script. Ceux-ci l'executent :
un refus qui n'arrete rien, une reprise qui retrouve un fichier tronque ou un
code de retour qui ment ne se voient pas a la lecture. Les doublures sont dans
tests/faux/outils.py ; elles ne calculent rien, et seule l'orchestration se
teste ici.

Linux seulement : le module ne s'execute pas ailleurs.
"""
import gzip
import json
import os
import shutil
import stat
import subprocess
import tempfile
import unittest

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(RACINE, "bin", "pgx_genome.sh")
LOT = os.path.join(RACINE, "bin", "pgx_lot.sh")
DOUBLURES = os.path.join(RACINE, "tests", "faux", "outils.py")
VCF = os.path.join(RACINE, "bench", "qualification", "HG00699.vcf.gz")


def executable():
    if os.name == "nt":
        return "le module ne s'execute que sous Linux"
    for outil in ("bash", "python3"):
        if not shutil.which(outil):
            return outil + " absent"
    r = subprocess.run(["python3", "-c", "import reportlab"], capture_output=True)
    if r.returncode != 0:
        return "reportlab absent de python3"
    return ""


TABLES = ["HG00699.annotations.tsv", "HG00699.genotypes.tsv"]


@unittest.skipIf(executable(), executable())
class Execution(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="pgx_essai_")
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        faux = os.path.join(self.d, "faux")
        os.makedirs(faux)
        for nom in ("samtools", "docker"):
            p = os.path.join(faux, nom)
            with open(p, "w", encoding="utf-8", newline="\n") as fh:
                fh.write('#!/bin/sh\nFAUX_ROLE=%s exec python3 "%s" "$@"\n'
                         % (nom, DOUBLURES))
            os.chmod(p, os.stat(p).st_mode | stat.S_IXUSR)
        self.cyrius = os.path.join(self.d, "cyrius")
        os.makedirs(self.cyrius)
        with open(os.path.join(self.cyrius, "star_caller.py"), "w",
                  encoding="utf-8", newline="\n") as fh:
            fh.write("import os, runpy\nos.environ['FAUX_ROLE'] = 'star_caller.py'\n"
                     "runpy.run_path(%r, run_name='__main__')\n" % DOUBLURES)
        # Les tables ou Cyrius range ses regions et ses positions : le module
        # en tire l'extraction d'un alignement sans prefixe.
        os.makedirs(os.path.join(self.cyrius, "data"))
        for nom, ligne in (
                ("CYP2D6_region_38.bed",
                 "chr22\t42123192\t42132032\tCYP2D6\td67\t0.6\n"
                 "chr20\t1000000\t1002000\tn1\tnorm\t0.5\n"
                 "chr5\t2000000\t2002000\tn2\tnorm\t0.5\n"),
                ("CYP2D6_SNP_38.txt", "chr22\t42123196\tg\t42135348\ta\texon9\n"),
                ("CYP2D6_target_variant_38.txt",
                 "chr22\t42126611\tG\t42140315\tC\tsnp\tg.42126611C>G\n"),
                ("CYP2D6_target_variant_homology_region_38.txt",
                 "chr22\t42126578\tT\t42140282\tC\tsnp\tg.42126578C>T\n"),
                ("CYP2D6_haplotype_38.txt",
                 "chr22\t42126658\tA\t42140362\tG\tg.42126938C>T\n")):
            with open(os.path.join(self.cyrius, "data", nom), "w",
                      encoding="utf-8", newline="\n") as fh:
                fh.write(ligne)
        self.cram = os.path.join(self.d, "HG00699.cram")
        with open(self.cram, "wb") as fh:
            fh.write(b"alignement de substitution")
        self.sortie = os.path.join(self.d, "resultat")
        self.appels = os.path.join(self.d, "appels.jsonl")
        self.env = {k: v for k, v in os.environ.items()
                    if not k.startswith(("PGX_", "FAUX_", "PYPGX"))}
        self.env["PATH"] = faux + os.pathsep + self.env["PATH"]
        self.env["PGX_CYRIUS"] = self.cyrius
        self.env["FAUX_JOURNAL"] = self.appels

    def lancer(self, *options, **reglages):
        cwd = reglages.pop("cwd", None)
        sortie = reglages.pop("sortie", self.sortie)
        cram = reglages.pop("cram", self.cram)
        vcf = reglages.pop("vcf", VCF)
        env = dict(self.env, **reglages)
        return subprocess.run(
            ["bash", SCRIPT, "--cram", cram, "--vcf", vcf, "--sortie", sortie,
             "--echantillon", "HG00699"] + list(options),
            env=env, cwd=cwd, capture_output=True, text=True)

    def trace(self, sortie=None):
        p = os.path.join(sortie or self.sortie, "sortie", "provenance.json")
        with open(p, encoding="utf-8") as fh:
            return json.load(fh)

    def etat(self, etage, sortie=None):
        return self.trace(sortie)["etages"][etage]["etat"]

    def appele(self, mot):
        if not os.path.exists(self.appels):
            return 0
        with open(self.appels, encoding="utf-8") as fh:
            return sum(1 for l in fh if mot in l)

    def livrables(self):
        d = os.path.join(self.sortie, "sortie")
        return sorted(os.listdir(d)) if os.path.isdir(d) else []

    def test_un_prototype_ne_remplace_pas_un_rendu_demande(self):
        self.assertEqual(self.lancer().returncode, 0)
        r = self.lancer("--si-incomplet", "--contexte", "essai")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertNotIn("deja complet", r.stdout)
        self.assertTrue(self.trace()["livraison"]["personnalise"])
        self.assertNotIn("essai", self.trace()["signature"])

    def test_un_nouveau_filtre_oblige_a_recalculer_la_qualite(self):
        self.assertEqual(self.lancer().returncode, 0)
        self.assertEqual(self.lancer("--etage", "filtre").returncode, 0)
        for nom in ("qualifie.vcf.gz", "perimetre.json", "qc_positions.tsv"):
            self.assertFalse(os.path.exists(os.path.join(self.sortie, "travail", nom)), nom)
        r = self.lancer("--etage", "appels,pharmcat")
        self.assertNotEqual(r.returncode, 0)
        self.assertNotIn("HG00699.report.json", self.livrables())

    def test_un_lien_de_sortie_ne_permet_pas_de_purger_un_autre_dossier(self):
        ailleurs = os.path.join(self.d, "ailleurs")
        os.makedirs(ailleurs)
        os.makedirs(self.sortie, exist_ok=True)
        os.symlink(ailleurs, os.path.join(self.sortie, "travail"))
        self.assertEqual(self.lancer().returncode, 2)
        self.assertTrue(os.path.islink(os.path.join(self.sortie, "travail")))

    def test_un_dossier_parent_ne_peut_pas_servir_d_identifiant(self):
        r = self.lancer("--echantillon", "..")
        self.assertEqual(r.returncode, 2)
        self.assertIn("identifiant inutilisable", r.stderr)

    def test_les_entrees_sont_verifiees_avant_de_purger_le_dossier(self):
        for opts in (dict(cram=self.d), dict(vcf=self.d)):
            r = self.lancer(**opts)
            self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
            self.assertIn("introuvable", r.stderr)
        r = self.lancer("--echantillon", "lot.log")
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        self.assertIn("identifiant inutilisable", r.stderr)
        self.assertFalse(os.path.exists(self.sortie))

    def test_la_reprise_ne_conserve_pas_une_autre_identite(self):
        ident = os.path.join(self.d, "identite.json")
        with open(ident, "w", encoding="utf-8") as fh:
            json.dump({"patient": "FICTIF A"}, fh)
        self.assertEqual(self.lancer("--identite", ident).returncode, 0)
        # Le meme chemin designe desormais une identite invalide.
        with open(ident, "w", encoding="utf-8") as fh:
            fh.write("{}")
        r = self.lancer("--si-incomplet", "--identite", ident)
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertNotIn("CR_HG00699.pdf", self.livrables())
        self.assertNotIn("FICTIF", json.dumps(self.trace()))

    def test_un_rendu_personnalise_ne_devient_pas_un_prototype_en_cache(self):
        self.assertEqual(self.lancer("--contexte", "essai").returncode, 0)
        r = self.lancer("--si-incomplet")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertNotIn("deja complet", r.stdout)
        self.assertNotIn("essai", self.trace()["signature"])

    def test_une_sortie_absente_ou_alteree_est_refaite(self):
        self.assertEqual(self.lancer().returncode, 0)
        d = os.path.join(self.sortie, "sortie")
        os.remove(os.path.join(d, "CR_HG00699.pdf"))
        r = self.lancer("--si-incomplet")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("CR_HG00699.pdf", self.livrables())
        with open(os.path.join(d, "HG00699.variants.tsv"), "a") as fh:
            fh.write("invalide\n")
        r = self.lancer("--si-incomplet")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertNotIn("deja complet", r.stdout)

    def test_la_reprise_verifie_la_configuration(self):
        self.assertEqual(self.lancer().returncode, 0)
        r = self.lancer("--si-incomplet", PGX_IMG_PHARMCAT="autre")
        self.assertNotIn("deja complet", r.stdout)
        r = self.lancer("--si-incomplet", PGX_IMG_PHARMCAT="autre", PGX_PYPGX="doublure")
        self.assertNotIn("deja complet", r.stdout)
        self.assertNotEqual(self.etat("pypgx"), "IGNORE")

    def test_la_reprise_ne_transmet_pas_un_ancien_cyp2d6(self):
        self.assertEqual(self.lancer().returncode, 0)
        r = self.lancer("--reprise", PGX_CYRIUS="")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        with open(os.path.join(self.sortie, "travail", "appels_externes.tsv")) as fh:
            self.assertNotIn("CYP2D6", fh.read())

    def test_une_relance_isolee_invalide_les_sorties_en_aval(self):
        self.assertEqual(self.lancer().returncode, 0)
        r = self.lancer("--etage", "cyp2d6", FAUX_D6="*1/*1")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertNotIn("CR_HG00699.pdf", self.livrables())
        self.assertNotIn("HG00699.report.json", self.livrables())
        self.assertNotEqual(self.lancer("--etage", "provenance").returncode, 0)
        self.assertFalse(self.trace()["reussite_complete"])

    def test_une_longueur_vcf_incompatible_est_refusee(self):
        vcf = os.path.join(self.d, "autre.vcf.gz")
        with gzip.open(VCF, "rt") as src, gzip.open(vcf, "wt") as dst:
            dst.write(src.read().replace("chr1,length=248956422", "chr1,length=249250621"))
        self.refus_a_l_entree("249250621", vcf=vcf)

    def test_un_chromosome_absent_du_vcf_est_refuse(self):
        vcf = os.path.join(self.d, "absent.vcf.gz")
        for retirer_entete in (True, False):
            with gzip.open(VCF, "rt") as src, gzip.open(vcf, "wt") as dst:
                for l in src:
                    if l.startswith("chr7\t") or (retirer_entete and l.startswith("##contig=<ID=chr7,")):
                        continue
                    dst.write(l)
            self.refus_a_l_entree("chr7", vcf=vcf)

    def test_le_lot_ne_reprend_pas_la_trace_d_un_lancement_refuse(self):
        self.assertEqual(self.lot(self.cram).returncode, 0)
        with open(self.cram, "wb"):
            pass
        r = self.lot(self.cram)
        self.assertNotEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("reussite complete : 0", r.stdout)
        with open(os.path.join(self.d, "lot", "tableau_de_bord.tsv")) as fh:
            lignes = fh.read().splitlines()
        self.assertEqual(len(lignes), 2)
        self.assertIn("HG00699\tFalse", lignes[1])

    def test_une_panne_ne_reprend_pas_le_succes_du_lot_precedent(self):
        self.assertEqual(self.lot(self.cram).returncode, 0)
        self.env["PGX_MOTEUR"] = "inconnu"
        r = self.lot(self.cram)
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        d = os.path.join(self.d, "lot")
        with open(os.path.join(d, "tableau_de_bord.tsv")) as fh:
            avant = fh.read()
        self.assertIn("HG00699\tFalse", avant)
        self.assertIn("trace absente ou etrangere", avant)
        r = subprocess.run(["python3", os.path.join(RACINE, "bin", "lot.py"), "tableau", d],
                           env=self.env, capture_output=True, text=True)
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        with open(os.path.join(d, "tableau_de_bord.tsv")) as fh:
            self.assertEqual(fh.read(), avant)

    def test_un_lot_en_echec_remonte_le_code_et_tous_les_refus(self):
        man = os.path.join(self.d, "m.tsv")
        with open(man, "w") as fh:
            fh.write("HG00699\t%s\t%s\n" % (self.cram, VCF))
            fh.write("INVALIDE\tabsent\t%s\n" % VCF)
            fh.write("HG00699\t%s\t%s\n" % (self.cram, VCF))
        r = subprocess.run(["bash", LOT, "--manifeste", man, "--sortie", self.sortie],
                           env=dict(self.env, FAUX_PANNE="quickcheck"), capture_output=True, text=True)
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        with open(os.path.join(self.sortie, "tableau_de_bord.tsv")) as fh:
            lignes = fh.read().splitlines()
        self.assertEqual(len(lignes), 4)
        self.assertEqual([l.split("\t")[0] for l in lignes[1:]], ["HG00699", "INVALIDE", "HG00699"])
        self.assertIn("alignement introuvable", lignes[2])
        self.assertIn("en double", lignes[3])

    # ------------------------------------------------------------ chaine entiere
    def test_une_execution_complete_rend_ses_livrables(self):
        r = self.lancer()
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        t = self.trace()
        self.assertTrue(t["reussite_complete"])
        self.assertEqual(t["etages_en_echec"], [])
        self.assertEqual(self.livrables(), ["CR_HG00699.pdf"] + TABLES + [
            "HG00699.report.json", "HG00699.variants.tsv", "provenance.json"])
        with open(os.path.join(self.sortie, "travail", "appels_externes.tsv"),
                  encoding="utf-8") as fh:
            genes = [l.split("\t")[0] for l in fh if l.strip()]
        self.assertEqual(genes, ["CYP2D6", "HLA-A", "HLA-B"])

    def test_l_en_tete_de_l_alignement_n_est_lu_qu_une_fois(self):
        # Sur un alignement distant, chaque lecture d'en-tete est un aller-retour.
        self.assertEqual(self.lancer().returncode, 0)
        with open(self.appels, encoding="utf-8") as fh:
            lectures = [l for l in fh if '"-H"' in l and "HG00699.cram" in l]
        self.assertEqual(len(lectures), 1, lectures)

    def test_un_dossier_de_sortie_relatif_est_accepte(self):
        # Les conteneurs s'executent dans leur propre dossier de travail : un
        # chemin relatif au dossier d'appel n'y designe plus rien.
        r = self.lancer(sortie="resultat", cram="HG00699.cram", cwd=self.d)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertTrue(self.trace()["reussite_complete"])

    # ------------------------------------------------------------------- refus
    def test_une_couverture_hors_domaine_ne_rend_aucun_resultat(self):
        r = self.lancer(FAUX_PROFONDEUR="12")
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        self.assertEqual(self.livrables(), ["provenance.json"])
        t = self.trace()
        self.assertFalse(t["reussite_complete"])
        self.assertEqual(t["etages"]["qc"]["etat"], "OK")
        for e in ("cyp2d6", "hla", "appels", "pharmcat", "rendu"):
            self.assertEqual(t["etages"][e]["etat"], "ECHEC", e)
        self.assertEqual(self.appele("star_caller"), 0)
        self.assertEqual(self.appele("pharmcat.jar"), 0)

    def test_un_etage_lance_apres_un_refus_ne_tourne_pas(self):
        self.lancer(FAUX_PROFONDEUR="12")
        r = self.lancer("--etage", "pharmcat", FAUX_PROFONDEUR="12")
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        self.assertEqual(self.appele("pharmcat.jar"), 0)

    def test_des_identites_divergentes_refusent_le_genome(self):
        r = self.lancer("--echantillon", "AUTRE", FAUX_SM="INCONNU")
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        t = self.trace()
        self.assertEqual(t["etages"]["recevabilite"]["etat"], "ECHEC")
        self.assertEqual(self.livrables(), ["provenance.json"])
        self.assertEqual(self.appele('"view", "-b"'), 0)

    def refus_a_l_entree(self, detail, **reglages):
        """Refuse a la recevabilite : le motif est dans l'etat, rien n'est
        produit, et l'alignement n'est pas meme parcouru."""
        r = self.lancer(**reglages)
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        e = self.trace()["etages"]["recevabilite"]
        self.assertEqual(e["etat"], "ECHEC")
        self.assertIn(detail, e["detail"])
        self.assertEqual(self.livrables(), ["provenance.json"])
        self.assertEqual(self.appele('"view", "-b"'), 0)

    def test_un_vcf_illisible_n_est_pas_un_vcf_vide(self):
        # bcftools n'a rien lu : dire « zero echantillon » enverrait chercher
        # la faute dans les donnees du patient.
        self.refus_a_l_entree("lecture du VCF impossible", FAUX_PANNE="vcf_illisible")

    # --------------------------------------------------- nommage des contigs
    def sans_prefixe(self, source=VCF, declarations=True, en_trop=""):
        """Le meme fichier de variants, contigs nommes « 1 … MT ». Sans
        declarations : l'en-tete ne nomme aucun contig, comme celui de certains
        appelants. En trop : un contig declare en plus."""
        def nu(contig):
            return "MT" if contig == "chrM" else contig[3:]
        chemin = os.path.join(self.d, "sans_prefixe.vcf.gz")
        with gzip.open(source, "rt", encoding="utf-8") as src, \
                gzip.open(chemin, "wt", encoding="utf-8", newline="\n") as dst:
            for l in src:
                if l.startswith("##contig=") and not declarations:
                    continue
                if l.startswith("#CHROM") and en_trop:
                    dst.write("##contig=<ID=%s>\n" % en_trop)
                if l.startswith("##contig=<ID=chr"):
                    nom = l[len("##contig=<ID="):].split(",")[0].split(">")[0]
                    if "_" not in nom:
                        l = l.replace("ID=" + nom, "ID=" + nu(nom), 1)
                elif not l.startswith("#"):
                    c = l.split("\t", 1)
                    l = nu(c[0]) + "\t" + c[1]
                dst.write(l)
        return chemin

    def contigs_de(self, chemin):
        with gzip.open(chemin, "rt", encoding="utf-8") as fh:
            return {l.split("\t", 1)[0] for l in fh if not l.startswith("#")}

    def lire(self, *chemin):
        with open(os.path.join(*chemin), "rb") as fh:
            return fh.read()

    def manifestes(self):
        with open(self.appels, encoding="utf-8") as fh:
            return [json.loads(l)[1] for l in fh if '"manifeste_cyrius"' in l]

    def appel_cyrius(self):
        with open(self.appels, encoding="utf-8") as fh:
            return [json.loads(l) for l in fh if '"star_caller.py"' in l][-1]

    def reference(self):
        chemin = os.path.join(self.d, "reference.fa")
        with open(chemin, "w", encoding="ascii") as fh:
            fh.write(">reference de substitution\n")
        return chemin

    def test_des_entrees_sans_prefixe_rendent_les_memes_resultats(self):
        # Le meme genome sous les deux nommages : tout ce qui est rendu doit
        # etre identique, puisque seuls les noms des contigs different.
        temoin = os.path.join(self.d, "temoin")
        self.assertEqual(self.lancer(sortie=temoin).returncode, 0)
        r = self.lancer(vcf=self.sans_prefixe(), FAUX_CONTIGS="sans_prefixe")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertTrue(self.trace()["reussite_complete"])
        for nom in TABLES + ["HG00699.variants.tsv", "HG00699.report.json"]:
            self.assertEqual(self.lire(self.sortie, "sortie", nom),
                             self.lire(temoin, "sortie", nom), nom)
        for nom in ("qc_positions.tsv", "perimetre.json", "profondeur.txt"):
            self.assertEqual(self.lire(self.sortie, "travail", nom),
                             self.lire(temoin, "travail", nom), nom)

    def test_les_intermediaires_restent_au_nommage_du_module(self):
        vcf = self.sans_prefixe()
        self.assertNotIn("chr1", self.contigs_de(vcf))
        r = self.lancer(vcf=vcf, FAUX_CONTIGS="sans_prefixe")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        t = os.path.join(self.sortie, "travail")
        self.assertEqual(self.contigs_de(os.path.join(t, "filtre.vcf.gz")),
                         self.contigs_de(VCF))
        # Le fichier, lui, est interroge sous ses propres noms.
        with open(os.path.join(t, "filtre.vcf.gz.regions.bed"), encoding="utf-8") as fh:
            regions = {l.split("\t")[0] for l in fh}
        self.assertIn("1", regions)
        self.assertEqual({c for c in regions if c.startswith("chr")}, set())
        with open(os.path.join(t, "tranche.bed"), encoding="utf-8") as fh:
            tranche = {l.split("\t")[0] for l in fh}
        self.assertIn("6", tranche)
        self.assertIn("HLA-A*01:01:01:01", tranche)
        self.assertEqual({c for c in tranche if c.startswith("chr")}, set())
        with open(self.appels, encoding="utf-8") as fh:
            appels = [json.loads(l) for l in fh]
        filtres = [a for a in appels if "-R" in a and "filtre.vcf.gz" in " ".join(a)]
        self.assertEqual([os.path.basename(a[a.index("-R") + 1]) for a in filtres],
                         ["filtre.vcf.gz.regions.bed"])
        # L'acces aleatoire de la recevabilite s'eprouve lui aussi sous ce nom.
        comptes = [a for a in appels if a[:3] == ["samtools", "view", "-c"]]
        self.assertTrue(comptes[0][-1].startswith("1:"), comptes[0])

    def test_un_fichier_de_variants_sans_declaration_de_contig_est_relie_par_son_index(self):
        vcf = self.sans_prefixe(declarations=False)
        r = self.lancer(vcf=vcf, FAUX_CONTIGS="sans_prefixe")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.contigs_de(os.path.join(self.sortie, "travail", "filtre.vcf.gz")),
                         self.contigs_de(VCF))

    def test_un_fichier_de_variants_sans_index_lisible_est_relie_par_son_en_tete(self):
        r = self.lancer(vcf=self.sans_prefixe(), FAUX_CONTIGS="sans_prefixe",
                        FAUX_PANNE="index_s")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.trace()["entrees"]["contigs_renommes"]["variants"]["1"], "chr1")

    def test_un_contig_nomme_de_deux_facons_dans_le_fichier_de_variants_est_refuse(self):
        # « MT » et « M » dans le meme fichier : rien ne dit lequel est lu.
        self.refus_a_l_entree("contigs du VCF : chrM designe par plusieurs noms (MT, M)",
                              vcf=self.sans_prefixe(en_trop="M"),
                              FAUX_CONTIGS="sans_prefixe")

    def test_le_typage_complementaire_recoit_les_contigs_au_nommage_du_module(self):
        # L'etage 4b refuse un gene dont le contig manque au fichier de
        # variants : il doit le chercher sous le nom du module.
        self.lancer(vcf=self.sans_prefixe(), FAUX_CONTIGS="sans_prefixe",
                    PGX_PYPGX="typeur_absent")
        with open(os.path.join(self.sortie, "travail", "contigs_vcf.txt"),
                  encoding="utf-8") as fh:
            contigs = {l.strip() for l in fh if l.strip()}
        self.assertEqual(contigs, self.contigs_de(VCF))

    def test_le_renommage_est_dit_et_trace(self):
        r = self.lancer(vcf=self.sans_prefixe(), FAUX_CONTIGS="sans_prefixe")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("contigs sans prefixe (alignement et variants)", r.stdout)
        t = self.trace()
        self.assertIn("contigs sans prefixe (alignement et variants)",
                      t["etages"]["recevabilite"]["detail"])
        renommes = t["entrees"]["contigs_renommes"]
        self.assertEqual(renommes["alignement"]["1"], "chr1")
        self.assertEqual(renommes["alignement"]["MT"], "chrM")
        self.assertEqual(renommes["variants"]["1"], "chr1")
        self.assertNotIn("HLA-A*01:01:01:01", renommes["alignement"])

    def test_des_entrees_prefixees_se_lisent_comme_avant(self):
        # Aucune traduction, aucun en-tete reecrit, et Cyrius lit l'alignement
        # entier : le chemin valide ne change pas.
        r = self.lancer("--fasta", self.reference())
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.appele('"reheader"'), 0)
        self.assertEqual(self.manifestes(), [self.cram])
        self.assertIn("-r", self.appel_cyrius())
        self.assertNotIn("sans prefixe", r.stdout)
        self.assertEqual(self.trace()["entrees"]["contigs_renommes"],
                         {"alignement": {}, "variants": {}})
        self.assertFalse(os.path.exists(
            os.path.join(self.sortie, "travail", "filtre.vcf.gz.regions.bed")))

    def test_cyrius_recoit_une_extraction_au_nommage_du_module(self):
        # Cyrius nomme ses contigs « chr22 » : sur l'alignement d'origine il ne
        # lirait rien.
        r = self.lancer("--fasta", self.reference(), vcf=self.sans_prefixe(),
                        FAUX_CONTIGS="sans_prefixe")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        m = self.manifestes()
        self.assertEqual(len(m), 1, m)
        self.assertTrue(m[0].endswith("/extrait.bam"), m)
        # L'extraction est un BAM au nommage du module : la reference de
        # l'alignement, nommee autrement, ne lui correspond plus.
        self.assertNotIn("-r", self.appel_cyrius())
        # La tranche et l'extraction de Cyrius : deux en-tetes reecrits.
        self.assertEqual(self.appele('"reheader"'), 2)
        with open(self.appels, encoding="utf-8") as fh:
            vues = [json.loads(l) for l in fh if '"-L"' in l]
        regions = [v[v.index("-L") + 1] for v in vues]
        self.assertEqual([os.path.basename(p) for p in regions],
                         ["tranche.bed", "regions.bed"])
        # Ses regions de normalisation couvrent des contigs que le module ne
        # vise pas : toutes doivent etre demandees sous un nom que l'alignement porte.
        with open(self.appels, encoding="utf-8") as fh:
            inconnus = [json.loads(l)[1:] for l in fh if '"contigs_inconnus"' in l]
        self.assertEqual(inconnus, [[], []])

    def test_un_seul_des_deux_fichiers_peut_etre_sans_prefixe(self):
        r = self.lancer(vcf=self.sans_prefixe())
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("contigs sans prefixe (variants)", r.stdout)
        self.assertEqual(self.appele('"reheader"'), 0)
        r = self.lancer(FAUX_CONTIGS="sans_prefixe")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("contigs sans prefixe (alignement)", r.stdout)
        self.assertEqual(self.trace()["entrees"]["contigs_renommes"]["variants"], {})

    def test_un_autre_assemblage_sans_prefixe_est_refuse(self):
        # GRCh37 se distribue en « 1 … MT » : accepter le nom sans la longueur
        # rendrait des genotypes lus aux mauvaises coordonnees.
        self.refus_a_l_entree("en GRCh38", vcf=self.sans_prefixe(), FAUX_CONTIGS="b37")

    def test_un_autre_assemblage_prefixe_est_refuse_sans_reference(self):
        self.refus_a_l_entree("en GRCh38", FAUX_CONTIGS="grch37")

    def test_un_etage_lance_seul_relit_le_nommage(self):
        vcf = self.sans_prefixe()
        for e in ("recevabilite", "cyp2d6"):
            r = self.lancer("--etage", e, vcf=vcf, FAUX_CONTIGS="sans_prefixe")
            self.assertEqual(r.returncode, 0, e + "\n" + r.stdout + r.stderr)
        self.assertTrue(self.manifestes()[0].endswith("/extrait.bam"))

    def test_un_individu_se_lit_dans_un_fichier_a_plusieurs_sans_prefixe(self):
        r = self.lancer(vcf=self.sans_prefixe(self.a_trois()),
                        FAUX_CONTIGS="sans_prefixe")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        filtre = os.path.join(self.sortie, "travail", "filtre.vcf.gz")
        noms, champs = self.colonnes(filtre)
        _, attendus = self.colonnes(VCF)
        self.assertEqual(noms, ["HG00699"])
        self.assertEqual(champs, attendus)
        self.assertEqual(self.contigs_de(filtre), self.contigs_de(VCF))

    def test_un_en_tete_non_reecrit_ne_laisse_aucune_extraction(self):
        # Une extraction restee aux noms du fichier serait lue comme vide par
        # tout ce qui suit : l'etage echoue, et rien ne la prend pour une tranche.
        r = self.lancer(vcf=self.sans_prefixe(), FAUX_CONTIGS="sans_prefixe",
                        FAUX_PANNE="reheader")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        t = self.trace()
        self.assertEqual(t["etages"]["tranche"]["etat"], "ECHEC")
        self.assertEqual(t["etages"]["cyp2d6"]["etat"], "ECHEC")
        self.assertIn("extraction pour Cyrius", t["etages"]["cyp2d6"]["detail"])
        self.assertEqual(self.manifestes(), [])
        self.assertFalse(os.path.exists(os.path.join(self.sortie, "travail", "tranche.bam")))

    # ------------------------------------------------ plusieurs echantillons
    def a_trois(self, fusionne=False, noms=("PARENT1", "PARENT2")):
        """Le fichier de qualification, entre d'autres individus dont aucun
        genotype n'est le sien : lire une autre colonne se verrait. Fusionne :
        le dernier n'a aucune valeur, comme l'individu d'un fichier fusionne
        aux sites ou seuls les autres varient."""
        chemin = os.path.join(self.d, "famille.vcf.gz")
        with gzip.open(VCF, "rt", encoding="utf-8") as src, \
                gzip.open(chemin, "wt", encoding="utf-8", newline="\n") as dst:
            for l in src:
                if l.startswith("##"):
                    dst.write(l)
                    continue
                c = l.rstrip("\n").split("\t")
                if l.startswith("#CHROM"):
                    autres = list(noms)
                else:
                    reste = c[9].split(":")[1:]
                    autres = [":".join([gt] + reste) for gt in ("0/0", "1/1")][:len(noms)]
                    if fusionne:
                        autres[-1] = ":".join(["./."] + ["."] * len(reste))
                dst.write("\t".join(c[:9] + [autres[0], c[9]] + autres[1:]) + "\n")
        return chemin

    def colonnes(self, chemin):
        """Les noms d'echantillon d'un fichier, et ses champs par ligne."""
        noms, champs = [], []
        with gzip.open(chemin, "rt", encoding="utf-8") as fh:
            for l in fh:
                c = l.rstrip("\n").split("\t")
                if l.startswith("#CHROM"):
                    noms = c[9:]
                elif not l.startswith("#"):
                    champs.append(c[9:])
        return noms, champs

    def test_l_individu_nomme_est_extrait_d_un_fichier_a_plusieurs(self):
        r = self.lancer(vcf=self.a_trois())
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        noms, champs = self.colonnes(os.path.join(self.sortie, "travail", "filtre.vcf.gz"))
        _, attendus = self.colonnes(VCF)
        self.assertEqual(noms, ["HG00699"])
        self.assertEqual(champs, attendus)
        e = self.trace()["etages"]["recevabilite"]
        self.assertEqual(e["etat"], "OK")
        self.assertIn("VCF=HG00699 (1 sur 3)", e["detail"])
        # L'alignement et la colonne portent le meme nom : c'est une
        # concordance, et non une divergence acceptee.
        self.assertNotIn("divergentes", e["detail"])
        self.assertIn("identites concordantes (HG00699 (1 sur 3))", r.stdout)
        self.assertEqual(self.trace()["entrees"]["colonne_variants"], "HG00699")

    def test_une_ligne_sans_mesure_de_l_individu_n_est_pas_un_non_appele(self):
        # Un fichier fusionne : l'individu n'a de ligne que parce qu'un autre
        # varie. Elle est retiree, et la position se juge sur l'alignement.
        r = self.lancer("--echantillon", "PARENT2", vcf=self.a_trois(fusionne=True),
                        FAUX_SM="PARENT2")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        noms, champs = self.colonnes(os.path.join(self.sortie, "travail", "filtre.vcf.gz"))
        self.assertEqual(noms, ["PARENT2"])
        self.assertEqual(champs, [])
        _, attendus = self.colonnes(VCF)
        with open(os.path.join(self.sortie, "journal.txt"), encoding="utf-8") as fh:
            self.assertIn("%d ligne(s) sans valeur pour l'individu" % len(attendus), fh.read())
        with open(os.path.join(self.sortie, "travail", "qc_positions.tsv"),
                  encoding="utf-8") as fh:
            lignes = [l.rstrip("\n").split("\t") for l in fh]
        statut = lignes[0].index("statut")
        self.assertEqual({l[statut] for l in lignes[1:]} & {"non appelee"}, set())
        self.assertIn("reference, lue", {l[statut] for l in lignes[1:]})

    def test_un_fichier_a_un_echantillon_n_est_pas_decoupe(self):
        # Le chemin des fichiers a un seul echantillon ne change pas : aucune
        # extraction, et la trace ne nomme aucune colonne.
        self.assertEqual(self.lancer().returncode, 0)
        with open(self.appels, encoding="utf-8") as fh:
            vues = [json.loads(l) for l in fh if '"bcftools", "view"' in l]
        self.assertTrue(vues)
        self.assertEqual([v for v in vues if "-s" in v], [])
        self.assertEqual(self.trace()["entrees"]["colonne_variants"], "")

    def test_un_individu_absent_du_fichier_est_refuse_et_les_presents_nommes(self):
        r = self.lancer("--echantillon", "AUTRE", vcf=self.a_trois(), FAUX_SM="AUTRE")
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        e = self.trace()["etages"]["recevabilite"]
        self.assertEqual(e["etat"], "ECHEC")
        self.assertIn("AUTRE absent des 3 echantillons du VCF", e["detail"])
        self.assertIn("PARENT1, HG00699, PARENT2", r.stdout)
        self.assertEqual(self.livrables(), ["provenance.json"])
        self.assertEqual(self.appele('"view", "-b"'), 0)

    def test_deux_echantillons_sont_deja_plusieurs(self):
        r = self.lancer(vcf=self.a_trois(noms=("PARENT1",)))
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        noms, _ = self.colonnes(os.path.join(self.sortie, "travail", "filtre.vcf.gz"))
        self.assertEqual(noms, ["HG00699"])
        self.assertIn("VCF=HG00699 (1 sur 2)", self.trace()["etages"]["recevabilite"]["detail"])

    def test_un_nom_partiel_ne_designe_aucune_colonne(self):
        # « HG0069 » n'est pas « HG00699 » : la colonne se nomme en entier.
        r = self.lancer("--echantillon", "HG0069", vcf=self.a_trois(), FAUX_SM="HG0069")
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        self.assertIn("HG0069 absent des 3 echantillons du VCF",
                      self.trace()["etages"]["recevabilite"]["detail"])

    def test_un_nom_que_l_extraction_lirait_de_travers_est_refuse(self):
        # bcftools lit « ^X » comme « tous sauf X », et une virgule comme un
        # separateur : la colonne extraite ne serait pas celle demandee.
        for nom in ("^PARENT1", "PERE,MERE"):
            r = self.lancer("--echantillon", nom, vcf=self.a_trois(noms=(nom, "PARENT2")),
                            FAUX_SM=nom)
            self.assertEqual(r.returncode, 2, nom + "\n" + r.stdout + r.stderr)
            self.assertIn("nom de colonne non extractible",
                          self.trace()["etages"]["recevabilite"]["detail"])
            self.assertEqual(self.appele('"view", "-s"'), 0)

    def test_l_alignement_d_un_autre_individu_du_fichier_est_refuse(self):
        # L'alignement se nomme comme une autre colonne : les deux entrees ne
        # sont pas du meme individu, et rien d'autre ne le dirait.
        r = self.lancer(vcf=self.a_trois(), FAUX_SM="PARENT1")
        self.assertEqual(r.returncode, 2, r.stdout + r.stderr)
        e = self.trace()["etages"]["recevabilite"]
        self.assertEqual(e["etat"], "ECHEC")
        self.assertIn("alignement=PARENT1, autre colonne du VCF", e["detail"])
        self.assertEqual(self.appele('"view", "-b"'), 0)

    def test_un_alignement_au_nom_interne_reste_accepte_et_dit(self):
        r = self.lancer(vcf=self.a_trois(), FAUX_SM="INTERNE")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        e = self.trace()["etages"]["recevabilite"]
        self.assertIn("identites divergentes acceptees", e["detail"])
        self.assertIn("VCF=HG00699 (1 sur 3)", e["detail"])

    def test_un_etage_lance_seul_lit_la_colonne_de_la_recevabilite(self):
        vcf = self.a_trois()
        for e in ("recevabilite", "filtre"):
            r = self.lancer("--etage", e, vcf=vcf)
            self.assertEqual(r.returncode, 0, e + "\n" + r.stdout + r.stderr)
        noms, _ = self.colonnes(os.path.join(self.sortie, "travail", "filtre.vcf.gz"))
        self.assertEqual(noms, ["HG00699"])

    def test_le_typage_complementaire_lit_la_meme_colonne(self):
        # Le typeur recoit sa propre extraction du fichier d'origine : elle
        # doit porter le meme individu que le filtre.
        self.lancer(vcf=self.a_trois(), PGX_PYPGX="typeur_absent")
        with open(self.appels, encoding="utf-8") as fh:
            vues = [json.loads(l) for l in fh if "pypgx_regions.bed" in l]
        self.assertEqual(len(vues), 1, vues)
        self.assertEqual(vues[0][vues[0].index("-s") + 1], "HG00699")

    def test_un_autre_individu_du_meme_fichier_n_est_pas_tenu_pour_deja_fait(self):
        # Memes fichiers, autre colonne : ni resultat complet ni intermediaire
        # du premier ne doivent servir au second.
        vcf = self.a_trois()
        self.assertEqual(self.lancer(vcf=vcf).returncode, 0)
        r = self.lancer("--echantillon", "PARENT1", "--si-incomplet", "--reprise",
                        vcf=vcf, FAUX_SM="PARENT1")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertNotIn("deja complet", r.stdout)
        noms, champs = self.colonnes(os.path.join(self.sortie, "travail", "filtre.vcf.gz"))
        self.assertEqual(noms, ["PARENT1"])
        self.assertTrue(all(c[0].startswith("0/0") for c in champs))

    def test_un_vcf_sans_ad_est_refuse_a_l_entree(self):
        # Sans lectures par allele, ni l'equilibre allelique ni le melange ne
        # se mesurent : le controle qualite les sauterait sans le dire.
        self.refus_a_l_entree("VCF sans AD", FAUX_VCF="sans_ad")

    def test_un_alignement_tronque_est_refuse(self):
        self.refus_a_l_entree("alignement tronque", FAUX_PANNE="quickcheck")

    def test_des_identites_divergentes_acceptees_sont_dites_comme_telles(self):
        # Le champ SM d'un alignement peut etre un identifiant interne : la
        # demande nomme le VCF, la divergence est acceptee, jamais presentee
        # comme une concordance.
        r = self.lancer(FAUX_SM="INTERNE")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        e = self.trace()["etages"]["recevabilite"]
        self.assertEqual(e["etat"], "OK")
        self.assertIn("identites divergentes acceptees", e["detail"])
        self.assertIn("alignement=INTERNE", e["detail"])
        self.assertNotIn("identites concordantes", r.stdout)

    def test_la_trace_d_un_refus_porte_les_seuils_appliques(self):
        # Un genome refuse a l'entree n'a pas ete juge sans seuil : la trace
        # doit dire ceux de l'execution, pas zero.
        self.lancer("--echantillon", "AUTRE", FAUX_SM="INCONNU")
        seuils = self.trace()["seuils"]
        self.assertEqual(seuils["couverture_mediane_min"], 18)
        self.assertEqual(seuils["melange_part_max"], 35.0)

    # ------------------------------------------------------- typages sans appel
    def test_un_cyp2d6_ambigu_n_est_pas_transmis(self):
        r = self.lancer(FAUX_D6="*1/*46;*43/*45")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        t = self.trace()
        self.assertEqual(t["etages"]["cyp2d6"]["etat"], "SANS_RESULTAT")
        self.assertTrue(t["reussite_complete"])
        with open(os.path.join(self.sortie, "travail", "appels_externes.tsv"),
                  encoding="utf-8") as fh:
            self.assertNotIn("CYP2D6", fh.read())

    def test_un_cyp2d6_que_cyrius_n_a_pas_valide_n_est_pas_transmis(self):
        # L'etage et celui des appels externes jugent par la meme fonction : un
        # diplotype marque par l'outil est un etage sans resultat, et non un
        # etage reussi dont la ligne manquerait ensuite.
        for d6, filtre in (("*1/*2x3", "LowQ_high_CN"), ("*1/*2/*3", "PASS"), ("*1", "PASS")):
            r = self.lancer(FAUX_D6=d6, FAUX_D6_FILTRE=filtre)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            t = self.trace()
            self.assertEqual(t["etages"]["cyp2d6"]["etat"], "SANS_RESULTAT", d6)
            self.assertEqual(t["etages"]["appels"]["etat"], "OK", d6)
            self.assertTrue(t["reussite_complete"])
            with open(os.path.join(self.sortie, "travail", "appels_externes.tsv"),
                      encoding="utf-8") as fh:
                self.assertNotIn("CYP2D6", fh.read())
        self.assertIn("LowQ_high_CN", self.trace_de("*1/*2x3", "LowQ_high_CN"))

    def test_la_trace_dit_pourquoi_cyrius_n_a_rendu_aucun_diplotype(self):
        # La trace est le fichier qu'un laboratoire renvoie : elle doit suffire
        # a savoir ou l'outil s'est arrete, sans redemander son detail.
        detail = json.dumps({"x": {"Coverage_MAD": 0.142, "Median_depth": 71.2,
                                   "Total_CN": None, "Total_CN_raw": 3.47,
                                   "Variants_called": None, "CNV_group": None}})
        r = self.lancer(FAUX_D6="None", FAUX_D6_FILTRE="None", FAUX_D6_DETAIL=detail)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        e = self.trace()["etages"]["cyp2d6"]
        self.assertEqual(e["etat"], "SANS_RESULTAT")
        self.assertEqual(e["detail"], "aucun diplotype rendu : nombre de copies non tranche "
                                      "(valeur brute 3.47, dispersion de la profondeur 0.142)")
        # Sans detail, aucune cause n'est avancee.
        self.assertEqual(self.trace_de("None", "None"), "aucun diplotype rendu")

    def trace_de(self, d6, filtre):
        self.lancer(FAUX_D6=d6, FAUX_D6_FILTRE=filtre)
        return self.trace()["etages"]["cyp2d6"]["detail"]

    def test_un_fichier_de_cyrius_illisible_est_un_echec_et_non_une_abstention(self):
        # Le jugement plante sur ce fichier : le prendre pour « l'outil n'a rien
        # conclu » rendrait le gene non analyse, module en reussite complete.
        r = self.lancer(FAUX_PANNE="d6_illisible")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        t = self.trace()
        self.assertEqual(t["etages"]["cyp2d6"]["etat"], "ECHEC")
        self.assertIn("cyp2d6", t["etages_en_echec"])
        self.assertFalse(t["reussite_complete"])

    def test_un_tandem_valide_est_transmis(self):
        r = self.lancer(FAUX_D6="*36+*10/*4")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.etat("cyp2d6"), "OK")
        with open(os.path.join(self.sortie, "travail", "appels_externes.tsv"),
                  encoding="utf-8") as fh:
            self.assertIn("CYP2D6\t*36 + *10/*4\n", fh.read())
        self.assertEqual(self.trace()["etages"]["cyp2d6"]["detail"], "*36 + *10/*4 (PASS)")
        # Le journal dit la meme chose que la trace, et une seule fois.
        with open(os.path.join(self.sortie, "journal.txt"), encoding="utf-8") as fh:
            journal = fh.read()
        self.assertIn(" : *36 + *10/*4 (PASS)\n", journal)
        self.assertNotIn("(PASS) (PASS)", journal)

    def test_un_cyp2d6_part_sous_l_ecriture_de_l_interpreteur(self):
        # Sous l'ecriture de Cyrius, l'interpreteur rendrait le gene indetermine
        # sans rien signaler. La trace garde ce que l'outil avait ecrit.
        for d6, transmis, detail in (
                ("*1/*36+*36+*10", "*1/*36x2 + *10",
                 "*1/*36x2 + *10 (PASS), ecrit *1/*36+*36+*10 par Cyrius"),
                ("*1/*2x3", "*1/*2x≥3", "*1/*2x≥3 (PASS), ecrit *1/*2x3 par Cyrius"),
                ("*10/*36+*36+*83+*10", "*10/*36 + *36 + *83 + *10",
                 "*10/*36 + *36 + *83 + *10 (PASS), haplotype *36 + *36 + *83 + *10 "
                 "sans ecriture connue de l'interpreteur")):
            r = self.lancer(FAUX_D6=d6)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertEqual(self.etat("cyp2d6"), "OK", d6)
            with open(os.path.join(self.sortie, "travail", "appels_externes.tsv"),
                      encoding="utf-8") as fh:
                self.assertIn("CYP2D6\t%s\n" % transmis, fh.read())
            self.assertEqual(self.trace()["etages"]["cyp2d6"]["detail"], detail)
            # L'etage des appels externes le redit au journal, a cote des autres
            # notes : c'est lui qui ecrit la ligne transmise.
            with open(os.path.join(self.sortie, "journal.txt"), encoding="utf-8") as fh:
                self.assertIn("  note : CYP2D6 : " + detail.split(", ", 1)[1], fh.read())

    def test_un_fichier_d_identite_sans_patient_ne_rend_pas_de_compte_rendu(self):
        ident = os.path.join(self.d, "identite.json")
        with open(ident, "w", encoding="utf-8") as fh:
            fh.write("{}")
        r = self.lancer("--identite", ident)
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertEqual(self.trace()["etages_en_echec"], ["rendu"])
        self.assertNotIn("CR_HG00699.pdf", self.livrables())
        with open(ident, "w", encoding="utf-8") as fh:
            json.dump({"patient": "ESSAI Marie", "naissance": "01/02/1960"}, fh)
        r = self.lancer("--identite", ident)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("CR_HG00699.pdf", self.livrables())

    def test_sans_les_tables_le_compte_rendu_ne_sort_pas_seul(self):
        # Le document annonce des resultats « disponibles au format
        # structure » : il ne sort pas sans eux, et ceux d'avant ne restent pas.
        self.assertEqual(self.lancer().returncode, 0)
        os.remove(os.path.join(self.sortie, "travail", "qc_positions.tsv"))
        r = self.lancer("--etage", "rendu")
        self.assertNotEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.livrables(), ["HG00699.report.json"])
        with open(os.path.join(self.sortie, "travail", "etats.tsv"),
                  encoding="utf-8") as fh:
            self.assertIn("rendu	ECHEC", fh.read().split("rendu	OK")[-1])

    def test_un_rendu_qui_echoue_ne_laisse_pas_ceux_d_avant(self):
        self.assertEqual(self.lancer().returncode, 0)
        ident = os.path.join(self.d, "identite.json")
        with open(ident, "w", encoding="utf-8") as fh:
            fh.write("{}")
        r = self.lancer("--etage", "rendu", "--identite", ident)
        self.assertNotEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.livrables(), ["HG00699.report.json"])

    def test_aucun_appel_externe_n_est_pas_un_echec_des_appels(self):
        # Cyrius ne conclut pas et le typage HLA echoue : il n'y a aucune ligne
        # a transmettre, et c'est le typage HLA qui a failli, pas cet etage.
        r = self.lancer(FAUX_D6="*1/*46;*43/*45", FAUX_PAIRES="10")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        t = self.trace()
        self.assertEqual(t["etages"]["hla"]["etat"], "ECHEC")
        self.assertEqual(t["etages"]["appels"]["etat"], "OK")
        self.assertEqual(t["etages_en_echec"], ["hla"])
        self.assertNotIn("integer expression", r.stderr)

    def test_une_extraction_hla_interrompue_n_est_pas_typee(self):
        # Le flux s'arrete en route : les fichiers de lectures existent, assez
        # gros pour passer le seuil, et ne portent qu'une partie du complexe.
        r = self.lancer(FAUX_PANNE="collate")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertEqual(self.etat("hla"), "ECHEC")
        self.assertEqual(self.appele('"OptiTypePipeline.py", "-i"'), 0)

    # ------------------------------------------------------------------ reprise
    def test_la_reprise_ne_type_pas_des_lectures_tronquees(self):
        self.lancer(FAUX_PANNE="collate")
        r = self.lancer("--reprise")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        fq = os.path.join(self.sortie, "travail", "mhc_1.fq")
        with open(fq, encoding="ascii") as fh:
            self.assertEqual(sum(1 for _ in fh) // 4, 500)

    def test_la_reprise_survit_a_un_tri_interrompu(self):
        r = self.lancer(FAUX_PANNE="sort_tue")
        self.assertEqual(r.returncode, 143, r.stdout + r.stderr)
        r = self.lancer("--reprise")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        with open(os.path.join(self.sortie, "travail", "tranche.bam"), "rb") as fh:
            self.assertEqual(fh.read(), b"alignement trie")

    def test_la_reprise_n_emploie_pas_un_index_interrompu(self):
        r = self.lancer(FAUX_PANNE="index_tue")
        self.assertEqual(r.returncode, 143, r.stdout + r.stderr)
        r = self.lancer("--reprise")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        with open(os.path.join(self.sortie, "travail", "tranche.bam.bai"), "rb") as fh:
            self.assertEqual(fh.read(), b"index")

    def test_la_reprise_reutilise_la_tranche_et_le_typage_hla(self):
        self.lancer()
        os.remove(self.appels)
        r = self.lancer("--reprise")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.appele('"view", "-b"'), 0)
        self.assertEqual(self.appele('"OptiTypePipeline.py", "-i"'), 0)
        self.assertIn("repris", self.trace()["etages"]["hla"]["detail"])

    def test_sans_reprise_rien_n_est_reutilise(self):
        self.lancer()
        os.remove(self.appels)
        r = self.lancer()
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.appele('"view", "-b"'), 1)
        self.assertEqual(self.appele('"OptiTypePipeline.py", "-i"'), 1)

    # ------------------------------------------------------------------- etages
    def test_les_etages_lances_un_a_un_rendent_la_meme_trace(self):
        for e in ("recevabilite", "filtre", "tranche", "qc", "cyp2d6", "hla",
                  "pypgx", "appels", "pharmcat", "rendu"):
            r = self.lancer("--etage", e)
            self.assertEqual(r.returncode, 0, e + "\n" + r.stdout + r.stderr)
        r = self.lancer("--etage", "provenance")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        t = self.trace()
        self.assertTrue(t["reussite_complete"])
        self.assertEqual(t["etages"]["pypgx"]["etat"], "IGNORE")
        self.assertEqual(t["seuils"]["couverture_mediane_min"], 18)
        self.assertNotEqual(t["couverture_mediane_perimetre"], "")

    def test_une_trace_perimee_ne_decide_pas_du_code_de_retour(self):
        # La trace ne s'ecrit pas : le code de retour ne doit pas se lire dans
        # celle, complete, de l'execution anterieure.
        self.assertEqual(self.lancer().returncode, 0)
        with open(os.path.join(self.sortie, "travail", "etats.tsv"), "a",
                  encoding="utf-8", newline="\n") as fh:
            fh.write("rendu\tOK\tillisible\tligne abimee\n")
        r = self.lancer("--etage", "provenance")
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertEqual(self.livrables(), ["CR_HG00699.pdf"] + TABLES + [
            "HG00699.report.json", "HG00699.variants.tsv"])

    def test_un_etage_seul_refuse_d_autres_entrees(self):
        self.lancer()
        r = self.lancer("--etage", "pharmcat", "--gq", "30")
        self.assertEqual(r.returncode, 2)
        self.assertIn("recevabilite", r.stderr)

    def test_une_seconde_execution_sur_le_meme_dossier_est_refusee(self):
        os.makedirs(os.path.join(self.sortie, ".verrou"))
        with open(os.path.join(self.sortie, ".verrou", "pid"), "w") as fh:
            fh.write(str(os.getpid()))
        r = self.lancer()
        self.assertEqual(r.returncode, 3, r.stdout + r.stderr)
        self.assertEqual(self.appele("samtools"), 0)

    def test_des_intermediaires_sans_signature_ne_sont_jamais_repris(self):
        # Une tranche dont rien ne dit d'ou elle vient : aucune option ne doit
        # la faire passer pour celle de ces entrees.
        t = os.path.join(self.sortie, "travail")
        os.makedirs(t)
        for nom in ("tranche.bam", "tranche.bam.bai"):
            with open(os.path.join(t, nom), "wb") as fh:
                fh.write(b"origine inconnue")
        for options in ((), ("--reprise",)):
            r = self.lancer(*options)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            with open(os.path.join(t, "tranche.bam"), "rb") as fh:
                self.assertEqual(fh.read(), b"alignement trie", options)
            shutil.rmtree(t)
            os.makedirs(t)
            for nom in ("tranche.bam", "tranche.bam.bai"):
                with open(os.path.join(t, nom), "wb") as fh:
                    fh.write(b"origine inconnue")

    # ---------------------------------------------------------------------- lot
    def lot(self, cram):
        manifeste = os.path.join(self.d, "manifeste.tsv")
        with open(manifeste, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("HG00699\t%s\t%s\n" % (cram, VCF))
        return subprocess.run(
            ["bash", LOT, "--manifeste", manifeste, "--sortie",
             os.path.join(self.d, "lot"), "--parallele", "1"],
            env=self.env, capture_output=True, text=True)

    def test_un_lot_relance_saute_l_echantillon_deja_complet(self):
        r = self.lot(self.cram)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("reussite complete : 1", r.stdout)
        os.remove(self.appels)
        r = self.lot(self.cram)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.appele("samtools"), 0)
        self.assertIn("reussite complete : 1", r.stdout)
        with open(os.path.join(self.d, "lot", "lot.log"), encoding="utf-8") as fh:
            self.assertIn("deja complet", fh.read())

    def test_un_lot_lit_dans_le_meme_fichier_la_colonne_de_chaque_ligne(self):
        vcf = self.a_trois()
        manifeste = os.path.join(self.d, "manifeste.tsv")
        with open(manifeste, "w", encoding="utf-8", newline="\n") as fh:
            for nom in ("HG00699", "PARENT2"):
                cram = os.path.join(self.d, nom + ".cram")
                with open(cram, "wb") as al:
                    al.write(b"alignement de " + nom.encode())
                fh.write("%s\t%s\t%s\n" % (nom, cram, vcf))
        r = subprocess.run(
            ["bash", LOT, "--manifeste", manifeste, "--sortie",
             os.path.join(self.d, "lot"), "--parallele", "2"],
            env=dict(self.env, FAUX_SM="fichier"), capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("reussite complete : 2", r.stdout)
        for nom, gt in (("HG00699", None), ("PARENT2", "1/1")):
            noms, champs = self.colonnes(
                os.path.join(self.d, "lot", nom, "travail", "filtre.vcf.gz"))
            self.assertEqual(noms, [nom])
            if gt:
                self.assertTrue(all(c[0].startswith(gt) for c in champs), nom)

    def test_un_lot_relance_sur_un_autre_alignement_le_retraite(self):
        # Le manifeste est corrige : le meme identifiant designe un autre
        # fichier. Le resultat du premier ne doit pas rester sous ce nom.
        self.lot(self.cram)
        autre = os.path.join(self.d, "corrige.cram")
        with open(autre, "wb") as fh:
            fh.write(b"un autre alignement")
        os.remove(self.appels)
        r = self.lot(autre)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.appele('"view", "-b"'), 1)
        t = self.trace(os.path.join(self.d, "lot", "HG00699"))
        self.assertEqual(t["entrees"]["alignement"], autre)


if __name__ == "__main__":
    unittest.main(verbosity=2)
