# -*- coding: utf-8 -*-
"""Tests de l'etage des appels externes.

C'est l'etage le plus discret et l'un des plus dangereux : une faute d'ecriture
n'y leve aucune erreur, l'interpreteur rend simplement « indetermine » et le
compte rendu perd une recommandation sans que rien ne le signale.
"""
import io
import json
import os
import shutil
import sys
import tempfile
import unittest

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "bin"))

import appels_externes as a  # noqa: E402

ABSENT = os.path.join(tempfile.gettempdir(), "absent_xyz_appels.tsv")


def fichier(contenu):
    f = tempfile.mktemp(suffix=".tsv")
    with io.open(f, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(contenu)
    return f


class Cyp2d6(unittest.TestCase):
    def lis(self, genotype, filtre="PASS", entete="Genotype\tFilter"):
        f = fichier("%s\n%s\t%s\n" % (entete, genotype, filtre))
        try:
            return a.cyp2d6(f)
        finally:
            os.unlink(f)

    def test_un_diplotype_que_cyrius_n_a_pas_valide_n_est_pas_transmis(self):
        # Cyrius rend un diplotype meme quand il le marque : un nombre de copies
        # eleve et mal etabli sortirait en phenotype, sans aucune reserve.
        for filtre in ("LowQ_high_CN", "Not_assigned_to_haplotypes", "", "pass"):
            g, err = self.lis("*1/*2x3", filtre=filtre)
            self.assertIsNone(g, filtre)
            self.assertIn("filtre de Cyrius", err)

    def test_un_fichier_sans_colonne_de_filtre_n_est_pas_un_feu_vert(self):
        g, err = self.lis("*1/*2", filtre="x", entete="Genotype\tAutre")
        self.assertIsNone(g)
        self.assertIn("filtre de Cyrius", err)

    def test_le_jugement_seul_rend_un_code_qui_ne_se_confond_pas_avec_un_plantage(self):
        # Python sort en 1 sur toute exception : le refus doit porter un autre code.
        import subprocess
        script = os.path.join(RACINE, "bin", "appels_externes.py")
        for contenu, code, sortie in (
                (b"Genotype\tFilter\n*1/*4\tPASS\n", 0, "*1/*4"),
                (b"Genotype\tFilter\n*1/*4\tLowQ_high_CN\n", 3, "filtre de Cyrius"),
                (b"Genotype\tFilter\n\xff\xfe\tPASS\n", 1, "")):
            f = tempfile.mktemp(suffix=".tsv")
            with open(f, "wb") as fh:
                fh.write(contenu)
            try:
                r = subprocess.run([sys.executable, "-B", script, "--cyp2d6", f],
                                   capture_output=True, text=True)
            finally:
                os.unlink(f)
            self.assertEqual(r.returncode, code, r.stderr)
            self.assertIn(sortie, r.stdout)

    def test_un_diplotype_sans_barre_est_dit_illisible(self):
        g, err = self.lis("*1")
        self.assertIsNone(g)
        self.assertIn("diplotype illisible", err)

    def test_diplotype_simple(self):
        self.assertEqual(self.lis("*1/*4"), ("*1/*4", None))

    def test_tandem_entoure_d_espaces_autour_du_plus(self):
        # « *36+*10 » fait rendre « indetermine » a l'interpreteur, sans erreur ;
        # « *36 + *10 » est interprete. La faute ne se voit qu'au compte rendu.
        g, err = self.lis("*36+*10/*4")
        self.assertIsNone(err)
        self.assertEqual(g, "*36 + *10/*4")

    def test_espaces_deja_presents_ne_sont_pas_doubles(self):
        self.assertEqual(self.lis("*36 + *10/*4")[0], "*36 + *10/*4")

    def test_refuse_un_diplotype_ambigu(self):
        # Cyrius separe par un point-virgule les lectures entre lesquelles il
        # n'a pas tranche ; en choisir une serait affirmer ce qu'il n'a pas dit,
        # et l'interpreteur s'arrete sur une telle ligne, perdant le genome.
        for brut in ("*1/*2;*1/*41", "*1/*2,*1/*41", "*1/*2/*3"):
            g, err = self.lis(brut)
            self.assertIsNone(g, brut)
            self.assertIn("plusieurs diplotypes", err)

    def test_aucun_diplotype(self):
        for brut in ("", "None"):
            g, err = self.lis(brut)
            self.assertIsNone(g)
            self.assertIn("aucun diplotype", err)

    def sans_diplotype(self, appel):
        """Le motif rendu quand Cyrius ne nomme aucun diplotype, son detail
        etant depose a cote de son tableau."""
        d = tempfile.mkdtemp(prefix="pgx_d6_")
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        with io.open(os.path.join(d, "cyp2d6.tsv"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("Sample\tGenotype\tFilter\nECH\tNone\tNone\n")
        if appel is not None:
            with io.open(os.path.join(d, "cyp2d6.json"), "w", encoding="utf-8") as fh:
                fh.write(appel if isinstance(appel, str) else json.dumps({"ECH": appel}))
        g, err = a.cyp2d6(os.path.join(d, "cyp2d6.tsv"))
        self.assertIsNone(g)
        self.assertIn("aucun diplotype rendu", err)
        return err

    def test_le_motif_dit_a_quelle_etape_cyrius_s_est_arrete(self):
        # Sans lui, la trace dit seulement que le gene manque : il faut aller
        # chercher un second fichier sur le poste qui a lance l'analyse.
        vide = dict.fromkeys(("Total_CN", "Spacer_CN", "Total_CN_raw", "Variants_called",
                              "CNV_group", "Genotype", "Filter", "Call_info"))
        for appel, attendu in (
                (dict(vide, Coverage_MAD=0.0, Median_depth=0.0),
                 "aucune lecture comptee sur les regions de normalisation"),
                (dict(vide, Coverage_MAD=0.142, Median_depth=71.2, Total_CN_raw=3.47),
                 "nombre de copies non tranche (valeur brute 3.47, dispersion de la profondeur 0.142)"),
                (dict(vide, Total_CN=11, Total_CN_raw=11.02, CNV_group=None),
                 "remaniement non reconnu (11 copies)"),
                (dict(vide, Total_CN=5, Total_CN_raw=5.1, CNV_group="star68",
                      Variants_called=["g.42128945C>T"], Call_info="no_match"),
                 "aucune combinaison d'alleles repertories ne correspond (5 copies, groupe star68)")):
            self.assertTrue(self.sans_diplotype(appel).endswith(" : " + attendu),
                            self.sans_diplotype(appel))

    def test_sans_detail_lisible_le_motif_reste_nu(self):
        # Le detail est une aide au diagnostic : absent ou casse, il ne doit ni
        # arreter l'etage ni faire inventer une cause.
        for appel in (None, "{", "[]", "{}", '{"ECH": null}', '{"ECH": {}}'):
            self.assertEqual(self.sans_diplotype(appel), "aucun diplotype rendu", appel)

    def test_fichier_absent_ou_vide(self):
        g, err = a.cyp2d6(ABSENT)
        self.assertIsNone(g)
        self.assertIn("absent", err)
        f = fichier("Genotype\tFilter\n")
        try:
            g, err = a.cyp2d6(f)
        finally:
            os.unlink(f)
        self.assertIsNone(g)
        self.assertIn("vide", err)


class Hla(unittest.TestCase):
    def lis(self, a1, a2, b1, b2):
        f = fichier("A1\tA2\tB1\tB2\n%s\t%s\t%s\t%s\n" % (a1, a2, b1, b2))
        try:
            return a.hla(f)
        finally:
            os.unlink(f)

    def test_deux_genes(self):
        out, err = self.lis("A*31:01", "A*02:01", "B*57:01", "B*07:02")
        self.assertIsNone(err)
        self.assertEqual(out["HLA-A"], "*31:01/*02:01")
        self.assertEqual(out["HLA-B"], "*57:01/*07:02")

    def test_tronque_a_deux_champs(self):
        # L'interpreteur attend deux champs ; un troisieme le ferait echouer,
        # et le troisieme champ n'a aucune consequence de prescription.
        out, err = self.lis("A*31:01:02", "A*02:01:01:01",
                            "B*57:01:01", "B*07:02:01")
        self.assertIsNone(err)
        self.assertEqual(out["HLA-A"], "*31:01/*02:01")
        self.assertEqual(out["HLA-B"], "*57:01/*07:02")

    def test_un_allele_illisible_fait_tomber_son_gene_seul(self):
        # Rendre une ligne a demi remplie vaudrait mieux que rien pour un
        # humain, mais l'interpreteur ne lit pas une paire incomplete.
        out, err = self.lis("A*31:01", "", "B*57:01", "B*07:02")
        self.assertNotIn("HLA-A", out)
        self.assertIn("HLA-B", out)
        self.assertIn("HLA-A", err)

    def test_fichier_absent(self):
        out, err = a.hla(ABSENT)
        self.assertEqual(out, {})
        self.assertIn("absent", err)


class MtRnr1(unittest.TestCase):
    ENTETE = "gene\tclasse_rnpgx\tstatut\tallele_externe\tmotif\n"

    def lis(self, lignes):
        f = fichier(self.ENTETE + lignes)
        try:
            return a.mtrnr1(f)
        finally:
            os.unlink(f)

    def test_allele_rendu(self):
        # Gene haploide : un allele seul, jamais une paire.
        g, err = self.lis("MT-RNR1\t1\trendu\tm.1555A>G\t\n")
        self.assertIsNone(err)
        self.assertEqual(g, "m.1555A>G")
        self.assertNotIn("/", g)

    def test_gene_non_conclusif_n_est_pas_repris(self):
        # Reprendre un gene non conclusif ferait rendre « risque normal de
        # surdite sous aminoside » sur un gene que l'etage a refuse de typer.
        g, err = self.lis("MT-RNR1\t1\tnon conclusif\t\tcontig chrM absent\n")
        self.assertIsNone(g)
        self.assertIn("chrM", err)

    def test_statut_rendu_mais_allele_vide(self):
        g, err = self.lis("MT-RNR1\t1\trendu\t\t\n")
        self.assertIsNone(g)
        self.assertTrue(err)

    def test_gene_absent_du_typage(self):
        g, err = self.lis("BCHE\t1\trendu\t\t\n")
        self.assertIsNone(g)
        self.assertIn("absent", err)

    def test_fichier_absent(self):
        # L'etage 4b est optionnel : son fichier peut legitimement manquer, et
        # l'absence doit etre un motif, pas une exception.
        g, err = a.mtrnr1(ABSENT)
        self.assertIsNone(g)
        self.assertIn("absent", err)


if __name__ == "__main__":
    unittest.main(verbosity=2)
