# -*- coding: utf-8 -*-
"""Le nommage des contigs : accepter « 1 … MT » sans accepter un autre assemblage.

Deux fautes se paient sans bruit. Un contig mal relie, et les regions du module
interrogent un autre chromosome ou rien du tout. Un nom accepte sans verifier
la longueur, et un alignement GRCh37, qui se nomme lui aussi « 1 … MT », rend
des genotypes lus aux mauvaises coordonnees.
"""
import io
import os
import shutil
import sys
import tempfile
import unittest

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "bin"))

import contigs  # noqa: E402

GRCH38 = contigs.GRCH38
VISES = ["chr1", "chr6", "chr22", "chrX", "chrM"]
REQUIS = {"chr1", "chr6", "chr22", "chrX"}


def entete(noms, ecart=0):
    """Un en-tete d'alignement : nom dans le fichier -> longueur, celle de
    GRCh38 a un ecart pres."""
    return {natif: str(int(GRCH38[canonique]) + ecart) for canonique, natif in noms.items()}


PREFIXE = {c: c for c in VISES}
SANS = {"chr1": "1", "chr6": "6", "chr22": "22", "chrX": "X", "chrM": "MT"}


class Nom(unittest.TestCase):
    def test_le_nom_du_module_l_emporte(self):
        # Un fichier deja en « chr1 » se lit comme avant, meme s'il porte aussi
        # un contig nomme « 1 ».
        self.assertEqual(contigs.natif("chr1", {"chr1", "1"}), "chr1")

    def test_le_nom_sans_prefixe_est_reconnu(self):
        self.assertEqual(contigs.natif("chr22", {"1", "22", "X"}), "22")
        self.assertEqual(contigs.natif("chrX", {"1", "22", "X"}), "X")

    def test_le_mitochondrial_a_deux_noms_sans_prefixe(self):
        self.assertEqual(contigs.natif("chrM", {"1", "MT"}), "MT")
        self.assertEqual(contigs.natif("chrM", {"1", "M"}), "M")

    def test_deux_noms_pour_un_contig_ne_se_departagent_pas(self):
        with self.assertRaises(contigs.Ambigu):
            contigs.natif("chrM", {"MT", "M"})

    def test_un_contig_absent_n_est_relie_a_rien(self):
        self.assertIsNone(contigs.natif("chr6", {"1", "22"}))

    def test_un_nom_voisin_n_est_pas_le_contig(self):
        # « 11 » n'est pas « 1 », « chr1_KI270706v1_random » n'est pas « chr1 ».
        self.assertIsNone(contigs.natif("chr1", {"11", "chr1_KI270706v1_random"}))


class Alignement(unittest.TestCase):
    def juger(self, e, fai=None):
        return contigs.ecarts_alignement(e, REQUIS, VISES, fai)

    def test_un_alignement_prefixe_n_est_pas_renomme(self):
        table, ecarts = self.juger(entete(PREFIXE))
        self.assertEqual(ecarts, [])
        self.assertEqual(table, PREFIXE)
        self.assertFalse(contigs.renomme(table))

    def test_un_alignement_sans_prefixe_est_relie_contig_par_contig(self):
        table, ecarts = self.juger(entete(SANS))
        self.assertEqual(ecarts, [])
        self.assertEqual(table, SANS)
        self.assertTrue(contigs.renomme(table))

    def test_les_contigs_hors_des_ressources_sont_relies_aussi(self):
        # Cyrius normalise sur tous les autosomes : un contig que les
        # ressources du module ne visent pas doit se traduire comme les autres.
        e = entete(SANS)
        e["20"] = str(GRCH38["chr20"])
        table, ecarts = self.juger(e)
        self.assertEqual(ecarts, [])
        self.assertEqual(table["chr20"], "20")

    def test_un_contig_hors_des_ressources_doit_aussi_etre_celui_de_grch38(self):
        e = entete(SANS)
        e["20"] = "63025520"         # le chromosome 20 de GRCh37
        _, ecarts = self.juger(e)
        self.assertEqual(ecarts,
                         ["chr20 mesure 63025520 dans l alignement et 64444167 en GRCh38"])

    def test_un_grch37_sans_prefixe_est_refuse(self):
        # b37 et hs37d5 nomment leurs contigs « 1 … MT » : le nom seul les
        # ferait passer pour un GRCh38 sans prefixe.
        _, ecarts = self.juger(entete(SANS, ecart=1000))
        self.assertEqual(len(ecarts), len(VISES))
        self.assertIn("chr1 mesure 248957422 dans l alignement et 248956422 en GRCh38",
                      ecarts)

    def test_un_grch37_prefixe_est_refuse_meme_sans_reference(self):
        # Un BAM se lit sans reference : rien d'autre que la longueur ne dit
        # son assemblage.
        _, ecarts = self.juger(entete(PREFIXE, ecart=-5), fai=None)
        self.assertTrue(ecarts)
        self.assertIn("en GRCh38", ecarts[0])

    def test_un_contig_requis_absent_est_un_refus(self):
        e = entete(SANS)
        del e["22"]
        _, ecarts = self.juger(e)
        self.assertEqual(ecarts, ["chr22 absent de l alignement"])

    def test_un_mitochondrial_absent_n_est_pas_un_refus(self):
        e = entete(SANS)
        del e["MT"]
        table, ecarts = self.juger(e)
        self.assertEqual(ecarts, [])
        self.assertNotIn("chrM", table)

    def test_un_mitochondrial_present_doit_etre_celui_de_grch38(self):
        e = entete(SANS)
        e["MT"] = "16571"            # le chrM de hg19
        _, ecarts = self.juger(e)
        self.assertEqual(ecarts,
                         ["chrM mesure 16571 dans l alignement et 16569 en GRCh38"])

    def test_la_reference_fournie_doit_s_accorder_a_l_alignement(self):
        # La reference se lit sous le nom que porte l'alignement.
        fai = entete(SANS)
        fai["6"] = "1"
        _, ecarts = self.juger(entete(SANS), fai=fai)
        self.assertEqual(ecarts,
                         ["chr6 mesure 170805979 dans l alignement et 1 dans la reference"])

    def test_deux_noms_pour_le_mitochondrial_sont_un_refus(self):
        e = entete(SANS)
        e["M"] = "16569"
        _, ecarts = self.juger(e)
        self.assertEqual(ecarts, ["chrM designe par plusieurs noms (MT, M)"])


class Variants(unittest.TestCase):
    def test_les_noms_nus_et_les_longueurs_du_vcf_sont_controles(self):
        entete = ["##contig=<ID=1,length=249250621>", "##contig=<ID=22>"]
        table, ecarts = contigs.controler_variants(entete, {"1", "22"}, {"chr1"}, VISES)
        self.assertEqual(table["chr1"], "1")
        self.assertEqual(len(ecarts), 1)
        self.assertIn("249250621", ecarts[0])

    def test_un_chromosome_declare_sans_enregistrement_est_signale(self):
        h = ["##contig=<ID=1,length=248956422>"]
        self.assertTrue(contigs.controler_variants(h, set(), {"chr1"}, VISES)[1])
        self.assertFalse(contigs.controler_variants(h, None, {"chr1"}, VISES)[1])

    def test_un_contig_sans_variant_ni_declaration_reste_hors_table(self):
        table, ecarts = contigs.table_variants({"1", "22"}, VISES)
        self.assertEqual(ecarts, [])
        self.assertEqual(table, {"chr1": "1", "chr22": "22"})

    def test_un_fichier_peut_meler_les_deux_nommages(self):
        table, _ = contigs.table_variants({"chr1", "22", "MT"}, VISES)
        self.assertEqual(table, {"chr1": "chr1", "chr22": "22", "chrM": "MT"})

    def test_deux_noms_pour_un_contig_sont_un_ecart(self):
        _, ecarts = contigs.table_variants({"1", "MT", "M"}, VISES)
        self.assertEqual(ecarts, ["chrM designe par plusieurs noms (MT, M)"])


class Traduction(unittest.TestCase):
    VERS_MODULE = {"1": "chr1", "22": "chr22", "MT": "chrM"}
    VERS_FICHIER = {"chr1": "1", "chr22": "22", "chrM": "MT"}

    def test_les_regions_prennent_le_nom_du_fichier(self):
        bed = ["chr1\t10\t20\tA\n", "chr22\t5\t6\n", "HLA-A*01:01:01:01\t0\t3503\n",
               "chr6\t1\t2\n"]
        self.assertEqual(list(contigs.traduire_bed(bed, self.VERS_FICHIER)),
                         ["1\t10\t20\tA\n", "22\t5\t6\n", "HLA-A*01:01:01:01\t0\t3503\n",
                          "chr6\t1\t2\n"])

    def test_un_vcf_n_est_renomme_que_dans_sa_premiere_colonne_et_ses_declarations(self):
        vcf = ["##fileformat=VCFv4.2\n",
               "##contig=<ID=1,length=248956422>\n",
               "##contig=<ID=MT>\n",
               "##contig=<ID=GL000220.1,length=161802>\n",
               "##INFO=<ID=CHR2,Number=1,Type=String,Description=\"ID=1\">\n",
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tE\n",
               "1\t100\t22\tA\tG\t50\tPASS\tCHR2=22\tGT\t0/1\n",
               "MT\t1095\t.\tT\tC\t50\tPASS\t.\tGT\t1/1\n",
               "GL000220.1\t5\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\n"]
        self.assertEqual(list(contigs.traduire_vcf(vcf, self.VERS_MODULE)),
                         ["##fileformat=VCFv4.2\n",
                          "##contig=<ID=chr1,length=248956422>\n",
                          "##contig=<ID=chrM>\n",
                          "##contig=<ID=GL000220.1,length=161802>\n",
                          "##INFO=<ID=CHR2,Number=1,Type=String,Description=\"ID=1\">\n",
                          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tE\n",
                          "chr1\t100\t22\tA\tG\t50\tPASS\tCHR2=22\tGT\t0/1\n",
                          "chrM\t1095\t.\tT\tC\t50\tPASS\t.\tGT\t1/1\n",
                          "GL000220.1\t5\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\n"])

    def test_un_en_tete_d_alignement_garde_tout_sauf_les_noms(self):
        sam = ["@HD\tVN:1.6\tSO:coordinate\n",
               "@SQ\tSN:1\tLN:248956422\tM5:6aef897c3d6ff0c78aff06ac189178dd\tUR:1.fa\n",
               "@SQ\tSN:HLA-A*01:01:01:01\tLN:3503\tAN:22\n",
               "@RG\tID:1\tSM:MT\n",
               "@PG\tID:bwa\tCL:bwa mem 22 1\n"]
        self.assertEqual(list(contigs.traduire_entete(sam, self.VERS_MODULE)),
                         ["@HD\tVN:1.6\tSO:coordinate\n",
                          "@SQ\tSN:chr1\tLN:248956422\tM5:6aef897c3d6ff0c78aff06ac189178dd\tUR:1.fa\n",
                          "@SQ\tSN:HLA-A*01:01:01:01\tLN:3503\tAN:22\n",
                          "@RG\tID:1\tSM:MT\n",
                          "@PG\tID:bwa\tCL:bwa mem 22 1\n"])

    def test_une_liste_de_contigs_revient_au_nommage_du_module(self):
        self.assertEqual(list(contigs.traduire_noms(["1\n", "MT\n", "KI270728.1\n"],
                                                    self.VERS_MODULE)),
                         ["chr1\n", "chrM\n", "KI270728.1\n"])


class Table(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="pgx_contigs_")
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)

    def test_la_table_ecrite_se_relit_dans_les_deux_sens(self):
        p = os.path.join(self.d, "t.tsv")
        contigs.ecrire_table(p, {"chr1": "1", "chrM": "MT"}, ["chr1", "chr6", "chrM"])
        with io.open(p, encoding="utf-8") as fh:
            self.assertEqual(fh.read(), "1\tchr1\nMT\tchrM\n")
        self.assertEqual(contigs.lire_table(p),
                         ({"1": "chr1", "MT": "chrM"}, {"chr1": "1", "chrM": "MT"}))

    def test_la_table_grch38_porte_les_longueurs_de_l_assemblage(self):
        # Trois valeurs relevees dans l'index d'une reference GRCh38 : une
        # longueur fausse refuserait tout genome, ou en laisserait passer un autre.
        self.assertEqual(len(GRCH38), 25)
        self.assertEqual((GRCH38["chr1"], GRCH38["chr22"], GRCH38["chrM"]),
                         (248956422, 50818468, 16569))

    def test_les_ressources_du_module_sont_toutes_dans_la_table_grch38(self):
        # Un contig vise sans longueur de reference echapperait au controle
        # d'assemblage.
        ressources = os.path.join(RACINE, "ressources")
        beds = [os.path.join(ressources, f) for f in sorted(os.listdir(ressources))
                if f.endswith(".bed")]
        vises = contigs.contigs_bed(beds)
        self.assertTrue(vises)
        self.assertEqual([c for c in vises if c not in GRCH38], [])


class RegionsCyrius(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="pgx_cyrius_")
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        fichiers = {
            "CYP2D6_region_38.bed":
                "chr1\t1000\t3000\tn1\tnorm\t0.5\n"
                "chr22\t42123192\t42132032\tCYP2D6\td67\t0.6\n",
            "CYP2D6_SNP_38.txt":
                "#chr\tpos_CYP2D6\tbase\tpos_CYP2D7\tbase\tannotation\n"
                "chr22\t42123196\tg\t42135348\ta\texon9\n",
            "CYP2D6_target_variant_38.txt":
                "#chr\tpos\talt\tpos7\tref\ttype\tnom\n"
                "chr22\t42126611\tG\t42140315\tC\tsnp\tg.42126611C>G\n",
            "CYP2D6_target_variant_homology_region_38.txt":
                "#chr\tpos\talt\tpos7\tref\ttype\tnom\n"
                "chr22\t42126578\tT\t42155000\tC\tsnp\tg.42126578C>T\n",
            "CYP2D6_haplotype_38.txt":
                "#chr\tpos\tbase\tpos7\tbase7\tannotation\n"
                "chr22\t42120000\tA\t42140362\tG\tg.42126938C>T\n",
        }
        for nom, contenu in fichiers.items():
            with io.open(os.path.join(self.d, nom), "w", encoding="utf-8",
                         newline="\n") as fh:
                fh.write(contenu)

    def test_les_regions_de_comptage_et_l_enveloppe_des_positions(self):
        # Les positions s'interrogent une a une : la plus externe de toutes les
        # tables, marge comprise, borne l'extraction.
        self.assertEqual(contigs.regions_cyrius(self.d),
                         [("chr1", 1000, 3000),
                          ("chr22", 42123192, 42132032),
                          ("chr22", 42120000 - contigs.MARGE_CYRIUS,
                           42155000 + contigs.MARGE_CYRIUS)])

    def test_des_donnees_absentes_ne_rendent_pas_une_extraction_partielle(self):
        os.remove(os.path.join(self.d, "CYP2D6_SNP_38.txt"))
        with self.assertRaises(OSError):
            contigs.regions_cyrius(self.d)


if __name__ == "__main__":
    unittest.main()
