# -*- coding: utf-8 -*-
"""Tests de la trace d'execution.

La provenance porte le champ qu'une plateforme surveille, `reussite_complete`.
Il ne vaut vrai que si les neuf etages requis ont abouti : le typage
complementaire, optionnel, n'y entre pas, et un etat tolere ne doit pas se
confondre avec un echec.

Le calcul de ce champ est verifie en executant le module, et non en relisant
son source : un test qui cherche un mot dans le code survit a presque toutes
les fautes de logique.
"""
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "bin"))

import provenance as p  # noqa: E402

REQUIS = ["recevabilite", "filtre", "tranche", "qc", "cyp2d6", "hla",
          "appels", "pharmcat", "rendu"]


class Empreinte(unittest.TestCase):
    def fichier(self, octets):
        f = tempfile.mktemp()
        with open(f, "wb") as fh:
            fh.write(octets)
        return f

    def test_empreinte_complete(self):
        f = self.fichier(b"abc")
        try:
            self.assertEqual(p.sha256(f), hashlib.sha256(b"abc").hexdigest())
        finally:
            os.unlink(f)

    def test_empreinte_partielle_se_declare_comme_telle(self):
        # Un CRAM de cinquante gigaoctets ne se hache pas entierement : la
        # limite doit apparaitre dans la valeur, sinon deux empreintes
        # incomparables se ressemblent.
        f = self.fichier(b"x" * (1 << 21))
        try:
            v = p.sha256(f, limite=1 << 20)
        finally:
            os.unlink(f)
        self.assertIn("+partiel:", v)

    def test_fichier_absent_rend_une_chaine_vide(self):
        # Pas d'exception : la provenance s'ecrit toujours, meme sur un genome
        # refuse a l'entree.
        self.assertEqual(p.sha256(None), "")
        self.assertEqual(p.sha256(os.path.join(tempfile.gettempdir(),
                                               "absent_xyz_prov")), "")


    def test_la_cle_depend_aussi_de_l_index_et_du_moteur(self):
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "a.vcf.gz")
            with open(f, "w") as fh:
                fh.write("identique")
            args = ("", f, "", "", "")
            cle = p.empreinte_entrees(*args, "docker")
            self.assertNotEqual(cle, p.empreinte_entrees(*args, "apptainer"))
            with open(f + ".tbi", "w") as fh:
                fh.write("nouvel index")
            self.assertNotEqual(cle, p.empreinte_entrees(*args, "docker"))


class VersionsExterieures(unittest.TestCase):
    def test_un_outil_absent_ne_leve_pas(self):
        # Les versions sont relevees par sous-processus ; l'absence de l'outil
        # ne doit pas interrompre l'ecriture de la trace.
        self.assertEqual(p.version_pypgx(""), {})
        d = p.version_pypgx("commande_qui_n_existe_pas_xyz")
        self.assertEqual(d["commande"], "commande_qui_n_existe_pas_xyz")
        self.assertEqual(d["version"], "")

    def test_une_image_introuvable_rend_son_etiquette(self):
        nom = "depot/image_inexistante_xyz:1.0"
        self.assertEqual(p.version_image(nom), nom)

    def test_sous_apptainer_un_fichier_sif_est_trace_par_son_empreinte(self):
        # Sous Apptainer, seul un fichier local a un contenu fige : la trace
        # doit porter son empreinte, et non le nom qu'on lui a donne.
        with tempfile.NamedTemporaryFile(suffix=".sif", delete=False) as fh:
            fh.write(b"image factice")
        try:
            v = p.version_image(fh.name, "apptainer")
        finally:
            os.remove(fh.name)
        self.assertEqual(v, "sha256:" + hashlib.sha256(b"image factice").hexdigest())

    def test_sous_apptainer_une_image_de_depot_rend_son_etiquette(self):
        nom = "depot/image_inexistante_xyz:1.0"
        self.assertEqual(p.version_image(nom, "apptainer"), nom)

    def test_un_depot_git_absent_ne_leve_pas(self):
        self.assertIsInstance(p.version_git(tempfile.gettempdir()), (str, dict))


def livraison(d):
    dossier = os.path.join(d, "sortie")
    os.makedirs(dossier, exist_ok=True)
    for nom in ("CR_ECH.pdf", "ECH.report.json", "ECH.genotypes.tsv",
                "ECH.variants.tsv", "ECH.annotations.tsv"):
        with open(os.path.join(dossier, nom), "w") as fh:
            fh.write(nom)
    return {"fichiers": p.empreintes_livrables(dossier, "ECH"), "personnalise": False}


class ReussiteComplete(unittest.TestCase):
    """Le champ que surveille une plateforme, mesure en executant le module."""

    def setUp(self):
        self.d = tempfile.mkdtemp()
        os.makedirs(os.path.join(self.d, "travail"))
        p.ecrire_json(os.path.join(self.d, "travail", "livraison.json"), livraison(self.d))
        self.entrees = {}
        for nom in ("cram", "vcf"):
            c = os.path.join(self.d, nom + ".bin")
            with open(c, "wb") as fh:
                fh.write(b"x")
            self.entrees[nom] = c

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def trace(self, etats, fasta=None):
        chemin = os.path.join(self.d, "travail", "etats.tsv")
        with io.open(chemin, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("etage\tetat\tsecondes\tdetail\n")
            for etage, etat in etats:
                fh.write("%s\t%s\t1\tessai\n" % (etage, etat))
        r = subprocess.run(
            [sys.executable, os.path.join(RACINE, "bin", "provenance.py"),
             "--sortie", self.d, "--echantillon", "ECH",
             "--cram", self.entrees["cram"], "--vcf", self.entrees["vcf"],
             "--ressources", os.path.join(RACINE, "ressources"),
             "--gq", "20", "--profondeur", "10"]
            + (["--fasta", fasta] if fasta else []),
            capture_output=True)
        p_json = os.path.join(self.d, "sortie", "provenance.json")
        if not os.path.exists(p_json):
            self.fail("provenance.json non ecrit : %s"
                      % r.stderr.decode("utf-8", "replace")[-400:])
        with io.open(p_json, encoding="utf-8") as fh:
            return json.load(fh)

    def test_les_neuf_etages_ok_donnent_une_reussite_complete(self):
        d = self.trace([(e, "OK") for e in REQUIS])
        self.assertTrue(d["reussite_complete"])

    def test_un_etage_en_echec_la_fait_tomber(self):
        for perdu in REQUIS:
            etats = [(e, "ECHEC" if e == perdu else "OK") for e in REQUIS]
            d = self.trace(etats)
            self.assertFalse(d["reussite_complete"], perdu)

    def test_un_etage_manquant_la_fait_tomber(self):
        # Un etage qui n'a pas inscrit son etat n'a pas abouti : l'absence ne
        # doit pas se lire comme un succes.
        for absent in REQUIS:
            etats = [(e, "OK") for e in REQUIS if e != absent]
            d = self.trace(etats)
            self.assertFalse(d["reussite_complete"], absent)

    def test_un_etage_relance_apres_echec_compte_par_sa_derniere_execution(self):
        # Lance seul, un etage peut etre relance : la table porte alors deux
        # lignes pour lui. La derniere fait foi, et la relance est tracee.
        etats = [(e, "OK") for e in REQUIS]
        etats.insert(5, ("hla", "ECHEC"))
        d = self.trace(etats)
        self.assertTrue(d["reussite_complete"])
        self.assertEqual(d["etages"]["hla"]["etat"], "OK")
        self.assertEqual(d["etages"]["hla"]["tentatives"], 2)

    def test_un_etage_relance_qui_echoue_fait_tomber_le_genome(self):
        etats = [(e, "OK") for e in REQUIS] + [("hla", "ECHEC")]
        d = self.trace(etats)
        self.assertFalse(d["reussite_complete"])

    def test_l_ordre_ne_repete_pas_un_etage_relance(self):
        etats = [(e, "OK") for e in REQUIS] + [("hla", "OK")]
        d = self.trace(etats)
        self.assertEqual(d["ordre_des_etages"].count("hla"), 1)
        self.assertNotIn("tentatives", d["etages"]["cyp2d6"])

    def test_sans_resultat_n_est_pas_un_echec(self):
        # Cyrius qui ne tranche pas entre deux diplotypes n'est pas une faute
        # du module : le genome reste exploitable, le gene est signale.
        etats = [(e, "SANS_RESULTAT" if e == "cyp2d6" else "OK") for e in REQUIS]
        d = self.trace(etats)
        self.assertTrue(d["reussite_complete"])

    def test_l_etage_optionnel_ignore_ne_compte_pas(self):
        # Sans PyPGx installe, l'etage sort IGNORE ; le genome doit rester en
        # reussite complete, sinon le module serait declare en echec pour une
        # dependance qu'il annonce facultative.
        d = self.trace([(e, "OK") for e in REQUIS] + [("pypgx", "IGNORE")])
        self.assertTrue(d["reussite_complete"])
        self.assertIn("pypgx", d.get("etages_ignores") or [])

    def test_l_etage_optionnel_en_echec_fait_tomber_le_genome(self):
        # Non arme, il ne pese pas ; arme et en echec, il compte. On arme un
        # etage pour qu'il aboutisse, et un typage complementaire manquant
        # retire du compte rendu un gene de classe 1.
        d = self.trace([(e, "OK") for e in REQUIS] + [("pypgx", "ECHEC")])
        self.assertFalse(d["reussite_complete"])

    def test_la_trace_porte_la_version_du_module(self):
        # C'est la premiere chose qu'un auditeur demande d'un compte rendu :
        # quelle version du logiciel l'a produit.
        d = self.trace([(e, "OK") for e in REQUIS])
        self.assertIn("module", d)
        self.assertTrue(d["module"].get("version"),
                        "la version du module est vide")

    def test_la_trace_porte_les_seuils_et_les_empreintes(self):
        d = self.trace([(e, "OK") for e in REQUIS])
        texte = json.dumps(d)
        self.assertIn("20", texte)          # GQ
        self.assertIn("10", texte)          # profondeur
        self.assertTrue(any("sha256" in k or "empreinte" in k
                            for k in json.dumps(d).split('"')), d.keys())

    def test_la_trace_porte_l_index_complet_de_la_reference(self):
        # Le hash du FASTA s'arrete a 64 Mo, communs a deux GRCh38 avec ou sans
        # sequences decoy ; l'index, entier, decrit tous les contigs.
        fasta = os.path.join(self.d, "ref.fa")
        with open(fasta, "wb") as fh:
            fh.write(b">chr1\nACGT\n")
        with open(fasta + ".fai", "wb") as fh:
            fh.write(b"chr1\t4\t6\t4\t5\n")
        d = self.trace([(e, "OK") for e in REQUIS], fasta=fasta)
        self.assertEqual(d["entrees"]["empreinte_index_reference"],
                         hashlib.sha256(b"chr1\t4\t6\t4\t5\n").hexdigest())


class Complet(unittest.TestCase):
    """Ce qui decide du code de retour du module et du saut d'un echantillon
    dans un lot : une trace n'est acquise que complete, et de ces entrees."""

    def trace(self, contenu):
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        controle = livraison(d)
        image = "a@sha256:" + "a" * 64
        f = os.path.join(d, "sortie", "provenance.json")
        if isinstance(contenu, dict):
            contenu = dict({"echantillon": "ECH", "livraison": controle,
                            "moteur": "apptainer", "outils": {image: image}},
                           **contenu)
        with open(f, "w", encoding="utf-8") as fh:
            fh.write(contenu if isinstance(contenu, str) else json.dumps(contenu))
        return f

    def test_une_trace_complete(self):
        f = self.trace({"reussite_complete": True, "signature": "S"})
        self.assertTrue(p.complet(f))
        self.assertTrue(p.complet(f, "S"))

    def test_un_fichier_manquant_vide_ou_modifie_invalide_la_trace(self):
        for nom in ("CR_ECH.pdf", "ECH.report.json", "ECH.genotypes.tsv",
                    "ECH.variants.tsv", "ECH.annotations.tsv"):
            f = self.trace({"reussite_complete": True, "signature": "S"})
            fichier = os.path.join(os.path.dirname(f), nom)
            for valeur in ("x", ""):
                with open(fichier, "w") as fh:
                    fh.write(valeur)
                self.assertFalse(p.complet(f), nom)
            os.remove(fichier)
            self.assertFalse(p.complet(f, "S"), nom)

    def test_une_trace_seule_ou_une_image_non_verifiable_ne_se_reprend_pas(self):
        f = self.trace({"reussite_complete": True, "signature": "S", "livraison": {}})
        self.assertFalse(p.complet(f, "S"))
        for outils in ({}, {"a": "a"}, {"a": "ancien"}, {"a@sha256:abc": "a@sha256:abc"}):
            f = self.trace({"reussite_complete": True, "signature": "S", "outils": outils})
            self.assertTrue(p.complet(f))
            self.assertFalse(p.complet(f, "S"))

    def test_une_trace_incomplete(self):
        self.assertFalse(p.complet(self.trace({"reussite_complete": False,
                                               "signature": "S"}), "S"))
        # vrai au sens large ne suffit pas : seul le booleen vaut reussite
        self.assertFalse(p.complet(self.trace({"reussite_complete": "True"})))

    def test_une_autre_signature_ou_aucune(self):
        self.assertFalse(p.complet(self.trace({"reussite_complete": True,
                                               "signature": "S"}), "AUTRE"))
        # une trace ecrite avant que la signature existe : a retraiter
        self.assertFalse(p.complet(self.trace({"reussite_complete": True}), "S"))

    def test_une_trace_absente_ou_illisible(self):
        self.assertFalse(p.complet("/absent/provenance.json"))
        self.assertFalse(p.complet(self.trace('{"reussite_complete": tr')))
        self.assertFalse(p.complet(self.trace("[true]")))

    def test_la_ligne_de_commande_rend_le_verdict_en_code_de_retour(self):
        f = self.trace({"reussite_complete": True, "signature": "S"})
        script = os.path.join(RACINE, "bin", "provenance.py")
        for arguments, code in ((["--complet", f], 0), (["--complet", f, "S"], 0),
                                (["--complet", f, "AUTRE"], 1),
                                (["--complet", f + ".absent"], 1)):
            r = subprocess.run([sys.executable, "-B", script] + arguments,
                               capture_output=True)
            self.assertEqual(r.returncode, code, arguments)


if __name__ == "__main__":
    unittest.main(verbosity=2)
