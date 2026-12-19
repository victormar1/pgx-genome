# Flux de fichiers — module `pgx_genome.sh`

**Source de vérité :** `bin/pgx_genome.sh`

## Conventions et repères

- **RES** = `ressources/` (ressources figées, montées en lecture seule dans les conteneurs).
- **T** = `<SORTIE>/travail/` (fichiers intermédiaires).
- **sortie** = `<SORTIE>/sortie/` (livrables).
- Le module ne modifie **jamais** ses deux entrées externes (le CRAM et le VCF), montées `:ro`.
- Deux entrées externes de la plateforme : **le CRAM** (`--cram`, + `--fasta` obligatoire pour un CRAM) et **le VCF** (`--vcf`), d'un ou de plusieurs échantillons. Le FASTA de référence est une troisième entrée externe.

### Ressources figées — usage réel

| Ressource | Réellement lue par | Rôle |
|---|---|---|
| `pharmcat_positions.bed` | étage 0, 1, 2a | régions cibles (258 intervalles, ±50 pb), contigs requis dans l'alignement et le VCF, base du BED de tranche |
| `positions_exactes.bed` | étage 2b | positions exactes où mesurer la profondeur (`samtools depth -b`) |
| `pharmcat_positions.vcf` | étage 2b | les 1 226 positions diagnostiques attendues + tag `PX=` gène |
| `perimetre_rnpgx.json` | étage 2b + provenance | les 13 gènes du périmètre clinique RNPGx |
| `rnpgx_complement.vcf` | étage 2b | 18 positions de classe 1 et 2 du core panel RNPGx absentes des définitions PharmCAT (`PXCLASSE`, `PXTYPE`, `PXINTERP`, `PXNOTE`) ; mesurées, jamais interprétées |
| `rnpgx_complement.bed` / `_positions.bed` | étages 1, 2a, 2b | régions ±50 pb pour le filtre et la tranche ; positions exactes pour la profondeur |
| `pypgx_genes.json` | étage 4b | les 4 gènes typés hors interpréteur : région, 79 positions définissantes, positions du panel, carte allèle→position, nom de l'allèle de référence ; produit par `outils/construire_pypgx.py` depuis PyPGx |
| `pypgx_positions.bed` / `_tranche.bed` | étages 2a, 2b, 4b | positions définissantes pour la profondeur et la qualité ; ±50 pb pour la tranche (3 928 pb) |
| `pypgx_regions.bed` | étage 4b | régions complètes des 4 gènes, extraites du VCF pour le typeur (PyPGx lit la région, pas les seules positions) |
| `traductions_cpic_fr.json` | étage 7 | traduction de chaque texte CPIC émis, type de consigne, médicaments restitués, règle HLA-B*15:11 hors PharmCAT |
| `haplotypes_cyp2d6.json` | étages 3, 5 | les 184 noms d'haplotypes de CYP2D6 que l'interpréteur sait lire ; produit par `outils/construire_haplotypes_cyp2d6.py` depuis son archive |
| `genes_hgnc.json` | étage 7 | identifiant HGNC de chaque gène des ressources ; produit par `outils/construire_hgnc.py` depuis le HGNC |
| `tranche.bed` | non embarquée | le script construit son propre `travail/tranche.bed` dynamiquement (contigs HLA lus dans l'en-tête) |

---

## Table étape par étape

| Étape | Entrées | Traitement | Type de code / outil | Sorties | Échec si |
|---|---|---|---|---|---|
| **0. recevabilité** | CRAM + index, VCF + index, FASTA+`.fai`, `pharmcat_positions.bed`, tous les `.bed` des ressources | Sept contrôles : un échantillon, ou plusieurs dont celui que nomme `--echantillon` ; `AD` déclaré ; concordance d'identité, une divergence acceptée étant tracée, et un alignement au nom d'une autre colonne refusé ; CRAM non tronqué ; contigs visés présents, sous un seul nom, à la longueur de GRCh38, que porte `contigs.py`, et de la référence ; chromosomes requis présents dans le VCF, noms uniques et longueurs déclarées conformes à GRCh38 ; accès aléatoire possible. Relève le nom de chaque contig visé dans l'alignement (en-tête) et dans le VCF (en-tête et index) | Bash + `samtools` (hôte) + `bcftools` (conteneur) + **Python `contigs.py`** | `travail/etats.tsv`, `entete_alignement.txt`, `signature.txt`, `colonne_vcf.txt` (la colonne à lire, vide pour un seul échantillon), `contigs_alignement.tsv` et `contigs_variants.tsv` (nom dans le fichier, nom du module), `entete_variants.txt`, `noms_variants.txt`. Si refus : purge de `travail/`, 8 étages `ECHEC`, `provenance.json` seul, `exit 2` | l'un des sept contrôles échoue |
| **1. filtre** | VCF externe, `pharmcat_positions.bed`, `colonne_vcf.txt` | Restreint le VCF aux 258 régions cibles puis indexe. À plusieurs échantillons : n'extrait que la colonne de l'individu, puis retire ce qu'une fusion y ajoute sans le mesurer : les lignes sans aucune valeur, et les allèles d'autres individus sans lectures. VCF sans préfixe : régions traduites vers ses noms, enregistrements rendus au nommage `chr1` | Docker **bcftools** 1.24 ; à plusieurs échantillons, **Python `colonne_vcf.py`** ; VCF sans préfixe, **Python `contigs.py`** | `travail/filtre.vcf.gz` + `.tbi` ; VCF sans préfixe, `filtre.vcf.gz.regions.bed` (les régions sous ses noms) | `bcftools view` ou `index` échoue |
| **2a. tranche** | CRAM + FASTA, `pharmcat_positions.bed`, en-tête CRAM, `contigs_alignement.tsv` | Construit `tranche.bed` (cible + MHC + contigs HLA), sous les noms de l'alignement ; une seule traversée `view -M -L` → sort → index. Alignement sans préfixe : l'en-tête de l'extraction est réécrit au nommage `chr1` (`samtools reheader`), les lectures sont inchangées | Bash + `samtools` (hôte) ; alignement sans préfixe, **Python `contigs.py`** | `travail/tranche.bam` + `.bai`, toujours au nommage `chr1` ; `tranche.bed`, sous les noms de l'alignement | `view`, `reheader`, `sort` ou `index` échoue |
| **2b. contrôle qualité** | `filtre.vcf.gz`, `tranche.bam`, `pharmcat_positions.vcf`, `rnpgx_complement.vcf`, `perimetre_rnpgx.json` | Profondeur sur la tranche → `profondeur.txt` ; juge tous les enregistrements de chaque position, un seul écarté écarte la position, établit le périmètre, marque le périmètre clinique ; mesure à part les positions complémentaires RNPGx (jamais masquées dans le VCF) ; réécrit le VCF GT seul. **Mesure aussi deux conditions d'emploi** : couverture médiane du périmètre clinique, et part des hétérozygotes déséquilibrés | `samtools` + **Python `qc_perimetre.py`** + Docker bcftools (bgzip) | `profondeur.txt`, `qc_positions.tsv` (allèles du VCF et du catalogue séparés, triplets par enregistrement), `perimetre.json` (dont `couverture_mediane_retenue`, `melange_part` et les deux verdicts), `qualifie.vcf.gz` + `.tbi` | profondeur non mesurée, script échoue, >1 échantillon, perte d'enregistrement |
| **arrêt après 2b** | `verdict.tsv` | Deux motifs de refus, l'un et l'autre mesurés : couverture médiane sous `--couverture-min` (18 ×), ou part d'hétérozygotes déséquilibrés au-delà de `--melange-max` (35 %). Le refus n'est pas un avertissement : rien dans le compte rendu ne distinguerait un appel fondé sur une position lue d'un appel fondé sur une position supposée | Bash + `qc_perimetre.py` | 5 étages `ECHEC` avec le motif, `sortie/` purgée, `provenance.json` seul, `exit 2` | aucun — c'est le comportement voulu ; `--couverture-min 0` et `--melange-max 0` lèvent chacun sa porte |
| **un étage seul** (`--etage`) | `travail/signature.txt`, `travail/etats.tsv`, `travail/arret.txt`, `travail/verdict.tsv`, `travail/entete_alignement.txt`, `travail/contigs_alignement.tsv`, `travail/contigs_variants.tsv` | Retrouve dans le dossier ce qu'une exécution complète tient en mémoire : la recevabilité de ces entrées, un refus antérieur, le verdict du contrôle qualité | Bash | ses propres sorties, et ses lignes d'état ajoutées sous verrou | dossier sans recevabilité de ces entrées, ou génome déjà refusé (`exit 2`) ; étage déjà en cours (`exit 3`) |
| **3. CYP2D6** | CRAM complet + FASTA, dépôt Cyrius, `contigs_alignement.tsv` | `star_caller.py -g 38` sur le CRAM entier, dans un dossier temporaire `travail/cyrius.*` retiré ensuite ; diplotype absent, non unitaire ou non validé par le filtre de Cyrius → SANS_RESULTAT, jugé par `appels_externes.py --cyp2d6`. Alignement sans préfixe : Cyrius reçoit une extraction renommée de ses régions (les 3 004 de son fichier de régions et l'enveloppe de ses positions, ±2 kb), tirées des tables de son dépôt | **Dépôt Cyrius** (`python3`, hôte) ; alignement sans préfixe, `samtools` + **Python `contigs.py`** | `cyp2d6.tsv`, `cyp2d6.json` | Cyrius échoue ou sortie vide ; extraction ou réécriture de l'en-tête échoue |
| **4. HLA** | `tranche.bam`, contigs HLA | Extrait les lectures MHC → paires ; si ≥ 200 paires, OptiType type HLA I | `samtools` + Docker **OptiType** 1.3.5 | `mhc_1.fq`, `mhc_2.fq`, `hla/<ts>/<ts>_result.tsv`, `hla.tsv` | < 200 paires ou OptiType échoue |
| **4b. typage PyPGx** *(optionnel : `PGX_IMG_PYPGX` ou `PGX_PYPGX`)* | VCF externe, `profondeur.txt`, `pypgx_genes.json`, `pypgx_regions.bed`, `pypgx_positions.bed` | Extrait les 4 régions du VCF, par la même extraction que l'étage 1 ; relève les contigs, rendus au nommage `chr1` ; un gène n'est typé que si **toutes** ses positions définissantes sont lues ≥ seuil **et** retenues par la fonction de jugement de l'étage 2b, sinon non conclusif ; `run-ngs-pipeline` par gène (aucune variation de structure : ni profondeur ni contrôle requis) ; génotype reconstruit depuis les deux haplotypes, puis restreint aux positions du panel | Docker bcftools + **PyPGx 0.27.0** dans son image (`PGX_IMG_PYPGX`, ressource `PYPGX_BUNDLE` 0.25.0 montée) ou sur l'hôte (`PGX_PYPGX`) + **Python `typage_pypgx.py`** | `pypgx_entree.vcf.gz`, `contigs_vcf.txt`, `pypgx.tsv` (génotype du panel, génotype complet, génotype brut du typeur, allèles écartés), `pypgx.json` | extraction ou script échoue. Non activé → `IGNORE`, sans effet sur le reste |
| **5. outside calls** | `cyp2d6.tsv`, `hla.tsv`, `pypgx.tsv`, `haplotypes_cyp2d6.json` | Traduit au format PharmCAT `-po` ; chaque haplotype de CYP2D6 part sous le nom que l'interpréteur porte dans sa table (copies regroupées, sous-allèle retiré, ordre du tandem), ou tel quel avec une note s'il n'en a aucun ; MT-RNR1 en allèle seul (gène haploïde), repris uniquement si l'étage 4b l'a marqué rendu | **Python `appels_externes.py`** | `appels_externes.tsv` | un étage OK n'a pas déposé sa ligne |
| **6. interprétation** | `qualifie.vcf.gz` (aucun repli), `appels_externes.tsv` | Préprocesseur `--absent-to-ref` puis `pharmcat.jar -reporterJson` ; 22 gènes | Docker **PharmCAT** 3.4.0 | `qualifie.vcf.preprocessed.vcf.bgz`, `sortie/<ECH>.report.json`, `match_warnings.txt` | `qualifie.vcf.gz` absent ; préproc. ou jar échoue |
| **7. compte rendu** | `<ECH>.report.json`, `perimetre.json`, `traductions_cpic_fr.json` | CR PDF : médicaments concernés d'abord, puis 13 gènes, conclusion, limites ; recommandations CPIC fortes ou modérées qui modifient la prise en charge | **Python `compte_rendu.py`** (mise en page) et **`cr_logique.py`** (ce qui est rendu) + reportlab, puis **`resultats.py`** (même logique, `qc_positions.tsv`, `pypgx.tsv`, `genes_hgnc.json`) | `sortie/CR_<ECH>.pdf`, `<ECH>.genotypes.tsv`, `<ECH>.variants.tsv`, `<ECH>.annotations.tsv` et `travail/livraison.json` (empreintes du PDF, du rapport et des tables) | `report.json`, `perimetre.json` ou traductions absents ; gène sans identifiant HGNC |
| **provenance** | `etats.tsv`, hash CRAM/VCF/FASTA, de l'index de la référence et des ressources, digests des images, commit Cyrius | Agrège tout ; `reussite_complete` vrai si les 5 fichiers sont vérifiés, les 9 étages requis sont présents et qu'aucun étage, 4b compris s'il est activé, n'est en échec (SANS_RESULTAT et IGNORE ne sont pas des échecs) | **Python `provenance.py`** | `sortie/provenance.json` | toujours exécuté ; code de sortie du module |

---

## Pièges pour le bioinformaticien

1. **Le VCF qualifié ne garde que le `GT`.** Les autres champs de format font échouer le préprocesseur ; les génotypes hors seuils sont ramenés à `./.` (jamais « référence »). PharmCAT ne voit plus ni `GQ` ni `DP` ni `AD`.
2. **La profondeur vient de l'alignement, pas du VCF.** Mesurée par `samtools depth` sur `tranche.bam` ; le `DP` du VCF n'est qu'un repli. Un gVCF est accepté, ses blocs ignorés.
3. **Cyrius lit le CRAM entier, pas la tranche.** Seule branche à recevoir le CRAM complet ; ~3 000 régions de normalisation dispersées, d'où sa durée (~la moitié du total). Devant un alignement sans préfixe, il lit une extraction de ces mêmes régions, renommée : ses contigs sont figés en `chr1`.
4. **L'outside call CYP2D6 exige le nom exact de la table de l'interpréteur.** Il n'additionne pas les copies et ne retire pas un sous-allèle : `*36+*10`, `*36 + *36 + *10` ou `*4.013 + *4` deviendraient « indéterminé » en silence ; `*36 + *10`, `*36x2 + *10` et `*4x2` sont interprétés. Trois copies et plus d'un même allèle s'écrivent `x≥3`, sauf `*41x3`.
5. **Le périmètre clinique de 13 gènes ne restreint pas ce que PharmCAT reçoit, mais ce que le CR rapporte.** PharmCAT interprète 22 gènes ; le filtrage clinique est en aval, à l'étage 7.
6. **Le complément RNPGx est strictement additif.** Les positions hors définitions
   PharmCAT ne comptent pas dans le statut d'un gène et ne sont **jamais masquées**
   dans le VCF remis à l'interpréteur : son entrée est identique à ce qu'elle serait
   sans complément. Vérifié sur les 243 génomes du benchmark, zéro écart.
7. **Une région sur un contig absent de l'alignement est écartée** du BED de tranche.
   Un `chrM` manquant donne alors une position « profondeur inconnue », jamais un
   étage en échec ni un faux « référence ».
8. **Aucun repli, purge liée au hash des entrées.** L'étage 6 échoue si `qualifie.vcf.gz` manque (pas de rabattement sur `filtre.vcf.gz`). `travail/` n'est réutilisé qu'avec `--reprise` et signature d'entrées identique.
   Avant de sauter un calcul, `--si-incomplet` contrôle aussi les images et les
   cinq livrables. Un rendu personnalisé est toujours refait.
9. **Les conteneurs Docker tournent sous l'identité de l'appelant**, le dossier
   courant tenant lieu de dossier personnel : toute sortie lui appartient, et la
   purge du dossier de travail reste possible. Les verrous `.verrou*` portent le
   processus et l'hôte ; un verrou d'un autre hôte n'est jamais repris.
10. **Les intermédiaires sont toujours au nommage `chr1`.** Des entrées en `1` … `MT`
    sont interrogées sous leurs noms, et ce qui en sort est renommé avant d'être
    écrit : `tranche.bed` et `filtre.vcf.gz.regions.bed` sont les seuls fichiers de
    `travail/` à porter les noms d'origine. Les entrées elles-mêmes ne sont pas touchées.
