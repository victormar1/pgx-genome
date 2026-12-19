# Journal des versions

Les versions suivent `MAJEUR.MINEUR.CORRECTIF`. Un changement qui modifie un
résultat rendu — seuil, périmètre, version d'un outil, table clinique —
incrémente au moins le rang mineur et déclenche la revalidation décrite dans
`doc/VALIDATION.md`.

La version du module figure dans `provenance.json` et au pied du compte rendu.
Elle ne vaut aucune déclaration de conformité.

## 0.6.4

Une reprise pouvait conserver un PDF au nom du patient précédent. Le module
régénère les rendus personnalisés et vérifie les cinq fichiers livrés avant
de sauter un calcul. Une relance isolée invalide les fichiers en aval.

Le module refuse un chromosome requis absent du VCF ou de longueur
incompatible avec GRCh38. La table des variants décode chaque génotype avec
les allèles de sa ligne du VCF, y compris sur les sites décomposés.

Le bilan garde une ligne par demande, refus et doublons compris. Un lot
incomplet renvoie un code non nul, même si le dossier contenait déjà un
résultat complet. La recette Nextflow suit les mêmes règles.

**Validation.** Les 30 erreurs d'allèles relevées sur 3 201 lignes de
variants sont corrigées. Les 454 rapports rejoués depuis les intermédiaires
conservés donnent les mêmes diplotypes, phénotypes et recommandations
(`doc/VALIDATION.md`, § 3.8). Pour corriger les exports antérieurs, repartir
du VCF et refaire le contrôle qualité. La note de la 0.6.3 est rectifiée
sur l'amitriptyline. Les instructions d'installation indiquent désormais
les versions employées sur le banc, PyPGx 0.27.0 et données 0.25.0.

## 0.6.3

Un diplotype de CYP2D6 juste sortait « non interprétable » quand il portait
deux copies d'un même allèle ou un sous-allèle. Correction d'un défaut : le
diplotype rendu ne change pas, son phénotype est désormais rendu.

**Appels externes.** L'interpréteur cherche le nom entier d'un haplotype dans
sa table, sans additionner les copies ni retirer un sous-allèle. Chaque
haplotype de CYP2D6 lui est donc transmis sous le nom de cette table :
`*36 + *36 + *10` devient `*36x2 + *10`, `*4.013 + *4` devient `*4x2`, trois
copies et plus d'un même allèle s'écrivent `x≥3`. Seul le nom change. Un
haplotype sans nom dans la table part tel qu'il a été lu.

**Ressource.** `haplotypes_cyp2d6.json`, les 184 noms que l'interpréteur sait
lire, tirés de son archive par `outils/construire_haplotypes_cyp2d6.py`. Son
empreinte figure dans `provenance.json` avec les autres ressources.

**Trace.** L'étage CYP2D6 et le journal disent ce que Cyrius avait écrit quand
l'écriture transmise diffère, et nomment l'haplotype que l'interpréteur ne
connaît pas.

**Compte rendu.** Le diplotype s'affiche sous l'écriture transmise.

**Validation.** Le benchmark est rejoué de bout en bout, la validation
orthogonale depuis ses intermédiaires : sur 454 exécutions, 13 changent
d'écriture, 12 gagnent le phénotype que donne la somme de leurs copies, et
aucun autre gène ne change (`doc/VALIDATION.md`, § 3.14). Pour deux génomes,
le niveau de recommandation de l'amitriptyline passe de modéré à optionnel
dans le JSON de PharmCAT. Ce médicament ne figurait déjà pas dans le compte
rendu français. Les haplotypes sans nom dans la table restent
indéterminés (§ 4.10). Deux porteurs de B\*15:11 hors cohorte sont ajoutés :
l'allèle est retrouvé chez les trois porteurs typés (§ 3.1).

## 0.6.2

Le module lit les deux nommages de GRCh38, `chr1` … `chrM` et `1` … `MT`. Aucun
résultat rendu ne change sur les entrées déjà validées, d'où le rang correctif.

**Entrées.** L'alignement et le fichier de variants peuvent nommer leurs contigs
sans préfixe, l'un, l'autre ou les deux : la recevabilité relève le nom de chaque
contig dans chaque fichier (`contigs.py`), sans option. Un fichier qui nomme un
même contig de deux façons est refusé. Des entrées préfixées se lisent comme
avant.

**Assemblage.** Chaque contig primaire présent dans l'alignement doit avoir la
longueur qu'il a en GRCh38, que la référence soit fournie ou non. Jusqu'ici, un
BAM d'un autre assemblage nommé `chr1`, lu sans référence, passait ce contrôle.

**Étages.** Les régions sont traduites vers les noms du fichier interrogé, et ce
qui en est extrait est rendu au nommage `chr1` : aucun intermédiaire ni aucune
sortie ne change de forme. Cyrius, dont les contigs sont figés en `chr1`, reçoit
d'un alignement sans préfixe une extraction renommée des régions qu'il lit.

**Trace.** `provenance.json` porte `entrees.contigs_renommes`, vide pour des
entrées préfixées. Quand Cyrius ne rend aucun diplotype, l'étage CYP2D6 y dit à
quelle étape l'outil s'est arrêté : profondeur de référence, nombre de copies,
type de remaniement ou nom des allèles.

**Compte rendu.** Sans fichier d'identité, la mention devient « prototype,
identité non fournie ». Elle n'affirme plus que le génome est public ni qu'il ne
concerne aucun patient, ce que le module ne sait pas.

**Documentation.** Structure et exemple du fichier d'identité
(`exemples/identite.exemple.json`) ; il ne change que l'en-tête du compte rendu.

**Validation.** Dix génomes, délétion, duplications et hybrides de CYP2D6
compris : Cyrius rend le même résultat sur l'extraction que sur l'alignement
entier, et la chaîne rend les mêmes tables depuis des entrées sans préfixe que
depuis les entrées préfixées (`doc/VALIDATION.md`, § 3.13). 540 cas de test ;
406 mutants, 406 tués.

## 0.6.1

Le module lit un individu dans un fichier de variants à plusieurs échantillons.
Aucun résultat rendu ne change sur les entrées déjà validées, d'où le rang
correctif.

**Entrées.** `--echantillon` nomme la colonne lue d'un VCF à plusieurs
échantillons ; en lot, c'est l'identifiant de la ligne, et le même fichier sert
à plusieurs lignes. Un nom absent du fichier est refusé, les noms présents sont
donnés. Un alignement qui porte le nom d'une autre colonne est refusé. Un VCF à
un seul échantillon se lit comme avant.

**Fichiers fusionnés.** Une fusion de fichiers individuels ajoute à chacun des
lignes sans aucune valeur et, sur ses propres lignes, les allèles des autres
sans lectures : les unes et les autres sont retirés à l'extraction
(`colonne_vcf.py`).

**Contrôle qualité.** Le filtre de l'appelant juge le variant d'un site, pas
l'individu : il n'écarte plus une position que si l'individu y porte un allèle
alternatif. Sa qualité et ses lectures restent jugées. Aucune des 665 exécutions
des benchmarks ne portait de position écartée pour ce motif.

**Trace.** `provenance.json` porte `colonne_variants`. La signature de reprise
porte l'identifiant demandé : mêmes fichiers, autre individu, rien n'est repris.

**Dépôt.** La documentation part avec le code : `verifier_depot.py` refuse un
code modifié sans document, une option absente du mode d'emploi, un script que
rien ne cite et une version sans entrée au journal.

**Validation.** Quatre génomes lus en fusion de fichiers individuels, en appel
conjoint GATK et DRAGEN de 215 génomes et en trio : tables identiques à celles
du fichier individuel ou de la colonne extraite à la main (`doc/VALIDATION.md`,
§ 3.12). La recette Nextflow et Apptainer rendent les mêmes tables sur un
fichier partagé. MT-RNR1 n'est pas rendu depuis un appel conjoint (limite 4.9).
491 cas de test ; 348 mutants, 348 tués.

## 0.6.0

Le contrôle qualité s'applique au typage complémentaire, et trois tables
accompagnent le compte rendu. Le résultat rendu change sur deux points, d'où le
rang mineur.

**Résultat rendu.** Le typage complémentaire applique les seuils du contrôle
qualité : 1 couple gène × génome sur 972 devient non conclusif. Une statine ou
un aminoside rendu seul garde son nom et sa consigne : 49 comptes rendus sur 243.

**Tables.** `genotypes.tsv`, `variants.tsv` avec les rsID, et `annotations.tsv`
avec la version du référentiel sortent avec le compte rendu, ou pas du tout. Le
gène y porte son identifiant HGNC. Le compte rendu lui-même ne change pas.

**Contrôle qualité.** Une position à plusieurs enregistrements est écartée dès
qu'un seul l'est. La profondeur se lit sur l'alignement, jamais dans le VCF. Un
périmètre clinique introuvable arrête l'étage. `sensibilite_seuils.py` rend le
périmètre de l'étage aux seuils par défaut.

**Outside calls et typage.** Un diplotype CYP2D6 que Cyrius ne valide pas n'est
plus transmis à l'interpréteur. Un haplotype que PyPGx rend vide donne un gène
non conclusif.

**Compte rendu.** Une recommandation forte non traduite sort en texte source. Un
gène que le contrôle qualité n'a pas mesuré n'est plus rendu sans réserve. Un
rapport sans annotations CPIC arrête le rendu.

**Exécution.** Une tranche ou une extraction HLA interrompue n'est plus reprise.
Un lot relancé ne saute un génome que si ses entrées n'ont pas changé. La
recette Nextflow arrête le lot sur une configuration invalide.

**Code.** Les scripts shell ne contiennent plus de Python, et le lot a son
module, `bin/lot.py`. Les tests exécutent le pipeline entier sur de faux outils.
`comparer_rapports.py` compare aussi le typage complémentaire.

**Interface.** Sortent `--forcer`, quatre options de `compte_rendu.py` sans
appelant, `typage_pypgx.py --qualites` et `pypgx_qualites.tsv`. Entrent
`appels_externes.py --cyp2d6`, `sensibilite_seuils.py --ignorer-filtre`,
`resultats.py`, `outils/construire_hgnc.py`, et deux colonnes de
`qc_positions.tsv` : `filtre` et `lectures_alleliques`.

**Validation.** Benchmark orthogonal sur 211 génomes hors cohorte de réglage,
contre des assemblages en lecture longue : deux des trois critères d'acceptation
ne sont pas tenus (`doc/VALIDATION.md`, § 3.11). Rejoué sous la 0.6.0, il ne
change pas.

Hors les deux points ci-dessus, aucun résultat rendu ne change sur les 243
génomes du benchmark. 444 cas de test ; 272 mutants, 272 tués.

## 0.5.5

Correctifs issus d'un audit de code et de documentation par un agent de modèle
alternatif. Chaque défaut retenu a été vérifié sur le code réel avant d'être
corrigé, et chaque correction est tenue par un test.

**Recevabilité.** Un VCF qui ne déclare pas `AD` est refusé : sans lectures par
allèle, l'équilibre allélique et le critère de mélange ne se mesuraient pas, sans
que rien le signale. Une divergence acceptée entre le champ `SM` de l'alignement
et le nom du VCF est désormais dite et tracée, et non annoncée comme une
concordance.

**Exécution.** `INT` et `TERM` arrêtent le module après le nettoyage de ses
verrous. Les livrables d'une exécution précédente sont purgés à la recevabilité,
et une trace absente vaut échec. La version du module entre dans la signature de
reprise.

**Contrôle de non-régression.** Un génome refusé dans la référence puis rendu, et
une recommandation dont seule la force change, comptent comme écarts.

**Trace et compte rendu.** La trace porte le hash complet de l'index de la
référence ; un PMID nul n'est plus rendu comme référence.

**Outillage et documentation.** Le validateur reconnaît le trailer d'assistance à
son adresse et tout chemin Windows ; la CI teste une pull request sur sa fusion,
sans garder le jeton. Commandes d'installation copiables, Docker et Apptainer
précisés.

Aucun résultat rendu ne change sur une entrée conforme : le génome de
qualification rend 0 écart sur 12 couples gène × génome. 271 cas de test ; 99
mutants, 99 tués.

## 0.5.4

**Figures à jour.** La figure du coût par étage reprend la mesure du tableau
qu'elle illustre, 269 s par génome dont 145 s de typage HLA, au lieu d'une
mesure de la 0.1.0. Les autres figures passent au vocabulaire du glossaire et à
la typographie française ; aucun chiffre n'y change.

Aucun résultat rendu ne change.

## 0.5.3

**Vocabulaire du domaine.** La documentation emploie les termes du métier —
variant caller, outside calls, critère d'acceptation, mutation testing, digest —
et `doc/GLOSSAIRE.md` définit ceux du module. Les commentaires de code disent la
règle et ce qu'elle empêche, sans récit d'incident.

**Intégration continue.** GitHub Actions rejoue à chaque push les tests, les
contrôles du dépôt et la validation des messages de tout l'historique, sous
Python 3.8 et 3.13.

**Assistance par IA déclarée sous une forme unique.** Le validateur impose un
trailer sans nom de modèle ; `AGENTS.md` porte les consignes des assistants et
`CLAUDE.md` l'importe.

Aucun résultat rendu ne change. 257 cas de test ; 85 mutants, 85 tués.

## 0.5.2

**Le dénominateur du compte rendu se lit dans le périmètre.** Le document
annonce « N gènes rendus sur M ». M était écrit dans le code : il vaut bien 12
aujourd'hui, mais serait resté à 12 le jour où un gène entre au périmètre, sans
que rien ne le signale. Il se compte désormais sur les gènes du périmètre que
l'interpréteur connaît, treize moins POR, qui n'a aucune table clinique. Les
comptes rendus sont inchangés, dénominateur compris.

254 cas de test.

## 0.5.1

**Documentation resserrée pour une plateforme qui installe.** Le mode d'emploi
porte toute la mise en service, du clone à la qualification de l'installation ;
le README n'en garde plus de copie, et ses limites sont dites d'un trait. La
section du coût ne donne que ce qu'un ordonnanceur doit réserver et combien de
génomes mener de front ; les mesures restent au dossier de validation.

**Références corrigées.** Les trois digests d'images étaient tronqués à 46
des 64 caractères, et l'image construite sur place n'était pas documentée dans
`env/conteneurs.txt`. La recette Nextflow renvoyait à une section du mode
d'emploi qui n'existe plus. Le flux de fichiers nommait la seule installation
sur l'hôte pour activer le typage PyPGx, et décrivait la réussite
complète comme indifférente à cet étage, même activé.

Aucun résultat rendu ne change.

## 0.5.0

**Les consignes du compte rendu sont relues.** Vingt et une traductions sur 66
sont corrigées : trois consignes étaient atténuées ou durcies par rapport au
texte d'origine, et dix-huit omettaient l'adaptation de dose ultérieure, ce qui
pouvait faire passer une dose initiale plafond pour un plafond définitif. Le
pied du document ne porte plus de mention « à valider » : il nomme le référentiel
CPIC, qui fait foi, et la version de la table.

**Documentation réordonnée pour une plateforme qui déploie.** Le mode d'emploi
commence par la mise en service — prérequis, images, qualification de
l'installation — puis l'exploitation, puis le fonctionnement ; les sections
« bis » et « ter » disparaissent. Le dossier de validation ouvre sur une synthèse
et les trois limites qui engagent une plateforme.

## 0.4.3

**Un PyPGx inutilisable fait échouer son étage.** Il rendait
ses quatre gènes « non conclusifs » en réussite complète : une installation
cassée passait pour un génome difficile, et MT-RNR1 perdait ses recommandations
sans un mot.

**Une image désignée par un chemin absent est refusée au démarrage**, et une
lecture impossible du fichier de variants est nommée comme telle au lieu de
conclure à un fichier sans échantillon.

**Apptainer éprouvé** sur le génome de qualification : 0 écart, en fichiers
`.sif` comme en images du dépôt. **Témoins ajoutés au dossier** : ABCG2 et POR
confrontés à une puce de génotypage, 228 / 228 et 204 / 204 ; MT-RNR1 éprouvé
sur deux porteurs réels de m.1095T>C.

Aucun résultat rendu ne change sur une installation valide. 250 cas de test.

## 0.4.2

**Compte rendu de patient.** La mention « prototype » tombe dès que l'identité
est fournie ; la préindication se lit dans le fichier d'identité ou se passe
par `--contexte`. Sans cette correction, aucun document de patient ne pouvait
sortir du module.

**Portabilité sur une plateforme.** PyPGx tourne dans son
image (`PGX_IMG_PYPGX`), lancée comme les trois autres. Sous Docker, les
conteneurs tournent sous l'identité de l'appelant. Sous Apptainer, un fichier
`.sif` est accepté et son hash tracé. Un verrou posé depuis un autre hôte
n'est jamais repris. Cyrius n'écrit plus dans `/tmp`.

**Qualification d'une installation.** `bench/qualification/` porte un génome
public, son fichier de variants et le rapport de référence ; le mode d'emploi
décrit la mise en service, étape par étape.

**Documentation.** La liste des prélèvements du benchmark est déduite du lot
(`outils/construire_banc.py`) : 256 soumis, 242 analysés. Le README est
resserré sur l'emploi ; les preuves sont dans `doc/VALIDATION.md`, seule source.
Les affirmations périmées sur l'ancien lot de 105 génomes, le profil de
ressources et les comptes de tests sont retirées ou corrigées.

Aucun résultat rendu ne change : chaque correction du module est vérifiée sur
3 génomes contre le lot de validation, 0 écart. 247 cas de test.

## 0.4.1

**OptiType sur `--fils` fils.** La configuration de son image en fixait seize,
que le typage n'occupe pas : à quatre, il rend le même typage dans le même
temps. Seize fils par génome effondraient un lot à six ; il rend désormais 38,8
génomes par heure à froid.

**Recette Nextflow déclarée sur mesure.** Elle réservait seize cœurs au HLA, qui
en occupe un ; l'exécuteur faisait passer les typages un par un. Chaque étage
déclare désormais sa consommation mesurée, transmise au module comme nombre de
fils : 51,4 génomes par heure à froid au lieu de 16,8.

Aucun résultat rendu ne change : 0 écart sur 720 couples gène × génome, trente
génomes distincts. Débit et consommation par étage : `doc/VALIDATION.md` § 3.10.

## 0.4.0

**Un processus par étage.** `--etage` fait tourner les seuls étages nommés.
L'orchestration reste dans le script : ce qui a été validé d'un seul tenant est
ce qui tourne étage par étage. Chaque étage retrouve ses prérequis dans le
dossier de travail — la recevabilité de ces mêmes entrées, un refus antérieur,
le verdict du contrôle qualité — et refuse s'ils manquent. Deux instances d'un
même étage s'excluent, des étages différents tournent ensemble. La recette
Nextflow passe à un processus par étage et a été exécutée.

Sans `--etage`, rien ne change, et c'est mesuré : rendus identiques au lot. Le
gain de temps est d'une minute par génome ; le bénéfice tient à l'allocation par
étage et à la relance ciblée.

**Contrat d'exécution corrigé.** Le code 2 était décrit comme « aucun étage n'a
démarré », ce qui est faux depuis les refus après contrôle qualité.

**Vérification.** 233 cas de test ; mutation testing du découpage : 11
mutants, aucun survivant. Le contrôle du dépôt vérifie désormais la
syntaxe des scripts shell, qu'aucun test n'exécute.

## 0.3.0

**Spécificité à un mélange d'échantillons, mesurée.** Un contaminant injecté de
2 à 30 % dans les lectures d'un hôte : sans conséquence jusqu'à 10 %, le
document change à partir de 20 %, et à 30 % un faux appel unique change un
phénotype. Un indicateur d'ensemble est ajouté — part des hétérozygotes dont
l'allèle mineur est trop peu soutenu — et l'échantillon est refusé au-delà de
35 %, seuil posé sur 229 échantillons purs dont le plus haut est à 31,9 %. Ce
critère arrête un mélange de 30 % et **ne détecte pas celui de 20 %** : un
contrôle de contamination en amont reste nécessaire, et la limite est déclarée.

**Non-régression établie.** 5 génomes repassés sur les mêmes entrées : 60
couples gène × échantillon, **aucun écart** de diplotype, de phénotype ni de
recommandation. Un alignement réduit à 1 % de ses lectures est refusé.
`outils/comparer_rapports.py` rend cette comparaison exécutable, avec un code de
sortie qui en fait un contrôle de non-régression.

**Relecture des traductions outillée.** `outils/fiche_traductions.py` produit
la fiche de relecture des 66 traductions, classée par le nombre de comptes
rendus qui les emploient, avec une colonne de visa. Sur le benchmark, 51 sont rendues
et **aucun texte rendu n'est laissé sans traduction** ; les 15 entrées
inemployées sont listées à part, et leurs causes attendues nommées.

**Ce qui tient lieu de vérité pour ABCG2 et POR.** Faute de matériau de
référence, les deux positions sans vérité sont caractérisées : lues sur 243
génomes sur 243, à 33 × et 53 × de profondeur médiane, et pour ABCG2 — seul des
deux appelé depuis le fichier de variants — **243 génotypes sur 243 concordants
entre deux variant callers indépendants**, avec des hétérozygotes équilibrés. Le
dossier dit aussi ce que ces mesures ne prouvent pas.

**Vérification.** 219 cas de test ; mutation testing de l'indicateur de
mélange : 8 mutants, aucun survivant.

## 0.2.0

**Domaine de validité opposable.** Un génome dont la couverture médiane sur les
positions du périmètre clinique est inférieure à 18 × est refusé : arrêt au
sortir du contrôle qualité, code de sortie 2, aucun compte rendu. Le seuil est
placé par downsampling — 36 exécutions, 9 génomes : toute exécution sans faux
appel mesure 18 × ou plus, toute exécution qui en porte neuf mesure 13 × ou
moins. `--couverture-min 0` désactive ce critère. La couverture mesurée et le seuil
appliqué figurent dans la trace et au pied du compte rendu.

**Indépendance au variant caller, mesurée sur la base entière.** 243
génomes, 103 683 positions comparées en bases et non en indices d'allèles :
99,924 % de concordance, et aucun écart sur un gène rendu depuis le fichier de
variants. La transférabilité du seuil GQ, jusqu'ici mesurée sur 374 positions,
l'est désormais sur toutes : le GQ se déduit des PL, et la déduction est
vérifiée contre le GQ écrit avant d'être utilisée. 0,735 % des positions
changent de décision selon le variant caller ; aucune n'atteint le compte rendu.
Vérifié jusqu'au rendu sur 29 génomes repassés en entier des deux côtés : 232
couples gène × génome, 6 écarts de diplotype, tous une ambiguïté d'un côté
tranchée en l'un de ses propres membres de l'autre, et **aucun écart de
phénotype ni de recommandation**.

**Vérification.** 178 cas de test ; mutation testing du critère : 11
mutants, aucun survivant.

## 0.1.0

Premier état validé sur banc.

**Périmètre.** Treize gènes du sous-ensemble néphrologie et épilepsie du panel
socle RNPGx 2026. CYP2D6 par Cyrius, HLA de classe I par OptiType, MT-RNR1,
BCHE, MTHFR et POR par PyPGx, autres gènes et interprétation par PharmCAT.

**Validation.** 243 génomes publics ; 99,1 % de concordance sur les douze gènes
pour lesquels une vérité existe ; 81 porteurs d'allèle HLA à risque retrouvés
sans faux positif ; typage PyPGx concordant 243/243 avec la mesure
position par position. Répétabilité : 3 exécutions d'un même génome, 29 éléments
comparés, 0 écart. Indépendance au variant caller : 8 711 génotypes
concordants sur 8 720, les 9 écarts en région paralogue déjà traitée à part.
Limites déclarées dans `doc/VALIDATION.md`, dont l'absence de porteur de
MT-RNR1 sur le benchmark — son appel positif est exercé par un contrôle positif synthétique.

**Vérification.** 159 cas de test ; mutation testing : 47 mutants, aucun
survivant. Contrôles d'intégrité du dépôt et hooks Git de validation des
messages et du push. Le catalogue généré se
régénère à l'identique.

**Intégration.** Toutes les dépendances en conteneur, y compris le typeur
complémentaire. Moteur de conteneurs interchangeable, `docker` ou `apptainer`,
vérifié avant tout étage. Contrat d'exécution documenté : codes de sortie,
verrou de concurrence, champ à surveiller. Recette d'ordonnanceur dans
`exemples/`.

**Traçabilité et données personnelles.** La version du module figure dans la
trace d'exécution et au pied du compte rendu. L'identité du patient se lit dans
un fichier et non en argument de ligne de commande. La signature de reprise
couvre la référence, les ressources et l'image du typeur HLA.
