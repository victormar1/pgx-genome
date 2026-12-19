# Validation — état des preuves et protocole de revalidation

Ce document rassemble ce qui a été mesuré, ce qui ne l'a pas été, et ce qui
déclenche une revalidation. Il est destiné à être versé dans un dossier
technique. Chaque chiffre y vient d'une mesure rejouable : `bench/LISEZMOI.md`
dit comment la refaire.

## Synthèse

| | Résultat | § |
|---|---|---|
| Cohorte | 256 génomes publics du 1000 Genomes soumis : 13 refusés à l'entrée, 242 des 243 recevables menés au bout | 3.2 |
| **Exactitude** | **1000 / 1009** sur les dix gènes à vérité GeT-RM ou Sanger ; 100 % sur les huit gènes à allèles étoile | 3.1 |
| **Allèles HLA à risque** | **81 porteurs sur 81 retrouvés, aucun faux positif** | 3.1 |
| **Validation orthogonale** | **211 génomes hors cohorte de réglage**, vérité d'assemblage diploïde : **2 des 3 critères arrêtés d'avance ne sont pas tenus** — borne basse 97,86 % pour 98 % visés, et CYP3A5 `*1/*3` rendu `*1/*1` sur deux génomes | 3.11 |
| Gènes sans vérité GeT-RM | ABCG2 et POR confrontés à une puce de génotypage : 228 / 228 et 204 / 204 | 4.2 |
| **Domaine de validité** | aucun allèle à conséquence clinique perdu jusqu'à 18 × ; neuf faux appels à 11 ×, d'où le refus sous 18 × | 3.4 |
| Changement de variant caller | 103 683 positions, 99,924 % ; aucun écart de phénotype ni de recommandation sur 29 génomes rejoués | 3.5 |
| Répétabilité | trois exécutions d'un même génome, aucun écart | 3.2 |
| Fichier de variants à plusieurs échantillons | 4 génomes lus en fusion, en appel conjoint GATK et DRAGEN, en trio : tables identiques au fichier individuel ou à la colonne extraite à la main ; MT-RNR1 non rendu depuis un appel conjoint | 3.12 |
| Contigs sans préfixe | 10 génomes lus en `1` … `MT` : mêmes tables qu'en `chr1` ; Cyrius identique sur extraction et sur alignement entier | 3.13 |
| Écriture de CYP2D6 | benchmark rejoué en entier, validation orthogonale depuis ses intermédiaires : 13 changent d'écriture, 12 gagnent un phénotype jusque-là indéterminé, aucun autre gène ne bouge | 3.14 |
| Code | 586 cas de test ; 459 mutants, 459 tués | 3.6 |
| Débit | 51 génomes par heure sur 24 cœurs | 3.10 |

**Les trois limites qui engagent une plateforme** : un mélange d'échantillons de
20 % n'est pas détecté et appelle un contrôle de contamination en amont (4.6) ;
le seuil de qualité de génotype n'est mesuré que sur deux variant callers, ce qui
impose de confronter celui de la plateforme (4.3) ; deux des trois variants de
MT-RNR1 n'ont aucun porteur disponible (4.1). Les autres limites sont en § 4.

## 1. Usage prévu

Le module rend un avis pharmacogénétique sur treize gènes du sous-ensemble
néphrologie et épilepsie du panel socle RNPGx 2026, à partir d'un alignement et
d'un fichier de variants **produits en amont par la plateforme**.

| | |
|---|---|
| Entrées | alignement CRAM ou BAM sur GRCh38, fichier de variants d'un ou de plusieurs échantillons, référence indexée ; contigs nommés `chr1` … `chrM` ou `1` … `MT` |
| Sorties | avis structuré (`report.json`), génotype et annotation en tables séparées, compte rendu en français (`CR_<ECH>.pdf`), trace d'exécution (`provenance.json`) |
| Ne fait pas | ni séquençage, ni alignement, ni appel de variants, ni validation biologique |
| Décision finale | un biologiste médical ; le compte rendu porte sa ligne de validation |

## 2. Conditions d'emploi mesurées

| Condition | Valeur | Origine |
|---|---|---|
| Assemblage | GRCh38, la référence ayant servi à l'alignement | contrôlé à l'étage 0 sur la longueur des contigs visés, avec ou sans référence fournie |
| Nommage des contigs | `chr1` … `chrM`, sur lequel porte tout le benchmark ; `1` … `MT`, éprouvé sur 10 génomes, voir 3.13 | relevé à l'étage 0, tracé dans `provenance.json` |
| Profondeur | ≥ 10× par position diagnostique | seuil par défaut |
| Couverture | médiane ≥ 18 × sur les positions du périmètre clinique | 36 exécutions ; **sous le seuil le génome est refusé**, voir 3.4 |
| Pureté de l'échantillon | part d'hétérozygotes déséquilibrés ≤ 35 % | 229 exécutions ; **au-delà l'échantillon est refusé**, voir 3.7 — un mélange de 20 % n'est pas détecté |
| Qualité de génotype | GQ ≥ 20 | seuil par défaut, **voir la limite 4.3** |
| Équilibre allélique | ≥ 0,25 pour un hétérozygote, hors CYP2D6 | mesuré sur 105 génomes |
| Parallélisme en lot | jusqu'à 6 génomes | mesuré de 2 à 6, voir 3.10 ; au-delà, rien n'est mesuré |
| Dossier de sortie | disque local recommandé | 1 361 Mo/s contre 99 sur un disque monté ; les débits de 3.10 sont mesurés sur disque monté, donc minorants |
| Moteur de conteneurs | `docker`, éprouvé sur tout le benchmark ; `apptainer`, éprouvé sur le génome de qualification, voir 4.7 | vérifié avant tout étage ; un moteur ou une image absents sont refusés, non diagnostiqués comme une donnée fautive |
| Identité du patient | fichier, par `--identite` | un argument de ligne de commande est lisible dans la table des processus |

## 3. Preuves disponibles

### 3.1 Exactitude contre vérité indépendante

Génomes publics du 1000 Genomes (jeu haute couverture NYGC, GRCh38), vérité
GeT-RM (CDC) pour les gènes à allèles étoile, typage HLA Sanger (Gourraud
*et al.*, 2014) pour HLA-A et HLA-B. La liste des prélèvements est dans
`bench/echantillons.csv`, déduite du lot par `outils/construire_banc.py`.

| Mesure | Résultat |
|---|---|
| Concordance sur les dix gènes à vérité | **1000 / 1009 = 99,1 %** |
| Gènes à allèles étoile | 100 % sur les huit |
| HLA-A / HLA-B, deux champs | 190 / 194 et 189 / 194 |
| **Allèles HLA à risque** | **81 / 81 porteurs retrouvés, 0 faux positif** |

| Gène | Concordance | | Gène | Concordance |
|---|---|---|---|---|
| CYP2C9 | 92 / 92 | | SLCO1B1 | 65 / 65 |
| CYP2C19 | 93 / 93 | | TPMT | 87 / 87 |
| CYP2D6 | 97 / 97 | | NUDT15 | 6 / 6 |
| CYP3A4 | 101 / 101 | | HLA-A | 190 / 194 |
| CYP3A5 | 80 / 80 | | HLA-B | 189 / 194 |

POR et ABCG2, absents de GeT-RM, sont confrontés à la puce Omni 2.5 du 1000
Genomes : 204 / 204 et 228 / 228 concordants (limite 4.2). MT-RNR1 est traité en
4.1.

<p align="center"><img src="figures/concordance_par_gene.svg" alt="Concordance du module contre la vérité, par gène : 100 % sur les huit gènes à allèles étoile, 97,9 % et 97,4 % sur HLA-A et HLA-B" width="720"></p>

**Allèles HLA à risque.** La cohorte est enrichie en porteurs, surreprésentés
par rapport à leur fréquence en population.

| Allèle | Médicament | Porteurs | Retrouvés |
|---|---|---|---|
| A\*31:01 | carbamazépine | 25 | 25 |
| B\*15:02 | carbamazépine (SJS/NET) | 12 | 12 |
| B\*58:01 | allopurinol | 22 | 22 |
| B\*57:01 | abacavir | 21 | 21 |
| B\*15:11 | carbamazépine | 1 | 1 |

<p align="center"><img src="figures/hla_a_risque.svg" alt="Allèles HLA à risque : 81 porteurs sur 81 retrouvés, 0 faux positif" width="720"></p>

B\*15:11 n'a qu'un porteur dans la cohorte. Les deux autres porteurs que compte
le typage Sanger du 1000 Genomes, HG00581 et NA18570, ont été passés à part,
hors du calcul ci-dessus :

| Prélèvement | HLA-B, module | HLA-B, vérité Sanger | B\*15:11 |
|---|---|---|---|
| HG00581 | \*15:11 / \*40:01 | \*15:11 / \*40:01 | retrouvé |
| NA18570 | \*15:01 / \*15:11 | \*15:01 / \*15:11 | retrouvé |

Soit trois porteurs sur trois. Sur NA18570, HLA-A est rendu \*02:01 / \*02:01
quand la vérité dit \*02:01 / \*02:06 : un écart de second champ de plus dans la
famille A\*02 (4.4).

Les neuf écarts portent tous sur le second champ d'un allèle HLA, sans
conséquence de prescription ; ils sont détaillés en 4.4.

**Couverture des positions diagnostiques** : médiane 99,7 %, minimum 85,3 %. Aux
seuils par défaut, 88 % des couples gène × génome sont complets ; le reste est
rendu « partiel » et signalé comme tel, jamais rabattu sur une référence.

### 3.2 Robustesse de la chaîne

| Mesure | Résultat |
|---|---|
| Génomes soumis | 256 |
| Refus à l'entrée sur alignement non conforme | **13 / 13**, aucun résultat produit : 12 alignements tronqués, 1 sur un autre assemblage |
| Génomes recevables menés au bout | **242 / 243** ; le dernier porte un échec CYP2D6 isolé, signalé comme tel |
| Non-régression entre deux versions | **2 673 diplotypes, 0 écart** |
| Garde-fous de l'étage 4b exercés sur donnée réelle | 5 / 5, chacun refusant le seul gène concerné |
| **Répétabilité** | 3 exécutions indépendantes d'un même génome, **29 éléments comparés, 0 écart** |
| Reprise d'une exécution interrompue | résultat identique ; le typage HLA est réutilisé, 201 s → 2 s |

### 3.3 Typage PyPGx et contre-vérification par un second outil

**Typage PyPGx.** 243 génomes. Aucune vérité externe n'existe pour ces
quatre gènes ; la mesure de référence est le génotype relevé position par
position par le contrôle qualité, sur un chemin technique indépendant — l'un lit
l'alignement et sa profondeur, l'autre le seul fichier de variants.

Le fichier de variants disponible pour le benchmark ne couvrait que les régions de
l'interpréteur : pour les régions des quatre gènes et du complément RNPGx, les
génotypes ont été appelés depuis l'alignement par bcftools et ajoutés au fichier
de la plateforme, qui reste seul sur ses propres régions. Les douze gènes de
l'interpréteur sont donc validés sur les appels de la plateforme (GATK), et
ces quatre gènes sur des appels bcftools. Une plateforme fournit un fichier
couvrant le génome entier, contig mitochondrial compris, et n'a rien à ajouter.

| Gène | Rendus | Non conclusifs | Concordance avec la mesure |
|---|---|---|---|
| MT-RNR1 | 242 / 243 | 1 (contig `chrM` absent du fichier de variants) | aucun porteur dans le lot ; 2 porteurs de m.1095T>C hors lot, voir 4.1 |
| BCHE | 243 / 243 | 0 | 243 / 243 sur ses deux positions |
| MTHFR | 242 / 243 | 1 (hétérozygote déséquilibré, 8 lectures sur 36) | 242 / 242 sur C677T et A1298C |
| POR | 243 / 243 | 0 | 243 / 243 sur `rs1057868` |

Les fréquences alléliques observées rejoignent les valeurs publiées : BCHE
`rs1803274` 0,18 contre 0,20 attendu, MTHFR C677T 0,35 contre 0,33. Le MT-RNR1
non conclusif est le comportement voulu : sans le contig mitochondrial dans le
fichier de variants, le typeur rendrait « référence » — donc « risque normal de
surdité sous aminoside » — sur un gène jamais lu.

Depuis la 0.6.0, les positions définissantes sont jugées par la fonction du
contrôle qualité, profondeur d'appel et équilibre allélique compris. Rejouée sur
les extractions conservées des 243 génomes, la règle change 1 couple gène ×
génome sur 972 : le MTHFR ci-dessus, que le reste du module aurait écarté.

**L'appel positif de MT-RNR1** est éprouvé sur deux porteurs réels de
m.1095T>C (limite 4.1) ; pour m.1555A>G, faute de porteur, il est exercé par un
contrôle positif synthétique. Un fichier de variants portant `m.1555A>G` en homoplasmie
traverse la chaîne entière :
l'étage le type, l'allèle passe en outside call, l'interpréteur rend « risque
augmenté de surdité sous aminoside », **onze recommandations CPIC fortes** sont
générées, et la consigne « éviter les aminosides » figure au compte rendu avec
les onze molécules. Cela valide la chaîne logicielle, **non la détection** :
l'alignement ne porte pas le variant (`outils/cas_construit.py`).

**Contre-vérification par un second outil.** Les gènes à allèles étoile que
PyPGx sait typer ont été appelés en parallèle par PyPGx sur les mêmes entrées,
avec le nombre de copies pour CYP2D6 calibré sur le gène de contrôle VDR. Les
deux outils s'accordent sur **97,2 %** des couples. Contre la vérité GeT-RM, le
module est à **100 % (621 / 621)** et PyPGx à **98,4 % (613 / 623)** ; les écarts
sont à l'avantage du module (CYP2D6, SLCO1B1, NUDT15), qui s'abstient ou tranche
par classe de fonction là où PyPGx force un appel. En sens inverse, PyPGx type
POR — 129 porteurs de `*28` sur 244 — que l'interpréteur ne couvre pas : c'est
ce constat qui en a fait un étage du module.

<p align="center"><img src="figures/module_vs_pypgx.svg" alt="Contre-vérification indépendante : module 100 % (621/621) et PyPGx 98,4 % (613/623) contre GeT-RM, accord inter-outils 97,2 %" width="720"></p>

### 3.4 Domaine de validité en couverture

L'alignement est sous-échantillonné, les variants rappelés depuis l'alignement
réduit — sans quoi seule la mesure de profondeur changerait, pas les génotypes —
puis le module repasse en entier. **9 génomes, 36 exécutions.** Les niveaux sont
des fractions ; la profondeur indiquée est celle que le module mesure lui-même.

| Couverture | Profondeur médiane | Gènes complets | partiels | absents |
|---|---|---|---|---|
| pleine | 34 × | 9,0 | 0,0 | 0,0 |
| 67 % | 24 × | 8,4 | 0,6 | 0,0 |
| 50 % | 17 × | 5,2 | 3,7 | 0,1 |
| 33 % | 11 × | 1,0 | 7,6 | 0,4 |

Un changement de diplotype n'a pas la même portée selon sa nature. Une
abstention et une ambiguïté sont rendues comme telles et ne déclenchent aucune
recommandation ; un appel unique et différent, lui, affirme.

**Dans le périmètre clinique — les treize gènes que le compte rendu restitue :**

| Couverture | Faux | Abstentions | Ambiguïtés |
|---|---|---|---|
| 67 % | **1** | 0 | 0 |
| 50 % | **1** | 1 | 1 |
| 33 % | **9** | 5 | 5 |

**Le seul faux appel à 24 × et à 17 × est le même génome et le même gène** :
HLA-B rendu `*45:04/*57:01` au lieu de `*45:01/*57:01`. C'est un second champ,
et **l'allèle à risque `*57:01` est préservé** — la faiblesse déjà déclarée en
4.4, devenue visible quand la couverture baisse, et sans conséquence de
prescription.

**À 11 ×, neuf faux appels apparaissent**, dont huit de la même forme : un
allèle variant lu comme référence.

| Génome | Gène | Pleine couverture | À 11 × |
|---|---|---|---|
| HG00101, HG00142 | CYP3A5 | `*3/*3` | `*1/*1` |
| HG00131 | CYP3A5 | `*1/*3` | `*1/*1` |
| HG00111 | CYP3A4 | `*1/*22` | `*1/*1` |
| HG00122 | CYP3A4 | `*1/*10` | `*1/*1` |
| HG00122 | SLCO1B1 | `*1/*20` | `*1/*1` |
| HG00131 | SLCO1B1 | `*1/*14` | `*1/*1` |
| HG00118 | CYP2D6 | `*1/*41` | `*34/*119` |

La conséquence est vérifiée jusqu'à la conduite à tenir, et non supposée :

| Couverture | CYP3A5 | Phénotype | Conduite pour le tacrolimus |
|---|---|---|---|
| 34 × | `*3/*3` | métaboliseur lent | dose standard |
| 11 × | `*1/*1` | métaboliseur normal | **augmenter la dose initiale de 1,5 à 2 fois** |

À 11 ×, le compte rendu recommanderait donc de doubler la dose de tacrolimus
chez un patient qui est en réalité métaboliseur lent. Deux génomes sur neuf.

**À la couverture du benchmark, en revanche, le masquage n'a aucune conséquence
clinique.** Mesure directe : pour chaque gène du périmètre portant une position
masquée, l'interpréteur a été relancé sur le fichier non masqué, les appels
externes fournis des deux côtés.

| Mesure | n |
|---|---|
| Couples gène × génome avec une position masquée | 35 |
| Diplotype inchangé | 25 |
| Devenu une ambiguïté **contenant** l'appel non masqué | 9 |
| Devenu un appel unique différent | **1** |

Les neuf ambiguïtés sont le garde-fou qui fonctionne : la position masquée
aurait discriminé, et le module refuse de choisir — un gène ambigu ne déclenche
aucune recommandation. Le seul appel différent, SLCO1B1 `*1/*1` au lieu de
`*1/*37`, porte **le même phénotype, fonction normale, et les sept mêmes
recommandations de statines**.

**Conséquence : le domaine de validité s'arrête au niveau 50 %**, qui mesure
18 × sur les positions du périmètre clinique et 17 × sur le panel entier.
Jusque-là, aucun allèle à conséquence clinique n'est perdu.

**Le module refuse un génome hors de ce domaine.** Le contrôle qualité mesure la
couverture médiane des positions du périmètre sur l'alignement ; sous le seuil,
le génome est refusé — code de sortie 2, aucun document produit. Le refus plutôt
que l'avertissement : rien, dans le compte rendu, ne distinguerait un appel
fondé sur une position lue d'un appel fondé sur une position supposée.

Le seuil est placé par la mesure, sur les mêmes 36 exécutions :

| Niveau | Couverture médiane du périmètre | Faux appels | Porte |
|---|---|---|---|
| pleine | 35 à 40 × | 0 | accepté |
| 67 % | 24 à 28 × | 1, sans conséquence de prescription | accepté |
| 50 % | 18 à 21 × | 1, le même | accepté |
| 33 % | 11 à 13 × | **9** | **refusé, 9 sur 9** |

Tout seuil de 14 à 18 × sépare identiquement les deux groupes. **18 × est
retenu** : c'est le point le plus bas réellement mesuré, et le seuil
n'extrapole donc pas sous lui. `--couverture-min 0` désactive le critère ; la
couverture mesurée et le seuil appliqué figurent dans la trace et sur le compte
rendu.

<p align="center"><img src="figures/domaine_couverture.svg" alt="Domaine de validité en couverture : aucun faux appel jusqu'à 18 fois, neuf faux appels à 11 fois, seuil de refus à 18 fois" width="720"></p>

Hors périmètre, l'interpréteur rend dix autres gènes, mesurés mais non
rapportés : ils accusent un faux appel à 17 × et treize à 11 ×. Ces changements
n'atteignent pas le compte rendu, et c'est une raison de plus de ne pas les
rapporter.

**Ce que ces faux appels enseignent sur le mécanisme.** Les positions fautives
avaient bien été écartées par le contrôle qualité, qui écrit `./.` pour dire
qu'il ne leur fait pas confiance. Mais le préprocesseur de l'interpréteur
**supprime l'enregistrement**, et l'interpréteur suppose alors la référence.
Réinjecter le `./.` après le prétraitement ne change rien : l'interpréteur
l'ignore. Et `--absent-to-ref` ne peut pas être retiré — sans lui, 15 gènes sur
23 sortent indéterminés, parce que l'interpréteur a besoin de bien plus de
positions que les 1 226 mesurées par le module.

**Il n'existe donc aucun canal, par cette interface, pour signaler à
l'interpréteur qu'une position précise n'est pas fiable.** Le module ne peut
agir que dans son propre rendu : il déclare le gène « partiel » et affiche la
proportion de positions perdues. Un gène dont une part notable des positions
manque ne doit pas fonder une décision de posologie.

### 3.5 Indépendance au variant caller

**243 génomes**, mêmes alignements, mêmes positions, appel par le variant caller de
la plateforme (GATK) et par bcftools. Les génotypes sont comparés en bases et
non en indices d'allèles : les deux fichiers n'ont pas la même liste d'ALT, et
comparer les indices fabriquerait des désaccords qui n'en sont pas.

| Mesure | Résultat |
|---|---|
| Concordance des génotypes | **103 604 / 103 683 = 99,924 %** |
| Localisation des 79 écarts | CYP2D6 (59) ; CYP4F2 (18) ; NAT2 (1) ; CYP2B6 (1) |
| Écarts sur un gène rendu depuis le fichier de variants | **0** |

Les régions concernées sont les régions paralogues du périmètre, déjà
traitées à part : CYP2D6 est appelé par un outil dédié sur l'alignement
complet, les autres sont hors périmètre clinique. Les écarts ne sont pas
dispersés : `rs3915951` (CYP2D6) chez 26 génomes ; `rs1058172` (CYP2D6) chez 16 génomes ; `rs4020346` (CYP4F2) chez 15 génomes.

**Le seuil GQ ≥ 20 prend-il la même décision ?** bcftools n'écrit un GQ que sur
une quinzaine de positions par génome. Le GQ étant l'écart entre la deuxième
meilleure vraisemblance et la meilleure, il se déduit des PL, que `mpileup`
produit sur **toutes** les positions. La déduction est vérifiée avant d'être
utilisée :

| Côté | Positions | GQ déduit égal au GQ écrit | Même décision au seuil |
|---|---|---|---|
| plateforme, ses propres PL | 106 358 | **99,99 %** | — |
| bcftools, PL de `mpileup` contre GQ de l'appel | 4 269 | 71,98 % | **99,91 %** |

Le GQ déduit n'est pas numériquement identique au GQ écrit par bcftools —
le variant caller y ajoute son a priori — mais il prend la même décision au seuil. La
mesure passe ainsi de 374 à **103 683 positions**.

| Plateforme | bcftools | n | part |
|---|---|---|---|
| retenue | retenue | 102 872 | 99,218 % |
| écartée | retenue | 719 | 0,693 % |
| écartée | écartée | 49 | 0,047 % |
| retenue | écartée | 43 | 0,041 % |

**762 positions sur 103 683 changent de décision, soit 0,735 %.** Elles se
concentrent sur CYP2B6 (477) ; SLCO1B1 (151) ; CYP2D6 (86).

Une bascule ne change le rendu que si l'un des deux variant callers lit un **variant**
à cette position : une position écartée est supprimée par le prétraitement et
l'interpréteur suppose alors la référence, donc une référence retenue d'un
côté et écartée de l'autre donne le même résultat. Le critère porte sur les
deux génotypes : dans un sens le module verrait un allèle qu'il ne voyait pas,
dans l'autre il en perdrait un.

**42 bascules sur 762 portent un variant, et toutes sur
CYP2D6 et CYP4F2 — appelés hors du fichier de variants ou hors
périmètre. Aucune n'atteint donc le compte rendu.** Sur SLCO1B1, où se
concentrent 151 bascules, aucune ne porte un variant : `rs71581941` est une
position où le variant caller de la plateforme n'a aucune confiance et où l'autre lit
une référence, ce que l'interpréteur suppose de toute façon.

**Vérification sur le rendu, et non sur la seule position.** 29 génomes passés
en entier des deux côtés, 232 couples gène × génome sur les huit gènes que
le variant caller peut atteindre.

| Niveau | Identique | Différent |
|---|---|---|
| diplotype | 226 | **6** |
| phénotype | 232 | **0** |
| recommandations | 232 | **0** |

Les six écarts sont tous sur SLCO1B1 et tous de la même forme : le fichier de la
plateforme donne une **ambiguïté** (`*1/*15;*1/*45`) là où celui de bcftools
tranche pour **un membre de cette même ambiguïté** (`*1/*15`). Vérifié les six
fois : aucun appel ne sort de l'ensemble proposé par l'autre côté. C'est
`rs71581941` — sans confiance chez le variant caller de la plateforme, donc masquée, et
le module refuse alors de choisir ; lue avec confiance par l'autre, elle
discrimine.

Le sens de l'écart mérite d'être noté : sur le fichier de la plateforme, le
module est **plus prudent, pas moins juste**. Le phénotype et les
recommandations sont identiques dans les six cas.

Ces six écarts n'apparaissent pas sous 29 génomes : un échantillon de 9 en donne
72 couples sur 72 identiques. La vérification demande donc cet effectif.

**Ce que la comparaison ne couvre pas.** 2 190 positions, environ 9 par génome, portent une référence différente d'un fichier à l'autre — des indels ancrés sur une autre base — et sont hors comparaison : c'est là que deux variant callers divergent le plus. 350 positions portent plusieurs enregistrements, et c'est l'enregistrement appelé qui est retenu, comme à l'étage de contrôle.

### 3.6 Vérification du code

| Mesure | Résultat |
|---|---|
| Cas de test | 586 |
| Mutation testing, cumulé sur les versions | **459 mutants, 459 tués, 0 survivant** |
| Contrôles d'intégrité du dépôt | 6 mutants, 6 tués |
| Reproductibilité du catalogue généré | 3 régénérations, **même hash**, égal à celui du fichier livré |

En 0.6.4, les 31 défauts réintroduits un par un dans des copies isolées
ont fait échouer les assertions attendues. Ils portent sur la reprise,
les fichiers livrés, les contigs, les allèles et le bilan de lot.

Ces contrôles valent par ce qu'ils attrapent, et deux défauts leur doivent
d'avoir été vus plutôt que relus : un générateur de ressource non déterministe,
et une reprise qui réutilisait un typage HLA sans vérifier l'image qui l'avait
produit.

### 3.7 Spécificité à un mélange d'échantillons

Deux génomes du benchmark, choisis parce qu'ils diffèrent sur **les huit gènes**
rendus depuis le fichier de variants. Les lectures du contaminant sont injectées
dans celles de l'hôte à fraction croissante, sous une seule identité — une
contamination réelle précède le séquençage. Témoin : le mélange à 0 %, même
chaîne.

| Contaminant | Faux hétérozygotes | Diplotype changé | Document rendu |
|---|---|---|---|
| 0 à 10 % | 0 à 1 | 0 | **identique** |
| 20 % | 5 | 1 | ABCG2 `Unknown/Unknown`, **le module s'abstient** ; la rosuvastatine apparaît |
| 30 % | 10 | 1 | ABCG2 `G/T` au lieu de `T/T`, **faux appel unique** ; phénotype différent |

**En deçà de 10 %, aucune conséquence.** À 20 %, le garde-fou d'équilibre
allélique se déclenche et le gène sort indéterminé — mais une recommandation
apparaît au document, qui ne s'y trouve pas pour l'échantillon pur. À 30 %, le
garde-fou est défait : la fraction de l'allèle mineur ressemble à celle d'un
hétérozygote vrai, et le module rend un appel unique faux.

**Un garde-fou par position ne peut donc pas suffire**, et un indicateur
d'ensemble est ajouté : la part des hétérozygotes appelés dont l'allèle mineur
est soutenu par moins de 30 % des lectures.

| Mesure | Part déséquilibrée |
|---|---|
| 229 exécutions du lot, échantillons purs | médiane 7,7 %, 99ᵉ centile 22,5 %, **maximum 31,9 %** |
| mélange à 10 % | 12,5 % |
| mélange à 20 % | 25,0 % |
| mélange à 30 % | **41,5 %** |

Le seuil est posé à **35 %** : il laisse passer les 229 échantillons purs avec
de la marge et arrête le mélange à 30 %. Le témoin, appelé par bcftools quand le
lot l'est par GATK, mesure 7,7 % — exactement la médiane du lot : le variant caller ne
déplace pas l'indicateur, et les deux mesures se comparent.

**Ce que le critère ne voit pas.** Le mélange à 20 % mesure
25,0 %, dans l'étendue des échantillons purs. Ce n'est pas un réglage à affiner :
sur la quarantaine de positions hétérozygotes que l'étage lit, les quatre
statistiques essayées — part déséquilibrée, fraction médiane, premier quartile,
fraction moyenne — placent toutes le mélange à 20 % à l'intérieur de la
distribution des 229 échantillons purs. L'information n'y est pas.

**La détection d'un mélange reste donc à faire en amont**, sur le génome entier,
par l'outil de la plateforme. Le critère du module arrête un mélange grossier ;
elle ne remplace pas ce contrôle, et le déclarer autrement donnerait une fausse
assurance.

Réserve : un seul couple hôte–contaminant, non apparentés. Un contaminant
apparenté partage davantage de génotypes et produirait un indicateur plus bas à
fraction égale.

### 3.8 Non-régression

Chaque changement qui ne devrait pas modifier un résultat rendu est vérifié par
le rejeu de génomes du lot sur **les mêmes entrées**, comparé aux rapports
conservés par `outils/comparer_rapports.py` — diplotype, phénotype,
recommandations, typage PyPGx ; un génome repassé sans rapport est un écart. « Ne devrait
pas » n'est pas une mesure.

| Changement | Génomes | Couples gène × génome | Écarts |
|---|---|---|---|
| Portes de couverture et de mélange, couverture au compte rendu | 5 | 60 | **0** |
| Exécution étage par étage, recette Nextflow (3.9) | 30 | 720 | **0** |
| Déclaration de la mémoire par étage | 3 | 36 | **0** |
| Conteneurs sous l'identité de l'appelant, typeur dans son image, verrou par hôte | 3 | 36 | **0** |
| Refonte de l'orchestration, jugement unique du contrôle qualité et garde-fous du rendu (0.6.0) | 5 | 60, et 20 de typage PyPGx | **0** |
| Lecture d'un individu dans un fichier à plusieurs, filtre du site réservé au porteur (0.6.1) | 4 | 60 | **0** |
| Lecture des contigs sans préfixe, contrôle d'assemblage sur la longueur (0.6.2) | 32 | 384, et 128 de typage PyPGx | **0** |
| Écriture des haplotypes de CYP2D6 (0.6.3) | 454 | 5 448, et 1 816 de typage PyPGx | 13 attendus, sur CYP2D6 seul (3.14) ; **0** ailleurs |
| Contrôle d'entrée, reprise et export des variants (0.6.4) | 454 | 5 448, et 1 816 de typage PyPGx | **0** sur les rapports et les typages. Les allèles du TSV sont contrôlés séparément. |

La cinquième ligne compare la 0.6.0 à la 0.5.5 sur les mêmes entrées : lot, puis
un génome étage par étage, en reprise et par la recette Nextflow, sans écart. Le
comparateur lit le rapport de l'interpréteur et le typage PyPGx, non le document
rendu : le texte des 5 comptes rendus a donc été comparé à part. Quatre ne
diffèrent que par le numéro de version ; le cinquième gagne le nom de la
fluvastatine, que la 0.5.5 omettait pour une statine prescrite seule — 49 génomes
du benchmark sur 243 sont dans ce cas.

La ligne de la 0.6.1 rejoue le fichier individuel de quatre génomes et compare
les trois tables rendues et le jugement de chaque position. Le filtre du site ne
pouvait rien y changer : aucune des 665 exécutions des deux benchmarks ne porte
de position écartée pour ce motif.

La ligne de la 0.6.2 rejoue 45 prélèvements du lot sur leurs entrées : un génome
analysé sur huit, les 13 refus et l'échec de CYP2D6. Les 13 refus et l'échec se
reproduisent, et la fiche de performance contre les vérités rend les mêmes
appels et les mêmes écarts que sur le lot conservé. Seul le motif d'un refus
change : l'alignement refusé pour trois contigs absents l'est maintenant pour ce
qu'il est, un GRCh37, dont le chromosome 1 mesure 249 250 621 bases.

**Rejeu de la 0.6.4.** Sur les 243 génomes recevables du benchmark et les 211
du bras A de HPRC, le contrôle qualité est rejoué depuis les VCF filtrés et
les profondeurs conservées. Les VCF qualifiés décompressés et les appels
externes sont identiques à ceux de la 0.6.3. Les typages et le VCF prétraité
sont donc repris pour relancer PharmCAT, le PDF et les trois tables. Le
comparateur ne relève aucun changement de diplotype, de phénotype ou de
recommandation. Les tables de génotypes et d'annotations ainsi que la
confrontation aux vérités HPRC sont identiques octet pour octet.
Le texte extrait des 454 PDF ne diffère que par la date et la version du
module. Les 454 blocs de médicaments sont inchangés.

| Export vérifié contre le VCF source | Lignes | Allèles corrigés |
|---|---:|---:|
| Benchmark | 1 766 | 24 |
| HPRC, bras A | 1 435 | 6 |
| Ensemble | 3 201 | 30 |

Sur les 278 lignes modifiées, 247 changent la liste des allèles alternatifs
sans changer le génotype, une reprend l'ordre des deux allèles non phasés et
30 corrigent les allèles portés (27 NUDT15, 2 TPMT, 1 CYP3A4). Les 3 201
triplets référence, allèles alternatifs et génotype concordent avec la ligne
source. Les seuils de qualité et le périmètre restent inchangés.

**Depuis les CRAM.** Sur les 256 entrées du banc, le contrôle de recevabilité
retrouve les 243 acceptations et les 13 refus de la 0.6.3. Le génome de
qualification retrouve ses 12 résultats et ses 4 typages complémentaires.
Deux copies du VCF, l'une privée du chromosome 7
et l'autre déclarant une longueur incompatible avec GRCh38 sur le chromosome 1,
sont refusées à l'entrée sans rapport. Le lot ciblé de 18 génomes reproduit
les 13 refus, l'échec de CYP2D6 et les 4 réussites attendues. Les 18 lignes
figurent au bilan et le code du lot vaut 1. Les 5 rapports produits et les
15 tables concordent avec le rejeu. Seule la recevabilité a été rejouée
depuis les alignements pour les 256 entrées du banc.

**Environnement du rejeu.** Le banc monte les données PyPGx 0.25.0
(`746861c`) avec le typeur 0.27.0 et utilise Cyrius `7c060db`. Les images
n'ont pas changé. Pour PyPGx, construit localement, l'empreinte est celle de
l'image locale.

| Image | SHA-256 |
|---|---|
| bcftools 1.24 | `a3e0d3007ffe325c409b398f660840a3e7574d076219c6e82fc994ced87d47c3` |
| PharmCAT 3.4.0 | `bc498d55c33094002bd7e14221a6b3fcd7243a587675369bc1a5ecf6ac0e5319` |
| OptiType 1.3.5 | `58df597bc629ff3dccde13cf59a4de5935b971421f6b7a61dc96b50e2d75e9b1` |
| PyPGx 0.27.0 | `46358853f8fa48a95f1422a724ca4dacc83b92022f359cbc9d06c47a15bcb226` |

**Contrôles de reprise.** La lecture de trois PDF avec identités fictives
confirme le remplacement de l'identité à chemin constant. Avec Nextflow
25.04.6 en local et les doublures du dépôt, une relance après suppression
du PDF le recrée. Un doublon, une entrée absente et un lot entièrement
refusé restent visibles au bilan et entraînent un code non nul.

**Témoin négatif.** Un alignement réduit à 1 % de ses lectures est refusé par le
critère de couverture, sans compte rendu : un échantillon presque vide ne ressort
pas avec une réserve, il ressort refusé.

### 3.9 Exécution étage par étage

`--etage` fait tourner chaque étage seul, pour qu'un ordonnanceur alloue ses
ressources étage par étage et relance un étage sans rejouer les autres. C'est le
même code que l'exécution complète ; il est éprouvé sur génomes réels.

| Épreuve | Résultat |
|---|---|
| Exécution complète, contre le lot | **0 écart** sur 12 couples gène × génome |
| Étage par étage, CYP2D6, HLA et typage PyPGx en parallèle | **0 écart**, réussite complète |
| Recette Nextflow, deux génomes | **0 écart** sur 24 couples |
| Recette Nextflow, lots de dix génomes, à froid et déjà lus | **0 écart** sur 240 couples |
| Recette Nextflow, génome de qualification, typeur en image, sous Docker et sous Apptainer | **0 écart** sur 12 couples, dans les deux cas |
| Refus : dossier sans recevabilité, entrées changées, génome refusé en amont, étage déjà en cours | **7 codes sur 7** attendus |
| Verrou posé depuis un autre hôte | jamais repris, code 3 ; repris sur le même hôte si son processus est mort |
| Recette Nextflow, alignement tronqué | refusé, sorti de la chaîne, porté au bilan |
| Table d'états écrite par trois étages simultanés | aucune ligne entrelacée |
| Mutation testing | 11 mutants, aucun survivant |

Sur un génome seul, le gain de temps est modeste : les trois étages
indépendants sont bornés par le typage HLA, et le trio passe de 269 à 212
secondes. Sur un lot, la recette mène plus de génomes de front que le lanceur
de lot ; voir 3.10.

### 3.10 Débit et mémoire

Mesuré sur une machine de vingt-quatre cœurs, disque dur monté sous WSL2, sur
des lots de dix génomes. À froid : des génomes qu'aucun essai n'avait lus. Déjà
lus : les mêmes dix génomes pour tous les modes, ce qui retire le cache disque
de la comparaison.

| Mode | À froid | Déjà lus |
|---|---|---|
| Recette Nextflow, exécuteur local | **51,4 génomes/h** | 55,6 |
| Lot à 6 | 38,8 | 51,5 |
| Lot à 4, réglage par défaut | — | 39,0 |
| Lot à 2 | — | 23,7 |

Chaque passage rend les mêmes diplotypes, phénotypes et recommandations que le
lot de référence : **0 écart sur 720 couples** gène × génome.

Un génome coûte 351 secondes de processeur pour 270 secondes de durée, soit 1,3
cœur en moyenne ; le typage HLA en occupe 1,1 pendant 145 secondes. Le débit
tient donc au nombre de génomes menés de front, et cette machine est bornée par son
disque : à froid, la recette n'occupe que 5,8 cœurs sur 24.

**Le nombre de fils du typage HLA se règle, et quatre suffisent.** La
configuration de l'image d'OptiType en fixe seize, que le typage n'occupe pas. À
quatre fils, il rend le même typage sur 10 génomes sur 10, dans le même temps à
2 secondes près, avec 18 % de processeur en moins ; le module lui passe donc
`--fils`. Éprouvé sur trente génomes distincts, sans un écart de rendu.

**Mémoire.** Mesurée étage par étage sur trois génomes, dont le pire cas des 242
du lot de validation : le plus de lectures HLA (234 Mo contre 154 en médiane)
et la plus forte couverture (57 × contre 35 ×). La recette déclare la pointe
avec une marge de moitié au moins, ou la borne que l'outil se fixe lui-même :

| Processus | Pointe | Déclaré | Fondement |
|---|---|---|---|
| ouverture | 0,9 Go | 2 Go | samtools trie sur 768 Mo par fil au plus |
| contrôle qualité | 0,1 Go | 1 Go | |
| CYP2D6 | 0,65 Go | 1 Go | |
| HLA | 1,9 Go | 3 Go | typage identique sous 3 Go, sur les deux génomes les plus gourmands |
| typage PyPGx | 0,7 Go | 3 Go | PyPGx lance Beagle avec un tas de 2 Go |
| interprétation | 1,6 Go | 2 Go | PharmCAT rend le même avis sous 1 Go, et échoue sous 512 Mo |

Ainsi déclarée, la recette rend sur ces trois génomes les mêmes 36 couples que
le lot de validation. Sous Docker, les conteneurs échappent à la mémoire
réservée à la tâche ; sous Apptainer, ils y restent tenus.

### 3.11 Validation orthogonale hors cohorte de réglage

**211 génomes HPRC Release 2**, aucun dans la cohorte de réglage. La vérité
vient d'assemblages diploïdes en lecture longue. Deux bras, mêmes alignements :
VCF GATK (bras A) et DRAGEN 3.7.6 (bras B). Le protocole, préenregistré, est
dans `bench/orthogonale/protocole.md`.

Le benchmark a tourné sous la 0.5.5. Rejoué sous la 0.6.0 sur ses entrées
conservées, il ne change sur aucun des 422 passages : même VCF qualifié, mêmes
gènes recevables au typage complémentaire.

**Deux des trois critères d'acceptation ne sont pas tenus.**

| Critère, arrêté avant tout résultat | Bras A | Bras B |
|---|---|---|
| borne basse de l'IC à 95 % au moins égale à 98 % | **non tenu** — 97,86 % | **non tenu** — 97,95 % |
| aucun allèle HLA à risque manqué | tenu — 39 / 39 | tenu — 39 / 39 |
| aucun allèle sans fonction rendu en fonction normale | **non tenu** — 2 couples | **non tenu** — 1 couple |

Le troisième échoue sur CYP3A5, `*1/*3` rendu `*1/*1` : le module n'est pas
qualifié par ce benchmark sur ce gène. Les mesures de phénotype et hors
abstentions ci-dessous n'ont pas été arrêtées d'avance et ne lèvent pas ce
verdict.

| Mesure | Bras A | Bras B |
|---|---|---|
| **Diplotype**, 12 gènes | **2492 / 2532 = 98,42 %** [97,86 ; 98,84] | 2494 / 2532 = 98,50 % [97,95 ; 98,90] |
| Diplotype, hors les 4 abstentions | 2492 / 2528 = 98,58 % | 2494 / 2528 = 98,66 % |
| Phénotype, 8 gènes | 1682 / 1688 = 99,64 % | 1684 / 1688 = 99,76 % |
| Désaccords de phénotype qui changeraient une conduite | 4 / 1688 | 2 / 1688 |
| Allèles HLA à risque | 39 porteurs sur 39, 0 à tort | identique |
| Génomes sans écart sur les 12 gènes | 174 / 211 | 176 / 211 |

<p align="center"><img src="figures/concordance_hprc_par_gene.svg" alt="Concordance par gène sur 211 génomes hors cohorte de réglage : 100 % sur ABCG2, CYP2C9, CYP2C19, CYP3A4, NUDT15 et TPMT, 99,53 % sur POR, 99,05 % sur SLCO1B1, 98,58 % sur CYP3A5, 96,21 % sur HLA-A et HLA-B, 91,47 % sur CYP2D6" width="720"></p>

Les 40 écarts du bras A :

| Nature | Nombre | Gènes |
|---|---|---|
| Abstention | 4 | CYP2D6 |
| Discordance franche | 25 | HLA 16, CYP2D6 5, CYP3A5 3, POR 1 |
| Mêmes variants, autre répartition | 8 | CYP2D6 7, SLCO1B1 1 |
| Allèle de vérité hors des tables de l'outil | 3 | CYP2D6 2, SLCO1B1 1 |

<p align="center"><img src="figures/ecarts_hprc_nature.svg" alt="Décomposition des quarante écarts de diplotype du bras A : 25 discordances franches, 8 portant les mêmes variants autrement répartis, 4 abstentions, 3 dont l'allèle de vérité est hors des tables ; CYP2D6 en porte 18 dont 5 franches, HLA-A et HLA-B 8 franches chacun, CYP3A5 3, SLCO1B1 2, POR 1" width="720"></p>

Les 5 discordances CYP2D6 sont des allèles rares rendus par leur parent ; leur
fonction n'est pas établie ici. Les 16 du HLA sont 11 écarts de second champ et
5 erreurs de structure. Aucune ne touche un allèle à risque.

<p align="center"><img src="figures/hla_a_risque_hprc.svg" alt="Allèles HLA à risque sur 211 génomes hors cohorte de réglage : A*31:01 13 porteurs sur 13, B*58:01 10 sur 10, B*57:01 10 sur 10, B*15:02 6 sur 6, soit 39 sur 39 et aucun faux positif" width="720"></p>

Le bras B corrige deux couples et n'en casse aucun : McNemar exact bilatéral
p = 0,50. La mesure ne permet pas de préférer un variant caller à l'autre.

**Non couvert.** Le phénotype de CYP2D6, HLA-A, HLA-B et POR, faute d'appel
extérieur dans la vérité ; MT-RNR1, absent des assemblages.

### 3.12 Fichier de variants à plusieurs échantillons

Quatre génomes du 1000 Genomes, lus chacun dans son fichier individuel puis dans
cinq fichiers réels à plusieurs échantillons. Exécutions complètes ; la
comparaison porte sur les trois tables rendues et sur le jugement de chaque
position par le contrôle qualité.

| Fichier à plusieurs échantillons | Témoin | Génomes | Écarts |
|---|---|---|---|
| Fusion de 4 fichiers individuels DRAGEN (`bcftools merge`) | fichier individuel | 4 | **0** |
| Même fusion, absents ramenés à la référence | fichier individuel | 4 | **0** |
| Appel conjoint GATK filtré par VQSR, 215 génomes | colonne extraite à la main (`bcftools view -s`) | 4 | **0** |
| Appel conjoint DRAGEN 4.2.7, 215 génomes | colonne extraite à la main | 4 | **0** |
| Trio DRAGEN 4.2.7, appel de pedigree | fichier individuel | 1 | **0** sur les tables ; 10 positions jugées sur la ligne du trio |

Ce que la forme du fichier change, pour le même individu et à diplotype égal :

| Fichier | Réserves propres à ce fichier | MT-RNR1 |
|---|---|---|
| Fusion, trio DRAGEN | aucune | comme le fichier individuel |
| Appel conjoint GATK | SLCO1B1, 4 génomes sur 4 ; aucune dans le trio qui en est tiré | non rendu, 4 sur 4 : le fichier ne porte pas le contig mitochondrial |
| Appel conjoint DRAGEN | SLCO1B1, 3 sur 4 ; TPMT, 2 sur 4 | non rendu, 4 sur 4 : ses lignes de référence mitochondriales n'ont pas de qualité de génotype |

Un appel conjoint donne à l'individu une ligne à chaque site où un autre varie.
Ces réserves viennent de lignes où il est à la référence et que l'appelant note
d'une qualité insuffisante : une position de SLCO1B1 a une qualité médiane de 6
sur 213 références.

| Ce que retire ou retient l'extraction | Mesure, par génome |
|---|---|
| Lignes sans valeur retirées d'une fusion, positions visées | 55 à 71 |
| Lignes allégées des allèles d'un autre, sans lectures | 2 à 4 ; 12 à 16 sur les régions du typeur |
| Sites filtrés où l'individu est à la référence, appel conjoint GATK | 12 à 14, jugés sur sa qualité et ses lectures : 11 à 13 retenus |
| Génotypes porteurs filtrés par individu (`FT`) et de qualité suffisante, appel conjoint DRAGEN | 0 sur 79 303, tous individus |

Le filtre par individu de DRAGEN n'est pas lu : les 73 génotypes porteurs qu'il
marque hors du contig mitochondrial sont déjà écartés par leur qualité.

Refus et modes d'exécution, sur ces mêmes fichiers :

| Épreuve | Résultat |
|---|---|
| Nom absent d'un fichier de 215 | refusé ; le journal donne les 20 premiers noms et leur nombre |
| Alignement de l'enfant, colonne du père demandée (trio) | refusé |
| Onze étages lancés un à un (trio) | mêmes tables que l'exécution d'un seul tenant |
| `--reprise`, `--si-incomplet` | mêmes tables et tranche réutilisée. Un prototype complet vérifié est sauté. |
| Lot de 4 lignes sur le même fichier | 4 sur 4, mêmes tables ; relancé, 4 sautés |
| Recette Nextflow, 2 génomes sur le même fichier | mêmes tables |
| Apptainer, appel conjoint DRAGEN, 1 génome | mêmes tables que sous Docker |

### 3.13 Contigs sans préfixe

Dix génomes du 1000 Genomes, choisis pour leur CYP2D6 : délétion du gène,
duplications, hybrides `*68`, `*36` et `*13`. Chacun est lu sous son nommage
d'origine, `chr1`, puis sous le nommage `1` … `MT` : mêmes lectures et mêmes
variants, seuls les noms des contigs changent.

**Cyrius sur extraction.** Devant un alignement sans préfixe, Cyrius ne lit plus
l'alignement entier mais une extraction de ses régions. Les deux lectures sont
comparées sous le même nommage, ce qui isole l'effet de l'extraction.

| Mesure | Résultat |
|---|---|
| Diplotype, filtre, nombre de copies et comptes de lectures par variant (`x.tsv`, `x.json`) | **identiques, 10 génomes sur 10** |
| Diplotypes couverts | `*1/*5`, `*5/*68+*4`, `*3/*68+*4`, `*10/*10x2`, `*2x2/*29`, `*36+*10/*36+*10`, `*1/*36+*36+*10`, `*1+*90/*36+*10`, `*13+*2/*1`, `*15/*17` |
| Taille de l'extraction | 75 à 90 Mo |

**Chaîne entière.** Exécutions complètes, typage PyPGx compris. Le témoin est
l'exécution du même génome depuis ses entrées préfixées.

| Entrées sans préfixe | Génomes | Fichiers comparés au témoin | Écarts |
|---|---|---|---|
| BAM restreint aux régions lues, sans référence fournie ; VCF renommé | 10 | 15 par génome | **0** |
| CRAM entier renommé, avec sa référence renommée ; VCF renommé | 2 | 15 par génome | **0** |

Quatorze fichiers sont identiques octet pour octet : les trois tables rendues,
le jugement de chaque position, le périmètre, la profondeur, le verdict du
contrôle qualité, les appels externes, les typages HLA et PyPGx, le diplotype de
CYP2D6, et les enregistrements des fichiers de variants filtré, qualifié et
remis au typeur. Le quinzième, le rapport de l'interpréteur, ne diffère que par
ses deux horodatages, sur 27 000 à 31 000 champs. Le texte des comptes rendus
n'a pas été comparé : il se compose du rapport, du périmètre et du typage
PyPGx, tous identiques.

| Épreuve | Résultat |
|---|---|
| Entrées préfixées des dix génomes, contre les rapports conservés du lot | **0 écart** sur 120 couples gène × génome et 40 de typage PyPGx |
| 45 prélèvements du lot rejoués sur leurs entrées (3.8) | **0 écart** sur 384 couples et 128 de typage PyPGx ; 13 refus sur 13 et l'échec reproduits |
| Alignement GRCh37 réel, nommé `chr1`, du lot | refusé sur la longueur de ses contigs |
| Génome de qualification, entrées préfixées | **0 écart** sur 12 couples |
| `provenance.json`, entrées sans préfixe | 25 contigs renommés pour l'alignement, 17 pour le fichier de variants |
| Alignement d'un autre assemblage, nommé `1` ou `chr1`, avec ou sans référence | refusé à l'entrée, sur doublures (`tests/`) |
| Mutation testing | 47 mutants, aucun survivant |

**Non couvert.** Un alignement sans préfixe produit par une plateforme : les
entrées de cette mesure sont des fichiers publics renommés. La première
exécution sur de telles données se confronte au génome de qualification
(`doc/MODE_EMPLOI.md`, § 1.3).

### 3.14 Écriture des haplotypes de CYP2D6

L'interpréteur cherche le nom entier d'un haplotype dans sa table et rend
« indéterminé », sans erreur, devant un nom qu'il ne porte pas. Jusqu'à la
0.6.2, un diplotype juste écrit autrement sortait donc non interprétable.

**Ce que l'interpréteur lit**, mesuré sur des appels externes soumis un à un à
la version embarquée :

| Écriture soumise | Phénotype rendu |
|---|---|
| `*4 + *4`, `*4.013 + *4` | indéterminé |
| `*4x2` | interprété |
| `*36 + *36 + *10` | indéterminé |
| `*36x2 + *10` | interprété |
| `*10 + *36` | indéterminé |
| `*36 + *10` | interprété |
| `*2x3`, `*2x4`, `*1x3`, `*4x3` | indéterminé |
| `*2x≥3` | ultrarapide |
| `*41x3` | interprété, sous son propre nom |

**Effet sur les deux lots.** Le benchmark est rejoué de bout en bout sur ses
entrées, 256 prélèvements. La validation orthogonale, dont les alignements ne
sont pas conservés, est rejouée depuis ses intermédiaires : appels externes,
interprétation, compte rendu et tables. Chaque rejeu est comparé à l'exécution
conservée par `outils/comparer_rapports.py`.

| | Benchmark | Validation orthogonale |
|---|---|---|
| Exécutions rendues | 243 ; les 13 refus se reproduisent | 211 |
| Couples gène × génome comparés | 2 916, et 972 de typage PyPGx | 2 532, et 844 de typage PyPGx |
| Écriture de CYP2D6 changée | 7 | 6 |
| dont phénotype désormais rendu | **7** | **5** |
| Autre écart de diplotype ou de phénotype | **0** | **0** |
| Mesure contre les vérités | mêmes verdicts, mêmes écarts | 2 492 / 2 532, inchangée |

Sur le benchmark, la profondeur, le jugement de chaque position, le périmètre,
le typage PyPGx, le diplotype de CYP2D6 et la table des variants sont
identiques octet pour octet sur les 243 génomes ; les tables de génotypes et
d'annotations ne diffèrent que sur les 7 attendus. Le typage HLA-A et HLA-B est
identique partout ; HLA-C, que le module ne rend pas, change sur un génome.

| Écriture de Cyrius | Transmise | Exécutions | Phénotypes rendus |
|---|---|---|---|
| `*36 + *36 + *10` | `*36x2 + *10` | 10 | normal ou intermédiaire selon l'autre haplotype ; un reste indéterminé, face à `*71`, sans fonction établie |
| `*4.013 + *4` | `*4x2` | 2 | lent face à `*4`, intermédiaire face à `*1` |
| `*36 + *36` | `*36x2` | 1 | intermédiaire |

Les douze scores d'activité rendus sont ceux que donne la somme des fonctions
de chaque copie. Le verdict du comparateur contre les vérités ne change pour
aucune des treize exécutions : il porte sur le diplotype, que la correction ne
touche pas. Deux comptes rendus régénérés, lus page à page : la consigne
attendue paraît — codéine et tramadol à éviter pour le métaboliseur lent — et
le diplotype s'affiche sous l'écriture transmise.

**Rectificatif après relecture des comptes rendus.** Sur les 454 exécutions,
12 retrouvent un phénotype CYP2D6. À règles de rendu identiques, un seul bloc
de médicaments change, avec l'apparition de la codéine et du tramadol.
Pour deux témoins, le niveau de recommandation de l'amitriptyline passe de
`Moderate` à `Optional` dans le JSON de PharmCAT. Aucun des 454 blocs de
médicaments ne mentionne l'amitriptyline, avant ou après la correction.

**Non couvert.** Aucun génome des deux lots ne porte trois copies ou plus d'un
même allèle : l'écriture `x≥3` n'est éprouvée que sur un détail de Cyrius
construit, jusqu'au compte rendu. Cyrius et les étages en amont ne sont pas
rejoués sur la validation orthogonale.

## 4. Limites connues, à déclarer

**4.1 MT-RNR1 : un seul des trois variants est éprouvé sur porteur réel.** Ses
trois positions du panel sont de référence sur les 243 génomes du lot ;
l'appel négatif y est vérifié 242 fois. Deux porteurs de m.1095T>C ont été
trouvés hors du lot, dans les appels mitochondriaux de la phase 3 du 1000
Genomes — une autre série de séquençage, à basse couverture, et un autre appel —
puis passés en entier dans le module sur leur alignement 30× :

| | Lectures portant C à m.1095 | Module | Compte rendu |
|---|---|---|---|
| Porteur 1 | 13 255 / 13 269 | `m.1095T>C`, risque augmenté | « Éviter les aminosides », onze molécules |
| Porteur 2 | 14 772 / 14 782 | `m.1095T>C`, risque augmenté | « Éviter les aminosides », onze molécules |

Les deux sont homoplasmiques. **m.1555A>G et m.1494C>T n'ont aucun porteur
disponible** : la phase 3 n'en compte aucun sur 2 504 individus, et leur appel
positif n'est exercé que par un contrôle positif synthétique (`outils/cas_construit.py`), qui
valide la chaîne logicielle et non la détection. Un porteur hétéroplasmique n'a
pas été rencontré. Les génotypes mitochondriaux du benchmark viennent d'un appel
bcftools diploïde (§ 3.3) ; un variant caller mitochondrial de plateforme, qui écrit
une fraction d'hétéroplasmie, est à confronter au génome de qualification.

**4.2 POR et ABCG2 n'ont pas de vérité GeT-RM ; ils sont confrontés à une
puce.** GeT-RM couvre 41 gènes, et ni l'un ni l'autre. Leur position décisive est
confrontée aux génotypes de la puce Illumina Omni 2.5 du 1000 Genomes : une
technologie indépendante du séquençage et de tout variant caller, sur les
mêmes individus.

| | ABCG2 `rs2231142` | POR `rs1057868` |
|---|---|---|
| Génomes du lot génotypés sur la puce | 228 | 204 |
| **Concordants avec la puce** | **228 / 228** | **204 / 204** |
| Répartition 0 / 1 / 2 allèles alternatifs | 176 / 44 / 8 | 89 / 98 / 17 |
| Ce que le module rend et qui est comparé | génotype du contrôle qualité, celui que l'interpréteur reçoit | diplotype du typage PyPGx ; `*28` et `*36` portent la position |
| Profondeur médiane, GQ médian | 33 ×, 96 | 53 ×, 127 |
| Deux variant callers | 243 / 243 concordants (§ 3.5) | hors du fichier de variants |

Quinze génomes du lot ne figurent pas sur la puce, et 24 n'y ont pas de génotype
à la position de POR. Pour ABCG2, la table CPIC ne retient que cette position :
le phénotype rendu en découle directement. POR, de classe 2, est rendu en allèle
nommé sans interprétation.

**Ce que cela ne prouve pas.** La confrontation porte sur une position par gène,
pas sur un diplotype complet : un allèle de POR défini par une autre position
que `rs1057868` n'est pas vérifié ici.

**4.3 Le seuil GQ ≥ 20 est mesuré sur deux variant callers, pas sur tous.** Le GQ n'a
pas la même échelle d'un variant caller à l'autre : plafond 99 pour GATK, 127 pour
bcftools. Sur 103 683 positions et 243 génomes, aucun écart de décision
n'atteint le compte rendu (§ 3.5). **La réserve porte sur les familles non
mesurées** — DRAGEN et DeepVariant — et sur les positions dont la référence
s'écrit autrement, hors comparaison.

Trois positions méritent une vérification sur le variant caller de la plateforme
d'accueil, parce que leur décision change déjà entre les deux variant callers
mesurés : `rs186335453` et `rs36060847` (CYP2B6, hors périmètre clinique) et
`rs71581941` (SLCO1B1, 62 % des génomes). Aucune ne porte de variant sur ce
benchmark, et c'est pourquoi aucune n'y a de conséquence ; sur un autre variant caller,
cela se vérifie plutôt que de se supposer.

**4.4 Le second champ des allèles HLA vacille sur A\*02 et B\*27.** Les neuf
écarts du benchmark, tous « un allèle sur deux », le premier champ — celui qui porte
le risque — restant résolu :

| Prélèvement | Gène | Module | Vérité Sanger | Allèle discordant |
|---|---|---|---|---|
| NA18552 | HLA-A | \*02:07 / \*11:01 | \*02:01 / \*11:01 | 02:07 vs 02:01 |
| NA18966 | HLA-A | \*02:06 / \*02:07 | \*02:01 / \*02:06 | 02:07 vs 02:01 |
| NA18980 | HLA-A | \*11:02 / **\*31:01** | \*11:01 / **\*31:01** | 11:02 vs 11:01 — **A\*31:01 juste** |
| NA19007 | HLA-A | \*02:07 / \*26:03 | \*02:01 / \*26:03 | 02:07 vs 02:01 |
| HG01190 | HLA-B | \*18:01 / \*35:28 | \*15:20 / \*18:01(/18:17N) | 35:28 vs 15:20 |
| NA10854 | HLA-B | \*27:05 / \*44:02 | \*44:02 / \*27:03 | 27:05 vs 27:03 |
| NA11832 | HLA-B | \*27:05 / \*40:02 | \*40:02 / \*27:03·09·51·52 | 27:05 vs 27:0x, **vérité ambiguë** |
| NA19327 | HLA-B | \*45:01 / \*82:02 | \*45:01·45:07 / idem | 82:02 vs 45:07, **vérité ambiguë** |
| NA19917 | HLA-B | \*08:01 / \*15:03 | \*15:03·15:103 / \*41:02 | 08:01 vs 41:02 |

Ils se concentrent sur les familles A\*02 et B\*27, dont les sous-types ne
diffèrent que de un à deux SNP, souvent hors des exons typés par OptiType, sur
une référence GRCh38 linéaire pour une région multi-haplotype ; deux des vérités
Sanger sont elles-mêmes ambiguës. Aucun impact de prescription.

**4.5 Les consignes sont traduites ; le texte qui fait foi est celui du CPIC.**
Le compte rendu le dit. La table en compte 66, dont 39 sont restituées au
document ; aucun texte restitué n'est laissé sans traduction, et un texte inconnu
de la table sort en anglais plutôt que d'être tu. Les traductions sont relues
pour fidélité au texte d'origine et cohérence d'une consigne à l'autre.
`outils/fiche_traductions.py` produit la fiche de relecture, classée par usage,
que tout changement du référentiel oblige à refaire.

**4.6 Un mélange d'échantillons de 20 % n'est pas détecté par le module.** Il
modifie le document rendu (§ 3.7). Sur les positions que le module lit,
l'information n'existe pas : **un contrôle de contamination sur le génome entier
reste nécessaire en amont.**

**4.7 Apptainer n'est éprouvé que sur le génome de qualification.** Apptainer
1.5.5, installé sans privilège, a fait tourner le génome de qualification ; les
mesures de débit, de mémoire et de non-régression de ce dossier restent faites
sous Docker.

| Épreuve sous Apptainer | Résultat |
|---|---|
| Quatre images en fichiers `.sif` | **0 écart** sur 12 couples ; le hash de chaque fichier est tracé |
| Trois images tirées du dépôt, typeur en `.sif` | **0 écart** ; la trace ne porte que le tag |
| Fichier `.sif` absent | refusé au démarrage, code 2 |
| PyPGx inutilisable | étage 4b en échec, réussite complète fausse, code 1 |

**La conversion d'une image en `.sif` demande un dossier temporaire sur disque
local** : sur un disque monté, celle de l'interpréteur prend cinq heures et
demie, contre une minute sur disque local pour l'image du typeur. Sous Docker,
deux points tiennent à l'installation et non au module : les conteneurs tournent
sous l'identité de l'appelant, et ils échappent à la mémoire réservée par un
ordonnanceur à la tâche.

**4.8 La concordance d'identité compare des noms, pas des génotypes.** Le champ
`SM` d'un alignement est parfois un identifiant interne : 3 des 259 CRAM de la
base du benchmark, et un n'en porte aucun. Le module accepte donc une
divergence entre l'alignement et le fichier de variants quand l'identifiant
demandé nomme l'un des deux, et l'inscrit dans la trace. Une inversion
d'échantillons entre deux fichiers qui portent chacun un nom plausible ne se
détecte qu'en comparant leurs génotypes, en amont.

**4.9 MT-RNR1 n'est pas rendu depuis un appel conjoint, et le fichier à
plusieurs échantillons n'est éprouvé que sur quatre génomes.** Un appel conjoint
GATK ne porte pas le contig mitochondrial ; un appel conjoint DRAGEN donne à
chacun des lignes de référence mitochondriales sans qualité de génotype, que le
contrôle qualité écarte. Le gène sort non conclusif, jamais normal : pour le
rendre, il faut le fichier individuel ou celui du trio. La colonne et
l'alignement ne se confrontent que par leurs noms (4.8).

**4.10 Un haplotype de CYP2D6 sans nom dans la table de l'interpréteur sort
indéterminé.** Le module ne le rapproche d'aucun voisin : il le transmet tel
qu'il a été lu et le dit dans la trace. Quatre exécutions des deux lots sont
dans ce cas, pour trois écritures : `*36 + *36 + *83 + *10`, `*68 + *68 + *4`
et `*1 + *90`. S'y ajoutent les allèles nommés dans la table mais sans fonction
établie. Un changement de version de l'interpréteur oblige à régénérer la
table livrée (`outils/construire_haplotypes_cyp2d6.py`) ;
`outils/verifier_depot.py` la confronte à la table d'activité du benchmark,
tirée de la même archive, non à l'image en service.

## 5. Protocole de revalidation

Toute version des outils et des tables est figée dans `provenance.json` par
digest, non par tag : un compte rendu ancien est rejouable à
l'identique, tables cliniques comprises.

### 5.1 Déclencheurs

| Changement | Revalidation |
|---|---|
| Version d'une image (interpréteur, HLA, bcftools, PyPGx) | complète |
| Tables cliniques CPIC embarquées | complète |
| Dépôt de Cyrius, bundle de données de PyPGx | complète |
| Une ressource de `ressources/` | complète |
| Un seuil par défaut | complète |
| Code d'un étage | suite de tests, puis non-régression (3.8) |
| Variant caller en amont, ou plateforme d'accueil | **concordance entre variant callers et seuil de qualité**, section 3.5 ; génome de qualification, `doc/MODE_EMPLOI.md` § 1 |

### 5.2 Procédure

1. `python -m unittest discover -s tests` et `python outils/verifier_depot.py`
   doivent passer. Le hook `pre-push` les impose.
2. Rejouer le benchmark complet (`bench/preparer_banc.sh`, valeurs attendues dans
   `bench/LISEZMOI.md`) et comparer les diplotypes gène par gène à
   l'exécution précédente, par `outils/comparer_rapports.py`. Un écart n'est pas
   un échec : c'est un élément à instruire, dont la matérialité clinique se juge
   au cas par cas.
3. Consigner dans le dossier technique : les digests d'images, le nombre de
   diplotypes comparés, le nombre et la nature des écarts.
4. Si un écart touche une recommandation forte ou modérée, la décision de
   diffuser la nouvelle version appartient au biologiste responsable.

### 5.3 Ce que le dépôt fournit pour l'exécuter

| Outil | Rôle |
|---|---|
| `tests/` | 586 cas, vérifiés par mutation testing |
| `outils/verifier_depot.py` | intégrité des figures, cohérence du périmètre et des comptes annoncés, documentation à jour, syntaxe des scripts, reproductibilité des ressources générées |
| `outils/cas_construit.py` | exercice d'un allèle absent de la cohorte |
| `outils/fiche_traductions.py` | fiche de relecture des traductions, classée par usage, avec les entrées inemployées à part |
| `outils/comparer_rapports.py` | compare deux exécutions — diplotype, phénotype, recommandations, rapport manquant, typage PyPGx — et rend un code de sortie non nul au premier écart |
| `outils/construire_banc.py` | reconstruit la liste des prélèvements du benchmark depuis le lot et les tables de vérité |
| `bench/preparer_banc.sh`, `bench/fiche_performance.py`, `bench/confronter_puce.sh` | refont le benchmark depuis les données publiques et le confrontent aux vérités ; voir `bench/LISEZMOI.md` |
| `bench/qualification/` | un génome public, son fichier de variants et son rapport de référence, pour qualifier une installation |
| `provenance.json` | hash des entrées et des ressources, digests des images, seuils employés |
