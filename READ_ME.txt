================================================================================
MINI-COURS & DOCUMENTATION TECHNIQUE DU PROJET
Modélisation Multi-Échelle : Maillage Adaptatif (AMR) d'un Proton en Mouvement
================================================================================

Ce document présente l'ensemble du projet sous la forme d'un guide pédagogique
progressif. Il est conçu pour être accessible à tout lecteur (étudiant,
relecteur ou enseignant) souhaitant comprendre la physique du problème, les
méthodes numériques mises en œuvre et le fonctionnement détaillé de chacun des
11 scripts Python du dépôt.


================================================================================
CHAPITRE 1 : LA PROBLÉMATIQUE PHYSIQUE ET L'ENJEU MULTI-ÉCHELLE
================================================================================

1.1. Le système étudié
----------------------
L'objectif du projet est de modéliser, calculer et visualiser le potentiel
électrostatique créé par un proton (noyau d'hydrogène) qui se déplace à
l'intérieur d'une boîte de simulation.

1.2. Pourquoi parle-t-on de problème « multi-échelle » ?
---------------------------------------------------------------------
La difficulté principale réside dans le rapport d'échelle extrême entre la
taille du domaine observé et la taille de la particule :
- La boîte de simulation mesure 100 femtomètres de côté (L = 100 fm = 10^-13 m).
- Le proton est cent fois plus petit : son rayon vaut 1 femtomètre
  (R0 = 1 fm = 10^-15 m).
- À proximité immédiate du proton, le potentiel électrique varie très
  brutalement et forme un pic étroit et élevé.
- Dans le reste de la boîte (plus de 99 % du volume), le potentiel est faible et
  varie très lentement : le champ y est presque plat.

1.3. Limites d'un maillage uniforme classique
---------------------------------------------
Pour représenter fidèlement un proton de rayon 1 fm avec une grille régulière
classique (toutes les mailles de même taille), il faut une résolution d'environ
1024 x 1024 cellules :
- En 2D : 1024^2 = 1 048 576 mailles.
- En 3D : 1024^3 = 1 073 741 824 mailles (plus d'un milliard de cubes).
Plus de 99,8 % de ces cellules servent à calculer des zones vides où le champ
est quasi constant, ce qui entraîne un gaspillage considérable de mémoire et de
temps de calcul.

1.4. La solution : le raffinement de maillage adaptatif (AMR)
-------------------------------------------------------------
La méthode AMR (Adaptive Mesh Refinement) consiste à adapter automatiquement la
taille des mailles aux variations locales du phénomène physique :
- Loin du proton : on conserve de grandes mailles (calcul très rapide).
- Autour du proton : on subdivise récursivement les mailles en 4 sous-carrés
  en 2D (« Quadtree ») ou en 8 sous-cubes en 3D (« Octree »).
- En mouvement : le maillage se raffine devant la particule et se dé-raffine
  derrière elle à chaque pas de temps.

Gain obtenu dans ce projet :
- En 2D : ~1 543 mailles au lieu de 1 048 576 (facteur de réduction ~680x).
- En 3D : 21 386 cubes au lieu de 1 073 741 824 (facteur de réduction > 50 000x).


================================================================================
CHAPITRE 2 : LES 4 FONDEMENTS MATHÉMATIQUES ET NUMÉRIQUES
================================================================================

2.1. Adimensionnement des équations
-----------------------------------
Manipuler directement des longueurs de l'ordre de 10^-15 m génère des erreurs
d'arrondi numérique. Toutes les longueurs sont donc divisées par la taille
caractéristique de la boîte L = 10^-13 m :
- Les coordonnées spatiales x, y (et z en 3D) appartiennent à l'intervalle [0, 1].
- Le rayon adimensionné du proton vaut R0 = 1 fm / 100 fm = 0.01.
- Pour la lisibilité des graphiques, les axes sont reconvertis en femtomètres
  (de 0 à 100 fm) lors de l'affichage.

2.2. Régularisation C1 de la singularité coulombienne
-----------------------------------------------------
En électrostatique, le potentiel d'une charge ponctuelle décroît en 1/r (où r
est la distance au centre de la charge). Numériquement, cette formule diverge
vers l'infini lorsque r tend vers 0, ce qui provoque une division par zéro.

Physiquement, un proton n'est pas un point mathématique sans épaisseur mais une
sphère chargée de rayon R0 = 0.01. On remplace donc la singularité centrale par
une parabole inversée qui assure un raccordement C1 (continuité de la valeur
et de la dérivée première en r = R0) :
- À l'extérieur du proton (r > R0)  : phi(r) = 1 / r
- À l'intérieur du proton (r <= R0) : phi(r) = (3 - (r / R0)^2) / (2 * R0)

Ainsi, au centre exact du proton (r = 0), le potentiel est fini, lisse et
atteint un maximum exact de 3 / (2 * 0.01) = 150.

2.3. Estimateur d'erreur géométrique à 9 points (algorithme « aveugle »)
------------------------------------------------------------------------
L'algorithme de maillage ne connaît jamais les coordonnées (xp, yp) du proton.
Il décide de découper une maille uniquement en mesurant la courbure locale du
champ électrique grâce à une interpolation bilinéaire (« dalle plate ») :
1. Le potentiel exact est évalué aux 4 sommets du carré.
2. Une surface bilinéaire (dalle plate) est construite entre ces 4 valeurs.
3. L'écart |phi_exact - phi_dalle_plate| est mesuré sur 9 points de contrôle
   (le centre + les 4 quarts intérieurs + les 4 milieux des arêtes).
- Si l'écart maximal est inférieur au seuil (seuil_eps = 0.25), l'approximation
  linéaire est jugée suffisante : la maille est conservée.
- Si l'écart dépasse 0.25, la courbure est trop forte : la maille est divisée
  en 4 sous-carrés et le test est répété récursivement.

2.4. Superposition et calcul numérique des forces physiques
-----------------------------------------------------------
- Multi-particules : par linéarité des équations de l'électrostatique, le
  potentiel de plusieurs charges est simplement la somme des potentiels
  individuels (phi_total = phi_1 + phi_2).
- Dynamique newtonienne : pour simuler une interaction physique réelle
  (diffusion de Rutherford), le champ électrique E = -grad(phi) est calculé
  directement en dérivant la dalle plate bilinéaire de la maille contenant le
  projectile, puis intégré dans le temps via l'algorithme de Velocity-Verlet.


================================================================================
CHAPITRE 3 : ARCHITECTURE DES DOSSIERS ET FICHIERS
================================================================================

Projet_Multiscale_Modeling/
│
├── READ_ME.txt                              <-- Ce document pédagogique
├── extraction_code.py                       <-- Utilitaire d'export des scripts
├── tous_les_codes.txt                       <-- Compilation texte de tous les codes
│
├── src/                                     <-- Scripts Python numérotés par étape
│   ├── 01_potentiel.py                      <-- Loi physique 1D et régularisation C1
│   ├── 02_erreur_maille.py                  <-- Validation de l'estimateur bilinéaire
│   ├── 03_quadtree_statique.py              <-- Maillage adaptatif 2D (proton fixe)
│   ├── 04_quadtree_dynamique.py             <-- Suivi aveugle sur marche aléatoire
│   ├── 05_benchmark_validation.py           <-- Validation 1D et courbe de convergence
│   ├── 06_deux_protons.py                   <-- Suivi simultané de 2 protons mobiles
│   ├── 07_octree_3d_bonus.py                <-- Extension 3D (Octree + coupe plane)
│   ├── 08_visualisations_3d.py              <-- Nappe 3D et vue volumétrique écorchée
│   ├── 09_animation_synchronisee.py         <-- Double vue animée synchronisée (3D/2D)
│   ├── 10_equilibrage_2_1.py                <-- Lissage topologique 2:1 du maillage
│   └── 11_diffusion_rutherford_amr.py       <-- Couplage physique AMR + loi de Newton
│
├── figures/                                 <-- Figures PNG haute résolution
│   ├── 03_maillage_statique.png
│   ├── 05_validation_coupe1d.png
│   ├── 05_benchmark_convergence.png
│   ├── 07_octree_3d_coupe.png
│   ├── 08a_relief_potentiel_3d.png
│   ├── 08b_octree_3d_volumetrique.png
│   ├── 10_equilibrage_2_1.png
│   └── 11_trajectoire_rutherford_amr.png
│
└── animations/                              <-- Animations GIF dynamiques
    ├── 04_proton_mobile.gif
    ├── 04_proton_aleatoire.gif
    ├── 06_deux_protons.gif
    ├── 09_animation_synchronisee_3d_2d.gif
    └── 11_diffusion_rutherford_amr.gif


================================================================================
CHAPITRE 4 : DESCRIPTION DÉTAILLÉE DE CHAQUE SCRIPT (01 À 11)
================================================================================

--- ÉTAPE 01 : src/01_potentiel.py (Modélisation physique 1D) ---
- Objectif : Implémenter la fonction `potentiel_reg(x, y, xp, yp)` et vérifier
  la continuité du raccordement C1 au bord du proton.
- Fonctionnement : Trace le profil 1D du potentiel le long d'une coupe
  traversant la boîte de 0 à 100 fm, pour un proton centré en x = 50 fm.
- Résultat : Une courbe en cloche parfaitement lisse culminant à 150 au centre
  et décroissant en 1/r vers les bords. Deux lignes pointillées à 49 et 51 fm
  matérialisent la frontière r = R0.

--- ÉTAPE 02 : src/02_erreur_maille.py (Test de l'estimateur d'erreur 2D) ---
- Objectif : Valider le calcul de l'interpolation bilinéaire en coordonnées
  locales normalisées (xi, eta) dans [0, 1]^2.
- Fonctionnement : Évalue l'erreur d'approximation sur 3 carrés témoins de
  taille 20 x 20 fm placés à différentes distances du proton :
  * Carré vert (loin du proton)   -> Erreur = 0.037 (< 0.25 : maille gardée).
  * Carré orange (zone proche)    -> Erreur = 0.231 (< 0.25 : maille gardée).
  * Carré rouge (sur le proton)   -> Erreur = 142.9 (> 0.25 : à subdiviser).

--- ÉTAPE 03 : src/03_quadtree_statique.py (Maillage adaptatif 2D statique) ---
- Objectif : Construire l'arbre quaternaire récursif (`subdiviser`) autour
  d'un proton fixe excentré en (42 fm, 58 fm).
- Fonctionnement : Démarre sur une grille initiale 8 x 8 (64 carrés, niveau 0)
  et subdivise jusqu'au niveau 7 (taille minimale = 1/1024 ≈ 0,098 fm).
- Résultat (`figures/03_maillage_statique.png`) : Génère en ~27 ms un maillage
  de ~1 543 cellules (contre 1 048 576 en grille uniforme), visualisé à
  l'échelle globale à gauche et zoomé sur 12 x 12 fm à droite.

--- ÉTAPE 04 : src/04_quadtree_dynamique.py (Suivi aveugle en mouvement) ---
- Objectif : Démontrer que le maillage s'adapte dynamiquement sans connaître la
  position de la particule.
- Fonctionnement : La classe `ExperiencePhysique` encapsule le mouvement d'un
  proton suivant une marche aléatoire avec rebonds élastiques sur les parois.
  Le mailleur ne reçoit que la fonction capteur `mesurer_potentiel(x, y)` et
  reconstruit la grille à chaque pas de temps.
- Résultats : `animations/04_proton_mobile.gif` (trajectoire circulaire de
  référence) et `animations/04_proton_aleatoire.gif` (marche aléatoire).

--- ÉTAPE 05 : src/05_benchmark_validation.py (Validation numérique & Benchmark) ---
- Objectif : Fournir les preuves quantitatives de précision et de performance.
- Amélioration clé : Passage de 5 à 9 points de test par maille (ajout des 4
  milieux d'arêtes) pour garantir l'absence de dépassement d'erreur aux
  frontières entre mailles.
- Résultats :
  1. `figures/05_validation_coupe1d.png` : prouve que le potentiel interpolé
     épouse la solution exacte et que l'erreur absolue reste strictement
     inférieure au seuil eps = 0.25 sur toute la traversée du domaine.
  2. `figures/05_benchmark_convergence.png` : courbe en échelle logarithmique
     comparant l'erreur maximale en fonction du nombre de mailles pour l'AMR
     et pour des grilles uniformes N x N. À nombre de mailles égal (~1 500),
     l'AMR est plus de 100 fois plus précis qu'une grille uniforme.

--- ÉTAPE 06 : src/06_deux_protons.py (Superposition multi-particules) ---
- Objectif : Vérifier l'agnosticisme topologique de l'algorithme face à
  plusieurs sources de champ.
- Fonctionnement : Deux protons indépendants évoluent aléatoirement et le
  capteur renvoie la somme `phi1 + phi2`. L'algorithme Quadtree reste
  strictement inchangé.
- Résultat (`animations/06_deux_protons.gif`) : Deux zones de raffinement
  suivent chaque particule, fusionnent lors des rapprochements et se séparent
  ensuite (~2 900 mailles au total).

--- ÉTAPE 07 : src/07_octree_3d_bonus.py (Généralisation en 3D — Octree) ---
- Objectif : Étendre la méthode au domaine cubique 3D [0, 1]^3.
- Fonctionnement : Chaque cube est découpé en 8 sous-cubes (`subdiviser_3d`)
  et l'erreur est évaluée par interpolation trilinéaire sur ses 8 sommets.
- Résultat (`figures/07_octree_3d_coupe.png`) : En 0,98 s, l'Octree résout le
  volume avec 21 386 cubes contre 1 073 741 824 cubes pour une grille uniforme
  3D 1024^3 (gain de 50 207,7 fois moins de mailles). Une coupe plane en
  z = 50 fm permet d'observer le raffinement interne.

--- ÉTAPE 08 : src/08_visualisations_3d.py (Rendus 3D pédagogiques) ---
- Objectif : Illustrer géométriquement le lien entre la courbure du champ et
  le raffinement spatial.
- Résultats :
  1. `figures/08a_relief_potentiel_3d.png` : nappe 3D du potentiel combinée à
     la projection au sol (z = 0) des mailles du Quadtree.
  2. `figures/08b_octree_3d_volumetrique.png` : représentation volumétrique 3D
     de l'Octree en coupe écorchée (un huitième retiré), montrant l'emboîtement
     des cubes autour de la sphère du proton.

--- ÉTAPE 09 : src/09_animation_synchronisee.py (Double vue 3D / 2D) ---
- Objectif : Synchroniser en temps réel la représentation physique 3D et le
  suivi adaptatif 2D sur une marche aléatoire.
- Résultat (`animations/09_animation_synchronisee_3d_2d.gif`) : Affiche côte à
  côte le déplacement du pic de potentiel en 3D (avec sa grille projetée au
  sol) et la vue 2D de dessus du maillage AMR.

--- ÉTAPE 10 : src/10_equilibrage_2_1.py (Conformité topologique 2:1) ---
- Objectif : Garantir la régularité topologique du maillage en vue d'une
  résolution d'équations aux dérivées partielles (éléments finis / volumes finis).
- Principe : La règle 2:1 impose que deux mailles voisines partageant une
  arête n'aient jamais plus de 1 niveau de subdivision d'écart, afin d'éviter
  les instabilités numériques aux nœuds suspendus (hanging nodes).
- Résultat (`figures/10_equilibrage_2_1.png`) : Avec le réglage standard
  (N_base=8, eps=0.25), le Quadtree respecte nativement la règle 2:1 (0 saut
  interdit). Sur une grille initiale grossière (N_base=2, eps=0.8), le script
  détecte les 12 interfaces illégales (en rouge) et subdivise en cascade les
  mailles adjacentes (en bleu, +16 mailles de transition) pour lisser le
  maillage (496 -> 508 mailles).

--- ÉTAPE 11 : src/11_diffusion_rutherford_amr.py (Couplage physique complet) ---
- Objectif : Fermer la boucle multiphysique en couplant le maillage AMR à la
  dynamique newtonienne (expérience historique de diffusion de Rutherford).
- Fonctionnement : Un noyau cible fixe est placé en (50 fm, 50 fm) et un
  proton projectile est tiré depuis la gauche (paramètre d'impact b = 8 fm).
  À chaque micro-pas de temps (intégration de Velocity-Verlet), la force de
  répulsion électrique F = -kappa * grad(phi) est calculée directement par
  dérivation de l'interpolation bilinéaire sur la maille AMR contenant le
  projectile.
- Résultats (`animations/11_diffusion_rutherford_amr.gif` et
  `figures/11_trajectoire_rutherford_amr.png`) : La trajectoire calculée sur
  le maillage AMR (en cyan) se superpose à l'hyperbole analytique exacte (en
  pointillés blancs), avec un angle de déviation mesuré de 57,21° et un écart
  final de seulement 0,003 fm en sortie de boîte.


================================================================================
CHAPITRE 5 : RÉCAPITULATIF DES PARAMÈTRES NUMÉRIQUES
================================================================================

- `L_phys = 1e-13`   : Taille physique du domaine [m] (100 fm).
- `R0 = 0.01`        : Rayon adimensionné du proton (correspond à 1 fm).
- `N_base = 8`       : Résolution de la grille initiale (8 x 8 = 64 mailles),
                       dimensionnée pour garantir la détection systématique
                       d'une particule de rayon 0.01.
- `niveau_max = 7`   : Profondeur maximale de l'arbre (maille minimale de taille
                       1 / (8 * 2^7) = 1/1024 ≈ 0,098 fm, soit ~10 mailles par
                       rayon de proton).
- `seuil_eps = 0.25` : Tolérance d'erreur maximale autorisée par maille.
- `xi, eta, zeta`    : Coordonnées locales normalisées dans [0, 1] à
                       l'intérieur d'une maille quelconque.
- `kappa = 0.05`     : Constante de couplage électrostatique (étape 11).


================================================================================
CHAPITRE 6 : JUSTIFICATION DES CHOIX MÉTHODOLOGIQUES (SYNTHÈSE)
================================================================================

1. Pourquoi initialiser l'arbre sur une grille 8 x 8 plutôt que 1 x 1 ?
   Le proton occupe seulement 1 % de la largeur de la boîte. Sur une maille
   unique [0, 1]^2, la particule pourrait se situer entre les points de test
   et ne pas déclencher de subdivision. Le découpage initial 8 x 8 assure une
   maille de départ de largeur 0.125 (12,5 fm), garantissant une détection
   fiable partout dans le domaine.

2. Pourquoi utiliser un estimateur à 9 points plutôt que 5 points ?
   Un contrôle limité à 5 points intérieurs laisse subsister de légers
   dépassements du seuil d'erreur le long des arêtes partagées entre mailles.
   L'ajout des 4 milieux d'arêtes borne strictement l'erreur sous `seuil_eps`
   en tout point du domaine (vérifié dans `05_validation_coupe1d.png`).

3. Comment l'indépendance entre la physique et le mailleur est-elle garantie ?
   Dans les simulations dynamiques (`04` et `06`), les positions des charges
   sont encapsulées dans une classe dédiée (`ExperiencePhysique`). Le mailleur
   ne reçoit en argument qu'une fonction d'évaluation scalaires. `f(x, y)` est
   déduit seul la géométrie du raffinement.

4. Quelle est l'utilité de l'équilibrage 2:1 (`10_equilibrage_2_1.py`) ?
   Il évite les transitions brusques de résolution (rapports 4:1 ou 8:1) qui
   dégradent la précision et la stabilité des schémas numériques lors de la
   résolution d'équations aux dérivées partielles (comme l'équation de Poisson).

5. Que démontre la simulation de Rutherford (`11_diffusion_rutherford_amr.py`) ?
   Elle valide l'utilisation du maillage adaptatif comme support complet de
   calcul physique : les gradients extraits des mailles AMR permettent de
   reproduire une trajectoire dynamique complexe avec une précision inférieure
   au centième de femtomètre (0,003 fm).
================================================================================