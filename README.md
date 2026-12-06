# Visualize the Potential of a Moving H with AMR

**Modélisation Multi-Échelle — Maillage Adaptatif (AMR) d'un Proton en Mouvement**

Ce projet modélise, calcule et visualise le potentiel électrostatique créé par un proton (noyau d'hydrogène) en mouvement à l'intérieur d'une boîte de simulation, à l'aide d'une méthode de **raffinement de maillage adaptatif (AMR)** en 2D (**Quadtree**) et en 3D (**Octree**), jusqu'au couplage multiphysique complet (**diffusion de Rutherford**).

<p align="center">
  <img src="animations/09_animation_synchronisee_3d_2d.gif" alt="Animation synchronisée 3D/2D du potentiel et du maillage AMR" width="49%" />
  <img src="animations/11_diffusion_rutherford_amr.gif" alt="Diffusion de Rutherford couplée au maillage AMR" width="49%" />
</p>

## Résultats clés

| Métrique | Grille uniforme ($1024^d$) | Maillage adaptatif (AMR) | Gain |
| :--- | ---: | ---: | :---: |
| **Nombre de mailles en 2D** | 1 048 576 | ~1 543 | **~680×** |
| **Nombre de mailles en 3D** | 1 073 741 824 | 21 386 | **> 50 000×** |
| **Précision à nombre de mailles égal (~1 500)** | Erreur de référence | **> 100× plus précis** | — |
| **Diffusion de Rutherford (écart final)** | Solution analytique | **0,003 fm** (déviation 57,21°) | — |

---

## 1. La problématique physique et l'enjeu multi-échelle

### Le système étudié
L'objectif est de modéliser, calculer et visualiser le potentiel électrostatique créé par un proton (noyau d'hydrogène) qui se déplace à l'intérieur d'une boîte de simulation.

### Pourquoi un problème « multi-échelle » ?
La difficulté réside dans le rapport d'échelle extrême entre la taille du domaine observé et la taille de la particule :
- La boîte de simulation mesure **100 femtomètres** de côté ($L = 100\text{ fm} = 10^{-13}\text{ m}$).
- Le proton est cent fois plus petit : son rayon vaut **1 femtomètre** ($R_0 = 1\text{ fm} = 10^{-15}\text{ m}$).
- À proximité immédiate du proton, le potentiel électrique varie très brutalement et forme un pic étroit et élevé.
- Dans le reste de la boîte (plus de 99 % du volume), le potentiel est faible et varie très lentement.

### Limites d'un maillage uniforme classique
Pour représenter fidèlement un proton de rayon $1\text{ fm}$ avec une grille régulière classique, il faut une résolution d'environ $1024$ cellules par axe :
- **En 2D** : $1024^2 = 1\,048\,576$ mailles.
- **En 3D** : $1024^3 = 1\,073\,741\,824$ mailles (plus d'un milliard de cubes).

Plus de 99,8 % de ces cellules servent à calculer des zones quasi constantes, ce qui gaspille mémoire et temps de calcul.

### La solution : Adaptive Mesh Refinement (AMR)
La méthode **AMR** adapte automatiquement la taille des mailles aux variations locales du champ :
- **Loin du proton** : grandes mailles (calcul rapide).
- **Autour du proton** : subdivision récursive en 4 sous-carrés en 2D (**Quadtree**) ou en 8 sous-cubes en 3D (**Octree**).
- **En mouvement** : le maillage se raffine devant la particule et se dé-raffine derrière elle à chaque pas de temps.

---

## 2. Fondements mathématiques et numériques

### 2.1. Adimensionnement des équations
Toutes les longueurs sont divisées par la taille caractéristique de la boîte $L = 10^{-13}\text{ m}$ afin d'éviter les erreurs d'arrondi numérique :
- Coordonnées spatiales : $x, y$ (et $z$ en 3D) $\in [0, 1]$.
- Rayon adimensionné du proton : $R_0 = \frac{1\text{ fm}}{100\text{ fm}} = 0{,}01$.
- Pour la lisibilité des graphiques, les axes sont reconvertis en femtomètres ($0$ à $100\text{ fm}$) lors de l'affichage.

### 2.2. Régularisation $C^1$ de la singularité coulombienne
Le potentiel d'une charge ponctuelle en $1/r$ diverge lorsque $r \to 0$. Un proton étant physiquement une sphère chargée de rayon $R_0 = 0{,}01$, on remplace la singularité centrale par une parabole inversée assurant un raccordement $C^1$ (continuité de la valeur et de la dérivée première en $r = R_0$) :

$$\phi(r) = \begin{cases} \dfrac{1}{r} & \text{si } r > R_0 \\[8pt] \dfrac{3 - (r / R_0)^2}{2 R_0} & \text{si } r \le R_0 \end{cases}$$

Au centre exact du proton ($r = 0$), le potentiel est fini, lisse et atteint exactement $\phi(0) = \frac{3}{2 \times 0{,}01} = 150$.

### 2.3. Estimateur d'erreur géométrique à 9 points (algorithme « aveugle »)
L'algorithme de maillage **ne connaît jamais les coordonnées $(x_p, y_p)$ du proton**. Il décide de découper une maille uniquement en mesurant la courbure locale via une interpolation bilinéaire (« dalle plate ») :
1. Le potentiel exact est évalué aux 4 sommets du carré.
2. Une surface bilinéaire est construite entre ces 4 valeurs.
3. L'écart $|\phi_{\text{exact}} - \phi_{\text{dalle}}| $ est mesuré sur **9 points de contrôle** (le centre + les 4 quarts intérieurs + les 4 milieux des arêtes).
4. Si l'écart maximal reste inférieur au seuil (`seuil_eps = 0.25`), la maille est conservée ; sinon elle est divisée en 4 sous-carrés récursivement.

### 2.4. Superposition et dynamique newtonienne
- **Multi-particules** : par linéarité de l'électrostatique, $\phi_{\text{total}} = \phi_1 + \phi_2$.
- **Diffusion de Rutherford** : le champ électrique $\vec{E} = -\nabla \phi$ est obtenu directement en dérivant l'interpolation bilinéaire de la maille AMR contenant le projectile, puis intégré dans le temps via l'algorithme de **Velocity-Verlet**.

---

## 3. Architecture du dépôt

```text
Projet_Multiscale_Modeling/
├── README.md                                <-- Documentation principale (GitHub)
├── READ_ME.txt                              <-- Documentation texte originale
├── extraction_code.py                       <-- Utilitaire d'export des scripts
├── tous_les_codes.txt                       <-- Compilation texte de tous les codes
│
├── src/                                     <-- 11 scripts Python progressifs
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
└── animations/                              <-- Animations GIF dynamiques
```

---

## 4. Parcours détaillé des 11 étapes

### Étape 01 — `src/01_potentiel.py` : Modélisation physique 1D
Implémente `potentiel_reg(x, y, xp, yp)` et vérifie la continuité $C^1$ au bord du proton ($x = 49\text{ fm}$ et $51\text{ fm}$) sur une coupe 1D de $0$ à $100\text{ fm}$.

### Étape 02 — `src/02_erreur_maille.py` : Estimateur d'erreur 2D
Valide l'interpolation bilinéaire en coordonnées locales $(\xi, \eta) \in [0, 1]^2$ sur 3 carrés témoins de $20 \times 20\text{ fm}$ :
- Loin du proton : erreur = `0.037` ($< 0.25$ → maille gardée).
- Zone proche : erreur = `0.231` ($< 0.25$ → maille gardée).
- Sur le proton : erreur = `142.9` ($> 0.25$ → à subdiviser).

### Étape 03 — `src/03_quadtree_statique.py` : Maillage adaptatif 2D statique
Construit le Quadtree récursif autour d'un proton fixe en $(42\text{ fm}, 58\text{ fm})$, partant d'une grille $8 \times 8$ jusqu'au niveau 7 (taille minimale $1/1024 \approx 0{,}098\text{ fm}$) en **~27 ms** (~1 543 mailles).

![Maillage statique 2D](figures/03_maillage_statique.png)

### Étape 04 — `src/04_quadtree_dynamique.py` : Suivi aveugle en mouvement
Encapsule le mouvement du proton dans `ExperiencePhysique` (marche aléatoire avec rebonds élastiques). Le mailleur ne reçoit que le capteur `mesurer_potentiel(x, y)` et reconstruit la grille à chaque pas de temps.

<p align="center">
  <img src="animations/04_proton_mobile.gif" alt="Trajectoire circulaire" width="48%" />
  <img src="animations/04_proton_aleatoire.gif" alt="Marche aléatoire" width="48%" />
</p>

### Étape 05 — `src/05_benchmark_validation.py` : Validation numérique & Benchmark
Passage de 5 à **9 points de test par maille** (ajout des 4 milieux d'arêtes) pour borner strictement l'erreur sous $\varepsilon = 0{,}25$ partout, et comparaison en échelle logarithmique entre AMR et grilles uniformes $N \times N$.

<p align="center">
  <img src="figures/05_validation_coupe1d.png" alt="Validation coupe 1D" width="49%" />
  <img src="figures/05_benchmark_convergence.png" alt="Benchmark convergence" width="49%" />
</p>

### Étape 06 — `src/06_deux_protons.py` : Superposition multi-particules
Deux protons indépendants évoluent aléatoirement et le capteur renvoie $\phi_1 + \phi_2$. Sans aucune modification de l'algorithme Quadtree, deux zones de raffinement suivent chaque particule, fusionnent lors des rapprochements puis se séparent (~2 900 mailles).

<p align="center">
  <img src="animations/06_deux_protons.gif" alt="Suivi de deux protons" width="60%" />
</p>

### Étape 07 — `src/07_octree_3d_bonus.py` : Généralisation en 3D (Octree)
Extension au cube $[0, 1]^3$ par subdivision en 8 sous-cubes et interpolation trilinéaire sur 8 sommets. Résolution en **0,98 s** avec **21 386 cubes** contre $1\,073\,741\,824$ en grille uniforme $1024^3$ (**gain × 50 207,7**).

### Étape 08 — `src/08_visualisations_3d.py` : Rendus 3D pédagogiques
Visualise le relief 3D du potentiel projeté sur le Quadtree au sol, ainsi que l'Octree 3D en coupe écorchée montrant l'emboîtement des cubes autour du proton.

<p align="center">
  <img src="figures/08a_relief_potentiel_3d.png" alt="Relief potentiel 3D" width="49%" />
  <img src="figures/08b_octree_3d_volumetrique.png" alt="Octree 3D volumétrique" width="49%" />
</p>

### Étape 09 — `src/09_animation_synchronisee.py` : Double vue animée 3D / 2D
Synchronise en temps réel le pic de potentiel 3D (avec sa grille projetée au sol) et la vue 2D de dessus du maillage AMR sur une marche aléatoire (`animations/09_animation_synchronisee_3d_2d.gif`).

### Étape 10 — `src/10_equilibrage_2_1.py` : Conformité topologique 2:1
Garantit que deux mailles voisines partageant une arête n'ont jamais plus de 1 niveau de subdivision d'écart (indispensable pour éviter les instabilités aux *hanging nodes* en éléments/volumes finis). Détecte et lisse en cascade les interfaces illégales sur une grille grossière ($496 \to 508$ mailles).

![Équilibrage 2:1](figures/10_equilibrage_2_1.png)

### Étape 11 — `src/11_diffusion_rutherford_amr.py` : Couplage physique complet (Rutherford)
Un noyau cible fixe est placé en $(50\text{ fm}, 50\text{ fm})$ et un proton projectile est tiré depuis la gauche (paramètre d'impact $b = 8\text{ fm}$). La force de répulsion $\vec{F} = -\kappa \nabla \phi$ est extraite directement des mailles AMR et intégrée par Velocity-Verlet. La trajectoire simulée se superpose à l'hyperbole analytique exacte (déviation mesurée de **57,21°**, écart final de **0,003 fm**).

<p align="center">
  <img src="figures/11_trajectoire_rutherford_amr.png" alt="Trajectoire de Rutherford AMR" width="49%" />
  <img src="figures/11b_conservation_energie_rutherford.png" alt="Conservation de l'énergie" width="49%" />
</p>

---

## 5. Paramètres numériques principaux

| Paramètre | Valeur | Description |
| :--- | :---: | :--- |
| `L_phys` | `1e-13` m | Taille physique du domaine ($100\text{ fm}$) |
| `R0` | `0.01` | Rayon adimensionné du proton ($1\text{ fm}$) |
| `N_base` | `8` | Grille initiale $8 \times 8$ (garantit la détection d'une particule de rayon $0{,}01$) |
| `niveau_max` | `7` | Profondeur maximale (maille min. $= 1/1024 \approx 0{,}098\text{ fm}$, ~10 mailles par rayon) |
| `seuil_eps` | `0.25` | Tolérance d'erreur maximale autorisée par maille |
| `kappa` | `0.05` | Constante de couplage électrostatique (étape 11) |

---

## 6. Synthèse des choix méthodologiques

1. **Pourquoi une grille initiale $8 \times 8$ plutôt que $1 \times 1$ ?**  
   Le proton n'occupe que 1 % de la largeur de la boîte. Sur une maille unique $[0, 1]^2$, il pourrait tomber entre les points de test et passer inaperçu. Le découpage initial $8 \times 8$ (mailles de $12{,}5\text{ fm}$) assure une détection fiable partout.
2. **Pourquoi un estimateur à 9 points plutôt que 5 points ?**  
   Un contrôle sur 5 points intérieurs laisse subsister de légers dépassements du seuil sur les arêtes partagées. L'ajout des 4 milieux d'arêtes borne strictement l'erreur sous `seuil_eps` en tout point.
3. **Comment l'indépendance physique / mailleur est-elle garantie ?**  
   Les positions des particules sont encapsulées dans `ExperiencePhysique`. Le mailleur ne reçoit qu'une fonction scalaire $f(x, y)$ et déduit seul toute la géométrie du raffinement.
4. **Pourquoi l'équilibrage 2:1 ?**  
   Il supprime les transitions brusques ($4:1$ ou $8:1$) qui dégradent la précision et la stabilité lors de la résolution d'EDP (comme l'équation de Poisson).
5. **Que démontre la simulation de Rutherford ?**  
   Elle valide l'utilisation du maillage AMR comme support complet de calcul physique : les gradients extraits des mailles reproduisent une trajectoire dynamique complexe à **0,003 fm** près.

---

## 7. Exécution des scripts

```bash
pip install numpy matplotlib pillow
python src/03_quadtree_statique.py
python src/11_diffusion_rutherford_amr.py
```
