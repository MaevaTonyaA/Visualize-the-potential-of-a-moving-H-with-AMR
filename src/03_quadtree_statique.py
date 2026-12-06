import math
import time
import matplotlib.pyplot as plt

# paramètres de la boîte (100 fm) et du proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys

# position décentrée du proton pour tester la détection automatique
x_proton, y_proton = 0.42, 0.58

# réglages du découpage adaptatif (quadtree)
N_base = 8          # grille de départ 8x8
niveau_max = 7      # max 7 découpages -> taille min = 1/1024
seuil_eps = 0.25    # erreur max tolérée sur une maille

def potentiel_reg(x, y, xp, yp):
    dx = x - xp
    dy = y - yp
    r = math.sqrt(dx * dx + dy * dy)

    if r > R0:
        return 1.0 / r
    else:
        return (3.0 - (r / R0) ** 2) / (2.0 * R0)

def valeur_sur_dalle_plate(xi, eta, p_bg, p_bd, p_hg, p_hd):
    return (
        (1.0 - xi) * (1.0 - eta) * p_bg
        + xi * (1.0 - eta) * p_bd
        + (1.0 - xi) * eta * p_hg
        + xi * eta * p_hd
    )

def calculer_erreur_maille(xmin, xmax, ymin, ymax, xp, yp):
    p_bg = potentiel_reg(xmin, ymin, xp, yp)
    p_bd = potentiel_reg(xmax, ymin, xp, yp)
    p_hg = potentiel_reg(xmin, ymax, xp, yp)
    p_hd = potentiel_reg(xmax, ymax, xp, yp)

    # 9 points de test : centre, 4 quarts et milieux des 4 côtés
    points_test = [
        (0.50, 0.50),
        (0.25, 0.25),
        (0.75, 0.25),
        (0.25, 0.75),
        (0.75, 0.75),
        (0.50, 0.00),
        (0.50, 1.00),
        (0.00, 0.50),
        (1.00, 0.50)
    ]

    erreur_max = 0.0
    for xi, eta in points_test:
        x_point = xmin + xi * (xmax - xmin)
        y_point = ymin + eta * (ymax - ymin)

        phi_plat = valeur_sur_dalle_plate(xi, eta, p_bg, p_bd, p_hg, p_hd)
        phi_vrai = potentiel_reg(x_point, y_point, xp, yp)
        erreur = abs(phi_vrai - phi_plat)

        if erreur > erreur_max:
            erreur_max = erreur

    return erreur_max

# fonction récursive qui coupe une maille en 4 tant que l'erreur est trop grande
def subdiviser(xmin, xmax, ymin, ymax, niveau, xp, yp, mailles_finales):
    erreur = calculer_erreur_maille(xmin, xmax, ymin, ymax, xp, yp)

    if erreur > seuil_eps and niveau < niveau_max:
        xmid = 0.5 * (xmin + xmax)
        ymid = 0.5 * (ymin + ymax)

        subdiviser(xmin, xmid, ymin, ymid, niveau + 1, xp, yp, mailles_finales)
        subdiviser(xmid, xmax, ymin, ymid, niveau + 1, xp, yp, mailles_finales)
        subdiviser(xmin, xmid, ymid, ymax, niveau + 1, xp, yp, mailles_finales)
        subdiviser(xmid, xmax, ymid, ymax, niveau + 1, xp, yp, mailles_finales)
    else:
        mailles_finales.append((xmin, xmax, ymin, ymax, niveau))

# création de la grille 8x8 de départ puis lancement du découpage
def generer_maillage_amr(xp, yp):
    mailles_finales = []
    largeur_base = 1.0 / N_base

    for i in range(N_base):
        for j in range(N_base):
            xmin = i * largeur_base
            xmax = (i + 1) * largeur_base
            ymin = j * largeur_base
            ymax = (j + 1) * largeur_base
            subdiviser(xmin, xmax, ymin, ymax, 0, xp, yp, mailles_finales)

    return mailles_finales

# lancement du calcul et bilan dans le terminal
t_debut = time.perf_counter()
mailles = generer_maillage_amr(x_proton, y_proton)
temps_ms = (time.perf_counter() - t_debut) * 1000

nb_unif_1D = N_base * (2 ** niveau_max)
nb_unif_2D = nb_unif_1D ** 2
nb_amr = len(mailles)

print("--- BILAN DU MAILLAGE ADAPTATIF (STATIQUE) ---")
print("Nombre de mailles AMR         :", nb_amr)
print("Grille uniforme équivalente   :", nb_unif_2D, "mailles (1024 x 1024)")
print("Gain en nombre de mailles     :", round(nb_unif_2D / nb_amr, 1), "fois moins de mailles")
print("Temps de calcul du maillage   :", round(temps_ms, 1), "ms")

# affichage 2D du maillage (vue globale à gauche, zoom à droite)
cmap = plt.get_cmap("inferno")
norm = plt.Normalize(vmin=0.0, vmax=150.0)

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

for idx, ax in enumerate(axes):
    for xmin, xmax, ymin, ymax, niv in mailles:
        xc = 0.5 * (xmin + xmax)
        yc = 0.5 * (ymin + ymax)
        val_phi = potentiel_reg(xc, yc, x_proton, y_proton)

        largeur = (xmax - xmin) * 100
        hauteur = (ymax - ymin) * 100
        carre = plt.Rectangle((xmin * 100, ymin * 100), largeur, hauteur,
                              facecolor=cmap(norm(val_phi)),
                              edgecolor="white", linewidth=0.35)
        ax.add_patch(carre)

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    fig.colorbar(sm, ax=ax, label=r"Potentiel adimensionné $\tilde{\varphi}$")

    cercle_proton = plt.Circle((x_proton * 100, y_proton * 100), R0 * 100,
                               fill=False, edgecolor="cyan", linestyle="--", linewidth=1.5,
                               label="Bord du proton (R0 = 1 fm)")
    ax.add_patch(cercle_proton)

    ax.set_aspect("equal")
    ax.set_xlabel("Position x [fm]")
    ax.set_ylabel("Position y [fm]")
    ax.legend(loc="upper right")

    if idx == 0:
        ax.set_title("Vue globale de la boîte (100 × 100 fm)")
        ax.set_xlim(0, 100)
        ax.set_ylim(0, 100)
    else:
        ax.set_title("Zoom sur le proton (fenêtre de 12 × 12 fm)")
        ax.set_xlim(x_proton * 100 - 6, x_proton * 100 + 6)
        ax.set_ylim(y_proton * 100 - 6, y_proton * 100 + 6)

plt.tight_layout()
plt.savefig("figures/03_maillage_statique.png", dpi=200, bbox_inches="tight")

# comptage des mailles et de la surface occupée par niveau
niveaux = list(range(niveau_max + 1))
nb_par_niv = []
surf_pct_niv = []

for n in niveaux:
    compteur = 0
    surface = 0.0
    for xmin, xmax, ymin, ymax, niv in mailles:
        if niv == n:
            compteur += 1
            surface += (xmax - xmin) * (ymax - ymin) * 100.0
    nb_par_niv.append(compteur)
    surf_pct_niv.append(surface)

print("\n--- RÉPARTITION PAR NIVEAU DE RAFFINEMENT ---")
for n in niveaux:
    print(f"Niveau {n} : {nb_par_niv[n]:4d} mailles | {surf_pct_niv[n]:6.2f} % de la surface")

# tracé des histogrammes par niveau
fig_hist, (ax_h1, ax_h2) = plt.subplots(1, 2, figsize=(12.5, 5.0))
palette = plt.get_cmap("plasma")
couleurs_barres = []
for i in range(len(niveaux)):
    pos = 0.15 + i * 0.70 / (len(niveaux) - 1)
    couleurs_barres.append(palette(pos))

barres1 = ax_h1.bar(niveaux, nb_par_niv, color=couleurs_barres, edgecolor="black", linewidth=0.7)
ax_h1.set_xlabel("Niveau de subdivision (0 = grille 8×8, 7 = finesse 1/1024)")
ax_h1.set_ylabel("Nombre de mailles")
ax_h1.set_title("Distribution du nombre de mailles par niveau")
ax_h1.set_xticks(niveaux)
ax_h1.set_ylim(0, max(nb_par_niv) * 1.15)
ax_h1.grid(axis="y", alpha=0.3)

for rect, nb in zip(barres1, nb_par_niv):
    ax_h1.text(rect.get_x() + rect.get_width() / 2.0, rect.get_height() + max(nb_par_niv) * 0.02,
               f"{nb}", ha="center", va="bottom", fontsize=9, fontweight="bold")

barres2 = ax_h2.bar(niveaux, surf_pct_niv, color=couleurs_barres, edgecolor="black", linewidth=0.7)
ax_h2.set_xlabel("Niveau de subdivision (0 = grille 8×8, 7 = finesse 1/1024)")
ax_h2.set_ylabel("Surface du domaine occupée [%]")
ax_h2.set_title("Part de la surface totale couverte par niveau")
ax_h2.set_xticks(niveaux)
ax_h2.set_ylim(0, max(surf_pct_niv) * 1.15)
ax_h2.grid(axis="y", alpha=0.3)

for rect, sp in zip(barres2, surf_pct_niv):
    label_sp = f"{sp:.1f}%" if sp >= 0.1 else f"{sp:.2f}%"
    ax_h2.text(rect.get_x() + rect.get_width() / 2.0, rect.get_height() + max(surf_pct_niv) * 0.02,
               label_sp, ha="center", va="bottom", fontsize=8.5, fontweight="bold")

plt.tight_layout()
plt.savefig("figures/03b_repartition_niveaux.png", dpi=200, bbox_inches="tight")
plt.close(fig_hist)
print("Figure enregistrée : figures/03b_repartition_niveaux.png")

plt.show()