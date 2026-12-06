import math
import time
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

# paramètres de la boîte (100 fm) et du proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys

x_proton, y_proton = 0.42, 0.58
N_base = 2
niveau_max = 8
seuil_eps = 0.8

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

    points_test = [
        (0.50, 0.50), (0.25, 0.25), (0.75, 0.25),
        (0.25, 0.75), (0.75, 0.75), (0.50, 0.00),
        (0.50, 1.00), (0.00, 0.50), (1.00, 0.50)
    ]

    erreur_max = 0.0
    for xi, eta in points_test:
        x_pt = xmin + xi * (xmax - xmin)
        y_pt = ymin + eta * (ymax - ymin)
        phi_plat = valeur_sur_dalle_plate(xi, eta, p_bg, p_bd, p_hg, p_hd)
        err = abs(potentiel_reg(x_pt, y_pt, xp, yp) - phi_plat)
        if err > erreur_max:
            erreur_max = err

    return erreur_max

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
        # le dernier booléen indique si la maille a été ajoutée par l'équilibrage
        mailles_finales.append((xmin, xmax, ymin, ymax, niveau, False))

def generer_quadtree_brut(xp, yp):
    mailles = []
    h0 = 1.0 / N_base
    for i in range(N_base):
        for j in range(N_base):
            subdiviser(i * h0, (i + 1) * h0, j * h0, (j + 1) * h0, 0, xp, yp, mailles)
    return mailles

# repère les côtés partagés entre deux mailles ayant >= 2 niveaux d'écart
def detecter_aretes_interdites(mailles):
    tol = 1e-9
    aretes_rouges = []

    for xmin_a, xmax_a, ymin_a, ymax_a, niv_a, _ in mailles:
        for xmin_b, xmax_b, ymin_b, ymax_b, niv_b, _ in mailles:
            if niv_b - niv_a < 2:
                continue

            # contact sur un bord vertical
            if abs(xmax_a - xmin_b) < tol or abs(xmin_a - xmax_b) < tol:
                y_bas = max(ymin_a, ymin_b)
                y_haut = min(ymax_a, ymax_b)
                if y_haut - y_bas > tol:
                    if abs(xmax_a - xmin_b) < tol:
                        x_mur = xmin_b
                    else:
                        x_mur = xmax_b
                    aretes_rouges.append(((x_mur, y_bas), (x_mur, y_haut)))

            # contact sur un bord horizontal
            if abs(ymax_a - ymin_b) < tol or abs(ymin_a - ymax_b) < tol:
                x_gauche = max(xmin_a, xmin_b)
                x_droite = min(xmax_a, xmax_b)
                if x_droite - x_gauche > tol:
                    if abs(ymax_a - ymin_b) < tol:
                        y_mur = ymin_b
                    else:
                        y_mur = ymax_b
                    aretes_rouges.append(((x_gauche, y_mur), (x_droite, y_mur)))

    return aretes_rouges

# découpe en 4 toute maille qui touche un voisin plus fin de 2 niveaux ou plus
def equilibrer_maillage_2_1(mailles_brutes):
    tol = 1e-9
    mailles = list(mailles_brutes)
    passes = 0

    while True:
        passes += 1
        nouvelles_mailles = []
        a_subdivise = False

        for xmin_a, xmax_a, ymin_a, ymax_a, niv_a, deja_ajoute in mailles:
            doit_couper = False

            for xmin_b, xmax_b, ymin_b, ymax_b, niv_b, _ in mailles:
                if niv_b - niv_a >= 2:
                    if (abs(xmax_a - xmin_b) < tol or abs(xmin_a - xmax_b) < tol) and (
                        min(ymax_a, ymax_b) - max(ymin_a, ymin_b) > tol
                    ):
                        doit_couper = True
                        break
                    if (abs(ymax_a - ymin_b) < tol or abs(ymin_a - ymax_b) < tol) and (
                        min(xmax_a, xmax_b) - max(xmin_a, xmin_b) > tol
                    ):
                        doit_couper = True
                        break

            if doit_couper:
                a_subdivise = True
                xmid = 0.5 * (xmin_a + xmax_a)
                ymid = 0.5 * (ymin_a + ymax_a)
                nouvelles_mailles.extend([
                    (xmin_a, xmid, ymin_a, ymid, niv_a + 1, True),
                    (xmid, xmax_a, ymin_a, ymid, niv_a + 1, True),
                    (xmin_a, xmid, ymid, ymax_a, niv_a + 1, True),
                    (xmid, xmax_a, ymid, ymax_a, niv_a + 1, True)
                ])
            else:
                nouvelles_mailles.append((xmin_a, xmax_a, ymin_a, ymax_a, niv_a, deja_ajoute))

        mailles = nouvelles_mailles
        if not a_subdivise:
            break

    return mailles, passes - 1

# lancement et bilan
t0 = time.perf_counter()
mailles_avant = generer_quadtree_brut(x_proton, y_proton)
aretes_avant = detecter_aretes_interdites(mailles_avant)

mailles_apres, nb_passes = equilibrer_maillage_2_1(mailles_avant)
aretes_apres = detecter_aretes_interdites(mailles_apres)
dt_ms = (time.perf_counter() - t0) * 1000.0

nb_mailles_tampon = 0
for m in mailles_apres:
    if m[5]:
        nb_mailles_tampon += 1

print("--- BILAN DE L'ÉQUILIBRAGE 2:1 DU QUADTREE ---")
print(f"Mailles avant équilibrage        : {len(mailles_avant)} (dont {len(aretes_avant)} sauts >= 2 niveaux)")
print(f"Mailles après équilibrage 2:1    : {len(mailles_apres)} (dont {len(aretes_apres)} saut interdit)")
print(f"Mailles de transition ajoutées   : +{nb_mailles_tampon} mailles en {nb_passes} passes ({dt_ms:.1f} ms)")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.2))

# panneau gauche : avant équilibrage
for xmin, xmax, ymin, ymax, niv, _ in mailles_avant:
    carre = plt.Rectangle((xmin * 100, ymin * 100), (xmax - xmin) * 100, (ymax - ymin) * 100,
                          facecolor="#161b22", edgecolor="white", linewidth=0.4)
    ax1.add_patch(carre)

for (x0, y0), (x1, y1) in aretes_avant:
    ax1.plot([x0 * 100, x1 * 100], [y0 * 100, y1 * 100], color="#ff3b30", linewidth=2.0)

ax1.add_patch(plt.Circle((x_proton * 100, y_proton * 100), R0 * 100,
                         fill=False, edgecolor="cyan", linestyle="--", linewidth=1.4))
ax1.set_xlim(0, 100)
ax1.set_ylim(0, 100)
ax1.set_aspect("equal")
ax1.set_xlabel("Position x [fm]")
ax1.set_ylabel("Position y [fm]")
ax1.set_title(f"Avant équilibrage ({len(mailles_avant)} mailles — {len(aretes_avant)} sauts interdits)")
ax1.legend(handles=[
    Line2D([0], [0], color="#ff3b30", lw=2.2, label="Interface illégale (écart >= 2 niveaux)"),
    Line2D([0], [0], color="cyan", lw=1.4, ls="--", label="Proton (R0 = 1 fm)")
], loc="upper right", fontsize=8.5)

# panneau droit : après équilibrage 2:1
for xmin, xmax, ymin, ymax, niv, est_tampon in mailles_apres:
    if est_tampon:
        couleur_fond = "#1f6feb"
        alpha_fond = 0.45
    else:
        couleur_fond = "#161b22"
        alpha_fond = 1.0
    carre = plt.Rectangle((xmin * 100, ymin * 100), (xmax - xmin) * 100, (ymax - ymin) * 100,
                          facecolor=couleur_fond, alpha=alpha_fond, edgecolor="white", linewidth=0.4)
    ax2.add_patch(carre)

ax2.add_patch(plt.Circle((x_proton * 100, y_proton * 100), R0 * 100,
                         fill=False, edgecolor="cyan", linestyle="--", linewidth=1.4))
ax2.set_xlim(0, 100)
ax2.set_ylim(0, 100)
ax2.set_aspect("equal")
ax2.set_xlabel("Position x [fm]")
ax2.set_ylabel("Position y [fm]")
ax2.set_title(f"Après équilibrage 2:1 ({len(mailles_apres)} mailles — 0 saut interdit)")
ax2.legend(handles=[
    Patch(facecolor="#1f6feb", alpha=0.55, edgecolor="white", label=f"Mailles de transition ajoutées (+{nb_mailles_tampon})"),
    Line2D([0], [0], color="cyan", lw=1.4, ls="--", label="Proton (R0 = 1 fm)")
], loc="upper right", fontsize=8.5)

plt.tight_layout()
plt.savefig("figures/10_equilibrage_2_1.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("Figure enregistrée : figures/10_equilibrage_2_1.png")