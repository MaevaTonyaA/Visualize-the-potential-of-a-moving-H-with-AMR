import math
import matplotlib.pyplot as plt

# paramètres de la boîte (100 fm) et du proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys

def potentiel_reg(x, y, xp, yp):
    dx = x - xp
    dy = y - yp
    r = math.sqrt(dx * dx + dy * dy)

    if r > R0:
        return 1.0 / r
    else:
        return (3.0 - (r / R0) ** 2) / (2.0 * R0)

# interpolation bilinéaire entre les 4 coins d'une maille (xi et eta entre 0 et 1)
def valeur_sur_dalle_plate(xi, eta, p_bg, p_bd, p_hg, p_hd):
    return (
        (1.0 - xi) * (1.0 - eta) * p_bg
        + xi * (1.0 - eta) * p_bd
        + (1.0 - xi) * eta * p_hg
        + xi * eta * p_hd
    )

# écart max entre le vrai potentiel et la dalle plate sur 5 points de la maille
def calculer_erreur_maille(xmin, xmax, ymin, ymax, xp, yp):
    p_bg = potentiel_reg(xmin, ymin, xp, yp)
    p_bd = potentiel_reg(xmax, ymin, xp, yp)
    p_hg = potentiel_reg(xmin, ymax, xp, yp)
    p_hd = potentiel_reg(xmax, ymax, xp, yp)

    points_test = [
        (0.50, 0.50),
        (0.25, 0.25),
        (0.75, 0.25),
        (0.25, 0.75),
        (0.75, 0.75)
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

# test sur 3 mailles de taille 0.2 x 0.2 avec le proton au centre
x_proton, y_proton = 0.5, 0.5

err_loin = calculer_erreur_maille(0.0, 0.2, 0.0, 0.2, x_proton, y_proton)
err_proche = calculer_erreur_maille(0.2, 0.4, 0.4, 0.6, x_proton, y_proton)
err_centre = calculer_erreur_maille(0.4, 0.6, 0.4, 0.6, x_proton, y_proton)

print("--- COMPARAISON DES ERREURS PAR MAILLE ---")
print("1. Maille loin du proton   :", round(err_loin, 4))
print("2. Maille proche du proton :", round(err_proche, 4))
print("3. Maille sur le proton    :", round(err_centre, 2))

# affichage des 3 mailles dans la boîte
fig, ax = plt.subplots(figsize=(6, 6))

mailles_test = [
    (0.0, 0.2, 0.0, 0.2, "seagreen", f"Loin\nErr = {round(err_loin, 3)}"),
    (0.2, 0.4, 0.4, 0.6, "darkorange", f"Proche\nErr = {round(err_proche, 2)}"),
    (0.4, 0.6, 0.4, 0.6, "crimson", f"Sur proton\nErr = {round(err_centre, 1)}")
]

for xmin, xmax, ymin, ymax, couleur, texte in mailles_test:
    largeur = (xmax - xmin) * 100
    hauteur = (ymax - ymin) * 100
    carre = plt.Rectangle((xmin * 100, ymin * 100), largeur, hauteur,
                          facecolor=couleur, alpha=0.25, edgecolor=couleur, linewidth=2)
    ax.add_patch(carre)
    ax.text((xmin + xmax) * 50, (ymin + ymax) * 50, texte,
            ha="center", va="center", fontweight="bold", fontsize=9)

proton = plt.Circle((50, 50), 1.0, color="black", label="Proton (R0 = 1 fm)")
ax.add_patch(proton)

ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.set_aspect("equal")
ax.set_xlabel("Position x [fm]")
ax.set_ylabel("Position y [fm]")
ax.set_title("Test 2 : Détection automatique de la courbure")
ax.legend()
plt.grid(True, alpha=0.3)
plt.savefig("figures/02_erreur_maille.png", dpi=200, bbox_inches="tight")
plt.show()