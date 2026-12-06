import math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# paramètres de la boîte (100 fm) et du proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys  # rayon sans dimension = 0.01
seuil_eps = 0.25

# proton placé au centre de la boîte (50 fm, 50 fm)
x_proton, y_proton = 0.5, 0.5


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


# 9 points de test utilisés dans le Quadtree (centre, 4 quarts, 4 milieux d'arêtes)
POINTS_TEST = [
    (0.50, 0.50),
    (0.25, 0.25), (0.75, 0.25),
    (0.25, 0.75), (0.75, 0.75),
    (0.50, 0.00), (0.50, 1.00),
    (0.00, 0.50), (1.00, 0.50),
]


def tracer_maille_3d(ax, xmin, xmax, ymin, ymax, titre, elev=26, azim=-48):
    # potentiel exact aux 4 coins de la maille
    p_bg = potentiel_reg(xmin, ymin, x_proton, y_proton)
    p_bd = potentiel_reg(xmax, ymin, x_proton, y_proton)
    p_hg = potentiel_reg(xmin, ymax, x_proton, y_proton)
    p_hd = potentiel_reg(xmax, ymax, x_proton, y_proton)

    # grille fine sur la maille pour afficher la surface exacte et la dalle bilinéaire
    n_grid = 55
    xi_1d = np.linspace(0.0, 1.0, n_grid)
    eta_1d = np.linspace(0.0, 1.0, n_grid)
    XI, ETA = np.meshgrid(xi_1d, eta_1d)

    X = xmin + XI * (xmax - xmin)
    Y = ymin + ETA * (ymax - ymin)
    Z_exact = np.zeros_like(X)
    Z_dalle = np.zeros_like(X)

    for i in range(n_grid):
        for j in range(n_grid):
            Z_exact[i, j] = potentiel_reg(X[i, j], Y[i, j], x_proton, y_proton)
            Z_dalle[i, j] = valeur_sur_dalle_plate(XI[i, j], ETA[i, j], p_bg, p_bd, p_hg, p_hd)

    # surface exacte (courbe) et dalle bilinéaire (plate)
    ax.plot_surface(
        X * 100, Y * 100, Z_exact,
        cmap="inferno", alpha=0.82, edgecolor="none", antialiased=True
    )
    ax.plot_surface(
        X * 100, Y * 100, Z_dalle,
        color="deepskyblue", alpha=0.35, edgecolor="steelblue",
        linewidth=0.3, rstride=9, cstride=9
    )

    # 4 coins de la maille (points d'ancrage de la dalle plate)
    coins_x = [xmin * 100, xmax * 100, xmin * 100, xmax * 100]
    coins_y = [ymin * 100, ymin * 100, ymax * 100, ymax * 100]
    coins_z = [p_bg, p_bd, p_hg, p_hd]
    ax.scatter(coins_x, coins_y, coins_z, color="navy", s=45, zorder=6)

    # segments verticaux rouges aux 9 points de test = écart |phi_exact - phi_dalle|
    erreur_max = 0.0
    for xi, eta in POINTS_TEST:
        x_pt = xmin + xi * (xmax - xmin)
        y_pt = ymin + eta * (ymax - ymin)
        phi_vrai = potentiel_reg(x_pt, y_pt, x_proton, y_proton)
        phi_plat = valeur_sur_dalle_plate(xi, eta, p_bg, p_bd, p_hg, p_hd)
        err = abs(phi_vrai - phi_plat)
        if err > erreur_max:
            erreur_max = err

        ax.plot(
            [x_pt * 100, x_pt * 100],
            [y_pt * 100, y_pt * 100],
            [phi_plat, phi_vrai],
            color="red", linewidth=2.0, zorder=7
        )
        ax.scatter([x_pt * 100], [y_pt * 100], [phi_vrai], color="red", s=18, zorder=8)
        ax.scatter([x_pt * 100], [y_pt * 100], [phi_plat], color="deepskyblue", edgecolor="black", s=18, zorder=8)

    decision = "SUBDIVISER (> 0.25)" if erreur_max > seuil_eps else "CONSERVER (<= 0.25)"
    ax.set_xlabel("x [fm]")
    ax.set_ylabel("y [fm]")
    ax.set_zlabel(r"Potentiel $\tilde{\varphi}$")
    ax.set_title(f"{titre}\nÉcart max = {erreur_max:.3f}  →  {decision}", fontsize=10.5)
    ax.view_init(elev=elev, azim=azim)
    return erreur_max


fig = plt.figure(figsize=(14, 6.2))

# panneau gauche : maille centrée sur le proton [40, 60] x [40, 60] fm
ax1 = fig.add_subplot(1, 2, 1, projection="3d")
err_centre = tracer_maille_3d(ax1, 0.4, 0.6, 0.4, 0.6, "Maille sur le proton (forte courbure)")

# panneau droit : maille loin du proton [0, 20] x [0, 20] fm
ax2 = fig.add_subplot(1, 2, 2, projection="3d")
err_loin = tracer_maille_3d(ax2, 0.0, 0.2, 0.0, 0.2, "Maille loin du proton (quasi plate)")

# légende commune
legende = [
    Patch(facecolor="darkorange", alpha=0.82, label=r"Potentiel exact $\tilde{\varphi}(x, y)$"),
    Patch(facecolor="deepskyblue", alpha=0.40, edgecolor="steelblue", label="Dalle bilinéaire (4 coins)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="navy", markersize=7, label="4 sommets d'interpolation"),
    Line2D([0], [0], color="red", lw=2.2, label=r"Écart $|\tilde{\varphi}_{\mathrm{exact}} - \tilde{\varphi}_{\mathrm{dalle}}|$ (9 pts)"),
]
fig.legend(handles=legende, loc="lower center", ncol=4, frameon=True, fontsize=9.5, bbox_to_anchor=(0.5, 0.01))

plt.tight_layout(rect=[0, 0.07, 1, 1])
plt.savefig("figures/02b_courbure_dalle_3d.png", dpi=200, bbox_inches="tight")
print(f"Écart max (sur le proton) : {err_centre:.3f}")
print(f"Écart max (loin du proton): {err_loin:.4f}")
print("Figure enregistrée : figures/02b_courbure_dalle_3d.png")
plt.show()
