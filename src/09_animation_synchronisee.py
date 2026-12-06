import math
import random
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from mpl_toolkits.mplot3d.art3d import Line3DCollection

random.seed(42)

# paramètres de la boîte (100 fm) et du proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys

N_base = 8
niveau_max = 7
seuil_eps = 0.25

# position et direction initiales du proton (cachées au maillage)
xp = random.uniform(0.20, 0.80)
yp = random.uniform(0.20, 0.80)
direction = random.uniform(0.0, 2.0 * math.pi)

def deplacer_aleatoirement(x_actuel, y_actuel, dir_actuelle):
    dir_actuelle = dir_actuelle + random.uniform(-0.85, 0.85)
    pas = 0.035

    nx = x_actuel + pas * math.cos(dir_actuelle)
    ny = y_actuel + pas * math.sin(dir_actuelle)

    if nx < 0.08:
        dir_actuelle = math.pi - dir_actuelle
        nx = 0.08
    elif nx > 0.92:
        dir_actuelle = math.pi - dir_actuelle
        nx = 0.92

    if ny < 0.08:
        dir_actuelle = -dir_actuelle
        ny = 0.08
    elif ny > 0.92:
        dir_actuelle = -dir_actuelle
        ny = 0.92

    return nx, ny, dir_actuelle

def mesurer_potentiel(x, y):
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

def calculer_erreur_maille(xmin, xmax, ymin, ymax):
    p_bg = mesurer_potentiel(xmin, ymin)
    p_bd = mesurer_potentiel(xmax, ymin)
    p_hg = mesurer_potentiel(xmin, ymax)
    p_hd = mesurer_potentiel(xmax, ymax)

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
        phi_vrai = mesurer_potentiel(x_pt, y_pt)
        err = abs(phi_vrai - phi_plat)
        if err > erreur_max:
            erreur_max = err

    return erreur_max

def subdiviser(xmin, xmax, ymin, ymax, niveau, mailles_finales):
    erreur = calculer_erreur_maille(xmin, xmax, ymin, ymax)

    if erreur > seuil_eps and niveau < niveau_max:
        xmid = 0.5 * (xmin + xmax)
        ymid = 0.5 * (ymin + ymax)
        subdiviser(xmin, xmid, ymin, ymid, niveau + 1, mailles_finales)
        subdiviser(xmid, xmax, ymin, ymid, niveau + 1, mailles_finales)
        subdiviser(xmin, xmid, ymid, ymax, niveau + 1, mailles_finales)
        subdiviser(xmid, xmax, ymid, ymax, niveau + 1, mailles_finales)
    else:
        mailles_finales.append((xmin, xmax, ymin, ymax, niveau))

def generer_maillage_amr():
    mailles_finales = []
    largeur_base = 1.0 / N_base
    for i in range(N_base):
        for j in range(N_base):
            subdiviser(
                i * largeur_base, (i + 1) * largeur_base,
                j * largeur_base, (j + 1) * largeur_base,
                0, mailles_finales
            )
    return mailles_finales

# préparation de l'animation double (relief 3D à gauche, vue 2D à droite)
nb_images = 36
trace_x, trace_y = [], []

grille_1d = np.linspace(0.0, 1.0, 101)
X_grid, Y_grid = np.meshgrid(grille_1d, grille_1d)

cmap = plt.get_cmap("inferno")
norm = plt.Normalize(vmin=0.0, vmax=150.0)

fig = plt.figure(figsize=(14, 6.2))
plt.subplots_adjust(left=0.04, right=0.87, wspace=0.28)

ax_3d = fig.add_subplot(1, 2, 1, projection="3d")
ax_2d = fig.add_subplot(1, 2, 2)

cax = fig.add_axes([0.90, 0.15, 0.018, 0.70])
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
fig.colorbar(sm, cax=cax, label=r"Potentiel adimensionné $\tilde{\varphi}$")

def mettre_a_jour(frame):
    global xp, yp, direction
    ax_3d.clear()
    ax_2d.clear()

    if frame > 0:
        xp, yp, direction = deplacer_aleatoirement(xp, yp, direction)

    trace_x.append(xp * 100)
    trace_y.append(yp * 100)

    mailles = generer_maillage_amr()

    # panneau gauche : surface 3D et grille projetée au sol
    Z_grid = np.zeros_like(X_grid)
    for i in range(101):
        for j in range(101):
            Z_grid[i, j] = mesurer_potentiel(X_grid[i, j], Y_grid[i, j])

    ax_3d.plot_surface(X_grid * 100, Y_grid * 100, Z_grid, cmap=cmap, norm=norm,
                       rstride=2, cstride=2, alpha=0.88, antialiased=True)

    segments_sol = []
    for xmin, xmax, ymin, ymax, niv in mailles:
        x0, x1, y0, y1 = xmin * 100, xmax * 100, ymin * 100, ymax * 100
        segments_sol.extend([
            [(x0, y0, 0), (x1, y0, 0)], [(x1, y0, 0), (x1, y1, 0)],
            [(x1, y1, 0), (x0, y1, 0)], [(x0, y1, 0), (x0, y0, 0)]
        ])
    ax_3d.add_collection3d(Line3DCollection(segments_sol, colors="royalblue", linewidths=0.4, alpha=0.75))
    ax_3d.plot(trace_x, trace_y, zs=0, zdir="z", color="black", linestyle=":", linewidth=1.2)

    ax_3d.set_xlim(0, 100)
    ax_3d.set_ylim(0, 100)
    ax_3d.set_zlim(0, 155)
    ax_3d.set_xlabel("x [fm]")
    ax_3d.set_ylabel("y [fm]")
    ax_3d.set_zlabel(r"Potentiel $\tilde{\varphi}$")
    ax_3d.set_title("Relief 3D du potentiel & grille au sol")
    ax_3d.view_init(elev=28, azim=-55)

    # panneau droit : vue 2D de dessus
    for xmin, xmax, ymin, ymax, niv in mailles:
        xc = 0.5 * (xmin + xmax)
        yc = 0.5 * (ymin + ymax)
        val_phi = mesurer_potentiel(xc, yc)

        carre = plt.Rectangle((xmin * 100, ymin * 100),
                              (xmax - xmin) * 100, (ymax - ymin) * 100,
                              facecolor=cmap(norm(val_phi)),
                              edgecolor="white", linewidth=0.35)
        ax_2d.add_patch(carre)

    ax_2d.plot(trace_x, trace_y, color="lightgray", linestyle=":", linewidth=1.2,
               label="Trajectoire aléatoire")
    proton = plt.Circle((xp * 100, yp * 100), R0 * 100,
                        fill=False, edgecolor="cyan", linestyle="--", linewidth=1.5,
                        label="Proton (R0 = 1 fm)")
    ax_2d.add_patch(proton)

    ax_2d.set_xlim(0, 100)
    ax_2d.set_ylim(0, 100)
    ax_2d.set_aspect("equal")
    ax_2d.set_xlabel("Position x [fm]")
    ax_2d.set_ylabel("Position y [fm]")
    ax_2d.set_title(f"Vue 2D AMR — Étape {frame + 1}/{nb_images} ({len(mailles)} mailles)")
    ax_2d.legend(loc="upper right", fontsize=8.5)

print("Génération de l'animation synchronisée 3D/2D (patiente ~20-25 secondes)...")
anim = FuncAnimation(fig, mettre_a_jour, frames=nb_images, interval=100, repeat=False)
anim.save("animations/09_animation_synchronisee_3d_2d.gif", writer="pillow", fps=10)
plt.close(fig)
print("Animation enregistrée avec succès dans : animations/09_animation_synchronisee_3d_2d.gif")