import math
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection

# paramètres de la boîte (100 fm) et du proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys
N_base = 8
niveau_max = 7
seuil_eps = 0.25

def potentiel_reg_2d(x, y, xp, yp):
    dx = x - xp
    dy = y - yp
    r = math.sqrt(dx * dx + dy * dy)
    if r > R0:
        return 1.0 / r
    else:
        return (3.0 - (r / R0) ** 2) / (2.0 * R0)

def potentiel_reg_3d(x, y, z, xp, yp, zp):
    dx = x - xp
    dy = y - yp
    dz = z - zp
    r = math.sqrt(dx * dx + dy * dy + dz * dz)
    if r > R0:
        return 1.0 / r
    else:
        return (3.0 - (r / R0) ** 2) / (2.0 * R0)

# outils pour le quadtree 2D
def valeur_dalle_2d(xi, eta, p_bg, p_bd, p_hg, p_hd):
    return (
        (1.0 - xi) * (1.0 - eta) * p_bg
        + xi * (1.0 - eta) * p_bd
        + (1.0 - xi) * eta * p_hg
        + xi * eta * p_hd
    )

def subdiviser_2d(xmin, xmax, ymin, ymax, niveau, xp, yp, mailles):
    p_bg = potentiel_reg_2d(xmin, ymin, xp, yp)
    p_bd = potentiel_reg_2d(xmax, ymin, xp, yp)
    p_hg = potentiel_reg_2d(xmin, ymax, xp, yp)
    p_hd = potentiel_reg_2d(xmax, ymax, xp, yp)

    points_test = [
        (0.50, 0.50), (0.25, 0.25), (0.75, 0.25),
        (0.25, 0.75), (0.75, 0.75), (0.50, 0.00),
        (0.50, 1.00), (0.00, 0.50), (1.00, 0.50)
    ]
    err_max = 0.0
    for xi, eta in points_test:
        x_pt = xmin + xi * (xmax - xmin)
        y_pt = ymin + eta * (ymax - ymin)
        err = abs(potentiel_reg_2d(x_pt, y_pt, xp, yp) - valeur_dalle_2d(xi, eta, p_bg, p_bd, p_hg, p_hd))
        if err > err_max:
            err_max = err

    if err_max > seuil_eps and niveau < niveau_max:
        xmid = 0.5 * (xmin + xmax)
        ymid = 0.5 * (ymin + ymax)
        subdiviser_2d(xmin, xmid, ymin, ymid, niveau + 1, xp, yp, mailles)
        subdiviser_2d(xmid, xmax, ymin, ymid, niveau + 1, xp, yp, mailles)
        subdiviser_2d(xmin, xmid, ymid, ymax, niveau + 1, xp, yp, mailles)
        subdiviser_2d(xmid, xmax, ymid, ymax, niveau + 1, xp, yp, mailles)
    else:
        mailles.append((xmin, xmax, ymin, ymax, niveau))

# outils pour l'octree 3D
def valeur_bloc_3d(xi, eta, zeta, c000, c100, c010, c110, c001, c101, c011, c111):
    return (
        (1.0 - xi) * (1.0 - eta) * (1.0 - zeta) * c000
        + xi * (1.0 - eta) * (1.0 - zeta) * c100
        + (1.0 - xi) * eta * (1.0 - zeta) * c010
        + xi * eta * (1.0 - zeta) * c110
        + (1.0 - xi) * (1.0 - eta) * zeta * c001
        + xi * (1.0 - eta) * zeta * c101
        + (1.0 - xi) * eta * zeta * c011
        + xi * eta * zeta * c111
    )

def subdiviser_3d(xmin, xmax, ymin, ymax, zmin, zmax, niveau, xp, yp, zp, cubes):
    c000 = potentiel_reg_3d(xmin, ymin, zmin, xp, yp, zp)
    c100 = potentiel_reg_3d(xmax, ymin, zmin, xp, yp, zp)
    c010 = potentiel_reg_3d(xmin, ymax, zmin, xp, yp, zp)
    c110 = potentiel_reg_3d(xmax, ymax, zmin, xp, yp, zp)
    c001 = potentiel_reg_3d(xmin, ymin, zmax, xp, yp, zp)
    c101 = potentiel_reg_3d(xmax, ymin, zmax, xp, yp, zp)
    c011 = potentiel_reg_3d(xmin, ymax, zmax, xp, yp, zp)
    c111 = potentiel_reg_3d(xmax, ymax, zmax, xp, yp, zp)

    points_test = [
        (0.50, 0.50, 0.50),
        (0.25, 0.25, 0.25), (0.75, 0.25, 0.25),
        (0.25, 0.75, 0.25), (0.75, 0.75, 0.25),
        (0.25, 0.25, 0.75), (0.75, 0.25, 0.75),
        (0.25, 0.75, 0.75), (0.75, 0.75, 0.75)
    ]
    err_max = 0.0
    for xi, eta, zeta in points_test:
        x_pt = xmin + xi * (xmax - xmin)
        y_pt = ymin + eta * (ymax - ymin)
        z_pt = zmin + zeta * (zmax - zmin)
        interp = valeur_bloc_3d(xi, eta, zeta, c000, c100, c010, c110, c001, c101, c011, c111)
        err = abs(potentiel_reg_3d(x_pt, y_pt, z_pt, xp, yp, zp) - interp)
        if err > err_max:
            err_max = err

    if err_max > seuil_eps and niveau < niveau_max:
        xmid = 0.5 * (xmin + xmax)
        ymid = 0.5 * (ymin + ymax)
        zmid = 0.5 * (zmin + zmax)

        subdiviser_3d(xmin, xmid, ymin, ymid, zmin, zmid, niveau + 1, xp, yp, zp, cubes)
        subdiviser_3d(xmid, xmax, ymin, ymid, zmin, zmid, niveau + 1, xp, yp, zp, cubes)
        subdiviser_3d(xmin, xmid, ymid, ymax, zmin, zmid, niveau + 1, xp, yp, zp, cubes)
        subdiviser_3d(xmid, xmax, ymid, ymax, zmin, zmid, niveau + 1, xp, yp, zp, cubes)

        subdiviser_3d(xmin, xmid, ymin, ymid, zmid, zmax, niveau + 1, xp, yp, zp, cubes)
        subdiviser_3d(xmid, xmax, ymin, ymid, zmid, zmax, niveau + 1, xp, yp, zp, cubes)
        subdiviser_3d(xmin, xmid, ymid, ymax, zmid, zmax, niveau + 1, xp, yp, zp, cubes)
        subdiviser_3d(xmid, xmax, ymid, ymax, zmid, zmax, niveau + 1, xp, yp, zp, cubes)
    else:
        cubes.append((xmin, xmax, ymin, ymax, zmin, zmax, niveau))

# figure 1 : nappe 3D du potentiel et maillage projeté au sol
print("Génération de la nappe 3D du potentiel...")
xp_2d, yp_2d = 0.5, 0.5
mailles_2d = []
h0 = 1.0 / N_base

for i in range(N_base):
    for j in range(N_base):
        subdiviser_2d(i * h0, (i + 1) * h0, j * h0, (j + 1) * h0, 0, xp_2d, yp_2d, mailles_2d)

grille = np.linspace(0.0, 1.0, 161)
X, Y = np.meshgrid(grille, grille)
Z = np.zeros_like(X)
for i in range(161):
    for j in range(161):
        Z[i, j] = potentiel_reg_2d(X[i, j], Y[i, j], xp_2d, yp_2d)

fig1 = plt.figure(figsize=(10, 7.5))
ax1 = fig1.add_subplot(1, 1, 1, projection="3d")

surf = ax1.plot_surface(X * 100, Y * 100, Z, cmap="inferno",
                        rstride=2, cstride=2, alpha=0.88, antialiased=True)

segments_sol = []
for xmin, xmax, ymin, ymax, niv in mailles_2d:
    x0, x1, y0, y1 = xmin * 100, xmax * 100, ymin * 100, ymax * 100
    segments_sol.extend([
        [(x0, y0, 0), (x1, y0, 0)],
        [(x1, y0, 0), (x1, y1, 0)],
        [(x1, y1, 0), (x0, y1, 0)],
        [(x0, y1, 0), (x0, y0, 0)]
    ])

collection_sol = Line3DCollection(segments_sol, colors="royalblue", linewidths=0.45, alpha=0.7)
ax1.add_collection3d(collection_sol)

fig1.colorbar(surf, ax=ax1, shrink=0.6, pad=0.1, label=r"Potentiel adimensionné $\tilde{\varphi}$")
ax1.set_xlim(0, 100)
ax1.set_ylim(0, 100)
ax1.set_zlim(0, 155)
ax1.set_xlabel("Position x [fm]")
ax1.set_ylabel("Position y [fm]")
ax1.set_zlabel(r"Hauteur du potentiel $\tilde{\varphi}$")
ax1.set_title("Relief 3D du potentiel régularisé et maillage Quadtree projeté au sol")
ax1.view_init(elev=28, azim=-55)

plt.tight_layout()
plt.savefig("figures/08a_relief_potentiel_3d.png", dpi=200, bbox_inches="tight")
plt.close(fig1)
print("Figure enregistrée : figures/08a_relief_potentiel_3d.png")

# figure 2 : vue 3D écorchée de l'octree
print("Génération de la vue 3D écorchée de l'Octree...")
xp_3d, yp_3d, zp_3d = 0.50, 0.50, 0.50
cubes_3d = []
for i in range(N_base):
    for j in range(N_base):
        for k in range(N_base):
            subdiviser_3d(
                i * h0, (i + 1) * h0, j * h0, (j + 1) * h0, k * h0, (k + 1) * h0,
                0, xp_3d, yp_3d, zp_3d, cubes_3d
            )

def extraire_aretes_cubes(liste_cubes, coupe_ecorchee=True, zoom_rayon=None):
    segments = []
    couleurs = []
    palette = plt.get_cmap("plasma")

    for xmin, xmax, ymin, ymax, zmin, zmax, niv in liste_cubes:
        xc = 0.5 * (xmin + xmax)
        yc = 0.5 * (ymin + ymax)
        zc = 0.5 * (zmin + zmax)

        # on retire un coin du cube pour voir l'intérieur
        if coupe_ecorchee and (xc > xp_3d and yc < yp_3d and zc > zp_3d):
            continue

        if zoom_rayon is not None:
            if (abs(xc - xp_3d) > zoom_rayon or
                abs(yc - yp_3d) > zoom_rayon or
                abs(zc - zp_3d) > zoom_rayon):
                continue

        x0, x1 = xmin * 100, xmax * 100
        y0, y1 = ymin * 100, ymax * 100
        z0, z1 = zmin * 100, zmax * 100

        aretes_cube = [
            [(x0, y0, z0), (x1, y0, z0)], [(x1, y0, z0), (x1, y1, z0)],
            [(x1, y1, z0), (x0, y1, z0)], [(x0, y1, z0), (x0, y0, z0)],
            [(x0, y0, z1), (x1, y0, z1)], [(x1, y0, z1), (x1, y1, z1)],
            [(x1, y1, z1), (x0, y1, z1)], [(x0, y1, z1), (x0, y0, z1)],
            [(x0, y0, z0), (x0, y0, z1)], [(x1, y0, z0), (x1, y0, z1)],
            [(x1, y1, z0), (x1, y1, z1)], [(x0, y1, z0), (x0, y1, z1)]
        ]

        rouge, vert, bleu, _ = palette(niv / niveau_max)
        alpha = 0.08 + 0.55 * (niv / niveau_max) ** 1.5
        rgba = (rouge, vert, bleu, alpha)

        segments.extend(aretes_cube)
        couleurs.extend([rgba] * 12)

    return segments, couleurs

fig2 = plt.figure(figsize=(14, 6.2))

u = np.linspace(0, 2 * np.pi, 24)
v = np.linspace(0, np.pi, 16)
xs = xp_3d * 100 + (R0 * 100) * np.outer(np.cos(u), np.sin(v))
ys = yp_3d * 100 + (R0 * 100) * np.outer(np.sin(u), np.sin(v))
zs = zp_3d * 100 + (R0 * 100) * np.outer(np.ones(np.size(u)), np.cos(v))

ax_g = fig2.add_subplot(1, 2, 1, projection="3d")
segs_g, cols_g = extraire_aretes_cubes(cubes_3d, coupe_ecorchee=True, zoom_rayon=None)
ax_g.add_collection3d(Line3DCollection(segs_g, colors=cols_g, linewidths=0.45))
ax_g.plot_surface(xs, ys, zs, color="cyan", alpha=0.9)
ax_g.set_xlim(0, 100)
ax_g.set_ylim(0, 100)
ax_g.set_zlim(0, 100)
ax_g.set_xlabel("x [fm]")
ax_g.set_ylabel("y [fm]")
ax_g.set_zlabel("z [fm]")
ax_g.set_title("Vue 3D globale de l'Octree (coupe écorchée)")
ax_g.view_init(elev=24, azim=-45)

ax_d = fig2.add_subplot(1, 2, 2, projection="3d")
segs_d, cols_d = extraire_aretes_cubes(cubes_3d, coupe_ecorchee=True, zoom_rayon=0.05)
ax_d.add_collection3d(Line3DCollection(segs_d, colors=cols_d, linewidths=0.55))
ax_d.plot_surface(xs, ys, zs, color="cyan", alpha=0.95)
ax_d.set_xlim(45, 55)
ax_d.set_ylim(45, 55)
ax_d.set_zlim(45, 55)
ax_d.set_xlabel("x [fm]")
ax_d.set_ylabel("y [fm]")
ax_d.set_zlabel("z [fm]")
ax_d.set_title("Zoom 3D sur le cœur (cubes imbriqués autour du proton)")
ax_d.view_init(elev=24, azim=-45)

sm = plt.cm.ScalarMappable(cmap="plasma", norm=plt.Normalize(vmin=0, vmax=niveau_max))
sm.set_array([])
fig2.colorbar(sm, ax=[ax_g, ax_d], shrink=0.7, pad=0.06,
              label="Niveau de subdivision 3D (0 = grand cube, 7 = cube minimal)")

plt.savefig("figures/08b_octree_3d_volumetrique.png", dpi=200, bbox_inches="tight")
plt.close(fig2)
print("Figure enregistrée : figures/08b_octree_3d_volumetrique.png")