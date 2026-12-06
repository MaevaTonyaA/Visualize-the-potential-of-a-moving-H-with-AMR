import math
import time
import matplotlib.pyplot as plt

# paramètres du cube 3D (100 fm) et du proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys

x_proton, y_proton, z_proton = 0.42, 0.58, 0.50

# réglages du découpage 3D (octree)
N_base = 8
niveau_max = 7
seuil_eps = 0.25

# potentiel régularisé en 3D
def potentiel_reg_3d(x, y, z, xp, yp, zp):
    dx = x - xp
    dy = y - yp
    dz = z - zp
    r = math.sqrt(dx * dx + dy * dy + dz * dz)

    if r > R0:
        return 1.0 / r
    else:
        return (3.0 - (r / R0) ** 2) / (2.0 * R0)

# interpolation trilinéaire entre les 8 sommets d'un cube
def valeur_sur_bloc_3d(xi, eta, zeta, c000, c100, c010, c110, c001, c101, c011, c111):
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

# erreur maximale mesurée sur 15 points internes et sur les faces du cube
def calculer_erreur_cube(xmin, xmax, ymin, ymax, zmin, zmax, xp, yp, zp):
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
        (0.25, 0.75, 0.75), (0.75, 0.75, 0.75),
        (0.50, 0.50, 0.00), (0.50, 0.50, 1.00),
        (0.50, 0.00, 0.50), (0.50, 1.00, 0.50),
        (0.00, 0.50, 0.50), (1.00, 0.50, 0.50)
    ]

    erreur_max = 0.0
    for xi, eta, zeta in points_test:
        x_pt = xmin + xi * (xmax - xmin)
        y_pt = ymin + eta * (ymax - ymin)
        z_pt = zmin + zeta * (zmax - zmin)

        phi_interp = valeur_sur_bloc_3d(
            xi, eta, zeta, c000, c100, c010, c110, c001, c101, c011, c111
        )
        phi_vrai = potentiel_reg_3d(x_pt, y_pt, z_pt, xp, yp, zp)
        erreur = abs(phi_vrai - phi_interp)

        if erreur > erreur_max:
            erreur_max = erreur

    return erreur_max

# découpe un cube en 8 sous-cubes si l'erreur dépasse le seuil
def subdiviser_3d(xmin, xmax, ymin, ymax, zmin, zmax, niveau, xp, yp, zp, cubes_finaux):
    erreur = calculer_erreur_cube(xmin, xmax, ymin, ymax, zmin, zmax, xp, yp, zp)

    if erreur > seuil_eps and niveau < niveau_max:
        xmid = 0.5 * (xmin + xmax)
        ymid = 0.5 * (ymin + ymax)
        zmid = 0.5 * (zmin + zmax)

        # 4 sous-cubes du bas
        subdiviser_3d(xmin, xmid, ymin, ymid, zmin, zmid, niveau + 1, xp, yp, zp, cubes_finaux)
        subdiviser_3d(xmid, xmax, ymin, ymid, zmin, zmid, niveau + 1, xp, yp, zp, cubes_finaux)
        subdiviser_3d(xmin, xmid, ymid, ymax, zmin, zmid, niveau + 1, xp, yp, zp, cubes_finaux)
        subdiviser_3d(xmid, xmax, ymid, ymax, zmin, zmid, niveau + 1, xp, yp, zp, cubes_finaux)

        # 4 sous-cubes du haut
        subdiviser_3d(xmin, xmid, ymin, ymid, zmid, zmax, niveau + 1, xp, yp, zp, cubes_finaux)
        subdiviser_3d(xmid, xmax, ymin, ymid, zmid, zmax, niveau + 1, xp, yp, zp, cubes_finaux)
        subdiviser_3d(xmin, xmid, ymid, ymax, zmid, zmax, niveau + 1, xp, yp, zp, cubes_finaux)
        subdiviser_3d(xmid, xmax, ymid, ymax, zmid, zmax, niveau + 1, xp, yp, zp, cubes_finaux)
    else:
        cubes_finaux.append((xmin, xmax, ymin, ymax, zmin, zmax, niveau))

def generer_octree_3d(xp, yp, zp):
    cubes_finaux = []
    largeur_base = 1.0 / N_base

    for i in range(N_base):
        for j in range(N_base):
            for k in range(N_base):
                xmin, xmax = i * largeur_base, (i + 1) * largeur_base
                ymin, ymax = j * largeur_base, (j + 1) * largeur_base
                zmin, zmax = k * largeur_base, (k + 1) * largeur_base
                subdiviser_3d(xmin, xmax, ymin, ymax, zmin, zmax, 0, xp, yp, zp, cubes_finaux)

    return cubes_finaux

# calcul et bilan 3D
print("Construction de l'Octree 3D en cours...")
t_debut = time.perf_counter()
cubes_3d = generer_octree_3d(x_proton, y_proton, z_proton)
temps_s = time.perf_counter() - t_debut

nb_unif_1D = N_base * (2 ** niveau_max)
nb_unif_3D = nb_unif_1D ** 3
nb_octree = len(cubes_3d)

print("--- BILAN DU MAILLAGE ADAPTATIF 3D (OCTREE) ---")
print("Nombre de cubes Octree 3D     :", nb_octree)
print("Grille uniforme 3D équivalente:", nb_unif_3D, "cubes (1024 x 1024 x 1024)")
print("Gain en nombre de mailles 3D  :", round(nb_unif_3D / nb_octree, 1), "fois moins de cubes !")
print("Temps de calcul 3D            :", round(temps_s, 2), "s")

# sélection des cubes traversés par le plan horizontal z = z_proton
coupe_2d = []
for cube in cubes_3d:
    if cube[4] <= z_proton < cube[5]:
        coupe_2d.append(cube)

cmap = plt.get_cmap("inferno")
norm = plt.Normalize(vmin=0.0, vmax=150.0)

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

for idx, ax in enumerate(axes):
    for xmin, xmax, ymin, ymax, zmin, zmax, niv in coupe_2d:
        xc = 0.5 * (xmin + xmax)
        yc = 0.5 * (ymin + ymax)
        val_phi = potentiel_reg_3d(xc, yc, z_proton, x_proton, y_proton, z_proton)

        carre = plt.Rectangle((xmin * 100, ymin * 100),
                              (xmax - xmin) * 100, (ymax - ymin) * 100,
                              facecolor=cmap(norm(val_phi)),
                              edgecolor="white", linewidth=0.35)
        ax.add_patch(carre)

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    fig.colorbar(sm, ax=ax, label=r"Potentiel 3D dans le plan $z = 50\,$fm")

    cercle_proton = plt.Circle((x_proton * 100, y_proton * 100), R0 * 100,
                               fill=False, edgecolor="cyan", linestyle="--", linewidth=1.5,
                               label="Section du proton (R0 = 1 fm)")
    ax.add_patch(cercle_proton)

    ax.set_aspect("equal")
    ax.set_xlabel("Position x [fm]")
    ax.set_ylabel("Position y [fm]")
    ax.legend(loc="upper right")

    if idx == 0:
        ax.set_title("Coupe 2D de l'Octree 3D (boîte 100 × 100 fm)")
        ax.set_xlim(0, 100)
        ax.set_ylim(0, 100)
    else:
        ax.set_title("Zoom sur la coupe 3D (fenêtre 12 × 12 fm)")
        ax.set_xlim(x_proton * 100 - 6, x_proton * 100 + 6)
        ax.set_ylim(y_proton * 100 - 6, y_proton * 100 + 6)

plt.tight_layout()
plt.savefig("figures/07_octree_3d_coupe.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("Figure enregistrée : figures/07_octree_3d_coupe.png")