import math
import random
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

random.seed(42)

# paramètres de la boîte (100 fm) et du proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys

# réglages du maillage adaptatif
N_base = 8
niveau_max = 7
seuil_eps = 0.25

# position et direction de départ du proton (cachées au maillage)
xp = random.uniform(0.15, 0.85)
yp = random.uniform(0.15, 0.85)
direction = random.uniform(0.0, 2.0 * math.pi)

# déplace le proton au hasard avec rebond sur les bords de la boîte
def deplacer_aleatoirement(x_actuel, y_actuel, dir_actuelle):
    dir_actuelle = dir_actuelle + random.uniform(-0.9, 0.9)
    pas = 0.035  # déplacement de 3.5 fm par image

    nouveau_x = x_actuel + pas * math.cos(dir_actuelle)
    nouveau_y = y_actuel + pas * math.sin(dir_actuelle)

    if nouveau_x < 0.05:
        dir_actuelle = math.pi - dir_actuelle
        nouveau_x = 0.05
    elif nouveau_x > 0.95:
        dir_actuelle = math.pi - dir_actuelle
        nouveau_x = 0.95

    if nouveau_y < 0.05:
        dir_actuelle = -dir_actuelle
        nouveau_y = 0.05
    elif nouveau_y > 0.95:
        dir_actuelle = -dir_actuelle
        nouveau_y = 0.95

    return nouveau_x, nouveau_y, dir_actuelle

# capteur de potentiel : le maillage l'interroge sans connaître xp ni yp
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
        phi_vrai = mesurer_potentiel(x_point, y_point)
        erreur = abs(phi_vrai - phi_plat)

        if erreur > erreur_max:
            erreur_max = erreur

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
            xmin = i * largeur_base
            xmax = (i + 1) * largeur_base
            ymin = j * largeur_base
            ymax = (j + 1) * largeur_base
            subdiviser(xmin, xmax, ymin, ymax, 0, mailles_finales)

    return mailles_finales

# préparation de l'animation
nb_images = 45
trace_x = []
trace_y = []

cmap = plt.get_cmap("inferno")
norm = plt.Normalize(vmin=0.0, vmax=150.0)

fig, ax = plt.subplots(figsize=(6.5, 6.5))
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
fig.colorbar(sm, ax=ax, label=r"Potentiel adimensionné $\tilde{\varphi}$")

def mettre_a_jour(frame):
    global xp, yp, direction
    ax.clear()

    if frame > 0:
        xp, yp, direction = deplacer_aleatoirement(xp, yp, direction)

    trace_x.append(xp * 100)
    trace_y.append(yp * 100)

    mailles = generer_maillage_amr()

    for xmin, xmax, ymin, ymax, niv in mailles:
        xc = 0.5 * (xmin + xmax)
        yc = 0.5 * (ymin + ymax)
        val_phi = mesurer_potentiel(xc, yc)

        carre = plt.Rectangle((xmin * 100, ymin * 100),
                              (xmax - xmin) * 100, (ymax - ymin) * 100,
                              facecolor=cmap(norm(val_phi)),
                              edgecolor="white", linewidth=0.35)
        ax.add_patch(carre)

    ax.plot(trace_x, trace_y, color="lightgray", linestyle=":", linewidth=1.2,
            label="Trajectoire aléatoire")
    proton = plt.Circle((xp * 100, yp * 100), R0 * 100,
                        fill=False, edgecolor="cyan", linestyle="--", linewidth=1.5,
                        label="Proton (R0 = 1 fm)")
    ax.add_patch(proton)

    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_aspect("equal")
    ax.set_xlabel("Position x [fm]")
    ax.set_ylabel("Position y [fm]")
    ax.set_title(f"Recherche aveugle AMR — Étape {frame + 1}/{nb_images} ({len(mailles)} mailles)")
    ax.legend(loc="upper right")

print("Simulation aléatoire en cours...")
anim = FuncAnimation(fig, mettre_a_jour, frames=nb_images, interval=90, repeat=False)
anim.save("animations/04_proton_aleatoire.gif", writer="pillow", fps=10)
plt.close(fig)
print("Animation enregistrée avec succès dans : animations/04_proton_aleatoire.gif")