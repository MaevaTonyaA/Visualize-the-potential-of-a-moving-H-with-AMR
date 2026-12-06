import math
import random
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

random.seed(42)

# paramètres de la boîte (100 fm) et d'un proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys

# réglages du maillage adaptatif
N_base = 8
niveau_max = 7
seuil_eps = 0.25

# positions et directions de départ des deux protons (cachées au maillage)
xp1 = random.uniform(0.20, 0.45)
yp1 = random.uniform(0.20, 0.80)
dir1 = random.uniform(0.0, 2.0 * math.pi)

xp2 = random.uniform(0.55, 0.80)
yp2 = random.uniform(0.20, 0.80)
dir2 = random.uniform(0.0, 2.0 * math.pi)

# déplace une particule au hasard avec rebond sur les bords
def avancer_particule(xp, yp, direction):
    direction = direction + random.uniform(-0.8, 0.8)
    pas = 0.032

    nx = xp + pas * math.cos(direction)
    ny = yp + pas * math.sin(direction)

    if nx < 0.06:
        direction = math.pi - direction
        nx = 0.06
    elif nx > 0.94:
        direction = math.pi - direction
        nx = 0.94

    if ny < 0.06:
        direction = -direction
        ny = 0.06
    elif ny > 0.94:
        direction = -direction
        ny = 0.94

    return nx, ny, direction

# potentiel régularisé créé par un seul proton
def potentiel_unitaire(x, y, xp, yp):
    dx = x - xp
    dy = y - yp
    r = math.sqrt(dx * dx + dy * dy)

    if r > R0:
        return 1.0 / r
    else:
        return (3.0 - (r / R0) ** 2) / (2.0 * R0)

# capteur aveugle : somme des potentiels des deux protons
def mesurer_potentiel(x, y):
    phi1 = potentiel_unitaire(x, y, xp1, yp1)
    phi2 = potentiel_unitaire(x, y, xp2, yp2)
    return phi1 + phi2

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

# animation du suivi simultané des deux protons
nb_images = 40
trace_x1, trace_y1 = [], []
trace_x2, trace_y2 = [], []

cmap = plt.get_cmap("inferno")
norm = plt.Normalize(vmin=0.0, vmax=160.0)

fig, ax = plt.subplots(figsize=(6.5, 6.5))
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
fig.colorbar(sm, ax=ax, label=r"Potentiel total adimensionné $\tilde{\varphi}_1 + \tilde{\varphi}_2$")

def mettre_a_jour(frame):
    global xp1, yp1, dir1, xp2, yp2, dir2
    ax.clear()

    if frame > 0:
        xp1, yp1, dir1 = avancer_particule(xp1, yp1, dir1)
        xp2, yp2, dir2 = avancer_particule(xp2, yp2, dir2)

    trace_x1.append(xp1 * 100)
    trace_y1.append(yp1 * 100)
    trace_x2.append(xp2 * 100)
    trace_y2.append(yp2 * 100)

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

    ax.plot(trace_x1, trace_y1, color="lightgray", linestyle=":", linewidth=1.1, label="Trajectoire Proton 1")
    ax.plot(trace_x2, trace_y2, color="skyblue", linestyle=":", linewidth=1.1, label="Trajectoire Proton 2")

    p1 = plt.Circle((xp1 * 100, yp1 * 100), R0 * 100,
                    fill=False, edgecolor="cyan", linestyle="--", linewidth=1.5, label="Protons (R0 = 1 fm)")
    p2 = plt.Circle((xp2 * 100, yp2 * 100), R0 * 100,
                    fill=False, edgecolor="cyan", linestyle="--", linewidth=1.5)
    ax.add_patch(p1)
    ax.add_patch(p2)

    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_aspect("equal")
    ax.set_xlabel("Position x [fm]")
    ax.set_ylabel("Position y [fm]")
    ax.set_title(f"AMR Multi-Protons — Étape {frame + 1}/{nb_images} ({len(mailles)} mailles)")
    ax.legend(loc="upper right", fontsize=8)

print("Simulation à 2 protons en cours (patiente ~15 secondes)...")
anim = FuncAnimation(fig, mettre_a_jour, frames=nb_images, interval=90, repeat=False)
anim.save("animations/06_deux_protons.gif", writer="pillow", fps=10)
plt.close(fig)
print("Animation enregistrée avec succès dans : animations/06_deux_protons.gif")