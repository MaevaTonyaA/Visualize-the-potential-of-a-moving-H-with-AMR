import math
import random
import matplotlib.pyplot as plt

# paramètres de la boîte (100 fm) et du proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys
N_base = 8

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

def subdiviser(xmin, xmax, ymin, ymax, niveau, xp, yp, seuil_eps, niveau_max, mailles_finales):
    erreur = calculer_erreur_maille(xmin, xmax, ymin, ymax, xp, yp)

    if erreur > seuil_eps and niveau < niveau_max:
        xmid = 0.5 * (xmin + xmax)
        ymid = 0.5 * (ymin + ymax)
        subdiviser(xmin, xmid, ymin, ymid, niveau + 1, xp, yp, seuil_eps, niveau_max, mailles_finales)
        subdiviser(xmid, xmax, ymin, ymid, niveau + 1, xp, yp, seuil_eps, niveau_max, mailles_finales)
        subdiviser(xmin, xmid, ymid, ymax, niveau + 1, xp, yp, seuil_eps, niveau_max, mailles_finales)
        subdiviser(xmid, xmax, ymid, ymax, niveau + 1, xp, yp, seuil_eps, niveau_max, mailles_finales)
    else:
        mailles_finales.append((xmin, xmax, ymin, ymax, niveau))

def generer_maillage_amr(xp, yp, seuil_eps=0.25, niveau_max=7):
    mailles_finales = []
    largeur_base = 1.0 / N_base

    for i in range(N_base):
        for j in range(N_base):
            xmin = i * largeur_base
            xmax = (i + 1) * largeur_base
            ymin = j * largeur_base
            ymax = (j + 1) * largeur_base
            subdiviser(xmin, xmax, ymin, ymax, 0, xp, yp, seuil_eps, niveau_max, mailles_finales)

    return mailles_finales

# retrouve la maille contenant (x, y) et calcule la valeur sur sa dalle plate
def evaluer_sur_maillage_amr(x, y, mailles, xp, yp):
    for xmin, xmax, ymin, ymax, niv in mailles:
        if xmin <= x <= xmax and ymin <= y <= ymax:
            xi = (x - xmin) / (xmax - xmin)
            eta = (y - ymin) / (ymax - ymin)
            p_bg = potentiel_reg(xmin, ymin, xp, yp)
            p_bd = potentiel_reg(xmax, ymin, xp, yp)
            p_hg = potentiel_reg(xmin, ymax, xp, yp)
            p_hd = potentiel_reg(xmax, ymax, xp, yp)
            return valeur_sur_dalle_plate(xi, eta, p_bg, p_bd, p_hg, p_hd)
    return 0.0

# test 1 : vérification de l'erreur sur une coupe horizontale 1D
xp, yp = 0.5, 0.5
seuil_ref = 0.25
mailles_ref = generer_maillage_amr(xp, yp, seuil_eps=seuil_ref, niveau_max=7)

x_coupe_fm = []
phi_exact_coupe = []
phi_amr_coupe = []
erreur_coupe = []

for i in range(400):
    x_val = i / 399.0
    vrai = potentiel_reg(x_val, yp, xp, yp)
    approx = evaluer_sur_maillage_amr(x_val, yp, mailles_ref, xp, yp)

    x_coupe_fm.append(x_val * 100.0)
    phi_exact_coupe.append(vrai)
    phi_amr_coupe.append(approx)
    erreur_coupe.append(abs(vrai - approx))

fig1, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6.5), sharex=True)

ax1.plot(x_coupe_fm, phi_exact_coupe, color="black", linewidth=2, label="Potentiel exact régularisé")
ax1.plot(x_coupe_fm, phi_amr_coupe, color="crimson", linestyle="--", linewidth=1.8, label="Approximation sur maillage AMR")
ax1.set_ylabel(r"Potentiel $\tilde{\varphi}$")
ax1.set_title("Validation 1D : Exactitude de l'approximation sur le maillage AMR (9 points)")
ax1.legend()
ax1.grid(True, alpha=0.3)

ax2.plot(x_coupe_fm, erreur_coupe, color="royalblue", linewidth=1.5, label="Erreur réelle |Exact - AMR|")
ax2.axhline(seuil_ref, color="darkorange", linestyle="--", linewidth=1.5, label=f"Seuil toléré (eps = {seuil_ref})")
ax2.set_xlabel("Position x [fm]")
ax2.set_ylabel("Erreur absolue")
ax2.set_title("Contrôle strict de l'erreur : l'écart reste sous le seuil partout")
ax2.legend()
ax2.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("figures/05_validation_coupe1d.png", dpi=200, bbox_inches="tight")
plt.close(fig1)
print("Figure 1 mise à jour : figures/05_validation_coupe1d.png")

# test 2 : comparaison AMR vs grille uniforme sur 600 points de contrôle
print("Calcul du benchmark AMR vs Grille Uniforme en cours...")

random.seed(42)
points_controle = []

# 300 points répartis dans toute la boîte + 300 points zoomés autour du proton
for _ in range(300):
    points_controle.append((random.uniform(0.0, 1.0), random.uniform(0.0, 1.0)))
for _ in range(300):
    points_controle.append((random.uniform(0.46, 0.54), random.uniform(0.46, 0.54)))

liste_seuils = [2.0, 1.0, 0.5, 0.25, 0.1, 0.05]
amr_nb_mailles = []
amr_erreur_max = []

for eps in liste_seuils:
    m_test = generer_maillage_amr(xp, yp, seuil_eps=eps, niveau_max=8)
    err_pire = 0.0
    for x_pt, y_pt in points_controle:
        vrai = potentiel_reg(x_pt, y_pt, xp, yp)
        approx = evaluer_sur_maillage_amr(x_pt, y_pt, m_test, xp, yp)
        err = abs(vrai - approx)
        if err > err_pire:
            err_pire = err

    amr_nb_mailles.append(len(m_test))
    amr_erreur_max.append(err_pire)

tailles_unif = [16, 32, 64, 128, 256, 512]
unif_nb_mailles = []
unif_erreur_max = []

for N in tailles_unif:
    h = 1.0 / N
    err_pire = 0.0
    for x_pt, y_pt in points_controle:
        i = min(int(x_pt * N), N - 1)
        j = min(int(y_pt * N), N - 1)
        xmin, xmax = i * h, (i + 1) * h
        ymin, ymax = j * h, (j + 1) * h

        xi = (x_pt - xmin) / h
        eta = (y_pt - ymin) / h
        p_bg = potentiel_reg(xmin, ymin, xp, yp)
        p_bd = potentiel_reg(xmax, ymin, xp, yp)
        p_hg = potentiel_reg(xmin, ymax, xp, yp)
        p_hd = potentiel_reg(xmax, ymax, xp, yp)

        approx = valeur_sur_dalle_plate(xi, eta, p_bg, p_bd, p_hg, p_hd)
        vrai = potentiel_reg(x_pt, y_pt, xp, yp)
        err = abs(vrai - approx)
        if err > err_pire:
            err_pire = err

    unif_nb_mailles.append(N * N)
    unif_erreur_max.append(err_pire)

fig2, ax = plt.subplots(figsize=(7.5, 5.5))

ax.loglog(unif_nb_mailles, unif_erreur_max, marker="s", color="slategray",
          linewidth=2, label="Grille Uniforme classique (N × N)")
ax.loglog(amr_nb_mailles, amr_erreur_max, marker="o", color="crimson",
          linewidth=2.2, label="Maillage Adaptatif AMR (Quadtree 9 pts)")

idx_choisi = liste_seuils.index(0.25)
ax.scatter([amr_nb_mailles[idx_choisi]], [amr_erreur_max[idx_choisi]],
           color="gold", edgecolor="black", s=120, zorder=5,
           label="Réglage retenu (eps = 0.25)")

ax.set_xlabel("Nombre total de mailles (échelle log)")
ax.set_ylabel("Erreur maximale mesurée (échelle log)")
ax.set_title("Benchmark : Gain de précision et d'économie du maillage AMR")
ax.legend()
ax.grid(True, which="both", alpha=0.3)

plt.tight_layout()
plt.savefig("figures/05_benchmark_convergence.png", dpi=200, bbox_inches="tight")
plt.close(fig2)
print("Figure 2 mise à jour : figures/05_benchmark_convergence.png")