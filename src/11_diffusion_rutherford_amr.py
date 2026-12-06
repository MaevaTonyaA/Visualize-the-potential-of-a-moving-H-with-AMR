import math
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# paramètres de la boîte (100 fm) et des deux protons (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys

# noyau cible fixe au centre de la boîte
x_cible, y_cible = 0.50, 0.50

# conditions initiales du proton projectile tiré depuis la gauche
x0_proj = 0.12
param_impact = 0.08
y0_proj = y_cible + param_impact
vx0_proj = 1.0
vy0_proj = 0.0
kappa = 0.05

# réglages du maillage adaptatif
N_base = 8
niveau_max = 7
seuil_eps = 0.25

def potentiel_unitaire(x, y, xp, yp):
    dx = x - xp
    dy = y - yp
    r = math.sqrt(dx * dx + dy * dy)
    if r > R0:
        return 1.0 / r
    else:
        return (3.0 - (r / R0) ** 2) / (2.0 * R0)

def potentiel_total(x, y, x_proj, y_proj):
    return (
        potentiel_unitaire(x, y, x_cible, y_cible)
        + potentiel_unitaire(x, y, x_proj, y_proj)
    )

def valeur_sur_dalle_plate(xi, eta, p_bg, p_bd, p_hg, p_hd):
    return (
        (1.0 - xi) * (1.0 - eta) * p_bg
        + xi * (1.0 - eta) * p_bd
        + (1.0 - xi) * eta * p_hg
        + xi * eta * p_hd
    )

def calculer_erreur_maille(xmin, xmax, ymin, ymax, x_proj, y_proj):
    p_bg = potentiel_total(xmin, ymin, x_proj, y_proj)
    p_bd = potentiel_total(xmax, ymin, x_proj, y_proj)
    p_hg = potentiel_total(xmin, ymax, x_proj, y_proj)
    p_hd = potentiel_total(xmax, ymax, x_proj, y_proj)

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
        err = abs(potentiel_total(x_pt, y_pt, x_proj, y_proj) - phi_plat)
        if err > erreur_max:
            erreur_max = err

    return erreur_max

def subdiviser(xmin, xmax, ymin, ymax, niveau, x_proj, y_proj, mailles_finales):
    erreur = calculer_erreur_maille(xmin, xmax, ymin, ymax, x_proj, y_proj)

    if erreur > seuil_eps and niveau < niveau_max:
        xmid = 0.5 * (xmin + xmax)
        ymid = 0.5 * (ymin + ymax)
        subdiviser(xmin, xmid, ymin, ymid, niveau + 1, x_proj, y_proj, mailles_finales)
        subdiviser(xmid, xmax, ymin, ymid, niveau + 1, x_proj, y_proj, mailles_finales)
        subdiviser(xmin, xmid, ymid, ymax, niveau + 1, x_proj, y_proj, mailles_finales)
        subdiviser(xmid, xmax, ymid, ymax, niveau + 1, x_proj, y_proj, mailles_finales)
    else:
        mailles_finales.append((xmin, xmax, ymin, ymax, niveau))

def generer_maillage_amr(x_proj, y_proj):
    mailles = []
    h0 = 1.0 / N_base
    for i in range(N_base):
        for j in range(N_base):
            subdiviser(i * h0, (i + 1) * h0, j * h0, (j + 1) * h0, 0, x_proj, y_proj, mailles)
    return mailles

# calcule la force répulsive directement sur la maille AMR contenant le projectile
def calculer_acceleration_sur_amr(xp, yp, mailles):
    for xmin, xmax, ymin, ymax, niv in mailles:
        if xmin <= xp <= xmax and ymin <= yp <= ymax:
            hx = xmax - xmin
            hy = ymax - ymin
            xi = (xp - xmin) / hx
            eta = (yp - ymin) / hy

            p_bg = potentiel_unitaire(xmin, ymin, x_cible, y_cible)
            p_bd = potentiel_unitaire(xmax, ymin, x_cible, y_cible)
            p_hg = potentiel_unitaire(xmin, ymax, x_cible, y_cible)
            p_hd = potentiel_unitaire(xmax, ymax, x_cible, y_cible)

            dphi_dx = ((1.0 - eta) * (p_bd - p_bg) + eta * (p_hd - p_hg)) / hx
            dphi_dy = ((1.0 - xi) * (p_hg - p_bg) + xi * (p_hd - p_bd)) / hy

            return -kappa * dphi_dx, -kappa * dphi_dy

    return 0.0, 0.0

# trajectoire théorique exacte pour comparaison
def calcul_trajectoire_theorique(duree_totale, dt_ref=1e-4):
    xt, yt = x0_proj, y0_proj
    vxt, vyt = vx0_proj, vy0_proj
    nb_pas = int(duree_totale / dt_ref)
    xs, ys = [xt * 100], [yt * 100]

    for _ in range(nb_pas):
        dx, dy = xt - x_cible, yt - y_cible
        r3 = (dx ** 2 + dy ** 2) ** 1.5
        ax1, ay1 = kappa * dx / r3, kappa * dy / r3

        xt += vxt * dt_ref + 0.5 * ax1 * dt_ref ** 2
        yt += vyt * dt_ref + 0.5 * ay1 * dt_ref ** 2

        dx2, dy2 = xt - x_cible, yt - y_cible
        r3_2 = (dx2 ** 2 + dy2 ** 2) ** 1.5
        ax2, ay2 = kappa * dx2 / r3_2, kappa * dy2 / r3_2

        vxt += 0.5 * (ax1 + ax2) * dt_ref
        vyt += 0.5 * (ay1 + ay2) * dt_ref
        xs.append(xt * 100)
        ys.append(yt * 100)

    return xs, ys

# paramètres de la simulation temporelle
nb_images = 36
duree_simu = 0.88
dt_image = duree_simu / nb_images
sous_pas = 6
dt = dt_image / sous_pas

x_theo, y_theo = calcul_trajectoire_theorique(duree_simu)

xp, yp = x0_proj, y0_proj
vxp, vyp = vx0_proj, vy0_proj
hist_x, hist_y = [xp * 100], [yp * 100]

def calculer_energies(x, y, vx, vy):
    ec = 0.5 * (vx ** 2 + vy ** 2)
    ep = kappa * potentiel_unitaire(x, y, x_cible, y_cible)
    return ec, ep, ec + ep

ec0, ep0, etot0 = calculer_energies(x0_proj, y0_proj, vx0_proj, vy0_proj)
hist_ec = [ec0]
hist_ep = [ep0]
hist_etot = [etot0]

cmap = plt.get_cmap("inferno")
norm = plt.Normalize(vmin=0.0, vmax=150.0)

fig, ax = plt.subplots(figsize=(6.8, 6.5))
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
fig.colorbar(sm, ax=ax, label=r"Potentiel total adimensionné $\tilde{\varphi}$")

def mettre_a_jour(frame):
    global xp, yp, vxp, vyp
    ax.clear()

    if frame > 0:
        for _ in range(sous_pas):
            mailles_step = generer_maillage_amr(xp, yp)
            ax1, ay1 = calculer_acceleration_sur_amr(xp, yp, mailles_step)

            xp += vxp * dt + 0.5 * ax1 * dt ** 2
            yp += vyp * dt + 0.5 * ay1 * dt ** 2

            mailles_step2 = generer_maillage_amr(xp, yp)
            ax2, ay2 = calculer_acceleration_sur_amr(xp, yp, mailles_step2)

            vxp += 0.5 * (ax1 + ax2) * dt
            vyp += 0.5 * (ay1 + ay2) * dt

        hist_x.append(xp * 100)
        hist_y.append(yp * 100)
        ec_courant, ep_courant, etot_courant = calculer_energies(xp, yp, vxp, vyp)
        hist_ec.append(ec_courant)
        hist_ep.append(ep_courant)
        hist_etot.append(etot_courant)

    mailles = generer_maillage_amr(xp, yp)

    for xmin, xmax, ymin, ymax, niv in mailles:
        xc = 0.5 * (xmin + xmax)
        yc = 0.5 * (ymin + ymax)
        val_phi = potentiel_total(xc, yc, xp, yp)
        carre = plt.Rectangle((xmin * 100, ymin * 100),
                              (xmax - xmin) * 100, (ymax - ymin) * 100,
                              facecolor=cmap(norm(val_phi)),
                              edgecolor="white", linewidth=0.35)
        ax.add_patch(carre)

    ax.plot(x_theo, y_theo, color="white", linestyle="--", linewidth=1.3,
            alpha=0.85, label="Hyperbole théorique exacte")
    ax.plot(hist_x, hist_y, color="cyan", linewidth=2.0,
            label="Trajectoire calculée sur AMR")

    ax.quiver(xp * 100, yp * 100, vxp * 9, vyp * 9, color="lime",
              angles="xy", scale_units="xy", scale=1, width=0.007, zorder=6,
              label="Vecteur vitesse")

    ax.add_patch(plt.Circle((x_cible * 100, y_cible * 100), R0 * 100,
                            fill=False, edgecolor="gold", linewidth=1.8, label="Noyau cible fixe"))
    ax.add_patch(plt.Circle((xp * 100, yp * 100), R0 * 100,
                            fill=False, edgecolor="cyan", linestyle="--", linewidth=1.6, label="Proton projectile"))

    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_aspect("equal")
    ax.set_xlabel("Position x [fm]")
    ax.set_ylabel("Position y [fm]")
    ax.set_title(f"Diffusion de Rutherford sur AMR — Étape {frame + 1}/{nb_images} ({len(mailles)} mailles)")
    ax.legend(loc="lower right", fontsize=8)

print("Simulation couplée de Rutherford en cours (patiente ~25 secondes)...")
anim = FuncAnimation(fig, mettre_a_jour, frames=nb_images, interval=100, repeat=False)
anim.save("animations/11_diffusion_rutherford_amr.gif", writer="pillow", fps=10)

mettre_a_jour(nb_images - 1)
plt.savefig("figures/11_trajectoire_rutherford_amr.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# graphique de conservation de l'énergie mécanique
t_axe = []
derive_rel_pct = []
for i in range(len(hist_etot)):
    t_axe.append(i * dt_image)
    derive_rel_pct.append(abs(hist_etot[i] - etot0) / etot0 * 100.0)

fig_e, (ax_e1, ax_e2) = plt.subplots(2, 1, figsize=(8, 6.2), sharex=True)

ax_e1.plot(t_axe, hist_ec, color="royalblue", linewidth=1.8, label=r"Énergie cinétique $E_c$")
ax_e1.plot(t_axe, hist_ep, color="darkorange", linewidth=1.8, label=r"Énergie potentielle $E_p$")
ax_e1.plot(t_axe, hist_etot, color="crimson", linestyle="--", linewidth=2.0, label=r"Énergie totale $E_{\mathrm{tot}} = E_c + E_p$")
ax_e1.set_ylabel("Énergie adimensionnée")
ax_e1.set_title("Échange énergétique lors de la diffusion de Rutherford sur AMR")
ax_e1.legend()
ax_e1.grid(True, alpha=0.3)

ax_e2.plot(t_axe, derive_rel_pct, color="seagreen", linewidth=1.8, label=r"Dérive relative $|E(t) - E_0| / E_0$")
ax_e2.set_xlabel("Temps adimensionné")
ax_e2.set_ylabel("Écart relatif [%]")
ax_e2.set_title("Conservation de l'énergie mécanique (Velocity-Verlet sur dalles AMR)")
ax_e2.legend()
ax_e2.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("figures/11b_conservation_energie_rutherford.png", dpi=200, bbox_inches="tight")
plt.close(fig_e)

angle_deg = math.degrees(math.atan2(vyp, vxp))
ecart_final_fm = math.hypot(hist_x[-1] - x_theo[-1], hist_y[-1] - y_theo[-1])
print("--- BILAN DU COUPLAGE PHYSIQUE DE RUTHERFORD ---")
print(f"Angle de déviation final mesuré : {angle_deg:.2f}°")
print(f"Écart final vs théorie exacte   : {ecart_final_fm:.3f} fm")
print("Fichiers générés : animations/11_diffusion_rutherford_amr.gif et figures/11_trajectoire_rutherford_amr.png")
print(f"Dérive énergétique maximale     : {max(derive_rel_pct):.3f} %")