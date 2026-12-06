import math
import matplotlib.pyplot as plt

# paramètres de la boîte (100 fm) et du proton (1 fm)
L_phys = 1e-13
R0_phys = 1e-15
R0 = R0_phys / L_phys  # rayon sans dimension = 0.01

# potentiel régularisé pour éviter la division par zéro au centre
def potentiel_reg(x, y, xp, yp):
    dx = x - xp
    dy = y - yp
    r = math.sqrt(dx * dx + dy * dy)

    if r > R0:
        return 1.0 / r
    else:
        return (3.0 - (r / R0) ** 2) / (2.0 * R0)

# coupe horizontale passant par le proton au centre (0.5, 0.5)
xp = 0.5
yp = 0.5
liste_x = []
liste_phi = []

for i in range(1001):
    x = i / 1000.0
    phi = potentiel_reg(x, yp, xp, yp)
    liste_x.append(x * 100)  # passage en fm
    liste_phi.append(phi)

val_centre = potentiel_reg(0.5, 0.5, xp, yp)
val_bord = potentiel_reg(0.51, 0.5, xp, yp)
print("Valeur au centre du proton (r = 0)  :", round(val_centre, 1))
print("Valeur au bord du proton   (r = R0) :", round(val_bord, 1))

# tracé du graphique
plt.figure(figsize=(7, 4))
plt.plot(liste_x, liste_phi, color="crimson", linewidth=2)
plt.axvline(49, color="gray", linestyle="--", label="Bords du proton (±1 fm)")
plt.axvline(51, color="gray", linestyle="--")
plt.xlabel("Position x [fm]")
plt.ylabel(r"Potentiel adimensionné $\tilde{\varphi}$")
plt.title("Test 1 : Profil du potentiel")
plt.legend()
plt.grid(True, alpha=0.3)
plt.savefig("figures/01_potentiel_1d.png", dpi=200, bbox_inches="tight")
plt.show()