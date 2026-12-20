import csv
import matplotlib.pyplot as plt
import os

with open("results/convergence_2d.csv", newline="") as file:
    reader = csv.DictReader(file)
    rows = [{k.strip(): v for k, v in row.items()} for row in reader]

h = [1.0 / int(row["N"]) for row in rows]
l1 = [float(row["error_L1"]) for row in rows]
l2 = [float(row["error_L2"]) for row in rows]
linf = [float(row["error_Linf"]) for row in rows]

plt.figure(figsize=(7, 5))
plt.loglog(h, l1, "o-", label="Erreur L1")
plt.loglog(h, l2, "s-", label="Erreur L2")
plt.loglog(h, linf, "^-", label="Erreur Linf")
plt.loglog(h, h, "k--", label="Pente 1")
plt.loglog(h, [value ** 2 for value in h], "k:", label="Pente 2")

plt.xlabel("Pas de maille h")
plt.ylabel("Erreur")
plt.title("Convergence 2D - Volumes Finis (Upwind)")
plt.grid(True, which="both", linestyle="--", alpha=0.5)
plt.legend()
plt.tight_layout()

os.makedirs("results", exist_ok=True)
plt.savefig("results/convergence_2d.png", dpi=200)
print("Graphique de convergence 2D généré avec succès !")