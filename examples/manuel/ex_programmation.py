# Programmation des données : lancement d'un tablier de 90 m par poussage, sur un banc
# (appuis en x = -90, -60, -30 et 0 m) puis sur des piles en x = 30, 60 et 90 m. Pour chaque position
# d'avancement, un modèle est construit, calculé et dépouillé ; on forme l'enveloppe.
import csv
import io
import keta
from keta.kinds import Bar

L, pas_maillage, q = 90.0, 2.5, -150e3
appuis_fixes = [-90.0, -60.0, -30.0, 0.0, 30.0, 60.0, 90.0]

def tablier(avance: float) -> tuple[keta.Model, list[Bar], list[float]]:
    """Modèle du tablier dont l'about avant est en x = avance."""
    m = keta.Model()
    beton = m.materials.add(E=36e9, nu=0.2, rho=0.0)
    sec = m.sections.props(A=6.0, Iy=5.0, Iz=40.0, J=8.0)
    xs = [avance - L + pas_maillage * i for i in range(int(L / pas_maillage) + 1)]
    nd = {round(x, 6): m.nodes.add(x, 0, 0) for x in xs}
    cles = sorted(nd)
    barres = [m.bars.add(nd[cles[i]], nd[cles[i + 1]], section=sec, material=beton)
              for i in range(len(cles) - 1)]
    sous = [x for x in appuis_fixes if cles[0] <= x <= cles[-1]]
    for k, x in enumerate(sous):
        m.supports.add(nd[x], block="dx dy dz rx" if k == 0 else "dy dz rx")
    poids = m.cases.add("poids", kind="permanent")
    poids.udl(barres, wz=q)
    return m, barres, sous

table = io.StringIO()                       # tableau CSV (ici en mémoire ; open("poussage.csv", "w") sinon)
ecrit = csv.writer(table, delimiter=";")
ecrit.writerow(["avance [m]", "appuis", "M min [kN.m]", "M max [kN.m]"])
env_min: tuple[float, float | None] = (0.0, None)
env_max: tuple[float, float | None] = (0.0, None)
for avance in [5.0 * i for i in range(19)]:
    m, barres, sous = tablier(avance)
    cas = m.analyze(stations=3)["poids"]
    M = [My for b in barres for My in cas.forces(b).My]
    ecrit.writerow([avance, len(sous), round(min(M) / 1e3, 1) + 0.0, round(max(M) / 1e3, 1) + 0.0])
    if min(M) < env_min[0]:
        env_min = (min(M), avance)
    if max(M) > env_max[0]:
        env_max = (max(M), avance)
print(table.getvalue().strip())
print(f"enveloppe : moment de travée {env_min[0] / 1e3:.1f} kN.m (avance {env_min[1]} m), "
      f"moment sur appui {env_max[0] / 1e3:.1f} kN.m (avance {env_max[1]} m)")
print(f"contrôle : console de 25 m, q L²/2 = {-q * 25**2 / 2 / 1e3:.1f} kN.m")
