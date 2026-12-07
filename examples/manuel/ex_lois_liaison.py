# Liaisons non linéaires : suspente travaillant en traction seule, appui à jeu,
# et chemin d'équilibre d'une liaison adoucissante pilotée en déplacement.
import keta
from keta.kinds import Link, Node
from keta.units import GPa, kN, mm

E, I, L = 210 * GPa, 1e-4, 3.0
kb = 3 * E * I / L**3                                  # raideur de la console en bout

def console(z_ancrage: float) -> tuple[keta.Model, Node, Link]:
    """Console de 3 m encastrée en a ; nœud fixe g à la hauteur z_ancrage au-dessus du bout c."""
    m = keta.Model()
    a, c, g = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0), m.nodes.add(L, 0, z_ancrage)
    m.bars.add(a, c, section=m.sections.props(A=1e-2, Iy=I, Iz=I, J=1e-4), material=m.materials.add(E=E, nu=0.3))
    m.supports.fix(a)
    m.supports.fix(g)
    return m, c, m.links.add(g, c)

for P in (-10 * kN, 10 * kN):
    m, c, lien = console(1.0)                          # x du lien : de g vers c (vers le bas)
    m.links.law(lien, "dx", "tension", k=5e6)
    C = m.cases.add("P", kind="variable")
    C.point(c, fz=P)
    r = m.material_nonlinear.link_laws(C)
    print(f"P = {P / kN:+.0f} kN : uz = {r.displacement(c).uz / mm:8.4f} mm, effort suspente = "
          f"{r.link_force(lien).fx / kN:7.3f} kN ({r.iterations} itérations)")
print(f"attendus : {-10e3 / (kb + 5e6) / mm:.4f} mm (suspente active), {10e3 / kb / mm:.4f} mm (détendue)")

# Appui à jeu de 2 mm (raideur 1e8 N/m au-delà) sous la console
m, c, lien = console(0.0)
m.links.law(lien, "dz", "gap", k=1e8, param=0.002)
C = m.cases.add("P", kind="variable")
C.point(c, fz=-20 * kN)
r = m.material_nonlinear.link_laws(C)
print(f"jeu de 2 mm : uz = {r.displacement(c).uz / mm:.4f} mm, réaction du butoir {r.link_force(lien).fz / kN:.3f} kN")

# Ressort adoucissant (pic à 100 N pour 10 mm, palier à 40 N) piloté en déplacement
m = keta.Model()
sol, n1 = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 0)
m.supports.fix(sol)
m.supports.roller(n1, free="dx")
lien = m.links.add(sol, n1)
m.links.law(lien, "dx", "points", points=[(0, 0), (0.01, 100.0), (0.03, 40.0), (0.1, 40.0)])
C = m.cases.add("F", kind="variable")
C.point(n1, fx=1.0)
chemin = m.material_nonlinear.link_laws_path(C, node=n1, dof="dx", targets=[0.05], steps=10)
for u, lam in zip(chemin.control[::2], chemin.load_factor[::2]):
    print(f"   u = {u / mm:6.2f} mm : lambda = {lam:7.3f}")
