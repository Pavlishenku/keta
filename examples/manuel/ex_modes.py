# Modes propres : poutre isostatique de 20 m (masse répartie), puis ajout d'une masse ponctuelle.
import math
import keta
from keta.kinds import NodeChain
from keta.units import GPa, kg_m3, t

L, E, I, rho, A = 20.0, 35 * GPa, 0.5, 2500 * kg_m3, 1.5

def poutre(masse: float = 0.0) -> tuple[keta.Model, NodeChain]:
    m = keta.Model()
    sec = m.sections.props(A=A, Iy=I, Iz=2.0, J=0.3)
    mat = m.materials.add(E=E, nu=0.2, rho=rho)
    nd = m.bars.line((0, 0, 0), (L, 0, 0), n=20, section=sec, material=mat).nodes
    m.supports.add(nd[0], block="dx dy dz rx rz")
    m.supports.add(nd[-1], block="dy dz rz")
    for x in nd[1:-1]:
        m.supports.add(x, block="dx dy rx rz")              # flexion dans le plan XZ seulement
    if masse:
        m.masses.add(nd[10], masse)
    return m, nd

m, nd = poutre()
mo = m.dynamics.modal(n_modes=4)
print(mo)
mu = rho * A
for k, f in enumerate(mo.frequencies, start=1):
    fth = k * k * math.pi / (2 * L * L) * math.sqrt(E * I / mu)
    print(f"mode {k} : f = {f:8.4f} Hz  T = {mo.periods[k - 1]:.4f} s  (Euler-Bernoulli : {fth:8.4f} Hz)")
print("masse totale par direction [t] :", (mo.total_mass[:3] / t).round(3).tolist())
for k, r in enumerate(mo.mass_ratio(), start=1):
    print(f"mode {k} : masse effective selon Z = {mo.effective_mass()[k - 1, 2] / t:8.3f} t ({100 * r[2]:6.2f} %)")
phi = mo.mode(1).displacement(nd[10])
print(f"déformée modale 1 au noeud {nd[10].id} (amplitude unité en crête) : uz = {phi.uz:.4f}")

m2, nd2 = poutre(masse=20 * t)
f2 = m2.dynamics.modal(n_modes=1, method="dense").frequencies[0]
print(f"avec une masse de 20 t à mi-portée : f1 = {f2:.4f} Hz")
