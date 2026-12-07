# Mode shapes: simply supported beam of 20 m (distributed mass), then addition of a point mass.
import math
import keta
from keta.kinds import NodeChain
from keta.units import GPa, kg_m3, t

L, E, I, rho, A = 20.0, 35 * GPa, 0.5, 2500 * kg_m3, 1.5

def make_beam(mass: float = 0.0) -> tuple[keta.Model, NodeChain]:
    m = keta.Model()
    sec = m.sections.props(A=A, Iy=I, Iz=2.0, J=0.3)
    mat = m.materials.add(E=E, nu=0.2, rho=rho)
    nd = m.bars.line((0, 0, 0), (L, 0, 0), n=20, section=sec, material=mat).nodes
    m.supports.add(nd[0], block="dx dy dz rx rz")
    m.supports.add(nd[-1], block="dy dz rz")
    for x in nd[1:-1]:
        m.supports.add(x, block="dx dy rx rz")              # bending in the XZ plane only
    if mass:
        m.masses.add(nd[10], mass)
    return m, nd

m, nd = make_beam()
mo = m.dynamics.modal(n_modes=4)
print(mo)
mu = rho * A
for k, f in enumerate(mo.frequencies, start=1):
    fth = k * k * math.pi / (2 * L * L) * math.sqrt(E * I / mu)
    print(f"mode {k}: f = {f:8.4f} Hz  T = {mo.periods[k - 1]:.4f} s  (Euler-Bernoulli: {fth:8.4f} Hz)")
print("total mass per direction [t]:", (mo.total_mass[:3] / t).round(3).tolist())
for k, r in enumerate(mo.mass_ratio(), start=1):
    print(f"mode {k}: effective mass along Z = {mo.effective_mass()[k - 1, 2] / t:8.3f} t ({100 * r[2]:6.2f} %)")
phi = mo.mode(1).displacement(nd[10])
print(f"mode shape 1 at node {nd[10].id} (unit peak amplitude): uz = {phi.uz:.4f}")

m2, nd2 = make_beam(mass=20 * t)
f2 = m2.dynamics.modal(n_modes=1, method="dense").frequencies[0]
print(f"with a mass of 20 t at midspan: f1 = {f2:.4f} Hz")
