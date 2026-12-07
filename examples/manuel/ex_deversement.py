# Torsion non uniforme et déversement d'un IPE 300 (inertie de gauchissement Iw),
# flambement sur un état de compression fixé.
import math
import keta
from keta.kinds import BarChain, NodeChain, Section
from keta.units import GPa, kN, kNm

E, NU = 210 * GPa, 0.3
G = E / (2 * (1 + NU))
A, IY, IZ, J, IW = 53.8e-4, 8356e-8, 604e-8, 20.1e-8, 126e-9

def barre(L: float, n: int) -> tuple[keta.Model, Section, NodeChain, BarChain]:
    m = keta.Model()
    st = m.materials.add(E=E, nu=NU)
    s = m.sections.props(A=A, Iy=IY, Iz=IZ, J=J)
    ligne = m.bars.line((0, 0, 0), (L, 0, 0), n=n, section=s, material=st)
    return m, s, ligne.nodes, ligne.bars

# 1) Console de 4 m, gauchissement empêché à l'encastrement, couple de torsion 1 kN.m en bout
L, T = 4.0, 1 * kNm
m, s, nd, b = barre(L, 1)
m.supports.fix(nd[0])
C = m.cases.add("T", kind="variable")
C.point(nd[-1], mx=T)
r = m.stability.warping(C, Iw={s: IW}, warping_fixed=[nd[0]])
k = math.sqrt(G * J / (E * IW))
print(f"rotation de torsion en bout : {r.displacement(nd[-1]).rx:.6f} rad "
      f"(Vlasov : {T / (G * J) * (L - math.tanh(k * L) / k):.6f} rad ; Saint-Venant seul : {T * L / (G * J):.6f})")
efforts = r.forces(b[0])
print(f"bimoment à l'encastrement : {abs(efforts.Mw[0]) / 1e3:.4f} kN.m2 "
      f"(T tanh(kL) / k = {T * math.tanh(k * L) / k / 1e3:.4f} kN.m2)")

# 2) Déversement sous moment uniforme, appuis à fourche, L = 6 m
L, M0 = 6.0, 1 * kNm
mcr = math.pi / L * math.sqrt(E * IZ * G * J * (1 + math.pi**2 * E * IW / (G * J * L * L)))
for n in (8, 16, 32):
    m, s, nd, b = barre(L, n)
    m.supports.add(nd[0], block="dx dy dz rx")
    m.supports.add(nd[-1], block="dy dz rx")
    M = m.cases.add("M", kind="variable")
    M.point(nd[0], my=M0)
    M.point(nd[-1], my=-M0)
    lam = m.stability.lateral_buckling(M, Iw={s: IW}, n_modes=1).factors[0]
    print(f"{n:3d} éléments : Mcr = {lam * M0 / kNm:.4f} kN.m (forme fermée {mcr / kNm:.4f} kN.m)")

# 3) Poteau articulé de 5 m déjà comprimé à 0,4 Pcr (cas fixe) : multiplicateur du cas variable
L = 5.0
pcr = math.pi**2 * E * IZ / L**2
m, s, nd, b = barre(L, 1)
m.supports.add(nd[0], block="dx dy dz rx")
m.supports.add(nd[-1], block="dy dz")
fixe = m.cases.add("fixe")
variable = m.cases.add("variable", kind="variable")
fixe.point(nd[-1], fx=-0.4 * pcr)
variable.point(nd[-1], fx=-1.0)
res = m.stability.buckling_on_state(variable, constant=fixe, n_modes=1, bisection=True)
print(f"charge variable critique : {res.factors[0] / kN:.3f} kN (0,6 Pcr = {0.6 * pcr / kN:.3f} kN)")
