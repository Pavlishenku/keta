"""keta example: mode-based imperfections and nodal point masses.

Two engine features, exercised end to end against closed forms.

1. Imperfect column (EN 1993-1-1 section 5.3.2). A pinned-pinned steel column is
   buckled, and its lowest buckling mode is re-injected as an initial geometric
   imperfection scaled to an erection-tolerance bow delta0 = L/1000. A
   second-order (P-Delta) solve at a working compression P = 0.8 * P_cr then
   amplifies that bow. The load-induced extra midspan deflection is compared to
   the EN amplified-imperfection form

       delta_add = delta0 * alpha / (1 - alpha),   alpha = P / P_cr,

   which for alpha = 0.8 amplifies the seeded bow four-fold.

2. Spring-mass cantilever. A massless steel cantilever (a material with no
   density, so the beam carries no distributed mass) with a lumped point mass at
   its free tip is the textbook single-degree-of-freedom oscillator: the tip
   bending stiffness is k = 3EI/L^3, so

       f = sqrt(3EI / (m L^3)) / (2 pi).

   Modal analysis of the point-mass model is compared to that closed form.

Run after building the extension:
    cmake --build build --target keta_python   (then PYTHONPATH=build/python)
    python examples/python/imperfect_column.py
"""

from __future__ import annotations

import math

import keta
from keta.kinds import Case, CaseKind, Chain, Node
from keta.units import GPa, kN, kg, mm

L = 4.0
N_ELEMS = 10
B, H = 0.06, 0.12
ALPHA = 0.8

def build_column(axial: float) -> tuple[keta.Model, Chain, Case]:
    """A pinned-pinned steel column along +X, meshed into N_ELEMS beams, under an
    axial compression `axial` [N] at the top directed toward the base. Returns
    (model, column chain, load case)."""
    m = keta.Model()
    column = m.bars.line((0.0, 0.0, 0.0), (L, 0.0, 0.0), n=N_ELEMS, section=m.sections.rect(B, H),
                         material=m.materials.steel())
    m.supports.add(column.nodes[0], block="dx dy dz rx")
    m.supports.add(column.nodes[-1], block="dy dz")
    compression = m.cases.add("compression", kind=CaseKind.VARIABLE)
    compression.point(column.nodes[-1], fx=-axial)
    return m, column, compression

m_ref, _, unit = build_column(1.0)
assert not m_ref.validate(), m_ref.validate()
Pcr = float(m_ref.stability.buckling(unit, n_modes=1).factors[0])
P = ALPHA * Pcr
delta0 = L / 1000.0

md, column, working = build_column(P)
buck = md.stability.buckling(working, n_modes=4)
lam1 = float(buck.factors[0])
mid: Node = column.nodes[N_ELEMS // 2]
print(buck)

dy_mid = buck.mode(1).displacement(mid).uy
scale = delta0 / dy_mid
imperfect = md.stability.imperfect(buckling=buck, mode=1, scale=scale)
print(imperfect)

so = imperfect.stability.second_order(working)
bow_add_fem = abs(so.displacement(mid).uy)
bow_add_en = delta0 * ALPHA / (1.0 - ALPHA)

print("\n--- 1. Imperfect pinned-pinned column (EN 1993 amplified bow) ---")
print(f"Euler P_cr (FEM buckling) : {Pcr / kN:10.3f} kN")
print(f"working load P = 0.8 P_cr : {P / kN:10.3f} kN   (lambda_1 of design model = {lam1:.4f})")
print(f"seeded bow delta0 = L/1000: {delta0 / mm:10.3f} mm")
print(f"amplified bow (FEM 2nd-ord): {bow_add_fem / mm:10.3f} mm")
print(f"delta0*alpha/(1-alpha)    : {bow_add_en / mm:10.3f} mm")
rel = abs(bow_add_fem - bow_add_en) / bow_add_en
print(f"relative difference       : {rel * 100:10.3f} %")
print(f"total midspan bow         : {(delta0 + bow_add_fem) / mm:10.3f} mm"
      f"   (delta0/(1-alpha) = {delta0 / (1 - ALPHA) / mm:.3f} mm)")
assert abs(lam1 - 1.0 / ALPHA) < 0.02, f"design lambda_1 should be ~1/alpha: {lam1}"
assert rel < 0.05, f"amplified bow off by {rel * 100:.2f}%"

E = 210 * GPa
IM = 8.0e-5
LC = 2.0
MASS = 500 * kg

osc = keta.Model()
massless = osc.materials.add(E=E, nu=0.3, rho=None)
sec = osc.sections.props(A=0.01, Iy=IM, Iz=IM, J=1.0e-6)
n1 = osc.nodes.add(0.0, 0.0, 0.0)
n2 = osc.nodes.add(LC, 0.0, 0.0)
osc.bars.add(n1, n2, section=sec, material=massless)
osc.supports.fix(n1)
osc.supports.roller(n2, free="dz ry")
pm = osc.masses.add(n2, MASS)

assert not osc.validate(), osc.validate()

modal = osc.dynamics.modal(n_modes=3)
print("\n--- 2. Spring-mass cantilever (massless beam + tip point mass) ---")
print(modal)
f_fem = float(modal.frequencies[0])
f_hand = math.sqrt(3.0 * E * IM / (MASS * LC**3)) / (2.0 * math.pi)
rel_f = abs(f_fem - f_hand) / f_hand
print(f"tip mass                  : {MASS:10.1f} kg   (point mass {pm.id})")
print(f"f_1 (FEM modal)           : {f_fem:10.5f} Hz")
print(f"sqrt(3EI/mL^3)/2pi        : {f_hand:10.5f} Hz")
print(f"relative error            : {rel_f * 100:10.5f} %")
assert rel_f < 1e-3, f"spring-mass frequency off by {rel_f * 100:.4f}%"

print("\nOK: seeded buckling-mode imperfection amplifies as delta0*alpha/(1-alpha),")
print("    and the point-mass cantilever matches the spring-mass frequency.")
