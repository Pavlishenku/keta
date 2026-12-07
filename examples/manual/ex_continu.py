# Continuum elements: beam modelled as a plane-stress wall (Q8 quadrilaterals),
# clamped, with a distributed shear force of 20 kN at its free end.
import keta

L, h, t, P, E = 4.0, 0.4, 0.1, 20e3, 30e9
nx, ny = 20, 2
m = keta.Model()
mat = m.materials.add(E=E, nu=0.0)
# nodes at half-element spacing (the element centres are not used)
N = {}
for j in range(2 * ny + 1):
    for i in range(2 * nx + 1):
        if i % 2 == 0 or j % 2 == 0:
            N[i, j] = m.nodes.add(L * i / (2 * nx), h * j / (2 * ny), 0.0)
elements = []
for j in range(0, 2 * ny, 2):
    for i in range(0, 2 * nx, 2):
        corners = [N[i, j], N[i + 2, j], N[i + 2, j + 2], N[i, j + 2]]            # anticlockwise
        midsides = [N[i + 1, j], N[i + 2, j + 1], N[i + 1, j + 2], N[i, j + 1]]   # sides 1-2, 2-3, 3-4, 4-1
        elements.append(m.elements.add("plane_stress", corners + midsides, material=mat, t=t))
for j in range(2 * ny + 1):
    m.supports.add(N[0, j], block="dx dy")                     # clamping of the end face x = 0
V = m.cases.add("V", kind="variable")
for e in elements[nx - 1::nx]:                                 # last element of each row
    V.element_traction(e, face=2, traction=(0.0, -P / (h * t), 0.0))   # face 2 (side 2-3): x = L

state = m.analyze()[V]
v = state.displacement(N[2 * nx, ny]).uy
I = t * h**3 / 12
print(f"tip deflection (mid-depth fibre): {v * 1e3:.4f} mm")
print(f"Timoshenko beam (shear 5/6): {-(P * L**3 / (3 * E * I) + P * L / (5 / 6 * E / 2 * t * h)) * 1e3:.4f} mm")
sx, sy, txy, sz = state.element_stress(elements[nx // 2], (0.0, -1.0, 0.0))  # midspan, bottom edge
print(f"sigma_x at x = {L / 2 + L / (2 * nx):.1f} m, bottom fibre: {sx / 1e6:.3f} MPa "
      f"(simple bending: {-P * (L / 2 - L / (2 * nx)) * h / 2 / I / 1e6:.3f} MPa)")
