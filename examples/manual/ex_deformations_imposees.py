# Imposed strains: uniform curvature, shortening, linear variation, dislocation.
import keta

E, A, I, L = 30e9, 0.2, 4e-3, 5.0
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
p = m.bars.add(a, b, section=m.sections.props(A=A, Iy=I, Iz=I, J=I), material=m.materials.add(E=E, nu=0.2))
m.supports.fix(a)
k = 2e-4
C1, C2, C3, C4 = (m.cases.add(name) for name in ("curvature", "shortening", "linear", "kink"))
C1.prestrain(p, ky=k)                                       # uniform curvature
C2.prestrain(p, strain=-3e-4)                               # uniform shortening
C3.prestrain_linear(p, start=(0, 0, 0), end=(0, k, 0))      # curvature from 0 to k
C4.prestrain_point(p, at=0.5, ry=1e-3)                      # 1 mrad kink at mid-length
r = m.analyze()
d = [r[c].displacement(b) for c in (C1, C2, C3, C4)]
print(f"uniform curvature:  rotation {d[0].ry * 1e3:8.4f} mrad (kL = {k * L * 1e3:.4f}), "
      f"deflection {d[0].uz * 1e3:8.4f} mm (kL2/2 = {k * L * L / 2 * 1e3:.4f})")
print(f"shortening:         ux = {d[1].ux * 1e3:8.4f} mm (eps L = {-3e-4 * L * 1e3:.4f})")
print(f"linear curvature:   rotation {d[2].ry * 1e3:8.4f} mrad (kL/2 = {k * L / 2 * 1e3:.4f})")
print(f"kink at mid-length: deflection {d[3].uz * 1e3:8.4f} mm (1e-3 L/2 = {1e-3 * L / 2 * 1e3:.4f})")

# same strains on a bar clamped at both ends: forces, no displacement
m.supports.fix(b)
st = m.analyze()[C2].forces(p).at(xi=0.5)
print(f"restrained shortening: N = {st.N / 1e3:.1f} kN (-E A eps = {E * A * 3e-4 / 1e3:.1f})")
