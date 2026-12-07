# Déformations imposées : courbure uniforme, raccourcissement, variation linéaire, dislocation.
import keta

E, A, I, L = 30e9, 0.2, 4e-3, 5.0
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
p = m.bars.add(a, b, section=m.sections.props(A=A, Iy=I, Iz=I, J=I), material=m.materials.add(E=E, nu=0.2))
m.supports.fix(a)
k = 2e-4
C1, C2, C3, C4 = (m.cases.add(nom) for nom in ("courbure", "raccourcissement", "linéaire", "pli"))
C1.prestrain(p, ky=k)                                       # courbure uniforme
C2.prestrain(p, strain=-3e-4)                               # raccourcissement uniforme
C3.prestrain_linear(p, start=(0, 0, 0), end=(0, k, 0))      # courbure de 0 à k
C4.prestrain_point(p, at=0.5, ry=1e-3)                      # pli de 1 mrad à mi-longueur
r = m.analyze()
d = [r[c].displacement(b) for c in (C1, C2, C3, C4)]
print(f"courbure uniforme  : rotation {d[0].ry * 1e3:8.4f} mrad (kL = {k * L * 1e3:.4f}), "
      f"flèche {d[0].uz * 1e3:8.4f} mm (kL2/2 = {k * L * L / 2 * 1e3:.4f})")
print(f"raccourcissement   : ux = {d[1].ux * 1e3:8.4f} mm (eps L = {-3e-4 * L * 1e3:.4f})")
print(f"courbure linéaire  : rotation {d[2].ry * 1e3:8.4f} mrad (kL/2 = {k * L / 2 * 1e3:.4f})")
print(f"pli à mi-longueur  : flèche {d[3].uz * 1e3:8.4f} mm (1e-3 L/2 = {1e-3 * L / 2 * 1e3:.4f})")

# mêmes déformations sur une barre encastrée aux deux bouts : efforts, sans déplacement
m.supports.fix(b)
st = m.analyze()[C2].forces(p).at(xi=0.5)
print(f"raccourcissement empêché : N = {st.N / 1e3:.1f} kN (-E A eps = {E * A * 3e-4 / 1e3:.1f})")
