# Sections d'étude : découpage des barres, lecture des efforts, contraintes et
# « contrainte généralisée » (combinaison linéaire d'efforts) calculée en Python.
import keta

def z(x: float) -> float:                                         # supprime le zéro négatif d'affichage
    return 0.0 if abs(x) < 1e-6 else x

L, q = 12.0, -40e3
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
poutre = m.bars.add(a, b, section=m.sections.rect(0.4, 1.0), material=m.materials.concrete())
m.supports.add(a, block="dx dy dz rx")
m.supports.add(b, block="dy dz")
C1 = m.cases.add("C1", kind="variable")
C1.udl(poutre, wz=q)
C1.point(b, fx=-500e3)                            # compression de 500 kN

cas = m.analyze(stations=7)[C1]                   # 7 sections d'étude par barre (pas L/6)
A, I, v = 0.4 * 1.0, 0.4 * 1.0**3 / 12, 0.5
print("  x/L      x [m]      N [kN]    Vz [kN]    My [kN.m]  sig_inf [MPa]  sig_sup [MPa]")
for s in cas.forces(poutre):                      # une Station par section d'étude
    s_inf = s.N / A + s.My * (-v) / I             # sigma = N/A + My z / Iy
    s_sup = s.N / A + s.My * (+v) / I
    print(f"{s.xi:6.4f} {s.x:9.3f} {s.N / 1e3:11.2f} {z(s.Vz) / 1e3:10.2f} {z(s.My) / 1e3:12.2f} "
          f"{s_inf / 1e6:14.3f} {s_sup / 1e6:14.3f}")
# contrainte généralisée : C = 0,25 N + 0,33 My + 10 (combinaison quelconque d'efforts),
# calculée d'un coup sur les colonnes (tableaux numpy) des efforts
f = cas.forces(poutre)
C = 0.25 * f.N + 0.33 * f.My + 10.0
print("contrainte généralisée C(x) :", " ".join(f"{c / 1e3:.2f}" for c in C), "(x 1000)")
print("efforts d'extrémité (repère local, origine puis extrémité) :")
e = cas.end_forces(poutre)
print(" ", " ".join(f"{v / 1e3:.1f}" for v in (*e.origin, *e.end)))
