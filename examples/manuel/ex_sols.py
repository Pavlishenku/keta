# Interaction sol-structure : coefficients de poussée, courbes p-y, t-z et q-z,
# ressorts de sol non linéaires et poussée des terres sur un voile.
import keta
from keta.params import EarthLayer
from keta.units import deg, kN, kN_m3, mm

phi = 30 * deg
print(f"Rankine : Ka = {keta.soil.ka_rankine(phi):.4f}, Kp = {keta.soil.kp_rankine(phi):.4f} ; "
      f"Jaky : K0 = {keta.soil.k0_jaky(phi):.4f}")
d = 20 * deg
print(f"Coulomb (delta = 20°) : Ka = {keta.soil.ka_coulomb(phi, d):.4f}, Kp = {keta.soil.kp_coulomb(phi, d):.4f}")
py = keta.soil.py_sand(phi, gamma=10 * kN_m3, X=3.0, D=1.0, k=16e6)
print("p-y sable (X = 3 m, D = 1 m), derniers points [(y m, p N/m)] :", [(round(y, 5), round(p)) for y, p in py[-4:]])
print("t-z argile :", [(round(z, 4), round(t)) for z, t in keta.soil.tz_clay(tmax=40e3, D=1.0)][:4], "...")
print("q-z pointe :", [(round(z, 4), round(q)) for z, q in keta.soil.qz(Qp=2e6, D=1.0)][-3:])

# Pieu de 10 m (tube 1,0 x 0,02) dans le sable : ressorts p-y tous les mètres, effort horizontal en tête
m = keta.Model()
nd = m.bars.line((0, 0, 0), (0, 0, -10.0), n=10, section=m.sections.tube(d=1.0, t=0.02),
                 material=m.materials.steel()).nodes
for i, x in enumerate(nd[1:], start=1):
    loi = keta.soil.py_sand(phi, gamma=10 * kN_m3, X=float(i), D=1.0, k=16e6)
    m.supports.ground_spring(x, (1, 0, 0), [(y, p * 1.0) for y, p in loi])   # 1 m de pieu par ressort
for x in nd:
    m.supports.add(x, block="dy rx rz" + (" dz" if x == nd[-1] else ""))
H = m.cases.add("H", kind="variable")
H.point(nd[0], fx=300 * kN)
r = m.material_nonlinear.link_laws(H)
print(f"pieu : déplacement en tête {r.displacement(nd[0]).ux / mm:.3f} mm, rotation {r.displacement(nd[0]).ry * 1e3:.4f} mrad")

# Voile de 3 m poussé de 5 cm vers l'extérieur : la poussée tend vers l'état actif
m = keta.Model()
w = [m.nodes.add(0, 0, -z) for z in (0.0, 1.0, 2.0, 3.0)]
for x in w:
    m.supports.fix(x)
couche = EarthLayer(top=0.0, bottom=-3.0, sv_top=0.0, gamma=18 * kN_m3, Ka=1 / 3, K0=0.5, Kp=3.0, kh_A=1e7)
liens = m.supports.earth_pressure(w, away=(1, 0, 0), up=(0, 0, 1), layers=[couche], distribution="lumped")
D = m.cases.add("déplacement du voile", kind="settlement")
for x in w:
    D.support_displacement(x, dx=0.05)
r = m.material_nonlinear.link_laws(D)
F = sum(r.link_force(lien).fx for lien in liens if lien is not None)
print(f"voile : poussée totale {abs(F) / kN:.3f} kN/m (active Ka gamma H²/2 = {18e3 * 9 / 2 / 3 / kN:.3f} kN/m)")
