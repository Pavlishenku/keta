# Trois fils (cuivre, acier, cuivre) portant une poutre rigide : force Q au milieu et
# échauffement uniforme dT des trois fils.
import keta
from keta.kinds import BarKind, CaseKind
from keta.units import GPa, MPa, kN, mm

Ec, ac, Es, as_ = 110 * GPa, 16.5e-6, 210 * GPa, 12e-6   # cuivre, acier : modules [Pa], dilatation [1/K]
A, L, e, Q, dT = 50e-6, 0.5, 0.25, 15 * kN, 30.0          # aire, longueur, entraxe, force, échauffement

m = keta.Model()
cuivre = m.materials.add(E=Ec, nu=0.3, alpha=ac)
acier = m.materials.add(E=Es, nu=0.3, alpha=as_)
fil = m.sections.props(A=A, Iy=1e-12, Iz=1e-12, J=1e-12)
haut = [m.nodes.add(x, 0, 0) for x in (-e, 0, e)]
bas = [m.nodes.add(x, 0, -L) for x in (-e, 0, e)]
fils = [m.bars.add(h, b, section=fil, material=mat, kind=BarKind.TRUSS)
        for h, b, mat in zip(haut, bas, (cuivre, acier, cuivre))]
for h, b in zip(haut, bas):
    m.supports.fix(h)
    m.supports.add(b, block="dx dy")
for b in (bas[0], bas[2]):                            # poutre rigide : même déplacement vertical
    m.links.constraint([(b, "dz", 1.0), (bas[1], "dz", -1.0)])
cas_q = m.cases.add("force et échauffement", kind=CaseKind.VARIABLE)
cas_q.point(bas[1], fz=-Q)
cas_q.thermal(fils, dt=dT)
cas = m.analyze()[cas_q]

# Forme fermée : équilibre sigma_s + 2 sigma_c = Q / A, égalité des allongements des trois fils
sc = (Q / A - Es * (ac - as_) * dT) / (2 + Es / Ec)
ss = Q / A - 2 * sc
w = -(ss / Es + as_ * dT) * L
for nom, v, ref in (("contrainte acier  [MPa]", cas.forces(fils[1]).at(xi=0).N / A / MPa, ss / MPa),
                    ("contrainte cuivre [MPa]", cas.forces(fils[0]).at(xi=0).N / A / MPa, sc / MPa),
                    ("déplacement de la poutre [mm]", cas.displacement(bas[1]).uz / mm, w / mm)):
    ecart = 100 * (v - ref) / ref
    print(f"{nom:30s} keta {v:9.4f}  forme fermée {ref:9.4f}  écart {round(ecart, 4) + 0:.4f} %")
    assert abs(ecart) < 1e-7
