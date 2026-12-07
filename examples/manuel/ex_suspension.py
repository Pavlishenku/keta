# Pont suspendu : un tablier de 21 travées de 10 m pendu à un câble porteur entre deux selles
# distantes de 240 m. Recherche de forme du câble sous les charges des suspentes, assemblage, puis
# suspentes à leur longueur à vide, correction en deux étapes des longueurs à vide du câble (le tablier,
# raide, reprend une part de la charge).
import keta
from keta.kinds import Case
from keta.params import Suspension

def pont() -> tuple[keta.Model, Case, Suspension, float]:
    m = keta.Model()
    acier = m.materials.add(E=200e9, nu=0.3, rho=0.0)
    fil = m.materials.add(E=195e9, nu=0.3, rho=7850.0)
    tige = m.materials.add(E=160e9, nu=0.3, rho=0.0)
    s_tablier = m.sections.props(A=0.5, Iy=0.8, Iz=5.0, J=1.0)
    s_cable = m.sections.props(A=0.30, Iy=1e-6, Iz=1e-6, J=1e-6)
    s_suspente = m.sections.props(A=0.01, Iy=1e-8, Iz=1e-8, J=1e-8)
    nh, x0, dx, q = 21, 20.0, 10.0, 150e3
    noeuds = [m.nodes.add(x0 - dx / 2, 0, 5.0)] + [m.nodes.add(x0 + dx * i, 0, 5.0) for i in range(nh)] \
        + [m.nodes.add(x0 + dx * (nh - 1) + dx / 2, 0, 5.0)]
    tablier = m.bars.chain(noeuds, section=s_tablier, material=acier)
    m.supports.add(noeuds[0], block="dx dy rx")              # le tablier est pendu, pas appuyé
    m.supports.add(noeuds[-1], block="dy")
    D = m.cases.add("tablier", kind="permanent")
    D.udl(tablier.bars, wz=-q)
    donnees = Suspension(left=(0, 0, 40), right=(240, 0, 40), hanger_x=tuple(x0 + dx * i for i in range(nh)),
                         hanger_load=(q * dx,) * nh, hanger_deck_nodes=tuple(noeuds[1:-1]), cable_material=fil,
                         cable_section=s_cable, hanger_material=tige, hanger_section=s_suspente, target_sag=25.0)
    return m, D, donnees, q * dx * nh

# 1. recherche de forme seule : tension horizontale et longueur à vide du câble
m, D, donnees, poids = pont()
forme = keta.sections.form_find_cable(donnees.left, donnees.right, hanger_x=donnees.hanger_x,
                                      hanger_load=donnees.hanger_load, ea=195e9 * 0.30,
                                      w=7850.0 * 0.30 * 9.80665, target_sag=25.0)
print(f"forme : H = {forme.H / 1e6:.2f} MN, flèche {forme.sag:.3f} m, longueur à vide {forme.total_l0:.3f} m")

# 2. assemblage dans le modèle et équilibre sous le poids du tablier
sm = m.suspension.build(donnees)
r = m.cables.static(D)
ecart = max(abs(r.displacement(n).uz) for n in sm.cable_nodes[1:-1])
print(f"assemblé : {len(sm.cables)} tronçons de câble, {len(sm.hanger_bars)} suspentes ; "
      f"réaction verticale {r.sum_reactions().fz / 1e6:.3f} MN pour {poids / 1e6:.3f} MN de tablier ; "
      f"câble écarté de son profil de {ecart * 1e3:.2f} mm")

# 3. les mêmes suspentes à leur longueur à vide : leur défaut de longueur va dans le cas permanent
m1, D1, donnees1, _ = pont()
sm1 = m1.suspension.build(donnees1, hanger_fit_case=D1)
r1 = m1.cables.static(D1)
fleche = min(r.displacement(n).uz for n in donnees.hanger_deck_nodes)
fleche1 = min(r1.displacement(n).uz for n in donnees1.hanger_deck_nodes)
print(f"suspentes : posées sans contrainte, le tablier descend de {-fleche * 1e3:.1f} mm ; à leur longueur à vide "
      f"(de {min(sm1.hanger_l0):.3f} à {max(sm1.hanger_l0):.3f} m), de {-fleche1 * 1e3:.1f} mm")

# 4. correction en deux étapes : les longueurs à vide ramènent le câble sur son profil
m2, D2, donnees2, _ = pont()
u = m2.suspension.solve_uelm(donnees2, D2, tol=1e-10)
r2 = m2.cables.static(D2)
ecart2 = max(abs(r2.displacement(n).uz) for n in u.cable_nodes[1:-1])
print(f"deux étapes : écart {u.extra['deviation_stage1'] * 1e3:.2f} mm avant correction, {ecart2 * 1e3:.4f} mm après, "
      f"{u.extra['iterations']} itérations ; longueur à vide totale {sum(u.extra['l0']):.3f} m")
assert ecart2 < 1e-7 and abs(r.sum_reactions().fz - poids - 7850.0 * 0.30 * 9.80665 * forme.total_l0) < 1e-6 * poids
