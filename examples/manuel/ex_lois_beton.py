# Lois différées du béton : raccourcissement d'un poteau de 4 m sous 2 MN appliqués
# à 28 jours, pour plusieurs lois de fluage et de retrait.
import math
import keta
from keta.params import (Bpel91CreepLaw, ConcreteLaw, CourbonCreepLaw, Creep, CreepFunctions, Ec2CreepLaw,
                         Fib2010CreepLaw, Phase)

def poteau(loi: ConcreteLaw | CreepFunctions, charge: bool = True) -> list[float]:
    m = keta.Model()
    c = m.materials.add(E=35e9, nu=0.2, rho=0.0)
    m.materials.creep_law(c, loi)
    a, b = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 4)
    m.bars.add(a, b, section=m.sections.rect(0.4, 0.4), material=c)
    m.supports.fix(a)
    m.supports.add(b, block="dx dy rx ry rz")
    N = m.cases.add("N", kind="permanent")
    N.point(b, fz=-2e6 if charge else 0.0)
    dates = [28, 128, 365, 3650, 10000]
    r = m.construction.phased([Phase(t, name=f"{t} j", cases=(N,) if t == 28 else ()) for t in dates],
                              creep=Creep(substeps_per_decade=16))
    return [phase.displacement(b).uz for phase in r]

u0 = -2e6 * 4 / (35e9 * 0.16)
print(f"raccourcissement élastique : {u0 * 1e3:.4f} mm")
print("dates [j]                 :      28      128      365     3650    10000")
ec2 = Ec2CreepLaw(fck=35e6, rh=70.0, h_mm=400.0, cement="N")
lois = [("COURBON", CourbonCreepLaw(E=35e9)),
        ("EC2", ec2),
        ("EC2, fluage seul", None),
        ("BPEL", Bpel91CreepLaw(fc28=35e6, rh=70.0, rm_cm=10.0)),
        ("FIB2010", Fib2010CreepLaw(fck=35e6, rh=70.0, h_mm=400.0, cement="N"))]
for nom, loi in lois:
    if loi is None:   # retrait seul (poteau non chargé) retranché de la loi EC2
        u = [a - b for a, b in zip(poteau(ec2), poteau(ec2, charge=False))]
    else:
        u = poteau(loi)
    print(f"{nom:17} [mm] : " + " ".join(f"{x * 1e3:8.3f}" for x in u))

# Loi définie par l'utilisateur : phi(t, t0) = 1,5 (1 - exp(-(t - t0) / 100)), module constant
def phi(t: float, t0: float) -> float:
    return 1.5 * (1 - math.exp(-(t - t0) / 100)) if t > t0 else 0.0
u = poteau(CreepFunctions(phi=phi, E_ref=lambda t0: 35e9))
print(f"{'utilisateur':17} [mm] : " + " ".join(f"{x * 1e3:8.3f}" for x in u))
print(f"contrôle COURBON à 10000 j : u0 (1 + phi) = {u0 * (1 + 2 * (1 - math.exp(-0.006 * 9972))) * 1e3:.3f} mm")
