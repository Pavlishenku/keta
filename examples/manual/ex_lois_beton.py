# Time-dependent concrete laws: shortening of a 4 m column under 2 MN applied
# at 28 days, for several creep and shrinkage laws.
import math
import keta
from keta.params import (Bpel91CreepLaw, ConcreteLaw, CourbonCreepLaw, Creep, CreepFunctions, Ec2CreepLaw,
                         Fib2010CreepLaw, Phase)

def column(law: ConcreteLaw | CreepFunctions, loaded: bool = True) -> list[float]:
    m = keta.Model()
    c = m.materials.add(E=35e9, nu=0.2, rho=0.0)
    m.materials.creep_law(c, law)
    a, b = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 4)
    m.bars.add(a, b, section=m.sections.rect(0.4, 0.4), material=c)
    m.supports.fix(a)
    m.supports.add(b, block="dx dy rx ry rz")
    N = m.cases.add("N", kind="permanent")
    N.point(b, fz=-2e6 if loaded else 0.0)
    dates = [28, 128, 365, 3650, 10000]
    r = m.construction.phased([Phase(t, name=f"{t} days", cases=(N,) if t == 28 else ()) for t in dates],
                              creep=Creep(substeps_per_decade=16))
    return [phase.displacement(b).uz for phase in r]

u0 = -2e6 * 4 / (35e9 * 0.16)
print(f"elastic shortening: {u0 * 1e3:.4f} mm")
print("dates [days]          :       28      128      365     3650    10000")
ec2 = Ec2CreepLaw(fck=35e6, rh=70.0, h_mm=400.0, cement="N")
laws = [("COURBON", CourbonCreepLaw(E=35e9)),
        ("EC2", ec2),
        ("EC2, creep only", None),
        ("BPEL", Bpel91CreepLaw(fc28=35e6, rh=70.0, rm_cm=10.0)),
        ("FIB2010", Fib2010CreepLaw(fck=35e6, rh=70.0, h_mm=400.0, cement="N"))]
for name, law in laws:
    if law is None:   # shrinkage alone (unloaded column) subtracted from the EC2 law
        u = [a - b for a, b in zip(column(ec2), column(ec2, loaded=False))]
    else:
        u = column(law)
    print(f"{name:17} [mm]: " + " ".join(f"{x * 1e3:8.3f}" for x in u))

# User-defined law: phi(t, t0) = 1.5 (1 - exp(-(t - t0) / 100)), constant modulus
def phi(t: float, t0: float) -> float:
    return 1.5 * (1 - math.exp(-(t - t0) / 100)) if t > t0 else 0.0
u = column(CreepFunctions(phi=phi, E_ref=lambda t0: 35e9))
print(f"{'user-defined':17} [mm]: " + " ".join(f"{x * 1e3:8.3f}" for x in u))
print(f"COURBON check at 10000 days: u0 (1 + phi) = {u0 * (1 + 2 * (1 - math.exp(-0.006 * 9972))) * 1e3:.3f} mm")
