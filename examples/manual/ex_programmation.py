# Programming the data: launching of a 90 m deck by incremental launching, on a casting bed
# (supports at x = -90, -60, -30 and 0 m) then on piers at x = 30, 60 and 90 m. For each launching
# position, a model is built, analysed and post-processed; the envelope is formed.
import csv
import io
import keta
from keta.kinds import Bar

L, mesh_step, q = 90.0, 2.5, -150e3
fixed_supports = [-90.0, -60.0, -30.0, 0.0, 30.0, 60.0, 90.0]

def deck(advance: float) -> tuple[keta.Model, list[Bar], list[float]]:
    """Model of the deck whose front end is at x = advance."""
    m = keta.Model()
    concrete = m.materials.add(E=36e9, nu=0.2, rho=0.0)
    sec = m.sections.props(A=6.0, Iy=5.0, Iz=40.0, J=8.0)
    xs = [advance - L + mesh_step * i for i in range(int(L / mesh_step) + 1)]
    nd = {round(x, 6): m.nodes.add(x, 0, 0) for x in xs}
    keys = sorted(nd)
    bars = [m.bars.add(nd[keys[i]], nd[keys[i + 1]], section=sec, material=concrete)
            for i in range(len(keys) - 1)]
    under = [x for x in fixed_supports if keys[0] <= x <= keys[-1]]
    for k, x in enumerate(under):
        m.supports.add(nd[x], block="dx dy dz rx" if k == 0 else "dy dz rx")
    weight = m.cases.add("weight", kind="permanent")
    weight.udl(bars, wz=q)
    return m, bars, under

table = io.StringIO()                       # CSV table (here in memory; open("launching.csv", "w") otherwise)
writer = csv.writer(table, delimiter=";")
writer.writerow(["advance [m]", "supports", "M min [kN.m]", "M max [kN.m]"])
env_min: tuple[float, float | None] = (0.0, None)
env_max: tuple[float, float | None] = (0.0, None)
for advance in [5.0 * i for i in range(19)]:
    m, bars, under = deck(advance)
    state = m.analyze(stations=3)["weight"]
    M = [My for b in bars for My in state.forces(b).My]
    writer.writerow([advance, len(under), round(min(M) / 1e3, 1) + 0.0, round(max(M) / 1e3, 1) + 0.0])
    if min(M) < env_min[0]:
        env_min = (min(M), advance)
    if max(M) > env_max[0]:
        env_max = (max(M), advance)
print(table.getvalue().strip())
print(f"envelope: span moment {env_min[0] / 1e3:.1f} kN.m (advance {env_min[1]} m), "
      f"moment over support {env_max[0] / 1e3:.1f} kN.m (advance {env_max[1]} m)")
print(f"check: cantilever of 25 m, q L²/2 = {-q * 25**2 / 2 / 1e3:.1f} kN.m")
