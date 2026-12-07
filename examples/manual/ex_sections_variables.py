# Bar with variable section: cantilever of 8 m with linearly varying depth (1.0 -> 0.5 m),
# then inverse parabolic second moment of area; comparison with the integral of M m / EI(x).
from collections.abc import Callable
from typing import TypedDict
import keta

E, L, P, b = 30e9, 8.0, 100e3, 0.3
Props = TypedDict("Props", {"A": float, "Iy": float, "Iz": float, "J": float})    # arguments of m.sections.props

def cantilever(law: str, orig: Props, ext: Props, mid: Props | None = None, n: int = 1) -> float:
    m = keta.Model()
    c = m.materials.add(E=E, nu=0.2, rho=0.0)
    s = m.sections.props(A=0.3, Iy=0.025, Iz=0.002, J=0.005)       # "mean" section of the bar
    line = m.bars.line((0, 0, 0), (L, 0, 0), n, section=s, material=c)
    m.supports.fix(line.nodes[0])
    m.bars.taper(line.bars[0], law=law, origin=m.sections.props(**orig), end=m.sections.props(**ext),
                 mid=None if mid is None else m.sections.props(**mid))
    Q = m.cases.add("P", kind="variable")
    Q.point(line.nodes[-1], fz=-P)
    return m.analyze()[Q].displacement(line.nodes[-1]).uz

def rect(h: float) -> Props:                    # properties of a b x h rectangle (no shear)
    return dict(A=b * h, Iy=b * h**3 / 12, Iz=h * b**3 / 12, J=0.1 * b**3 * h)

def simpson(f: Callable[[float], float], a: float, c: float, n: int = 2000) -> float:
    step = (c - a) / n
    return step / 3 * sum((1 if i in (0, n) else 4 if i % 2 else 2) * f(a + i * step) for i in range(n + 1))

w = cantilever("lin_z", rect(1.0), rect(0.5))
def h(x: float) -> float:
    return 1.0 + (0.5 - 1.0) * x / L
wref = simpson(lambda x: P * (L - x) ** 2 / (E * b * h(x) ** 3 / 12), 0, L)
print(f"linear depth: uz = {w * 1e3:.5f} mm; integral of M m / EI = {-wref * 1e3:.5f} mm")

I0, Im, I1 = 0.025, 0.012, 0.004
w = cantilever("para", dict(A=0.3, Iy=I0, Iz=0.002, J=0.005), dict(A=0.2, Iy=I1, Iz=0.002, J=0.005),
               dict(A=0.25, Iy=Im, Iz=0.002, J=0.005))
def inv(t: float) -> float:
    return (1 / I0) * 2 * (t - 0.5) * (t - 1) - (1 / Im) * 4 * t * (t - 1) + (1 / I1) * 2 * t * (t - 0.5)
wref = simpson(lambda x: P * (L - x) ** 2 * inv(x / L) / E, 0, L)
print(f"inverse parabolic: uz = {w * 1e3:.5f} mm; integral = {-wref * 1e3:.5f} mm")

# the same cantilever split into 8 prismatic bars of mean depth
m = keta.Model()
c = m.materials.add(E=E, nu=0.2, rho=0.0)
nd = [m.nodes.add(i * 1.0, 0, 0) for i in range(9)]
for i in range(8):
    hm = h(i + 0.5)
    m.bars.add(nd[i], nd[i + 1], section=m.sections.props(A=b * hm, Iy=b * hm**3 / 12, Iz=hm * b**3 / 12, J=0.01),
               material=c)
m.supports.fix(nd[0])
Q = m.cases.add("P", kind="variable")
Q.point(nd[-1], fz=-P)
print(f"8 prismatic bars: uz = {m.analyze()[Q].displacement(nd[-1]).uz * 1e3:.5f} mm")
