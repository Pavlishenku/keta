"""Cross-sections and single cables outside a model: catalogue properties, polygonal sections
(Saint-Venant warping by finite elements) and their stresses, thin-walled sections (Vlasov, Bredt),
the elastic catenary, Ernst's modulus, the form finding of a suspension cable, hangers and hinge
laws.

A section of a model is made by ``m.sections`` (``catalog``, ``polygon``, ``props``); the
functions here read properties without a model, for instance ``m.sections.props(**vars(p))`` of
a ``SectionProps``.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence

from keta._guard import MODULUS, check_units, keywords
from keta._norms import call, record

__all__ = ["SectionProps", "catalog", "PolygonProps", "Region", "polygon", "PointStress", "PolygonStress",
           "polygon_stress", "ThinWallProps", "WallGraph", "thinwall", "thinwall_from_nodes", "thinwall_from_quads",
           "Catenary", "catenary", "catenary_l0", "ernst_modulus", "ErnstStiffness", "ernst_stiffness", "CableForm",
           "form_find_cable", "hanger_unstrained_length", "hinge_law_at"]

Ring = Sequence[tuple[float, float]]

def _ring(r: Ring) -> list[tuple[float, float]]:
    return [(float(y), float(z)) for y, z in r]

@dataclasses.dataclass(frozen=True)
class SectionProps:
    """The properties of a section, the names ``m.sections.props`` takes.

    Attributes
    ----------
    A : float
        [m^2].
    Iy, Iz : float
        [m^4].
    J : float
        The torsion constant [m^4].
    Avy, Avz : float
        The shear areas [m^2].
    Iw : float
        The warping constant [m^6].
    """

    A: float
    Iy: float
    Iz: float
    J: float
    Avy: float
    Avz: float
    Iw: float

@keywords
def catalog(designation: str) -> SectionProps:
    """The properties of a catalogue profile, with its root fillets.

    Parameters
    ----------
    designation : str
        ``"IPE300"``, ``"HEA200"``, ``"HEB600"``, ``"UPN200"`` ...

    Returns
    -------
    SectionProps

    References
    ----------
    Euronorm 19-57 and EN 10365:2017 (dimensions); ArcelorMittal, Sales programme (properties).

    Examples
    --------
    >>> import keta
    >>> p = keta.sections.catalog("IPE300")
    >>> round(p.A * 1e4, 2), round(p.Iy * 1e8, 0), round(p.Iz * 1e8, 1)      # tables: 53.8 cm2, 8356 cm4, 603.8 cm4
    (53.81, 8356.0, 603.8)
    """
    return record(SectionProps, call("section_props", designation), rename={"Asy": "Avy", "Asz": "Avz"})

@dataclasses.dataclass(frozen=True)
class Region:
    """A region of a composite polygonal section and its material.

    Attributes
    ----------
    outline : sequence of (y, z)
        [m].
    E : float
        [Pa].
    nu : float
        [-].
    """

    outline: Ring
    E: float
    nu: float = 0.3

@dataclasses.dataclass(frozen=True)
class PolygonProps:
    """The properties of a polygonal section [m].

    Attributes
    ----------
    A : float
        The geometric area.
    yc, zc : float
        The (elastic) centroid in the frame of the outline.
    Iy, Iz, Iyz : float
        Centroidal (transformed to E_ref in a composite section).
    I1, I2, phi : float
        The principal moments and the angle of the principal axes [rad].
    J : float
        The Saint-Venant torsion constant.
    Iw : float
        The warping constant about the shear centre.
    ys, zs : float
        The shear centre from the centroid.
    Avy, Avz : float
        The shear areas.
    ymax, zmax : float
        The largest distances from the centroid.
    EA_ref : float
        The transformed axial rigidity [N].
    E_ref : float
        The modulus the properties are transformed to [Pa] (1 for a plain section).
    """

    A: float
    yc: float
    zc: float
    Iy: float
    Iz: float
    Iyz: float
    I1: float
    I2: float
    phi: float
    J: float
    Iw: float
    ys: float
    zs: float
    Avy: float
    Avz: float
    ymax: float
    zmax: float
    EA_ref: float
    E_ref: float

def _materials(base: tuple[float, float] | None, regions: Sequence[Region], nu: float,
               where: str) -> tuple[list[dict[str, float]], list[dict[str, object]]]:
    if not regions:
        if base is not None:
            raise TypeError(f"{where}: a base material goes with regions")
        return [], []
    if base is None:
        raise TypeError(f"{where}: a composite section names its base material base=(E, nu)")
    mats = [{"E": float(base[0]), "nu": float(base[1])}]
    regs: list[dict[str, object]] = []
    for r in regions:
        if not isinstance(r, Region):
            raise TypeError(f"{where}: regions are keta.sections.Region, got {r!r}")
        check_units(where, {"E": MODULUS}, {"E": r.E})
        m = {"E": float(r.E), "nu": float(r.nu)}
        if m not in mats:
            mats.append(m)
        regs.append({"outline": _ring(r.outline), "material": mats.index(m)})
    return mats, regs

@keywords
def polygon(outer: Ring, *, holes: Sequence[Ring] = (), nu: float = 0.2, mesh_size: float = 0.0,
            base: tuple[float, float] | None = None, regions: Sequence[Region] = ()) -> PolygonProps:
    """The properties of a polygonal section with openings, by finite elements (Tri6) of the
    warping problem.

    Parameters
    ----------
    outer : sequence of (y, z)
        [m].
    holes : sequence of rings
    nu : float
        The Poisson ratio of a plain section.
    mesh_size : float
        0: automatic [m].
    base : (E, nu) or None
        The material outside the regions of a composite section [Pa, -].
    regions : sequence of Region
        The other materials; the properties are transformed to the base modulus.

    Returns
    -------
    PolygonProps

    References
    ----------
    Pilkey, Analysis and design of elastic beams (2002), chapters 6 and 7 (warping, shear centre,
    shear areas).

    Examples
    --------
    >>> import keta
    >>> p = keta.sections.polygon([(0, 0), (1, 0), (1, 2), (0, 2)])
    >>> round(p.A, 12), round(p.Iy, 9), round(1 * 2 ** 3 / 12, 9), round(p.zc, 12)
    (2.0, 0.666666667, 0.666666667, 1.0)
    >>> round(p.J / (0.2287 * 2 * 1 ** 3), 2)         # Saint-Venant: beta b^3 h, beta(2) = 0.2287
    1.0
    """
    mats, regs = _materials(base, regions, nu, "sections.polygon")
    return record(PolygonProps, call("section_polygon", _ring(outer), holes=[_ring(h) for h in holes], nu=nu,
                                     mesh_size=mesh_size, materials=mats, regions=regs))

@dataclasses.dataclass(frozen=True)
class PointStress:
    """The stresses at a point of a section [Pa].

    Attributes
    ----------
    sigma : float
        Normal.
    tau_y, tau_z, tau : float
        Shear components and modulus.
    von_mises : float
    """

    sigma: float
    tau_y: float
    tau_z: float
    tau: float
    von_mises: float

@dataclasses.dataclass(frozen=True)
class PolygonStress:
    """The stresses of a polygonal section.

    Attributes
    ----------
    points : tuple of PointStress
        At the points asked for.
    sigma_min, sigma_max : (value [Pa], y, z)
        The extreme normal stresses of N, My, Mz over the mesh nodes.
    von_mises_max : float
        [Pa].
    """

    points: tuple[PointStress, ...]
    sigma_min: tuple[float, float, float]
    sigma_max: tuple[float, float, float]
    von_mises_max: float

@keywords
def polygon_stress(outer: Ring, *, N: float = 0.0, Vy: float = 0.0, Vz: float = 0.0, T: float = 0.0,
                   My: float = 0.0, Mz: float = 0.0, B: float = 0.0, points: Sequence[tuple[float, float]] = (),
                   holes: Sequence[Ring] = (), nu: float = 0.2, mesh_size: float = 0.0,
                   base: tuple[float, float] | None = None, regions: Sequence[Region] = ()) -> PolygonStress:
    """The stresses of a polygonal section under actions at its elastic centroid and shear centre:
    sigma = N / A + My z / Iy - Mz y / Iz (times E / E_ref in a composite section) plus the warping
    stress of the bimoment B; shear stresses of Vy, Vz and T from the Saint-Venant fields.

    Parameters
    ----------
    outer : sequence of (y, z)
    N, Vy, Vz, T, My, Mz, B : float
        [N, N m, N m^2].
    points : sequence of (y, z)
        In the frame of the outline [m].
    holes, nu, mesh_size, base, regions
        As ``polygon``.

    Returns
    -------
    PolygonStress

    References
    ----------
    Pilkey (2002), chapters 6 and 7.

    Examples
    --------
    >>> import keta
    >>> s = keta.sections.polygon_stress([(0, 0), (1, 0), (1, 2), (0, 2)], N=1e5, My=1e5, points=[(0.5, 2.0)])
    >>> round(s.points[0].sigma, 6), round(1e5 / 2.0 + 1e5 * 1.0 / (2 ** 3 / 12), 6)
    (200000.0, 200000.0)
    """
    mats, regs = _materials(base, regions, nu, "sections.polygon_stress")
    d = call("section_stress", _ring(outer), {"N": N, "Vy": Vy, "Vz": Vz, "T": T, "My": My, "Mz": Mz, "B": B},
             points=_ring(points), holes=[_ring(h) for h in holes], nu=nu, mesh_size=mesh_size, materials=mats,
             regions=regs)
    return record(PolygonStress, d, convert={"points": lambda v: tuple(PointStress(**p) for p in v)})

@dataclasses.dataclass(frozen=True)
class ThinWallProps:
    """The properties of a thin-walled section [m].

    Attributes
    ----------
    A, yc, zc, Iy, Iz, Iyz, I1, I2, phi
        As ``PolygonProps``.
    J : float
        J_open + J_closed.
    J_open : float
        sum b t^3 / 3 of the walls.
    J_closed : float
        Bredt's part of the cells.
    cells : int
        The number of closed cells.
    ys, zs : float
        The shear centre from the centroid.
    Iw : float
        The warping constant [m^6].
    Avy, Avz : float
    Wely, Welz : float
        The elastic moduli [m^3].
    """

    A: float
    yc: float
    zc: float
    Iy: float
    Iz: float
    Iyz: float
    I1: float
    I2: float
    phi: float
    J: float
    J_open: float
    J_closed: float
    cells: int
    ys: float
    zs: float
    Iw: float
    Avy: float
    Avz: float
    Wely: float
    Welz: float

@dataclasses.dataclass(frozen=True)
class WallGraph:
    """The midline of a thin-walled section, for ``thinwall``.

    Attributes
    ----------
    nodes : tuple of (y, z)
        [m].
    walls : tuple of (node_a, node_b, t_a, t_b)
        Nodes numbered from 1; the thicknesses at the two ends [m].
    """

    nodes: tuple[tuple[float, float], ...]
    walls: tuple[tuple[int, int, float, float], ...]

def _from1(i: int, n: int, what: str) -> int:
    if isinstance(i, bool) or not isinstance(i, int) or not 1 <= i <= n:
        raise TypeError(f"sections: {what} {i!r} is not a number from 1 to {n}")
    return i - 1

@keywords
def thinwall(nodes: Sequence[tuple[float, float]], walls: Sequence[Sequence[float]]) -> ThinWallProps:
    """A thin-walled section from its midline: open parts by Vlasov, closed cells by Bredt (any
    number of cells).

    Parameters
    ----------
    nodes : sequence of (y, z)
        [m].
    walls : sequence of (node_a, node_b, t) or (node_a, node_b, t_a, t_b)
        Nodes numbered from 1; a wall whose thickness varies linearly from a to b [m].

    Returns
    -------
    ThinWallProps

    References
    ----------
    Vlasov, Thin-walled elastic beams (1961); Bredt (1896); Kollbrunner and Basler, Torsion in
    structures (1969).

    Examples
    --------
    >>> import keta
    >>> p = keta.sections.thinwall([(0, 0), (1, 0), (1, 1), (0, 1)], [(1, 2, 0.01), (2, 3, 0.01), (3, 4, 0.01),
    ...                                                               (4, 1, 0.01)])
    >>> p.cells, round(p.J_closed, 9), round(4 * 1.0 ** 2 / (4 * 1.0 / 0.01), 9)    # Bredt 4 A^2 / (s / t)
    (1, 0.01, 0.01)
    """
    n = len(nodes)
    raw = []
    for w in walls:
        if len(w) not in (3, 4):
            raise TypeError(f"sections.thinwall: a wall is (node_a, node_b, t) or (node_a, node_b, t_a, t_b), got {w!r}")
        a, b = _from1(w[0], n, "node"), _from1(w[1], n, "node")  # type: ignore[arg-type]
        raw.append((a, b, *(float(t) for t in w[2:])))
    return record(ThinWallProps, call("thinwall_section", _ring(nodes), raw))

def _graph(d: dict[str, object]) -> WallGraph:
    nodes = tuple((float(y), float(z)) for y, z in d["nodes"])  # type: ignore[attr-defined]
    walls = tuple((int(a) + 1, int(b) + 1, float(ta), float(tb)) for a, b, ta, tb in d["walls"])  # type: ignore[attr-defined]
    return WallGraph(nodes, walls)

@keywords
def thinwall_from_quads(contour: Sequence[tuple[float, float]], walls: Sequence[tuple[int, int, int, int]], *,
                        snap: float = 0.0) -> WallGraph:
    """The wall graph of a section from its contour: each wall is four points (p, q, r, s) in order
    around it, p->q and s->r its faces; the midline joins the middles of the end caps p-s and q-r.

    Parameters
    ----------
    contour : sequence of (y, z)
        [m].
    walls : sequence of (p, q, r, s)
        Points numbered from 1.
    snap : float
        Cap middles closer than this merge (0: 1e-6 of the extent) [m].

    Returns
    -------
    WallGraph

    References
    ----------
    Midline model of thin-walled sections (Vlasov 1961).

    Examples
    --------
    >>> import keta
    >>> g = keta.sections.thinwall_from_quads([(0, 0), (1, 0), (1, 0.02), (0, 0.02)], [(1, 2, 3, 4)])
    >>> g.nodes, g.walls
    (((0.0, 0.01), (1.0, 0.01)), ((1, 2, 0.02, 0.02),))
    """
    n = len(contour)
    raw = [tuple(_from1(i, n, "point") for i in w) for w in walls]
    return _graph(call("thinwall_from_quads", _ring(contour), raw, snap))

@keywords
def thinwall_from_nodes(contour: Sequence[tuple[float, float]], nodes: Sequence[Sequence[int]],
                        branches: Sequence[tuple[int, int]]) -> WallGraph:
    """The wall graph of a section from its contour, the contour points gathered at each junction
    and the branches between the junctions: the spread of a junction's points across a branch is
    its thickness there.

    Parameters
    ----------
    contour : sequence of (y, z)
        [m].
    nodes : sequence of sequences of int
        The points of each junction (at least two, numbered from 1).
    branches : sequence of (node_a, node_b)
        Junctions numbered from 1.

    Returns
    -------
    WallGraph

    References
    ----------
    Midline model of thin-walled sections (Vlasov 1961).

    Examples
    --------
    >>> import keta
    >>> g = keta.sections.thinwall_from_nodes([(0, 0), (1, 0), (1, 0.02), (0, 0.02)], [[1, 4], [2, 3]], [(1, 2)])
    >>> g.nodes, g.walls
    (((0.0, 0.01), (1.0, 0.01)), ((1, 2, 0.02, 0.02),))
    """
    n = len(contour)
    raw_nodes = [[_from1(i, n, "point") for i in pts] for pts in nodes]
    raw_branches = [(_from1(a, len(nodes), "junction"), _from1(b, len(nodes), "junction")) for a, b in branches]
    return _graph(call("thinwall_from_nodes", _ring(contour), raw_nodes, raw_branches))

@dataclasses.dataclass(frozen=True)
class Catenary:
    """The end forces of an elastic catenary [N].

    Attributes
    ----------
    H : float
        The horizontal tension.
    V1, V2 : float
        The vertical components at the ends (V2 = V1 + w l0).
    T1, T2 : float
        The end tensions.
    """

    H: float
    V1: float
    V2: float
    T1: float
    T2: float

@keywords
def catenary(dx: float, dz: float, *, l0: float, ea: float, w: float) -> Catenary:
    """The elastic catenary of unstrained length l0 on the chord (dx, dz).

    Parameters
    ----------
    dx : float
        The horizontal chord, > 0 [m].
    dz : float
        End 2 minus end 1, vertical [m].
    l0 : float
        The unstrained length [m].
    ea : float
        The axial rigidity [N].
    w : float
        The weight per unstrained metre [N/m].

    Returns
    -------
    Catenary

    References
    ----------
    Irvine, Cable structures (1981), 2.4.

    Examples
    --------
    >>> import keta
    >>> c = keta.sections.catenary(100.0, 0.0, l0=100.5, ea=1e9, w=100.0)
    >>> c.V2 - c.V1, 100.0 * 100.5                   # V2 = V1 + w l0
    (10050.0, 10050.0)
    >>> round(c.T1 ** 2, 3) == round(c.H ** 2 + c.V1 ** 2, 3)
    True
    """
    return record(Catenary, call("catenary", dx, dz, l0, ea, w))

@keywords
def catenary_l0(dx: float, dz: float, *, ea: float, w: float, h: float | None = None,
                end_tension: float | None = None, end: int = 2) -> float:
    """The unstrained length of the elastic catenary on the chord (dx, dz) whose horizontal tension
    is h, or whose tension at end ``end`` is end_tension (the taut branch).

    Parameters
    ----------
    dx, dz : float
        [m].
    ea, w : float
        [N, N/m].
    h : float or None
        [N].
    end_tension : float or None
        [N].
    end : int
        1 or 2.

    Returns
    -------
    float
        l0 [m].

    References
    ----------
    Irvine (1981), 2.4.

    Examples
    --------
    >>> import keta
    >>> c = keta.sections.catenary(100.0, 0.0, l0=100.5, ea=1e9, w=100.0)
    >>> round(keta.sections.catenary_l0(100.0, 0.0, ea=1e9, w=100.0, h=c.H), 9)    # back to l0
    100.5
    """
    return float(call("catenary_l0", dx, dz, ea=ea, w=w, h=h, end_tension=end_tension, end=end))

@keywords
def ernst_modulus(E: float, *, gamma: float, l: float, sigma: float) -> float:  # noqa: E741
    """Ernst's equivalent modulus of a sagging stay.

    Parameters
    ----------
    E : float
        The modulus of the stay [Pa].
    gamma : float
        Its specific weight w / A [N/m^3].
    l : float
        The horizontal projection [m].
    sigma : float
        The tension stress [Pa].

    Returns
    -------
    float
        E / (1 + (gamma l)^2 E / (12 sigma^3)) [Pa].

    References
    ----------
    Ernst, Der E-Modul von Seilen unter Berücksichtigung des Durchhanges, Der Bauingenieur 40 (1965).

    Examples
    --------
    >>> import keta
    >>> E, g, L, s = 200e9, 78.5e3, 100.0, 500e6
    >>> round(keta.sections.ernst_modulus(E, gamma=g, l=L, sigma=s) / 1e9, 9), round(E / (1 + (g * L) ** 2 * E / (12 * s ** 3)) / 1e9, 9)
    (198.37012493, 198.37012493)
    """
    check_units("sections.ernst_modulus", {"E": MODULUS}, {"E": E})
    return float(call("ernst_modulus", E, gamma, l, sigma))

@dataclasses.dataclass(frozen=True)
class ErnstStiffness:
    """Ernst's chord stiffness of an elastic catenary.

    Attributes
    ----------
    k : float
        1 / (1 / k_elastic + 1 / k_sag) [N/m].
    k_elastic : float
        EA / l0 [N/m].
    k_sag : float
        12 T^3 / ((w dx)^2 Lc) [N/m].
    chi : float
        The sag parameter w Lc cos^2(alpha) / h; the error on the exact catenary is about chi^2 / 5.
    note : bool
        chi > 0.1.
    """

    k: float
    k_elastic: float
    k_sag: float
    chi: float
    note: bool

@keywords
def ernst_stiffness(*, ea: float, l0: float, dx: float, dz: float, w: float, h: float) -> ErnstStiffness:
    """Ernst's linear chord stiffness: 1 / k = l0 / EA + (w dx)^2 Lc / (12 T^3), T = h Lc / dx.

    Parameters
    ----------
    ea : float
        [N].
    l0 : float
        [m].
    dx, dz : float
        The chord [m].
    w : float
        [N/m].
    h : float
        The horizontal tension [N].

    Returns
    -------
    ErnstStiffness

    References
    ----------
    Ernst (1965); Gimsing, Cable supported bridges (1997), 2.3.

    Examples
    --------
    >>> import keta
    >>> k = keta.sections.ernst_stiffness(ea=1e9, l0=100.0, dx=100.0, dz=0.0, w=100.0, h=1e5)
    >>> round(k.k_elastic, 6), round(1 / (1 / 1e7 + (100.0 * 100) ** 2 * 100 / (12 * 1e5 ** 3)), 3) == round(k.k, 3)
    (10000000.0, True)
    """
    return record(ErnstStiffness, call("ernst_stiffness", ea=ea, l0=l0, dx=dx, dz=dz, w=w, h=h))

@dataclasses.dataclass(frozen=True)
class CableForm:
    """The form of a suspension main cable.

    Attributes
    ----------
    H : float
        The horizontal tension of the first segment [N].
    nodes : tuple of (x, y, z)
        The saddles and the hanger points [m].
    segment_l0, segment_h, segment_tmax : tuple of float
        Each segment's unstrained length [m], horizontal tension and largest tension [N].
    hanger_tension : tuple of float
        [N].
    hanger_force : tuple of (Fx, Fy, Fz)
        [N].
    sag : float
        The mid-span sag below the saddle chord [m].
    saddle_force_left, saddle_force_right : (Fx, Fy, Fz)
        [N].
    total_l0 : float
        [m].
    iterations : int
    """

    H: float
    nodes: tuple[tuple[float, float, float], ...]
    segment_l0: tuple[float, ...]
    segment_h: tuple[float, ...]
    segment_tmax: tuple[float, ...]
    hanger_tension: tuple[float, ...]
    hanger_force: tuple[tuple[float, float, float], ...]
    sag: float
    saddle_force_left: tuple[float, float, float]
    saddle_force_right: tuple[float, float, float]
    total_l0: float
    iterations: int

@keywords
def form_find_cable(left: tuple[float, float, float], right: tuple[float, float, float], *,
                    hanger_x: Sequence[float], hanger_load: Sequence[float], ea: float, w: float = 0.0,
                    target_sag: float | None = None, target_h: float | None = None,
                    hanger_deck: Sequence[tuple[float, float]] = ()) -> CableForm:
    """The form finding of a suspension main cable between its saddles, each segment an elastic
    catenary in equilibrium at its nodes (in a model: ``m.suspension``).

    Parameters
    ----------
    left, right : (x, y, z)
        The saddles [m].
    hanger_x : sequence of float
        The abscissas of the hangers from the left saddle [m].
    hanger_load : sequence of float
        Each hanger's downward load [N].
    ea : float
        [N].
    w : float
        [N per unstrained m].
    target_sag : float or None
        The mid-span sag below the chord [m].
    target_h : float or None
        Or the horizontal tension of the first segment [N].
    hanger_deck : sequence of (x, z)
        The deck anchor of each inclined hanger in the cable plane (default: vertical hangers).

    Returns
    -------
    CableForm

    References
    ----------
    Gimsing, Cable supported bridges (1997), 3.2; Irvine (1981).

    Examples
    --------
    >>> import keta
    >>> xs = [10.0 * i for i in range(1, 20)]                      # 19 hangers of 100 kN on 200 m
    >>> f = keta.sections.form_find_cable((0, 0, 0), (200, 0, 0), hanger_x=xs, hanger_load=[1e5] * 19, ea=1e12,
    ...                                   target_sag=20.0)
    >>> abs(f.H / (1e5 / 10.0 * 200 ** 2 / (8 * 20.0)) - 1) < 0.01    # the parabola q L^2 / (8 f)
    True
    """
    if (target_sag is None) == (target_h is None):
        from keta.errors import ModelError

        raise ModelError("sections.form_find_cable: give target_sag or target_h, one of them")
    d = call("form_find_cable", tuple(map(float, left)), tuple(map(float, right)), [float(x) for x in hanger_x],
             [float(p) for p in hanger_load], ea=ea, w=w, target_sag=target_sag, target_h=target_h,
             hanger_deck=[(float(a), float(b)) for a, b in hanger_deck])
    return record(CableForm, d)

@keywords
def hanger_unstrained_length(length: float, *, ea: float, tension: float, w_axial: float = 0.0) -> float:
    """The unstrained length of a straight hanger.

    Parameters
    ----------
    length : float
        The stretched length [m].
    ea : float
        [N].
    tension : float
        The tension at one end [N].
    w_axial : float
        Its change per metre toward the other end [N/m]: from the foot of a vertical hanger of
        weight w, w; from its top, -w.

    Returns
    -------
    float
        L0 with length = L0 + (tension L0 + w_axial L0^2 / 2) / ea [m].

    References
    ----------
    Hooke's law integrated along the hanger.

    Examples
    --------
    >>> import keta
    >>> round(keta.sections.hanger_unstrained_length(10.0, ea=1e8, tension=1e5), 12), round(10.0 / (1 + 1e5 / 1e8), 12)
    (9.99000999001, 9.99000999001)
    """
    return float(call("hanger_unstrained_length", length, ea, tension, w_axial))

@keywords
def hinge_law_at(N: Sequence[float], laws: Sequence[Sequence[tuple[float, float]]], n: float) -> list[tuple[float, float]]:
    """The M-theta law of a hinge at an axial force, interpolated point by point between laws
    tabulated at ascending forces (softening allowed).

    Parameters
    ----------
    N : sequence of float
        The forces of the laws, ascending [N].
    laws : sequence of sequences of (theta, M)
        The same number of points each [rad, N m].
    n : float
        The axial force [N].

    Returns
    -------
    list of (theta, M)

    References
    ----------
    FEMA 356 (2000), 5.4.2.2 (generalised force-deformation relations).

    Examples
    --------
    >>> import keta
    >>> keta.sections.hinge_law_at([0.0, 1e6], [[(0.0, 0.0), (0.01, 1e5)], [(0.0, 0.0), (0.01, 2e5)]], 5e5)
    [(0.0, 0.0), (0.01, 150000.0)]
    """
    rows = call("hinge_law_at", [float(v) for v in N], [[(float(a), float(b)) for a, b in law] for law in laws], n)
    return [(float(a), float(b)) for a, b in rows]
