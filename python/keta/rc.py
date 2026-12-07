"""Reinforced and prestressed concrete sections: EN 1992-1-1 service states, cracking, crack
widths, resistances and interaction diagrams; fiber sections; composite sections; slabs and
shells (Wood-Armer, Clark-Nielsen, sandwich); the Résal effect; uniaxial material paths.

Two section models:

* ``Section``, a rectangle or a T of EN 1992-1-1 with one tension and one compression steel
  (z downward from the top fibre, M > 0 sagging);
* ``PolygonSection``, polygonal rings in (y, z) (outer counter-clockwise, voids clockwise) with
  ``Tendon`` and ``Bar`` objects, for the prestressed sections (strain e0 + ky z - kz y,
  tension positive, ``My > 0`` stretching the fibre +z).

The fiber functions take a ``keta.params.FiberSection`` (a meshed rectangle) and
``FiberTendon`` objects. Material laws are the typed laws of ``keta.params`` (``SarginLaw``,
``StrandLaw``, ...).
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable, Sequence
from typing import Any

from keta import _keta
from keta._guard import MODULUS, STRENGTH, check_units, keywords
from keta._norms import call, record, wrap
from keta.ec2 import StressLimits
from keta.params import FiberSection, Law

__all__ = [
    "Section", "StateI", "StateII", "RectCrackWidth", "Curvature", "BendingResistance",
    "Tendon", "Bar", "PolygonSection", "Fibre", "ServiceState", "SectionCrackWidth", "CrackingMoment",
    "Resistance", "Design", "StressRatios",
    "uncracked_service_state", "cracked_service_state", "nonlinear_service_state", "service_state",
    "stress_ratios", "crack_width", "cracking_moment", "resistance", "interaction_diagram", "ultimate_lever_arm",
    "design_section",
    "FiberTendon", "UltimatePoint", "fiber_m_kappa", "fiber_ultimate_point", "fiber_resultants", "fiber_state",
    "fiber_interaction",
    "CompositePart", "PointSteel", "CompositeState", "composite_resultants", "composite_state",
    "WoodArmer", "WoodArmerAssessment", "ClarkNielsen", "ShellReinforcement", "ResalShear", "wood_armer",
    "wood_armer_assess", "clark_nielsen", "shell_reinforcement", "resal_web_shear", "uniaxial_path",
]

Vec3 = tuple[float, float, float]

def _vec3(v: Sequence[float], where: str) -> Vec3:
    if len(v) != 3:
        raise TypeError(f"{where}: (N, My, Mz) or (e0, ky, kz) is three numbers, got {v!r}")
    return float(v[0]), float(v[1]), float(v[2])

def _law(law: Law | None, where: str) -> dict[str, Any] | None:
    if law is None:
        return None
    if not isinstance(law, Law):
        raise TypeError(f"{where}: a keta.params.Law is expected, got {law!r}")
    return law._raw()

@dataclasses.dataclass(frozen=True)
class StateI:
    """The uncracked (state I) service state of a ``Section``.

    Attributes
    ----------
    alpha_e : float
        Es (1 + phi) / Ecm [-].
    A, I : float
        The transformed area [m^2] and second moment of area [m^4].
    x : float
        The depth of the neutral axis from the top fibre [m].
    sigma_c_top, sigma_c_bot : float
        The concrete stresses at the top and bottom fibres, tension positive [Pa].
    sigma_s, sigma_s2 : float
        The stresses of the tension and compression steels [Pa].
    kappa : float
        The curvature [1/m].
    """

    alpha_e: float
    A: float
    x: float
    I: float  # noqa: E741
    sigma_c_top: float
    sigma_c_bot: float
    sigma_s: float
    sigma_s2: float
    kappa: float

@dataclasses.dataclass(frozen=True)
class StateII:
    """The cracked (state II) service state of a ``Section``: concrete in tension ignored.

    Attributes
    ----------
    alpha_e : float
        [-].
    x : float
        The depth of the neutral axis [m].
    I : float
        The cracked second moment of area [m^4].
    sigma_c_top : float
        The top concrete stress [Pa].
    sigma_s, sigma_s2 : float
        [Pa].
    kappa : float
        [1/m].
    lever_arm : float
        z [m].
    """

    alpha_e: float
    x: float
    I: float  # noqa: E741
    sigma_c_top: float
    sigma_s: float
    sigma_s2: float
    kappa: float
    lever_arm: float

@dataclasses.dataclass(frozen=True)
class RectCrackWidth:
    """The crack width of a ``Section`` (EN 1992-1-1 7.3.4).

    Attributes
    ----------
    x : float
        The depth of the neutral axis [m].
    sigma_s : float
        The steel stress of the cracked section [Pa].
    hc_ef, Ac_eff : float
        The depth [m] and area [m^2] of the effective tension area.
    rho_p_eff : float
        [-].
    d_eps : float
        eps_sm - eps_cm [-].
    s_r_max : float
        The maximum crack spacing [m].
    wide_spacing : bool
        Expression (7.14) applied (spacing above 5 (c + phi / 2)).
    wk : float
        The crack width [m].
    """

    x: float
    sigma_s: float
    hc_ef: float
    Ac_eff: float
    rho_p_eff: float
    d_eps: float
    s_r_max: float
    wide_spacing: bool
    wk: float

@dataclasses.dataclass(frozen=True)
class Curvature:
    """The tension-stiffening curvature of a ``Section`` (EN 1992-1-1 7.4.3).

    Attributes
    ----------
    M_cr : float
        The cracking moment [N m].
    kappa_I, kappa_II : float
        The curvatures of states I and II [1/m].
    zeta : float
        The distribution coefficient, Expression (7.19) [-].
    kappa : float
        zeta kappa_II + (1 - zeta) kappa_I [1/m].
    """

    M_cr: float
    kappa_I: float  # noqa: N815
    kappa_II: float  # noqa: N815
    zeta: float
    kappa: float

@dataclasses.dataclass(frozen=True)
class BendingResistance:
    """The ultimate sagging resistance of a ``Section`` with the rectangular block.

    Attributes
    ----------
    fcd, fyd : float
        [Pa].
    lam, eta : float
        The factors lambda and eta of the block, 3.1.7(3) [-].
    eps_cu3 : float
        [-].
    x : float
        The depth of the neutral axis [m].
    block : float
        lambda x [m].
    eps_s : float
        The strain of the tension steel [-].
    sigma_s, sigma_s2 : float
        [Pa].
    Fc : float
        The concrete force, compression negative [N].
    M_Rd : float
        [N m].
    steel_yields : bool
    """

    fcd: float
    fyd: float
    lam: float
    eta: float
    eps_cu3: float
    x: float
    block: float
    eps_s: float
    sigma_s: float
    sigma_s2: float
    Fc: float
    M_Rd: float
    steel_yields: bool

@dataclasses.dataclass(frozen=True)
class Section:
    """A rectangular or T reinforced-concrete section of EN 1992-1-1.

    z downward from the top fibre; N tension positive at the gross centroid; M > 0 sagging;
    stresses tension positive.

    Attributes
    ----------
    b, h : float
        The web width and the depth [m].
    d, As : float
        The depth [m] and area [m^2] of the tension steel.
    fck : float
        [Pa].
    bf, hf : float
        The top flange (0: a rectangle) [m].
    d2, As2 : float
        The compression steel [m, m^2].
    fctm, Ecm : float
        0: the values of Table 3.1 for fck [Pa].
    gamma_c, alpha_cc : float
        [-].
    fyk, Es : float
        [Pa].
    gamma_s : float
        [-].

    Examples
    --------
    >>> import keta
    >>> s = keta.rc.Section(b=0.3, h=0.5, d=0.45, As=1e-3, fck=30e6)
    >>> r = s.mrd()                                  # block 0.8 x at eta fcd = 20 MPa, the steel yields
    >>> fyd = 500e6 / 1.15
    >>> x = 1e-3 * fyd / (0.8 * 0.3 * 20e6)
    >>> round(r.M_Rd, 6), round(1e-3 * fyd * (0.45 - 0.4 * x), 6)
    (179899.180844, 179899.180844)
    >>> c = s.cracked(0.0, 100e3)                   # b x^2 / 2 = alpha_e As (d - x)
    >>> a = c.alpha_e * 1e-3
    >>> round(c.x, 12), round((-a + (a * a + 2 * 0.3 * a * 0.45) ** 0.5) / 0.3, 12)
    (0.116388710791, 0.116388710791)
    """

    b: float
    h: float
    d: float
    As: float
    fck: float
    bf: float = 0.0
    hf: float = 0.0
    d2: float = 0.0
    As2: float = 0.0
    fctm: float = 0.0
    Ecm: float = 0.0
    gamma_c: float = 1.5
    alpha_cc: float = 1.0
    fyk: float = 500e6
    Es: float = 200e9
    gamma_s: float = 1.15

    def __post_init__(self) -> None:
        check_units("rc.Section", {"fck": STRENGTH, "fyk": STRENGTH, "Es": MODULUS},
                    {"fck": self.fck, "fyk": self.fyk, "Es": self.Es})
        values = {f.name: float(getattr(self, f.name)) for f in dataclasses.fields(self)}
        object.__setattr__(self, "_rc", wrap(_keta.RcSection, **values))

    def uncracked(self, N: float, M: float, *, phi: float = 0.0) -> StateI:
        """The uncracked state under (N, M) (transformed section, alpha_e = Es (1 + phi) / Ecm)."""
        return record(StateI, wrap(self._rc.uncracked, N, M, phi))  # type: ignore[attr-defined]

    def cracked(self, N: float, M: float, *, phi: float = 0.0) -> StateII:
        """The cracked state under (N, M): concrete in tension ignored, linear in compression."""
        return record(StateII, wrap(self._rc.cracked, N, M, phi))  # type: ignore[attr-defined]

    def cracking_moment(self, *, N: float = 0.0, phi: float = 0.0, fct_eff: float = 0.0) -> float:
        """The sagging moment that brings the bottom fibre of the uncracked section to fct_eff
        (0: fctm) [N m]."""
        return float(wrap(self._rc.cracking_moment, N, phi, fct_eff))  # type: ignore[attr-defined]

    def crack_width(self, N: float, M: float, *, phi: float = 0.0, cover: float = 0.030, bar_dia: float = 0.016,
                    spacing: float = 0.0, k1: float = 0.8, k2: float = 0.5, k3: float = 3.4, k4: float = 0.425,
                    kt: float = 0.6, fct_eff: float = 0.0) -> RectCrackWidth:
        """The crack width wk = s_r,max (eps_sm - eps_cm), Expressions (7.8), (7.9), (7.11) and (7.14)."""
        return record(RectCrackWidth, wrap(self._rc.crack_width, N, M, phi, cover, bar_dia,  # type: ignore[attr-defined]
                                           spacing, k1, k2, k3, k4, kt, fct_eff))

    def curvature(self, N: float, M: float, *, phi: float = 0.0, beta: float = 0.5) -> Curvature:
        """The curvature with tension stiffening, Expressions (7.18) and (7.19) (beta 1 short-term,
        0.5 sustained or cyclic)."""
        return record(Curvature, wrap(self._rc.curvature, N, M, phi, beta))  # type: ignore[attr-defined]

    def deflection_ss(self, L: float, M_of_x: Callable[[float], float], *, N: float = 0.0, phi: float = 0.0,
                      beta: float = 0.5, n_per_half: int = 40, eps_cs: float = 0.0, phi_cr: float = -1.0) -> float:
        """The mid-span deflection of a simply supported beam under the moment M(x), by the unit-load
        integral of the Expression (7.18) curvature; eps_cs adds the shrinkage curvature (N = 0) [m]."""
        return float(wrap(self._rc.deflection_ss, L, M_of_x, N, phi, beta, n_per_half, eps_cs,  # type: ignore[attr-defined]
                          phi_cr))

    def shrinkage_curvature(self, eps_cs: float, *, phi: float = 0.0, cracked: bool = False) -> float:
        """The shrinkage curvature 1/r_cs = eps_cs alpha_e S / I, Expression (7.21), state I or II [1/m]."""
        return float(wrap(self._rc.shrinkage_curvature, eps_cs, phi, cracked))  # type: ignore[attr-defined]

    def mrd(self, *, N: float = 0.0) -> BendingResistance:
        """The ultimate sagging resistance with the rectangular block of 3.1.7(3) at the axial force N."""
        return record(BendingResistance, wrap(self._rc.mrd, N), rename={"lambda": "lam"})  # type: ignore[attr-defined]

    def interaction(self, *, n: int = 41) -> list[tuple[float, float]]:
        """The sagging branch of the N-M interaction curve: (N, M_Rd) at n axial forces between the
        squash and the tension capacities (points without equilibrium skipped)."""
        return [(float(a), float(b)) for a, b in wrap(self._rc.interaction, n)]  # type: ignore[attr-defined]

@dataclasses.dataclass(frozen=True)
class Tendon:
    """A tendon of a ``PolygonSection``.

    Attributes
    ----------
    y, z : float
        Its position [m].
    Ap : float
        Its area [m^2].
    eps_p0 : float
        Its initial strain (``keta.prestress.tendon_initial_strain``) [-].
    bonded : bool
        A bonded tendon follows the strain of the concrete at its level, an unbonded one keeps
        its force.
    dsigma_uls : float
        The stress increase of an unbonded tendon at the ultimate limit state, 5.10.8(2) [Pa].
    displaced_area : float
        The concrete taken away by the duct (an empty duct, or the tendon's area once grouted) [m^2].
    displaced_dy, displaced_dz : float
        The offset of that disc from the tendon [m].
    """

    y: float
    z: float
    Ap: float
    eps_p0: float
    bonded: bool = True
    dsigma_uls: float = 100e6
    displaced_area: float = 0.0
    displaced_dy: float = 0.0
    displaced_dz: float = 0.0

    def _raw(self) -> dict[str, Any]:
        return {f.name: getattr(self, f.name) for f in dataclasses.fields(self)}

@dataclasses.dataclass(frozen=True)
class Bar:
    """A passive bar of a ``PolygonSection``: its area is ``omega x weight``.

    Attributes
    ----------
    y, z : float
        [m].
    weight : float
        [-] (the area itself with ``omega = 1``).
    eps0 : float
        An initial strain [-].
    """

    y: float
    z: float
    weight: float = 1.0
    eps0: float = 0.0

    def _raw(self) -> list[float]:
        return [self.y, self.z, self.weight] + ([self.eps0] if self.eps0 != 0.0 else [])

@dataclasses.dataclass(frozen=True)
class PolygonSection:
    """A polygonal concrete section with its tendons and passive bars.

    Attributes
    ----------
    rings : sequence of rings of (y, z)
        The outline, counter-clockwise, then the voids, clockwise [m].
    tendons : sequence of Tendon
    bars : sequence of Bar
    omega : float
        The area of a bar of unit weight [m^2].
    strand : keta.params.Law or None
        The law of the tendons (None: Y1860S7, a ``StrandLaw``).
    Es : float
        The modulus of the bars [Pa].
    bars_displace_concrete : bool
        Each bar takes away its own area of concrete.

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.2, -0.4), (0.2, -0.4), (0.2, 0.4), (-0.2, 0.4)]]
    >>> P, Ap, Ep = 1e6, 1e-3, 195e9
    >>> s = keta.rc.PolygonSection(rect, tendons=[keta.rc.Tendon(0.0, 0.0, Ap, P / (Ap * Ep), bonded=False)])
    >>> st = keta.rc.uncracked_service_state(s, Ecm=35e9)          # a centred force: -P / A everywhere
    >>> round(st.fibre_min.stress, 3), round(st.fibre_max.stress, 3), round(-P / 0.32, 3)
    (-3125000.0, -3125000.0, -3125000.0)
    """

    rings: Sequence[Sequence[tuple[float, float]]]
    tendons: Sequence[Tendon] = ()
    bars: Sequence[Bar] = ()
    omega: float = 1.0
    strand: Law | None = None
    Es: float = 200e9
    bars_displace_concrete: bool = False

    def __post_init__(self) -> None:
        check_units("rc.PolygonSection", {"Es": MODULUS}, {"Es": self.Es})
        for t in self.tendons:
            if not isinstance(t, Tendon):
                raise TypeError(f"PolygonSection: tendons are keta.rc.Tendon, got {t!r}")
        for b in self.bars:
            if not isinstance(b, Bar):
                raise TypeError(f"PolygonSection: bars are keta.rc.Bar, got {b!r}")

    def _rings(self) -> list[list[tuple[float, float]]]:
        return [[(float(y), float(z)) for y, z in r] for r in self.rings]

    def _tendons(self) -> list[dict[str, Any]]:
        return [t._raw() for t in self.tendons]

    def _bars(self) -> list[list[float]]:
        return [b._raw() for b in self.bars]

    def _service(self) -> dict[str, Any]:
        """The section arguments of the service functions."""
        return {"strand": _law(self.strand, "PolygonSection strand"), "bars": self._bars(), "omega": self.omega,
                "Es": self.Es, "bars_displace_concrete": self.bars_displace_concrete}

    def _ultimate(self) -> dict[str, Any]:
        """The section arguments of the ultimate functions (the bars carry no displaced concrete there)."""
        return {"strand": _law(self.strand, "PolygonSection strand"), "bars": self._bars(), "omega": self.omega,
                "Es": self.Es}

def _section(s: PolygonSection, where: str) -> PolygonSection:
    if not isinstance(s, PolygonSection):
        raise TypeError(f"{where}: a keta.rc.PolygonSection is expected, got {s!r}")
    return s

@dataclasses.dataclass(frozen=True)
class Fibre:
    """An extreme vertex of a section and its concrete stress.

    Attributes
    ----------
    y, z : float
        [m].
    stress : float
        Tension positive [Pa].
    """

    y: float
    z: float
    stress: float

@dataclasses.dataclass(frozen=True)
class ServiceState:
    """A service state of a ``PolygonSection``, tension positive.

    Attributes
    ----------
    tendon_stress : tuple of float
        Each tendon's stress [Pa].
    concrete_stress : tuple of float
        The concrete stress at each tendon [Pa].
    point_stress : tuple of float
        The concrete stress at each point asked for [Pa].
    fibre_max, fibre_min : Fibre
        The most tensioned and the most compressed vertices of the rings.
    bar_stress : tuple of float
        Each bar's stress [Pa].
    plane : (e0, ky, kz)
        The strain plane e0 + ky z - kz y.
    decompressed : bool
        No concrete in tension.
    cracked : bool or None
        ``service_state`` only: the cracked state was selected.
    flexural_tension : float or None
        ``service_state`` only: the largest concrete stress of the uncracked section [Pa].
    """

    tendon_stress: tuple[float, ...]
    concrete_stress: tuple[float, ...]
    point_stress: tuple[float, ...]
    fibre_max: Fibre
    fibre_min: Fibre
    bar_stress: tuple[float, ...]
    plane: Vec3
    decompressed: bool
    cracked: bool | None = None
    flexural_tension: float | None = None
    _raw: dict[str, Any] = dataclasses.field(default_factory=dict, repr=False, compare=False)

def _state(d: dict[str, Any]) -> ServiceState:
    s = record(ServiceState, d, convert={"fibre_max": lambda v: Fibre(**v), "fibre_min": lambda v: Fibre(**v)})
    object.__setattr__(s, "_raw", dict(d))
    return s

def _pts(points: Sequence[tuple[float, float]]) -> list[tuple[float, float]]:
    return [(float(y), float(z)) for y, z in points]

@keywords
def uncracked_service_state(section: PolygonSection, *, Ecm: float, sustained: Sequence[float] = (0.0, 0.0, 0.0),
                            points: Sequence[tuple[float, float]] = ()) -> ServiceState:
    """The elastic service state of the uncracked section under its prestress and the sustained action.

    A bonded tendon carries Ep (eps_p0 + concrete strain), an unbonded one Ep eps_p0, a bar Es
    times the concrete strain.

    Parameters
    ----------
    section : PolygonSection
    Ecm : float
        The concrete modulus [Pa].
    sustained : (N, My, Mz)
        The action besides the prestress [N, N m].
    points : sequence of (y, z)
        Points where the concrete stress is wanted (inside the concrete) [m].

    Returns
    -------
    ServiceState

    References
    ----------
    EN 1992-1-1:2004, 5.10.2, 7.1(2); homogenised section.

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.2, -0.4), (0.2, -0.4), (0.2, 0.4), (-0.2, 0.4)]]
    >>> t = keta.rc.Tendon(0.0, -0.3, 1e-3, 1e6 / (1e-3 * 195e9), bonded=False)    # P = 1 MN at e = 0.3 m
    >>> st = keta.rc.uncracked_service_state(keta.rc.PolygonSection(rect, tendons=[t]), Ecm=35e9,
    ...                                      points=[(0.0, -0.4), (0.0, 0.4)])
    >>> A, I = 0.4 * 0.8, 0.4 * 0.8 ** 3 / 12
    >>> [round(s, 3) for s in st.point_stress], [round(-1e6 / A + 1e6 * 0.3 * z / I, 3) for z in (-0.4, 0.4)]
    ([-10156250.0, 3906250.0], [-10156250.0, 3906250.0])
    """
    s = _section(section, "rc.uncracked_service_state")
    check_units("rc.uncracked_service_state", {"Ecm": MODULUS}, {"Ecm": Ecm})
    return _state(call("prestress_service_state", s._rings(), s._tendons(), Ecm,
                       sustained=_vec3(sustained, "sustained"), points=_pts(points), **s._service()))

@keywords
def cracked_service_state(section: PolygonSection, *, Ecm: float, sustained: Sequence[float] = (0.0, 0.0, 0.0),
                          points: Sequence[tuple[float, float]] = ()) -> ServiceState:
    """The cracked service state: the concrete carries Ecm times its strain where it is compressed
    and nothing where it is stretched; tendons and bars stay elastic.

    Parameters
    ----------
    section : PolygonSection
    Ecm : float
        [Pa].
    sustained : (N, My, Mz)
        [N, N m].
    points : sequence of (y, z)
        [m].

    Returns
    -------
    ServiceState
        A section left compressed everywhere is in its uncracked state.

    References
    ----------
    EN 1992-1-1:2004, 7.2 and 7.3.4 (state II).

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
    >>> s = keta.rc.PolygonSection(rect, bars=[keta.rc.Bar(0.0, 0.2, 1e-3)])
    >>> st = keta.rc.cracked_service_state(s, Ecm=30e9, sustained=(0.0, 100e3, 0.0))
    >>> a = 200e9 / 30e9 * 1e-3                     # b x^2 / 2 = n As (d - x), d = 0.45 from the compressed face
    >>> x = (-a + (a * a + 2 * 0.3 * a * 0.45) ** 0.5) / 0.3
    >>> round(st.bar_stress[0], 0), round(100e3 / (1e-3 * (0.45 - x / 3)), 0)
    (244087872.0, 244087872.0)
    """
    s = _section(section, "rc.cracked_service_state")
    check_units("rc.cracked_service_state", {"Ecm": MODULUS}, {"Ecm": Ecm})
    return _state(call("cracked_service_state", s._rings(), s._tendons(), Ecm, sustained=_vec3(sustained, "sustained"),
                       points=_pts(points), **s._service()))

@keywords
def nonlinear_service_state(section: PolygonSection, *, concrete: Law, sustained: Sequence[float] = (0.0, 0.0, 0.0),
                            points: Sequence[tuple[float, float]] = (), fy: float = 500e6, ft: float = 525e6,
                            eps_ud: float = 0.025) -> ServiceState:
    """The nonlinear service state, each material on its own law.

    Parameters
    ----------
    section : PolygonSection
        Its ``strand`` is the tendons' law (default Y1860S7 at its characteristic strengths).
    concrete : keta.params.Law
        ``SarginLaw`` (fck, or fcm, Ecm, eps_c1, eps_cu1), ``ParabolaRectangleLaw``,
        ``TensionSofteningConcreteLaw`` or ``ElasticLaw``.
    sustained : (N, My, Mz)
    points : sequence of (y, z)
    fy, ft, eps_ud : float
        The bilinear curve of the bars, Es from the section [Pa, Pa, -].

    Returns
    -------
    ServiceState
        A strain past the bound of a law is refused.

    References
    ----------
    EN 1992-1-1:2004, 3.1.5 (Expression (3.14)), 3.2.7, 3.3.6.

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
    >>> s = keta.rc.PolygonSection(rect)
    >>> st = keta.rc.nonlinear_service_state(s, concrete=keta.params.ElasticLaw(E=30e9),
    ...                                      sustained=(-1e6, 0.0, 0.0))
    >>> round(st.fibre_min.stress, 3), round(-1e6 / 0.15, 3)        # an elastic concrete: N / A
    (-6666666.667, -6666666.667)
    """
    s = _section(section, "rc.nonlinear_service_state")
    check_units("rc.nonlinear_service_state", {"fy": STRENGTH, "ft": STRENGTH}, {"fy": fy, "ft": ft})
    return _state(call("nonlinear_service_state", s._rings(), s._tendons(), _law(concrete, "concrete"),
                       sustained=_vec3(sustained, "sustained"), points=_pts(points), fy=fy, ft=ft, eps_ud=eps_ud,
                       **s._service()))

@keywords
def service_state(section: PolygonSection, *, Ecm: float, fct_eff: float,
                  sustained: Sequence[float] = (0.0, 0.0, 0.0), points: Sequence[tuple[float, float]] = ()) -> ServiceState:
    """The service state 7.1(2) selects: uncracked while its largest concrete stress does not
    exceed fct_eff, cracked beyond (the choice is made on this action alone).

    Parameters
    ----------
    section : PolygonSection
    Ecm : float
        [Pa].
    fct_eff : float
        The tensile strength the selection compares with [Pa].
    sustained : (N, My, Mz)
    points : sequence of (y, z)

    Returns
    -------
    ServiceState
        With ``cracked`` and ``flexural_tension`` set.

    References
    ----------
    EN 1992-1-1:2004, 7.1(2).

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
    >>> s = keta.rc.PolygonSection(rect, bars=[keta.rc.Bar(0.0, 0.2, 1e-3)])
    >>> lo = keta.rc.service_state(s, Ecm=30e9, fct_eff=2.9e6, sustained=(0.0, 10e3, 0.0))
    >>> hi = keta.rc.service_state(s, Ecm=30e9, fct_eff=2.9e6, sustained=(0.0, 100e3, 0.0))
    >>> lo.cracked, hi.cracked, lo.flexural_tension < 2.9e6 < hi.flexural_tension
    (False, True, True)
    """
    s = _section(section, "rc.service_state")
    check_units("rc.service_state", {"Ecm": MODULUS}, {"Ecm": Ecm})
    return _state(call("service_state", s._rings(), s._tendons(), Ecm, fct_eff, sustained=_vec3(sustained, "sustained"),
                       points=_pts(points), **s._service()))

@dataclasses.dataclass(frozen=True)
class StressRatios:
    """The stresses of a service state that EN 1992-1-1 7.2 limits, and their ratios to the limits.

    Attributes
    ----------
    concrete_compression, bar_tension, tendon_tension : float
        The largest concrete compression (positive), bar tension and tendon tension [Pa].
    concrete_characteristic, concrete_quasi_permanent, bar, bar_imposed, tendon : float
        Each over its limit of ``keta.ec2.stress_limits`` [-]; which applies depends on the
        combination the state was computed under.
    """

    concrete_compression: float
    bar_tension: float
    tendon_tension: float
    concrete_characteristic: float
    concrete_quasi_permanent: float
    bar: float
    bar_imposed: float
    tendon: float

@keywords
def stress_ratios(state: ServiceState, limits: StressLimits) -> StressRatios:
    """The stresses of a service state over their limits.

    Parameters
    ----------
    state : ServiceState
    limits : keta.ec2.StressLimits

    Returns
    -------
    StressRatios

    References
    ----------
    EN 1992-1-1:2004, 7.2(2) to 7.2(5).

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
    >>> st = keta.rc.uncracked_service_state(keta.rc.PolygonSection(rect), Ecm=30e9, sustained=(-1.5e6, 0.0, 0.0))
    >>> r = keta.rc.stress_ratios(st, keta.ec2.stress_limits(30e6, 500e6, 1860e6))
    >>> round(r.concrete_compression, 3), round(r.concrete_characteristic, 9), round(1.5e6 / 0.15 / (0.6 * 30e6), 9)
    (10000000.0, 0.555555556, 0.555555556)
    """
    if not isinstance(state, ServiceState) or not state._raw:
        raise TypeError(f"rc.stress_ratios: a keta.rc.ServiceState is expected, got {state!r}")
    if not isinstance(limits, StressLimits):
        raise TypeError(f"rc.stress_ratios: a keta.ec2.StressLimits is expected, got {limits!r}")
    lim = {f.name: float(getattr(limits, f.name)) for f in dataclasses.fields(limits)}
    return record(StressRatios, call("stress_ratios", state._raw, lim))

@dataclasses.dataclass(frozen=True)
class SectionCrackWidth:
    """The crack width of a ``PolygonSection`` (EN 1992-1-1 7.3.4).

    Attributes
    ----------
    h, d, x : float
        The depth of the section along the strain gradient, the depth of the stretched steels and of
        the neutral axis [m].
    hc_ef, Ac_eff : float
        The effective tension area [m, m^2].
    As, Ap : float
        The bars and bonded tendons in it [m^2].
    xi1 : float
        sqrt(xi phi_s / phi_p) [-].
    rho_p_eff : float
        (As + xi1^2 Ap) / Ac_eff [-].
    sigma_s : float
        [Pa].
    d_eps : float
        eps_sm - eps_cm [-].
    s_r_max : float
        [m].
    wide_spacing : bool
    wk : float
        [m].
    """

    h: float
    d: float
    x: float
    hc_ef: float
    Ac_eff: float
    As: float
    Ap: float
    xi1: float
    rho_p_eff: float
    sigma_s: float
    d_eps: float
    s_r_max: float
    wide_spacing: bool
    wk: float

@keywords
def crack_width(section: PolygonSection, *, Ecm: float, action: Sequence[float], fct_eff: float, cover: float = 0.03,
                bar_dia: float = 0.016, spacing: float = 0.0, k1: float = 0.8, k2: float = 0.5, k3: float = 3.4,
                k4: float = 0.425, kt: float = 0.6, alpha_e: float = 0.0, xi: float = 0.0, tendon_dia: float = 0.0,
                xi1_squared: bool = False) -> SectionCrackWidth:
    """The crack width of a section under an action, from its cracked state.

    Parameters
    ----------
    section : PolygonSection
    Ecm : float
        [Pa].
    action : (N, My, Mz)
    fct_eff : float
        [Pa].
    cover, bar_dia, spacing : float
        [m] (spacing 0: Expression (7.11)).
    k1, k2, k3, k4, kt : float
        The factors of Expressions (7.9) and (7.11) [-].
    alpha_e : float
        0: Es / Ecm.
    xi : float
        The bond ratio of the tendons (Table 6.2); 0 leaves them out.
    tendon_dia : float
        Their equivalent diameter [m].
    xi1_squared : bool
        Expression (7.10) before the corrigendum AC:2010.

    Returns
    -------
    SectionCrackWidth
        A section without compressed zone is refused (``keta.ec2.crack_width`` then).

    References
    ----------
    EN 1992-1-1:2004, 7.3.2(3), 7.3.4, Expressions (7.8) to (7.14).

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
    >>> s = keta.rc.PolygonSection(rect, bars=[keta.rc.Bar(0.0, 0.2, 1e-3)])
    >>> w = keta.rc.crack_width(s, Ecm=30e9, action=(0.0, 100e3, 0.0), fct_eff=2.9e6)
    >>> hc = min(2.5 * (0.5 - 0.45), (0.5 - w.x) / 3)
    >>> round(w.hc_ef, 12), round(hc, 12), round(w.Ac_eff, 12), round(0.3 * hc, 12)
    (0.125, 0.125, 0.0375, 0.0375)
    """
    s = _section(section, "rc.crack_width")
    check_units("rc.crack_width", {"Ecm": MODULUS}, {"Ecm": Ecm})
    return record(SectionCrackWidth, call(
        "section_crack_width", s._rings(), s._tendons(), Ecm, _vec3(action, "action"), fct_eff, cover=cover,
        bar_dia=bar_dia, spacing=spacing, k1=k1, k2=k2, k3=k3, k4=k4, kt=kt, alpha_e=alpha_e, xi=xi,
        tendon_dia=tendon_dia, xi1_squared=xi1_squared, **s._service()))

@dataclasses.dataclass(frozen=True)
class CrackingMoment:
    """The cracking moment of an uncracked section.

    Attributes
    ----------
    moment : float
        M_cr, along the direction asked for [N m].
    fibre : Fibre
        The first vertex to reach fct, with its stress sigma_cp under the sustained action and the
        prestress.
    modulus : float
        The elastic modulus W of that fibre [m^3].
    """

    moment: float
    fibre: Fibre
    modulus: float

@keywords
def cracking_moment(section: PolygonSection, *, Ecm: float, fct: float, theta: float = 0.0,
                    sustained: Sequence[float] = (0.0, 0.0, 0.0), prestress: bool = True) -> CrackingMoment:
    """The moment of direction theta that, added to the sustained action, brings the first vertex
    of the uncracked section to fct: (fct - sigma_cp) W.

    Parameters
    ----------
    section : PolygonSection
    Ecm : float
        [Pa].
    fct : float
        [Pa].
    theta : float
        (My, Mz) = M_cr (cos theta, sin theta) [rad].
    sustained : (N, My, Mz)
    prestress : bool
        False slackens the tendons (eps_p0 = 0): M_rep of EN 1992-2 6.1(109) b).

    Returns
    -------
    CrackingMoment

    References
    ----------
    EN 1992-1-1:2004, 7.3.2; EN 1992-2:2005, 6.1(109).

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
    >>> m = keta.rc.cracking_moment(keta.rc.PolygonSection(rect), Ecm=30e9, fct=2.9e6)
    >>> round(m.moment, 6), round(2.9e6 * 0.3 * 0.5 ** 2 / 6, 6)       # fct b h^2 / 6
    (36250.0, 36250.0)
    """
    s = _section(section, "rc.cracking_moment")
    check_units("rc.cracking_moment", {"Ecm": MODULUS}, {"Ecm": Ecm})
    d = call("section_cracking_moment", s._rings(), s._tendons(), Ecm, fct, theta,
             sustained=_vec3(sustained, "sustained"), prestress=prestress, **s._service())
    return record(CrackingMoment, d, convert={"fibre": lambda v: Fibre(**v)})

@dataclasses.dataclass(frozen=True)
class Resistance:
    """The ultimate resistance of a ``PolygonSection``.

    Attributes
    ----------
    feasible : bool
        False: the section cannot carry N.
    M_R : float
        The resisting moment along the direction asked for [N m].
    resultants : (N, My, Mz)
    plane : (e0, ky, kz)
        The ultimate strain plane.
    tau : float
        Its pivot coordinate (A in [0, 1], then B, then C) [-].
    tendon_stress : tuple of float
        [Pa].
    """

    feasible: bool
    M_R: float
    resultants: Vec3
    plane: Vec3
    tau: float
    tendon_stress: tuple[float, ...]

def _uls(fyd: float, ftd: float, Es: float | None = None) -> None:
    check_units("rc", {"fyd": STRENGTH, "ftd": STRENGTH}, {"fyd": fyd, "ftd": ftd})

@keywords
def resistance(section: PolygonSection, *, fck: float, fcd: float, N: float = 0.0, theta: float = 0.0,
               fyd: float = 500e6 / 1.15, ftd: float = 525e6 / 1.15, eps_ud: float = 0.025,
               concrete: Law | None = None, deduct_displaced: bool = False) -> Resistance:
    """The resisting moment of a section at the axial force N, along the direction theta of (My, Mz).

    A bonded tendon follows the plane from its initial strain (Figure 6.1), an unbonded one keeps
    its stress plus ``dsigma_uls``; the bars follow the inclined branch fyd to ftd at eps_ud.

    Parameters
    ----------
    section : PolygonSection
    fck, fcd : float
        [Pa].
    N : float
        Tension positive [N].
    theta : float
        [rad].
    fyd, ftd, eps_ud : float
        The bars [Pa, Pa, -].
    concrete : keta.params.Law or None
        None: the parabola-rectangle of fck at fcd; ``ParabolaRectangleLaw`` (n = 1: the bilinear
        relation, ``keta.ec2.bilinear_concrete``) or ``SarginLaw``.
    deduct_displaced : bool
        The concrete displaced by the tendons and the bars is deducted.

    Returns
    -------
    Resistance

    References
    ----------
    EN 1992-1-1:2004, 6.1, Figure 6.1; 3.1.7.

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
    >>> fyd = 500e6 / 1.15
    >>> s = keta.rc.PolygonSection(rect, bars=[keta.rc.Bar(0.0, 0.2, 1e-3)])
    >>> r = keta.rc.resistance(s, fck=30e6, fcd=20e6, ftd=fyd)     # pivot B, the bar on its plateau
    >>> k = 2.0 / 3.5                                               # eps_c2 / eps_cu2
    >>> alpha, beta = 1 - k / 3, 1 - (0.5 - k * k / 12) / (1 - k / 3)
    >>> x = 1e-3 * fyd / (alpha * 0.3 * 20e6)
    >>> round(r.M_R, 6), round(1e-3 * fyd * (0.45 - beta * x), 6)
    (179463.111832, 179463.111832)
    """
    s = _section(section, "rc.resistance")
    check_units("rc.resistance", {"fck": STRENGTH, "fcd": STRENGTH}, {"fck": fck, "fcd": fcd})
    _uls(fyd, ftd)
    return record(Resistance, call("prestressed_section_resistance", s._rings(), fck, fcd, s._tendons(), N=N,
                                   theta=theta, fyd=fyd, ftd=ftd, eps_ud=eps_ud,
                                   concrete=_law(concrete, "concrete"), deduct_displaced=deduct_displaced,
                                   **s._ultimate()))

@keywords
def interaction_diagram(section: PolygonSection, *, fck: float, fcd: float, alpha: float, n_points: int = 61,
                        fyd: float = 500e6 / 1.15, ftd: float = 525e6 / 1.15, eps_ud: float = 0.025,
                        concrete: Law | None = None, deduct_displaced: bool = False) -> list[Vec3]:
    """The N-M interaction diagram, compression on the side of (cos alpha, sin alpha).

    Parameters
    ----------
    section : PolygonSection
    fck, fcd : float
        [Pa].
    alpha : float
        [rad].
    n_points : int
    fyd, ftd, eps_ud : float
    concrete : keta.params.Law or None
    deduct_displaced : bool

    Returns
    -------
    list of (N, My, Mz)
        The ultimate planes from pivot A to the squash, N decreasing [N, N m].

    References
    ----------
    EN 1992-1-1:2004, 6.1, Figure 6.1.

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
    >>> s = keta.rc.PolygonSection(rect)
    >>> d = keta.rc.interaction_diagram(s, fck=30e6, fcd=20e6, alpha=0.0, n_points=5)
    >>> round(d[-1][0], 3), -20e6 * 0.15                            # the squash of plain concrete
    (-3000000.0, -3000000.0)
    """
    s = _section(section, "rc.interaction_diagram")
    _uls(fyd, ftd)
    rows = call("prestressed_section_diagram", s._rings(), fck, fcd, s._tendons(), alpha, n_points=n_points, fyd=fyd,
                ftd=ftd, eps_ud=eps_ud, concrete=_law(concrete, "concrete"), deduct_displaced=deduct_displaced,
                **s._ultimate())
    return [(float(a), float(b), float(c)) for a, b, c in rows]

@keywords
def ultimate_lever_arm(section: PolygonSection, *, fck: float, fcd: float, N: float = 0.0, theta: float = 0.0,
                       fyd: float = 500e6 / 1.15, ftd: float = 525e6 / 1.15, eps_ud: float = 0.025) -> float:
    """The lever arm of the reinforcing steel at the ultimate limit state: on the ultimate plane,
    the distance between the resultants of the concrete compression and of the stretched bars.

    Parameters
    ----------
    section : PolygonSection
    fck, fcd, N, theta, fyd, ftd, eps_ud
        As ``resistance``.

    Returns
    -------
    float
        z [m].

    References
    ----------
    EN 1992-1-1:2004, 6.2.3(1) (inner lever arm z); EN 1992-2:2005, 6.1(109).

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
    >>> fyd = 500e6 / 1.15
    >>> s = keta.rc.PolygonSection(rect, bars=[keta.rc.Bar(0.0, 0.2, 1e-3)])
    >>> k = 2.0 / 3.5
    >>> beta = 1 - (0.5 - k * k / 12) / (1 - k / 3)
    >>> x = 1e-3 * fyd / ((1 - k / 3) * 0.3 * 20e6)
    >>> round(keta.rc.ultimate_lever_arm(s, fck=30e6, fcd=20e6, ftd=fyd), 12), round(0.45 - beta * x, 12)
    (0.412765157214, 0.412765157214)
    """
    s = _section(section, "rc.ultimate_lever_arm")
    _uls(fyd, ftd)
    return float(call("ultimate_lever_arm", s._rings(), fck, fcd, s._tendons(), N=N, theta=theta, fyd=fyd, ftd=ftd,
                      eps_ud=eps_ud, **s._ultimate()))

@dataclasses.dataclass(frozen=True)
class Design:
    """The required reinforcement of a section.

    Attributes
    ----------
    feasible : bool
    As : float
        The total area omega x sum of the weights [m^2].
    omega : float
        The smallest area per unit weight [m^2].
    plane : (e0, ky, kz)
    resultants : (N, My, Mz)
    """

    feasible: bool
    As: float
    omega: float
    plane: Vec3
    resultants: Vec3

@keywords
def design_section(rings: Sequence[Sequence[tuple[float, float]]], bars: Sequence[Bar], *, fck: float, fcd: float,
                   N: float = 0.0, My: float = 0.0, Mz: float = 0.0, fyd: float = 500e6 / 1.15,
                   ftd: float = 525e6 / 1.15, eps_ud: float = 0.025, Es: float = 200e9,
                   omega_max: float = 1.0) -> Design:
    """The required reinforcement of a polygonal section under N + My + Mz: the smallest omega such
    that the bars of area omega x weight carry the action.

    Parameters
    ----------
    rings : sequence of rings of (y, z)
        [m].
    bars : sequence of Bar
        The layout; the weights share the steel.
    fck, fcd : float
        [Pa].
    N, My, Mz : float
        [N, N m].
    fyd, ftd, eps_ud, Es
        The bars.
    omega_max : float
        The upper bound of the search [m^2].

    Returns
    -------
    Design

    References
    ----------
    EN 1992-1-1:2004, 6.1.

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
    >>> fyd = 500e6 / 1.15
    >>> s = keta.rc.PolygonSection(rect, bars=[keta.rc.Bar(0.0, 0.2, 1e-3)])
    >>> M = keta.rc.resistance(s, fck=30e6, fcd=20e6, ftd=fyd).M_R
    >>> d = keta.rc.design_section(rect, [keta.rc.Bar(0.0, 0.2)], fck=30e6, fcd=20e6, My=M, ftd=fyd)
    >>> round(d.As * 1e4, 9)                       # the bar of the resistance back: 10 cm^2
    10.0
    """
    for b in bars:
        if not isinstance(b, Bar):
            raise TypeError(f"rc.design_section: bars are keta.rc.Bar, got {b!r}")
    _uls(fyd, ftd)
    raw_bars = [(float(b.y), float(b.z), float(b.weight)) for b in bars]
    return record(Design, call("rc_design_section", [[(float(y), float(z)) for y, z in r] for r in rings], raw_bars,
                               fck, fcd, N=N, My=My, Mz=Mz, fyd=fyd, ftd=ftd, eps_ud=eps_ud, Es=Es,
                               omega_max=omega_max))

@dataclasses.dataclass(frozen=True)
class FiberTendon:
    """A tendon of a fiber section.

    Attributes
    ----------
    y, z : float
        [m].
    A : float
        [m^2].
    eps_p0 : float
        The initial strain [-].
    law : keta.params.Law or None
        None: Y1860S7.
    bonded : bool
        An unbonded tendon keeps its initial force.
    """

    y: float
    z: float
    A: float
    eps_p0: float
    law: Law | None = None
    bonded: bool = True

    def _raw(self) -> dict[str, Any]:
        d: dict[str, Any] = {"y": self.y, "z": self.z, "A": self.A, "eps_p0": self.eps_p0, "bonded": self.bonded}
        if self.law is not None:
            d["law"] = _law(self.law, "FiberTendon law")
        return d

def _fiber(section: FiberSection, tendons: Sequence[FiberTendon], where: str) -> dict[str, Any]:
    if not isinstance(section, FiberSection):
        raise TypeError(f"{where}: a keta.params.FiberSection is expected, got {section!r}")
    for t in tendons:
        if not isinstance(t, FiberTendon):
            raise TypeError(f"{where}: tendons are keta.rc.FiberTendon, got {t!r}")
    rebars = []
    for r in section.rebars:
        d: dict[str, Any] = {"y": r.y, "z": r.z, "A": r.A, "law": _law(r.law, "FiberRebar law")}
        if r.eps0 != 0.0:
            d["eps0"] = r.eps0
        rebars.append(d)
    return {"rect": (section.b, section.h, section.ny, section.nz), "concrete": _law(section.law, "FiberSection law"),
            "tendons": [t._raw() for t in tendons], "rebars": rebars}

@keywords
def fiber_m_kappa(section: FiberSection, kappas: Sequence[float], *, N: float = 0.0,
                  tendons: Sequence[FiberTendon] = ()) -> list[Vec3]:
    """The moment-curvature of a fiber section at constant N.

    Parameters
    ----------
    section : keta.params.FiberSection
    kappas : sequence of float
        The curvatures kappa_y [1/m].
    N : float
        [N].
    tendons : sequence of FiberTendon

    Returns
    -------
    list of (kappa_y, My, eps0)
        [1/m, N m, -].

    References
    ----------
    Fiber section integration (Spacone, Filippou and Taucer 1996); EN 1992-1-1:2004, 3.1.5, 3.2.7.

    Examples
    --------
    >>> import keta
    >>> sec = keta.params.FiberSection(0.3, 0.6, 4, 60, keta.params.ElasticLaw(E=30e9))
    >>> (k, M, e0), = keta.rc.fiber_m_kappa(sec, [1e-4])
    >>> round(M, 3), round(30e9 * 0.3 * 0.6 ** 3 / 12 * 1e-4, 3)    # E I kappa, to the midpoint rule
    (16195.5, 16200.0)
    """
    f = _fiber(section, tendons, "rc.fiber_m_kappa")
    rows = call("prestressed_m_kappa", f["rect"], f["concrete"], f["tendons"], [float(k) for k in kappas], N=N,
                rebars=f["rebars"])
    return [(float(a), float(b), float(c)) for a, b, c in rows]

@dataclasses.dataclass(frozen=True)
class UltimatePoint:
    """The ultimate point of a moment-curvature.

    Attributes
    ----------
    kappa_y, kappa_z : float
        [1/m].
    My, Mz : float
        [N m].
    eps0 : float
        [-].
    """

    kappa_y: float
    kappa_z: float
    My: float
    Mz: float
    eps0: float

@keywords
def fiber_ultimate_point(section: FiberSection, *, N: float = 0.0, tendons: Sequence[FiberTendon] = (),
                         alpha: float = 0.0, eps_steel_max: float | None = None) -> UltimatePoint:
    """The ultimate point of the moment-curvature of a fiber section at constant N: the largest
    curvature of direction alpha (kappa_y = k cos alpha, kappa_z = k sin alpha) that keeps every
    fibre, bar and bonded tendon within the strain bounds of its law.

    Parameters
    ----------
    section : keta.params.FiberSection
    N : float
    tendons : sequence of FiberTendon
    alpha : float
        [rad].
    eps_steel_max : float or None
        Also bounds the bilinear steels (None: their own bound).

    Returns
    -------
    UltimatePoint

    References
    ----------
    EN 1992-1-1:2004, 6.1(3) to 6.1(6).

    Examples
    --------
    >>> import keta
    >>> conc = keta.params.ParabolaRectangleLaw(fcd=20e6, eps_c2=2e-3, eps_cu2=3.5e-3, n=2.0)
    >>> steel = keta.params.SteelLaw(E=200e9, fy=435e6)
    >>> sec = keta.params.FiberSection(0.3, 0.5, 1, 400, conc, rebars=(keta.params.FiberRebar(0.0, 0.2, 1e-3, steel),))
    >>> u = keta.rc.fiber_ultimate_point(sec)
    >>> k = 2.0 / 3.5
    >>> x = 1e-3 * 435e6 / ((1 - k / 3) * 0.3 * 20e6)
    >>> exact = 1e-3 * 435e6 * (0.45 - (1 - (0.5 - k * k / 12) / (1 - k / 3)) * x)   # pivot B, the bar yielded
    >>> abs(u.My / exact - 1) < 1e-3                    # 400 fibre layers
    True
    """
    f = _fiber(section, tendons, "rc.fiber_ultimate_point")
    return record(UltimatePoint, call("prestressed_ultimate_point", f["rect"], f["concrete"], f["tendons"], N=N,
                                      rebars=f["rebars"], alpha=alpha, eps_steel_max=eps_steel_max))

@keywords
def fiber_resultants(section: FiberSection, plane: Sequence[float], *, tendons: Sequence[FiberTendon] = ()) -> Vec3:
    """The resultants of a fiber section under a strain plane eps = eps0 + kappa_y z - kappa_z y.

    Parameters
    ----------
    section : keta.params.FiberSection
    plane : (eps0, kappa_y, kappa_z)
    tendons : sequence of FiberTendon

    Returns
    -------
    (N, My, Mz)

    References
    ----------
    Fiber section integration.

    Examples
    --------
    >>> import keta
    >>> sec = keta.params.FiberSection(0.3, 0.6, 4, 24, keta.params.ElasticLaw(E=30e9))
    >>> N, My, Mz = keta.rc.fiber_resultants(sec, (1e-4, 0.0, 0.0))
    >>> round(N, 3), round(30e9 * 0.18 * 1e-4, 3)                    # E A eps0
    (540000.0, 540000.0)
    """
    f = _fiber(section, tendons, "rc.fiber_resultants")
    n, my, mz = call("fiber_resultants", f["rect"], f["concrete"], _vec3(plane, "plane"), tendons=f["tendons"],
                     rebars=f["rebars"])
    return float(n), float(my), float(mz)

@keywords
def fiber_state(section: FiberSection, action: Sequence[float], *, tendons: Sequence[FiberTendon] = ()) -> Vec3:
    """The strain plane of a fiber section in equilibrium with an action, every fibre within the
    strain bounds of its law (an action out of the capacity is refused).

    Parameters
    ----------
    section : keta.params.FiberSection
    action : (N, My, Mz)
    tendons : sequence of FiberTendon

    Returns
    -------
    (eps0, kappa_y, kappa_z)

    References
    ----------
    Fiber section integration (Newton on the plane).

    Examples
    --------
    >>> import keta
    >>> sec = keta.params.FiberSection(0.3, 0.6, 4, 24, keta.params.ElasticLaw(E=30e9))
    >>> e0, ky, kz = keta.rc.fiber_state(sec, (540e3, 0.0, 0.0))
    >>> round(e0, 12), abs(ky) < 1e-15
    (0.0001, True)
    """
    f = _fiber(section, tendons, "rc.fiber_state")
    a, b, c = call("fiber_state", f["rect"], f["concrete"], _vec3(action, "action"), tendons=f["tendons"],
                   rebars=f["rebars"])
    return float(a), float(b), float(c)

@keywords
def fiber_interaction(section: FiberSection, *, N: float = 0.0, n_alpha: int = 16, eps_steel_max: float = 0.01,
                      tendons: Sequence[FiberTendon] = ()) -> list[Vec3]:
    """The My-Mz interaction curve of a fiber section at constant N: the ultimate point of n_alpha
    bending directions alpha = 2 pi i / n_alpha.

    Parameters
    ----------
    section : keta.params.FiberSection
    N : float
    n_alpha : int
    eps_steel_max : float
        Bounds the strain of the plateau steels [-].
    tendons : sequence of FiberTendon

    Returns
    -------
    list of (alpha, My, Mz)

    References
    ----------
    EN 1992-1-1:2004, 6.1; 5.8.9 (biaxial bending).

    Examples
    --------
    >>> import keta, math
    >>> conc = keta.params.ParabolaRectangleLaw(fcd=20e6, eps_c2=2e-3, eps_cu2=3.5e-3, n=2.0)
    >>> steel = keta.params.SteelLaw(E=200e9, fy=435e6)
    >>> bars = tuple(keta.params.FiberRebar(y, z, 5e-4, steel) for y in (-0.1, 0.1) for z in (-0.1, 0.1))
    >>> sec = keta.params.FiberSection(0.3, 0.3, 30, 30, conc, rebars=bars)
    >>> c = keta.rc.fiber_interaction(sec, n_alpha=4)
    >>> round(abs(c[0][1]) / 1e3, 3) == round(abs(c[1][2]) / 1e3, 3)    # a square: the same in y and z
    True
    """
    f = _fiber(section, tendons, "rc.fiber_interaction")
    rows = call("fiber_interaction", f["rect"], f["concrete"], N=N, n_alpha=n_alpha, eps_steel_max=eps_steel_max,
                tendons=f["tendons"], rebars=f["rebars"])
    return [(float(a), float(b), float(c)) for a, b, c in rows]

@dataclasses.dataclass(frozen=True)
class CompositePart:
    """A material of a composite section on its rings (outer counter-clockwise, voids clockwise; a
    part inside another is a void of the outer one).

    Attributes
    ----------
    rings : sequence of rings of (y, z)
    law : keta.params.Law
        ``ParabolaRectangleLaw``, ``SarginLaw``, ``TensionSofteningConcreteLaw``, ``ElasticLaw``,
        ``SteelLaw``, ``HardeningSteelLaw``.
    """

    rings: Sequence[Sequence[tuple[float, float]]]
    law: Law

    def _raw(self) -> dict[str, Any]:
        return {"rings": [[(float(y), float(z)) for y, z in r] for r in self.rings], "law": _law(self.law, "law")}

@dataclasses.dataclass(frozen=True)
class PointSteel:
    """A point steel of a composite section.

    Attributes
    ----------
    y, z : float
        [m].
    A : float
        [m^2].
    law : keta.params.Law
        ``ElasticLaw``, ``SteelLaw``, ``HardeningSteelLaw``, ``StrandLaw``.
    eps0 : float
        An initial strain [-].
    """

    y: float
    z: float
    A: float
    law: Law
    eps0: float = 0.0

    def _raw(self) -> dict[str, Any]:
        return {"y": self.y, "z": self.z, "A": self.A, "law": _law(self.law, "law"), "eps0": self.eps0}

def _composite(parts: Sequence[CompositePart], steels: Sequence[PointSteel], where: str) -> tuple[list[Any], list[Any]]:
    for p in parts:
        if not isinstance(p, CompositePart):
            raise TypeError(f"{where}: parts are keta.rc.CompositePart, got {p!r}")
    for s in steels:
        if not isinstance(s, PointSteel):
            raise TypeError(f"{where}: steels are keta.rc.PointSteel, got {s!r}")
    return [p._raw() for p in parts], [s._raw() for s in steels]

@keywords
def composite_resultants(parts: Sequence[CompositePart], plane: Sequence[float], *,
                         steels: Sequence[PointSteel] = ()) -> Vec3:
    """The resultants of a composite section under the plane e0 + ky z - kz y (contour integrals of
    each law, no mesh).

    Parameters
    ----------
    parts : sequence of CompositePart
    plane : (e0, ky, kz)
    steels : sequence of PointSteel

    Returns
    -------
    (N, My, Mz)

    References
    ----------
    Exact integration of polynomial laws over polygons (Green's theorem).

    Examples
    --------
    >>> import keta
    >>> conc = keta.rc.CompositePart([[(-0.15, -0.3), (0.15, -0.3), (0.15, 0.3), (-0.15, 0.3)]],
    ...                              keta.params.ElasticLaw(E=30e9))
    >>> N, My, Mz = keta.rc.composite_resultants([conc], (0.0, 1e-4, 0.0))
    >>> round(My, 6), round(30e9 * 0.3 * 0.6 ** 3 / 12 * 1e-4, 6)    # E I ky
    (16200.0, 16200.0)
    """
    p, s = _composite(parts, steels, "rc.composite_resultants")
    n, my, mz = call("composite_section_resultants", p, _vec3(plane, "plane"), steels=s)
    return float(n), float(my), float(mz)

@dataclasses.dataclass(frozen=True)
class CompositeState:
    """The state of a composite section under an action.

    Attributes
    ----------
    plane : (e0, ky, kz)
    part_resultants : tuple of (N, My, Mz)
        The share of each part.
    steel_stress : tuple of float
        [Pa].
    """

    plane: Vec3
    part_resultants: tuple[Vec3, ...]
    steel_stress: tuple[float, ...]

@keywords
def composite_state(parts: Sequence[CompositePart], action: Sequence[float], *,
                    steels: Sequence[PointSteel] = ()) -> CompositeState:
    """The plane of a composite section whose resultants are the action (a state straining a part
    or a steel past the bound of its law is refused).

    Parameters
    ----------
    parts : sequence of CompositePart
    action : (N, My, Mz)
    steels : sequence of PointSteel

    Returns
    -------
    CompositeState

    References
    ----------
    Transformed section (elastic laws); EN 1994-1-1:2004, 6.2.1.4 (nonlinear resistance).

    Examples
    --------
    >>> import keta
    >>> conc = keta.rc.CompositePart([[(-0.15, -0.3), (0.15, -0.3), (0.15, 0.3), (-0.15, 0.3)]],
    ...                              keta.params.ElasticLaw(E=30e9))
    >>> bar = keta.rc.PointSteel(0.0, 0.0, 1e-3, keta.params.ElasticLaw(E=200e9))
    >>> st = keta.rc.composite_state([conc], (100e3, 0.0, 0.0), steels=[bar])
    >>> round(st.plane[0], 15), round(100e3 / (30e9 * 0.18 + 200e9 * 1e-3), 15)   # N / sum(E A)
    (1.7857142857e-05, 1.7857142857e-05)
    """
    p, s = _composite(parts, steels, "rc.composite_state")
    return record(CompositeState, call("composite_section_state", p, _vec3(action, "action"), steels=s))

@dataclasses.dataclass(frozen=True)
class WoodArmer:
    """The Wood-Armer design moments of a slab point (top >= 0, bottom <= 0) [N m/m].

    Attributes
    ----------
    mx_top, my_top, mx_bot, my_bot : float
    """

    mx_top: float
    my_top: float
    mx_bot: float
    my_bot: float

@keywords
def wood_armer(mx: float, my: float, mxy: float, *, alpha: float = 1.5707963267948966) -> WoodArmer:
    """The Wood-Armer design moments of the x bars and of the y' bars at alpha from x.

    Parameters
    ----------
    mx, my, mxy : float
        The moments per unit width, m > 0 stretching the face +z [N m/m].
    alpha : float
        The angle of the second layer [rad].

    Returns
    -------
    WoodArmer

    References
    ----------
    Wood, The reinforcement of slabs in accordance with a pre-determined field of moments, Concrete
    2 (1968); Armer, Concrete 2 (1968).

    Examples
    --------
    >>> import keta
    >>> w = keta.rc.wood_armer(50e3, 20e3, 10e3)       # orthogonal bars: m + |mxy| on both layers
    >>> w.mx_top, w.my_top, 50e3 + 10e3, 20e3 + 10e3
    (60000.0, 30000.0, 60000.0, 30000.0)
    """
    return record(WoodArmer, call("wood_armer", mx, my, mxy, alpha))

@dataclasses.dataclass(frozen=True)
class WoodArmerAssessment:
    """The utilisation of a slab point against its layer capacities.

    Attributes
    ----------
    u : float
        The worst demand over capacity over every yield line [-].
    u_top, u_bot : float
        The same per face [-].
    theta_top, theta_bot : float
        The critical yield-line normals [rad].
    """

    u: float
    u_top: float
    u_bot: float
    theta_top: float
    theta_bot: float

@keywords
def wood_armer_assess(mx: float, my: float, mxy: float, *, mx_top: float, my_top: float, mx_bot: float,
                      my_bot: float, alpha: float = 1.5707963267948966) -> WoodArmerAssessment:
    """The utilisation of a slab point against its four layer capacities (all >= 0), exact over every
    yield line.

    Parameters
    ----------
    mx, my, mxy : float
        [N m/m].
    mx_top, my_top, mx_bot, my_bot : float
        The capacities of the layers [N m/m].
    alpha : float
        [rad].

    Returns
    -------
    WoodArmerAssessment

    References
    ----------
    Johansen's yield criterion; Wood (1968).

    Examples
    --------
    >>> import keta
    >>> a = keta.rc.wood_armer_assess(30e3, 0.0, 0.0, mx_top=60e3, my_top=60e3, mx_bot=60e3, my_bot=60e3)
    >>> round(a.u, 12)                                  # pure mx: 30 / 60
    0.5
    """
    return record(WoodArmerAssessment, call("wood_armer_assess", mx, my, mxy, mx_top, my_top, mx_bot, my_bot, alpha))

@dataclasses.dataclass(frozen=True)
class ClarkNielsen:
    """The sandwich forces of a shell point (Clark-Nielsen).

    Attributes
    ----------
    nx_top, ny_top, nx_bot, ny_bot : float
        The steel forces of the layers, >= 0 [N/m].
    fc_top, fc_bot : float
        The concrete principal forces, <= 0 [N/m].
    """

    nx_top: float
    ny_top: float
    nx_bot: float
    ny_bot: float
    fc_top: float
    fc_bot: float

@keywords
def clark_nielsen(*, nx: float = 0.0, ny: float = 0.0, nxy: float = 0.0, mx: float = 0.0, my: float = 0.0,
                  mxy: float = 0.0, z_top: float = 0.0, z_bot: float = 0.0,
                  alpha: float = 1.5707963267948966) -> ClarkNielsen:
    """The Clark-Nielsen steel and concrete forces of the two sandwich layers.

    Parameters
    ----------
    nx, ny, nxy : float
        [N/m].
    mx, my, mxy : float
        [N m/m].
    z_top, z_bot : float
        The layers from the mid-surface, z_top > z_bot [m].
    alpha : float
        The angle of the second steel layer [rad].

    Returns
    -------
    ClarkNielsen

    References
    ----------
    Clark, Reinforcement for in-plane forces, Magazine of Concrete Research 28 (1976); Nielsen,
    Limit analysis and concrete plasticity (1984); EN 1992-2:2005, Annex F.

    Examples
    --------
    >>> import keta
    >>> c = keta.rc.clark_nielsen(nx=100e3, z_top=0.1, z_bot=-0.1)      # pure tension, half per layer
    >>> c.nx_top, c.nx_bot
    (50000.0, 50000.0)
    """
    return record(ClarkNielsen, call("clark_nielsen", nx=nx, ny=ny, nxy=nxy, mx=mx, my=my, mxy=mxy, z_top=z_top,
                                     z_bot=z_bot, alpha=alpha))

@dataclasses.dataclass(frozen=True)
class ShellReinforcement:
    """The reinforcement of a shell point.

    Attributes
    ----------
    asx_top, asy_top, asx_bot, asy_bot : float
        The layers [m^2/m].
    asw : float
        The shear reinforcement [m^2/m^2].
    v0 : float
        The principal transverse shear [N/m].
    vrdc : float
        The resistance without shear reinforcement [N/m].
    """

    asx_top: float
    asy_top: float
    asx_bot: float
    asy_bot: float
    asw: float
    v0: float
    vrdc: float

@keywords
def shell_reinforcement(*, nx: float = 0.0, ny: float = 0.0, nxy: float = 0.0, mx: float = 0.0, my: float = 0.0,
                        mxy: float = 0.0, qx: float = 0.0, qy: float = 0.0, d: float = 0.0, z: float = 0.0,
                        fck: float = 30e6, fcd: float = 0.85 * 30e6 / 1.5, fyd: float = 500e6 / 1.15,
                        fywd: float = 500e6 / 1.15, cot_theta: float = 1.0, rho_l: float = 0.0) -> ShellReinforcement:
    """The layer reinforcement of a shell point: sandwich model (Baumann, EN 1992-2 Annex F) for the
    membrane forces and moments, 6.2a / 6.8 for the transverse shear (m > 0 stretches the face +z).

    Parameters
    ----------
    nx, ny, nxy, mx, my, mxy, qx, qy : float
        [N/m, N m/m].
    d : float
        The effective depth [m].
    z : float
        The lever arm of the layers [m].
    fck, fcd, fyd, fywd : float
        [Pa].
    cot_theta : float
    rho_l : float
        The longitudinal ratio of 6.2a [-].

    Returns
    -------
    ShellReinforcement

    References
    ----------
    EN 1992-2:2005, Annex F and Annex LL; EN 1992-1-1:2004, 6.2.

    Examples
    --------
    >>> import keta
    >>> s = keta.rc.shell_reinforcement(nx=100e3, d=0.25, z=0.2)          # pure tension, nx / fyd shared
    >>> round((s.asx_top + s.asx_bot) * 1e6, 6), round(100e3 / (500e6 / 1.15) * 1e6, 6)
    (230.0, 230.0)
    """
    check_units("rc.shell_reinforcement", {"fck": STRENGTH, "fcd": STRENGTH, "fyd": STRENGTH, "fywd": STRENGTH},
                {"fck": fck, "fcd": fcd, "fyd": fyd, "fywd": fywd})
    return record(ShellReinforcement, call("rc_shell_reinforcement", nx=nx, ny=ny, nxy=nxy, mx=mx, my=my, mxy=mxy,
                                           qx=qx, qy=qy, d=d, z=z, fck=fck, fcd=fcd, fyd=fyd, fywd=fywd,
                                           cot_theta=cot_theta, rho_l=rho_l))

@dataclasses.dataclass(frozen=True)
class ResalShear:
    """The Résal effect of a variable-depth section.

    Attributes
    ----------
    Vy, Vz : float
        The shear left to the web [N].
    relief_y, relief_z : float
        The shear carried by the inclined chords [N].
    factors_y, factors_z : (per N, per My, per Mz)
        The relief per unit of each action.
    """

    Vy: float
    Vz: float
    relief_y: float
    relief_z: float
    factors_y: Vec3
    factors_z: Vec3

@keywords
def resal_web_shear(A: float, Iy: float, Iz: float, *, chords: Sequence[tuple[float, float, float, float, float]],
                    N: float = 0.0, Vy: float = 0.0, Vz: float = 0.0, My: float = 0.0, Mz: float = 0.0) -> ResalShear:
    """The Résal effect: the chords of a variable-depth section carry sigma_f x area along their
    inclined lines, relieving the web.

    Parameters
    ----------
    A, Iy, Iz : float
        The section about its principal centroidal axes [m^2, m^4].
    chords : sequence of (area, y, z, dy_dx, dz_dx)
        Each chord's area [m^2], centroid [m] and slopes along the bar [-].
    N, Vy, Vz, My, Mz : float
        [N, N m].

    Returns
    -------
    ResalShear

    References
    ----------
    Résal (1862); EN 1992-1-1:2004, 6.2.1(1), Expression (6.1) (V_ccd, V_td).

    Examples
    --------
    >>> import keta
    >>> chords = [(0.1, 0.0, 0.5, 0.0, -0.05), (0.1, 0.0, -0.5, 0.0, 0.05)]  # chords converging at 5 %
    >>> I = 2 * 0.1 * 0.5 ** 2
    >>> r = keta.rc.resal_web_shear(0.2, I, 1.0, chords=chords, My=1e6, Vz=1e5)
    >>> s = 1e6 * 0.5 / I * 0.1                                          # the chord force M z / I x area
    >>> round(r.relief_z, 6), round(-2 * s * 0.05, 6), round(r.Vz, 6), round(1e5 + 2 * s * 0.05, 6)
    (-100000.0, -100000.0, 200000.0, 200000.0)
    """
    rows = [tuple(float(v) for v in c) for c in chords]
    return record(ResalShear, call("resal_web_shear", A, Iy, Iz, rows, N=N, Vy=Vy, Vz=Vz, My=My, Mz=Mz))

@keywords
def uniaxial_path(law: Law, path: Sequence[float], *, stress_driven: bool = False) -> list[tuple[float, float]]:
    """A uniaxial law driven along a strain (or stress) path, one committed step each.

    Parameters
    ----------
    law : keta.params.Law
        With history: ``MixedSteelLaw``, ``AsymmetricVonMisesLaw``, ``SimoJuDamageLaw``,
        ``OliverPlasticDamageLaw``; memoryless design laws: ``SarginLaw``, ``HardeningSteelLaw``,
        ``StrandLaw``, ``TensionSofteningConcreteLaw``, ``UhpfrcLaw``.
    path : sequence of float
        The strains (or the stresses with ``stress_driven``).
    stress_driven : bool

    Returns
    -------
    list of (strain, stress)

    References
    ----------
    Simo and Hughes, Computational inelasticity (1998), 2.3 (mixed hardening); EN 1992-1-1:2004,
    3.1.5, 3.2.7, 3.3.6; NF P18-710 (2016).

    Examples
    --------
    >>> import keta
    >>> law = keta.params.MixedSteelLaw(E=200e9, fy=400e6, H=1e9, iso=0.5)
    >>> (e1, s1), (e2, s2) = keta.rc.uniaxial_path(law, [0.001, 0.003])
    >>> s1, round(s2, 3), round(400e6 + 200e9 * 1e9 / (200e9 + 1e9) * (0.003 - 0.002), 3)   # E, then E H / (E + H)
    (200000000.0, 400995024.876, 400995024.876)
    """
    if not isinstance(law, Law):
        raise TypeError(f"rc.uniaxial_path: a keta.params.Law is expected, got {law!r}")
    rows = call("uniaxial_path", law.kind, dict(law.parameters), [float(v) for v in path], stress_driven)
    return [(float(a), float(b)) for a, b in rows]
