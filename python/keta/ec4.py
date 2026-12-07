"""EN 1994-1-1 (steel-concrete composite beams): plastic moments, shear connection, deflection."""

from __future__ import annotations

import dataclasses
from typing import Any

from keta._guard import MODULUS, STRENGTH, check_units, keywords
from keta._norms import call

__all__ = ["SteelProfile", "Slab", "Sagging", "Hogging", "Deflection", "sagging", "hogging", "deflection", "eta_min"]

@dataclasses.dataclass(frozen=True)
class SteelProfile:
    """The steel I profile of a composite beam.

    Attributes
    ----------
    h, b, tw, tf, r : float
        Depth, flange width, web and flange thicknesses, root radius [m].
    A : float
        Area [m^2].
    Wpl : float
        Plastic modulus [m^3].
    I : float
        Second moment [m^4].
    fy : float
        Yield strength [Pa].
    gM0 : float
        Partial factor.
    E : float
        Modulus [Pa].
    """

    h: float
    b: float
    tw: float
    tf: float
    A: float  # noqa: N815
    Wpl: float  # noqa: N815
    I: float  # noqa: E741, N815
    r: float = 0.0
    fy: float = 355e6
    gM0: float = 1.0  # noqa: N815
    E: float = 210e9  # noqa: N815

    def __post_init__(self) -> None:
        check_units("ec4.SteelProfile", {"fy": STRENGTH, "E": MODULUS}, {"fy": self.fy, "E": self.E})

    def _raw(self) -> dict[str, Any]:
        return dataclasses.asdict(self)

@dataclasses.dataclass(frozen=True)
class Slab:
    """The concrete slab of a composite beam.

    Attributes
    ----------
    hs : float
        Its thickness [m].
    hp : float
        The height of the profiled sheeting [m].
    fck : float
        [Pa].
    gamma_c : float
        The partial factor [-].
    """

    hs: float
    hp: float = 0.0
    fck: float = 30e6
    gamma_c: float = 1.5

    def __post_init__(self) -> None:
        check_units("ec4.Slab", {"fck": STRENGTH}, {"fck": self.fck})

    def _raw(self) -> dict[str, Any]:
        return dataclasses.asdict(self)

@dataclasses.dataclass(frozen=True)
class Sagging:
    """The sagging plastic moment of a composite section.

    Attributes
    ----------
    Mpl : float
        The plastic moment with full connection [N m].
    MRd : float
        The resistance with the degree of connection eta [N m] (6.2.1.3).
    eta : float
        The degree of shear connection Nc / Ncf.
    x : float
        The plastic neutral axis from the top of the slab [m].
    Ncf : float
        The compressive force of the slab with full connection [N].
    """

    Mpl: float  # noqa: N815
    MRd: float  # noqa: N815
    eta: float
    x: float
    Ncf: float  # noqa: N815

@keywords
def sagging(steel: SteelProfile, slab: Slab, *, beff: float, Nc: float = 1e300) -> Sagging:  # noqa: N803
    """The sagging plastic moment (partial connection when Nc < Ncf).

    Parameters
    ----------
    steel : SteelProfile
    slab : Slab
    beff : float
        Effective width of the slab [m].
    Nc : float
        The force the connectors transmit [N] (default: full connection).

    Returns
    -------
    Sagging

    References
    ----------
    EN 1994-1-1:2004, 6.2.1.2 and 6.2.1.3 (partial connection).

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa
    >>> ipe = keta.ec4.SteelProfile(h=0.3, b=0.15, tw=0.0071, tf=0.0107, r=0.015, A=53.8e-4, Wpl=628e-6,
    ...                             I=8356e-8, fy=355 * MPa)
    >>> r = keta.ec4.sagging(ipe, keta.ec4.Slab(hs=0.12, fck=30 * MPa), beff=2.0)
    >>> npl = 53.8e-4 * 355e6                     # the steel yields, the slab is not fully compressed
    >>> x = npl / (0.85 * 20e6 * 2.0)              # neutral axis in the slab: 0.85 fcd beff x = A fy
    >>> round(r.x, 6), round(x, 6), round(r.Mpl), round(npl * (0.3 / 2 + 0.12 - x / 2))
    (0.056174, 0.056174, 462030, 462030)
    >>> round(r.Ncf), round(0.85 * 20e6 * 2.0 * 0.12)
    (4080000, 4080000)
    """
    d = call("ec4_sagging", steel._raw(), slab._raw(), beff, Nc)
    return Sagging(float(d["Mpl"]), float(d["MRd"]), float(d["eta"]), float(d["x"]), float(d["Ncf"]))

@dataclasses.dataclass(frozen=True)
class Hogging:
    """The hogging plastic moment of a composite section.

    Attributes
    ----------
    Mpl : float
        The plastic moment [N m].
    x : float
        The plastic neutral axis [m].
    alpha, psi : float
        The plastic compressed fraction and the elastic stress ratio of the web.
    web_class, flange_class : int
        The classes of the compressed web and flange (EN 1993-1-1 Table 5.2).
    plastic_valid : bool
        Whether both are class 1 or 2 (the plastic moment applies).
    """

    Mpl: float  # noqa: N815
    x: float
    alpha: float
    psi: float
    web_class: int
    flange_class: int
    plastic_valid: bool

@keywords
def hogging(steel: SteelProfile, *, As: float, fsk: float, zs: float, gamma_s: float = 1.15) -> Hogging:  # noqa: N803
    """The hogging plastic moment with the classes of the compressed web and flange.

    Parameters
    ----------
    steel : SteelProfile
    As : float
        The slab reinforcement in the effective width [m^2].
    fsk : float
        Its characteristic strength [Pa].
    zs : float
        Its height above the top of the steel [m].
    gamma_s : float
        Partial factor of the reinforcement.

    Returns
    -------
    Hogging

    References
    ----------
    EN 1994-1-1:2004, 6.2.1.2; classes by EN 1993-1-1 Table 5.2 (5.5.2).

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa
    >>> ipe = keta.ec4.SteelProfile(h=0.3, b=0.15, tw=0.0071, tf=0.0107, r=0.015, A=53.8e-4, Wpl=628e-6,
    ...                             I=8356e-8, fy=355 * MPa)
    >>> h = keta.ec4.hogging(ipe, As=1e-3, fsk=500 * MPa, zs=0.06)
    >>> fs = 1e-3 * 500e6 / 1.15                   # the bars pull fs; the steel balances it, PNA in the web
    >>> zw = fs / (2 * 0.0071 * 355e6)             # the shift of the neutral axis from mid-depth
    >>> round(h.Mpl), round(628e-6 * 355e6 + fs * (0.15 + 0.06) - 0.0071 * zw ** 2 * 355e6)
    (295495, 295495)
    >>> h.web_class, h.flange_class, h.plastic_valid
    (2, 1, True)
    """
    check_units("ec4.hogging", {"fsk": STRENGTH}, {"fsk": fsk})
    d = call("ec4_hogging", steel._raw(), As, fsk, zs, gamma_s)
    return Hogging(float(d["Mpl"]), float(d["x"]), float(d["alpha"]), float(d["psi"]), int(d["web_class"]),
                   int(d["flange_class"]), bool(d["plastic_valid"]))

@dataclasses.dataclass(frozen=True)
class Deflection:
    """The deflections of a simply supported composite beam [m] (positive downwards).

    Attributes
    ----------
    construction : float
        The construction stage (steel alone unless propped).
    permanent, variable, shrinkage : float
        The composite stages (long-term modular ratio nL for the permanent loads).
    total : float
    nL : float
        The long-term modular ratio.
    """

    construction: float
    permanent: float
    variable: float
    shrinkage: float
    total: float
    nL: float  # noqa: N815

@keywords
def deflection(steel: SteelProfile, slab: Slab, *, L: float, beff: float, g_a: float = 0.0,  # noqa: N803
               g_c: float = 0.0, g_s: float = 0.0, q: float = 0.0, propped: bool = False, n0: float = 210.0 / 33.0,
               phi_t: float = 0.0, phi_sh: float = 0.0, eps_cs: float = 0.0) -> Deflection:
    """The SLS deflection of a simply supported composite beam with its construction stage.

    Parameters
    ----------
    steel : SteelProfile
    slab : Slab
    L : float
        Span [m].
    beff : float
        Effective width [m].
    g_a, g_c, g_s, q : float
        Line loads [N/m]: steel weight, wet concrete, superimposed dead load, variable load.
    propped : bool
        Propped construction (the composite section takes every load).
    n0 : float
        Short-term modular ratio Ea / Ecm.
    phi_t, phi_sh : float
        Creep coefficients of the permanent loads and of the shrinkage (5.4.2.2).
    eps_cs : float
        Free shrinkage strain.

    Returns
    -------
    Deflection

    References
    ----------
    EN 1994-1-1:2004, 5.4.2.2 (modular ratios) and 7.3.1.

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa, kN_m
    >>> ipe = keta.ec4.SteelProfile(h=0.3, b=0.15, tw=0.0071, tf=0.0107, r=0.015, A=53.8e-4, Wpl=628e-6,
    ...                             I=8356e-8, fy=355 * MPa)
    >>> d = keta.ec4.deflection(ipe, keta.ec4.Slab(hs=0.12, fck=30 * MPa), L=8.0, beff=2.0, g_a=0.5 * kN_m,
    ...                         g_c=6 * kN_m, q=10 * kN_m)
    >>> round(d.construction, 6), round(5 * 6.5e3 * 8.0 ** 4 / (384 * 210e9 * 8356e-8), 6)   # the steel alone
    (0.019756, 0.019756)
    """
    d = call("ec4_deflection", steel._raw(), slab._raw(), L, beff, g_a, g_c, g_s, q, propped, n0, phi_t, phi_sh,
             eps_cs)
    return Deflection(float(d["construction"]), float(d["permanent"]), float(d["variable"]), float(d["shrinkage"]),
                      float(d["total"]), float(d["nL"]))

@keywords
def eta_min(fy: float, Le: float, *, Abf_over_Atf: float = 1.0) -> float:  # noqa: N803
    """The minimum degree of shear connection.

    Parameters
    ----------
    fy : float
        Yield strength of the steel [Pa].
    Le : float
        Length in sagging between the points of zero moment [m].
    Abf_over_Atf : float
        The ratio of the bottom to the top flange areas (unequal flanges).

    Returns
    -------
    float
        eta_min, at least 0.4 [-].

    References
    ----------
    EN 1994-1-1:2004, 6.6.1.2, eq. (6.12) and (6.13).

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa
    >>> keta.ec4.eta_min(355 * MPa, 10.0), round(1 - (355 / 355) * (0.75 - 0.03 * 10.0), 12)
    (0.55, 0.55)
    >>> keta.ec4.eta_min(355 * MPa, 30.0)          # Le > 25 m: full connection
    1.0
    """
    check_units("ec4.eta_min", {"fy": STRENGTH}, {"fy": fy})
    return float(call("ec4_eta_min", fy, Le, Abf_over_Atf))
