"""Soils: earth pressure coefficients (Rankine, Coulomb, Jaky), the trilinear earth-pressure law
and the API RP 2A soil springs of piles (p-y, t-z, q-z).

The laws are point lists [(d, F)] for ``m.supports.ground_spring``; the earth-pressure springs of
a wall are ``m.supports.earth_pressure``. Angles are in radians.
"""

from __future__ import annotations

from typing import Any

from keta._guard import keywords
from keta._norms import call

__all__ = ["ka_rankine", "kp_rankine", "k0_jaky", "ka_coulomb", "kp_coulomb", "earth_law", "py_soft_clay",
           "py_stiff_clay", "py_sand", "tz_clay", "tz_sand", "qz"]

def _pts(rows: Any) -> list[tuple[float, float]]:
    return [(float(a), float(b)) for a, b in rows]

@keywords
def ka_rankine(phi: float) -> float:
    """The active earth pressure coefficient of Rankine (horizontal ground, smooth vertical wall).

    Parameters
    ----------
    phi : float
        The friction angle [rad].

    Returns
    -------
    float
        Ka = tan^2(pi/4 - phi/2) [-].

    References
    ----------
    Rankine (1857); EN 1997-1:2004, Annex C.

    Examples
    --------
    >>> import keta, math
    >>> round(keta.soil.ka_rankine(math.radians(30)), 6), round(math.tan(math.pi / 4 - math.radians(15)) ** 2, 6)
    (0.333333, 0.333333)
    """
    return float(call("soil_ka_rankine", phi))

@keywords
def kp_rankine(phi: float) -> float:
    """The passive earth pressure coefficient of Rankine.

    Parameters
    ----------
    phi : float
        The friction angle [rad].

    Returns
    -------
    float
        Kp = tan^2(pi/4 + phi/2) = 1 / Ka [-].

    References
    ----------
    Rankine (1857); EN 1997-1:2004, Annex C.

    Examples
    --------
    >>> import keta, math
    >>> round(keta.soil.kp_rankine(math.radians(30)), 6), round(math.tan(math.pi / 4 + math.radians(15)) ** 2, 6)
    (3.0, 3.0)
    """
    return float(call("soil_kp_rankine", phi))

@keywords
def k0_jaky(phi: float) -> float:
    """The earth pressure coefficient at rest of Jaky (normally consolidated soil).

    Parameters
    ----------
    phi : float
        The friction angle [rad].

    Returns
    -------
    float
        K0 = 1 - sin(phi) [-].

    References
    ----------
    Jaky (1944); EN 1997-1:2004, 9.5.2, Expression (9.1).

    Examples
    --------
    >>> import keta, math
    >>> round(keta.soil.k0_jaky(math.radians(30)), 6), round(1 - math.sin(math.radians(30)), 6)
    (0.5, 0.5)
    """
    return float(call("soil_k0_jaky", phi))

@keywords
def ka_coulomb(phi: float, delta: float) -> float:
    """The active earth pressure coefficient of Coulomb (vertical wall, horizontal ground).

    Parameters
    ----------
    phi : float
        The friction angle [rad].
    delta : float
        The wall friction angle [rad].

    Returns
    -------
    float
        Ka = cos^2(phi) / (cos(delta) (1 + sqrt(sin(phi + delta) sin(phi) / cos(delta)))^2) [-];
        Rankine's for delta = 0.

    References
    ----------
    Coulomb (1776); EN 1997-1:2004, Annex C.

    Examples
    --------
    >>> import keta, math
    >>> p, d = math.radians(30), math.radians(20)
    >>> r = math.sqrt(math.sin(p + d) * math.sin(p) / math.cos(d))
    >>> round(keta.soil.ka_coulomb(p, d), 9), round(math.cos(p) ** 2 / (math.cos(d) * (1 + r) ** 2), 9)
    (0.297313857, 0.297313857)
    >>> round(keta.soil.ka_coulomb(p, 0.0), 6) == round(keta.soil.ka_rankine(p), 6)
    True
    """
    return float(call("soil_ka_coulomb", phi, delta))

@keywords
def kp_coulomb(phi: float, delta: float) -> float:
    """The passive earth pressure coefficient of Coulomb (vertical wall, horizontal ground, plane wedge).

    Parameters
    ----------
    phi : float
        The friction angle [rad].
    delta : float
        The wall friction angle [rad]; the plane wedge overestimates Kp for delta > phi / 3.

    Returns
    -------
    float
        Kp = cos^2(phi) / (cos(delta) (1 - sqrt(sin(phi + delta) sin(phi) / cos(delta)))^2) [-].

    References
    ----------
    Coulomb (1776); EN 1997-1:2004, Annex C.

    Examples
    --------
    >>> import keta, math
    >>> round(keta.soil.kp_coulomb(math.radians(30), 0.0), 6)
    3.0
    >>> p, d = math.radians(30), math.radians(10)
    >>> r = math.sqrt(math.sin(p + d) * math.sin(p) / math.cos(d))
    >>> round(keta.soil.kp_coulomb(p, d), 9), round(math.cos(p) ** 2 / (math.cos(d) * (1 - r) ** 2), 9)
    (4.143299513, 4.143299513)
    """
    return float(call("soil_kp_coulomb", phi, delta))

@keywords
def earth_law(P0: float, Pa: float, Pp: float, K: float) -> list[tuple[float, float]]:
    """The trilinear earth-pressure law of a wall spring.

    Parameters
    ----------
    P0, Pa, Pp : float
        The force at rest, active and passive (Pa <= P0 <= Pp) [N].
    K : float
        The subgrade stiffness [N/m].

    Returns
    -------
    list of (d, F)
        F(d) = -clamp(P0 - K d, Pa, Pp), d the movement away from the soil [m, N].

    References
    ----------
    Subgrade reaction with active and passive limits: SETRA, Guide « Ponts-cadres et portiques »
    (1992); EN 1997-1:2004, 9.5.

    Examples
    --------
    >>> import keta
    >>> law = keta.soil.earth_law(10e3, 5e3, 40e3, 1e6)
    >>> (0.0, -10e3) in law, ((10e3 - 5e3) / 1e6, -5e3) in law, (-(40e3 - 10e3) / 1e6, -40e3) in law
    (True, True, True)
    """
    return _pts(call("soil_earth_law", P0, Pa, Pp, K))

@keywords
def py_soft_clay(c: float, *, gamma: float, X: float, D: float, eps50: float, J: float = 0.5) -> list[tuple[float, float]]:
    """The p-y law of a pile in soft clay, static (Matlock).

    Parameters
    ----------
    c : float
        The undrained shear strength [Pa].
    gamma : float
        The effective unit weight [N/m^3].
    X : float
        The depth [m].
    D : float
        The pile diameter [m].
    eps50 : float
        The strain at half the maximum stress [-].
    J : float
        The empirical constant (0.25 to 0.5) [-].

    Returns
    -------
    list of (y, p)
        Per unit length of pile [m, N/m], odd about the origin: p / pu = 0.5 (y / yc)^(1/3) up to
        8 yc, with pu = min(3 c + gamma X + J c X / D, 9 c) D and yc = 2.5 eps50 D.

    References
    ----------
    API RP 2A-WSD (2000), 6.8.2; Matlock (1970).

    Examples
    --------
    >>> import keta
    >>> law = keta.soil.py_soft_clay(20e3, gamma=8e3, X=2.0, D=0.6, eps50=0.01)
    >>> pu, yc = min(3 * 20e3 + 8e3 * 2.0 + 0.5 * 20e3 * 2.0 / 0.6, 9 * 20e3) * 0.6, 2.5 * 0.01 * 0.6
    >>> at = lambda y: min(law, key=lambda q: abs(q[0] - y))[1]
    >>> at(yc), round(0.5 * pu, 6), at(8 * yc), round(pu, 6)
    (32800.0, 32800.0, 65600.0, 65600.0)
    """
    return _pts(call("soil_py_soft_clay", c, gamma, X, D, eps50, J))

@keywords
def py_stiff_clay(c: float, *, gamma: float, X: float, D: float, eps50: float, n: int = 16) -> list[tuple[float, float]]:
    """The p-y law of a pile in stiff clay above the water table, static (Welch and Reese).

    Parameters
    ----------
    c : float
        The undrained shear strength [Pa].
    gamma : float
        The effective unit weight [N/m^3].
    X : float
        The depth [m].
    D : float
        The pile diameter [m].
    eps50 : float
        The strain at half the maximum stress [-].
    n : int
        The force steps of the curve.

    Returns
    -------
    list of (y, p)
        p / pu = 0.5 (y / y50)^(1/4) up to 16 y50, y50 = 2.5 eps50 D [m, N/m].

    References
    ----------
    Welch and Reese (1972); Reese and Van Impe, Single piles and pile groups under lateral loading (2001).

    Examples
    --------
    >>> import keta
    >>> law = keta.soil.py_stiff_clay(100e3, gamma=9e3, X=1.0, D=0.6, eps50=0.005, n=4)
    >>> pu, y50 = min(3 * 100e3 + 9e3 + 0.5 * 100e3 / 0.6, 9 * 100e3) * 0.6, 2.5 * 0.005 * 0.6
    >>> at = lambda y: min(law, key=lambda q: abs(q[0] - y))[1]
    >>> round(at(y50), 6), round(0.5 * pu, 6), round(at(16 * y50), 6), round(pu, 6)
    (117700.0, 117700.0, 235400.0, 235400.0)
    """
    return _pts(call("soil_py_stiff_clay", c, gamma, X, D, eps50, n))

@keywords
def py_sand(phi: float, *, gamma: float, X: float, D: float, k: float, cyclic: bool = False,
            n: int = 16) -> list[tuple[float, float]]:
    """The p-y law of a pile in sand.

    Parameters
    ----------
    phi : float
        The friction angle [rad].
    gamma : float
        The effective unit weight [N/m^3].
    X : float
        The depth [m].
    D : float
        The pile diameter [m].
    k : float
        The initial modulus of subgrade reaction [N/m^3].
    cyclic : bool
        The cyclic loading (A = 0.9), else static (A = max(0.9, 3 - 0.8 X / D)).
    n : int
        The steps of the curve.

    Returns
    -------
    list of (y, p)
        p = A pu tanh(k X y / (A pu)) [m, N/m], pu of API RP 2A (coefficients C1, C2, C3).

    References
    ----------
    API RP 2A-WSD (2000), 6.8.6 and 6.8.7.

    Examples
    --------
    >>> import keta, math
    >>> law = keta.soil.py_sand(math.radians(30), gamma=10e3, X=3.0, D=0.6, k=2e7, n=16)
    >>> y1, p1 = [(y, p) for y, p in law if y > 0][0]      # the first step: s y1 = 4 / 16
    >>> round(p1 / y1, 3), round(2e7 * 3.0 * math.tanh(0.25) / 0.25, 3)    # the secant k X tanh(a) / a
    (58780478.977, 58780478.977)
    """
    return _pts(call("soil_py_sand", phi, gamma, X, D, k, cyclic, n))

@keywords
def tz_clay(tmax: float, D: float) -> list[tuple[float, float]]:
    """The t-z law of the shaft friction of a pile in clay (peak kept, no softening).

    Parameters
    ----------
    tmax : float
        The maximum friction per unit length of pile [N/m].
    D : float
        The pile diameter [m].

    Returns
    -------
    list of (z, t)
        t / tmax 0.30, 0.50, 0.75, 0.90, 1.00 at z / D 0.0016, 0.0031, 0.0057, 0.0080, 0.0100 [m, N/m].

    References
    ----------
    API RP 2A-WSD (2000), 6.7.2.

    Examples
    --------
    >>> import keta
    >>> law = keta.soil.tz_clay(50e3, 0.6)
    >>> min(law, key=lambda q: abs(q[0] - 0.0031 * 0.6))[1], 0.5 * 50e3
    (25000.0, 25000.0)
    """
    return _pts(call("soil_tz_clay", tmax, D))

@keywords
def tz_sand(tmax: float) -> list[tuple[float, float]]:
    """The t-z law of the shaft friction of a pile in sand.

    Parameters
    ----------
    tmax : float
        The maximum friction per unit length of pile [N/m].

    Returns
    -------
    list of (z, t)
        Linear to tmax at z = 0.1 in (2.54 mm), flat beyond [m, N/m].

    References
    ----------
    API RP 2A-WSD (2000), 6.7.2.

    Examples
    --------
    >>> import keta
    >>> law = keta.soil.tz_sand(10e3)
    >>> min(law, key=lambda q: abs(q[0] - 0.00254))      # tmax reached at 0.1 in
    (0.00254, 10000.0)
    """
    return _pts(call("soil_tz_sand", tmax))

@keywords
def qz(Qp: float, D: float) -> list[tuple[float, float]]:
    """The q-z law of the end bearing of a pile tip (compression only, spring axis pointing up).

    Parameters
    ----------
    Qp : float
        The end bearing capacity [N].
    D : float
        The pile diameter [m].

    Returns
    -------
    list of (z, Q)
        Q / Qp 0.25, 0.50, 0.75, 0.90, 1.00 at z / D 0.002, 0.013, 0.042, 0.073, 0.100 (downward
        movements negative), zero in tension [m, N].

    References
    ----------
    API RP 2A-WSD (2000), 6.7.3.

    Examples
    --------
    >>> import keta
    >>> law = keta.soil.qz(1e6, 0.6)
    >>> min(law, key=lambda q: abs(q[0] + 0.013 * 0.6))[1], -0.5 * 1e6
    (-500000.0, -500000.0)
    """
    return _pts(call("soil_qz", Qp, D))
