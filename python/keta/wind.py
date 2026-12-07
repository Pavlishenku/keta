"""Wind: the mean wind profile of EN 1991-1-4, turbulence spectra and coherence, the unsteady
aerodynamics of a flat plate (Theodorsen, Sears, Scanlan), vortex shedding and the LRC equivalent
loads.

The analyses of a structure under wind are ``m.wind``.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence

import numpy as np

from keta import _keta
from keta._enums import AdmittanceKind, SpectrumForm, WindComponent, coerce
from keta._guard import keywords
from keta._norms import call

__all__ = ["Profile", "spectrum", "davenport_coherence", "theodorsen", "sears", "admittance",
           "scanlan_from_theodorsen", "vortex_critical_speed", "scruton_number", "vortex_amplitude_ratio",
           "lrc_loads"]

@dataclasses.dataclass(frozen=True)
class Profile:
    """The mean wind profile of EN 1991-1-4 (logarithmic law, flat terrain).

    Attributes
    ----------
    vb : float
        The basic wind speed [m/s].
    z0 : float
        The roughness length (terrain category II: 0.05) [m].
    zmin : float
        The minimum height (II: 2) [m].
    rho : float
        The air density [kg/m^3].
    co : float
        The orography factor [-].
    kI : float
        The turbulence factor [-].

    Examples
    --------
    >>> import keta, math
    >>> p = keta.wind.Profile(vb=26.0)
    >>> z = 10.0
    >>> vm = 0.19 * math.log(z / 0.05) * 26.0               # kr = 0.19 for z0 = 0.05
    >>> iv = 1.0 / math.log(z / 0.05)
    >>> round(p.vm(z), 9), round(vm, 9)
    (26.173687791, 26.173687791)
    >>> round(p.qp(z), 6), round((1 + 7 * iv) * 0.5 * 1.225 * vm ** 2, 6)
    (973.965685, 973.965685)
    """

    vb: float
    z0: float = 0.05
    zmin: float = 2.0
    rho: float = 1.225
    co: float = 1.0
    kI: float = 1.0  # noqa: N815

    def _raw(self) -> _keta.WindProfile:
        return _keta.WindProfile(self.vb, self.z0, self.zmin, self.rho, self.co, self.kI)

    def kr(self) -> float:
        """The terrain factor kr = 0.19 (z0 / 0.05)^0.07 [-] (EN 1991-1-4, Expression (4.5))."""
        return float(self._raw().kr())

    def vm(self, z: float) -> float:
        """The mean wind speed vm(z) = kr ln(max(z, zmin) / z0) co vb [m/s] (Expressions (4.3), (4.4))."""
        return float(self._raw().vm(z))

    def iv(self, z: float) -> float:
        """The turbulence intensity Iv(z) = kI / (co ln(max(z, zmin) / z0)) [-] (Expression (4.7))."""
        return float(self._raw().iv(z))

    def qp(self, z: float) -> float:
        """The peak velocity pressure qp(z) = (1 + 7 Iv(z)) 1/2 rho vm(z)^2 [Pa] (Expression (4.8))."""
        return float(self._raw().qp(z))

@keywords
def spectrum(n: float, *, U: float, sigma: float, L: float, component: WindComponent | str = WindComponent.U,
             form: SpectrumForm | str = SpectrumForm.EN1991) -> float:
    """The one-sided spectrum of a turbulence component.

    Parameters
    ----------
    n : float
        The frequency [Hz].
    U : float
        The mean speed [m/s].
    sigma : float
        The standard deviation of the component [m/s].
    L : float
        Its integral length scale [m].
    component : keta.kinds.WindComponent or str
        ``U``, ``V``, ``W`` (von Karman's lateral form for v and w).
    form : keta.kinds.SpectrumForm or str
        ``EN1991``: n S / sigma^2 = 6.8 fL / (1 + 10.2 fL)^(5/3), fL = n L / U, every component;
        ``VON_KARMAN``: 4 fL / (1 + 70.8 fL^2)^(5/6) (u), 4 fL (1 + 755.2 fL^2) / (1 + 283.2 fL^2)^(11/6) (v, w).

    Returns
    -------
    float
        S(n) [(m/s)^2/Hz]; it integrates to sigma^2.

    References
    ----------
    EN 1991-1-4:2005, Annex B, Expression (B.2); von Karman (1948); ESDU 85020.

    Examples
    --------
    >>> import keta
    >>> fL = 0.2 * 100.0 / 25.0
    >>> S = keta.wind.spectrum(0.2, U=25.0, sigma=4.0, L=100.0)
    >>> round(S, 9), round(4.0 ** 2 * 6.8 * fL / (1 + 10.2 * fL) ** (5 / 3) / 0.2, 9)
    (10.852499235, 10.852499235)
    >>> Sv = keta.wind.spectrum(0.2, U=25.0, sigma=4.0, L=100.0, component="v", form="von_karman")
    >>> round(Sv, 9), round(16 * 4 * fL * (1 + 755.2 * fL ** 2) / (1 + 283.2 * fL ** 2) ** (11 / 6) / 0.2, 9)
    (8.888554282, 8.888554282)
    """
    comp = ("u", "v", "w").index(coerce(WindComponent, component, "wind.spectrum component").value)
    return float(call("wind_spectrum", coerce(SpectrumForm, form, "wind.spectrum form").value, comp, n, U, sigma, L))

@keywords
def davenport_coherence(n: float, *, dy: float, dz: float, Uj: float, Uk: float, Cy: float, Cz: float) -> float:
    """The coherence of a turbulence component between two points (Davenport).

    Parameters
    ----------
    n : float
        The frequency [Hz].
    dy, dz : float
        The horizontal and vertical separations [m].
    Uj, Uk : float
        The mean speeds at the two points [m/s].
    Cy, Cz : float
        The decay coefficients [-].

    Returns
    -------
    float
        exp(-2 n sqrt((Cy dy)^2 + (Cz dz)^2) / (Uj + Uk)) [-].

    References
    ----------
    Davenport, The spectrum of horizontal gustiness near the ground in high winds (1961); Dyrbye and
    Hansen, Wind loads on structures (1997), 5.3.

    Examples
    --------
    >>> import keta, math
    >>> c = keta.wind.davenport_coherence(0.5, dy=10.0, dz=0.0, Uj=25.0, Uk=25.0, Cy=10.0, Cz=10.0)
    >>> round(c, 12), round(math.exp(-2 * 0.5 * 10.0 * 10.0 / 50.0), 12)
    (0.135335283237, 0.135335283237)
    """
    return float(call("davenport_coherence", n, dy, dz, Uj, Uk, Cy, Cz))

@keywords
def theodorsen(k: float) -> complex:
    """Theodorsen's function C(k) of a harmonically oscillating flat plate.

    Parameters
    ----------
    k : float
        The reduced frequency omega b / U (b the half-chord) [-].

    Returns
    -------
    complex
        C(k) = F + i G = H1(k) / (H1(k) + i H0(k)), H the Hankel functions of the second kind (exact).

    References
    ----------
    Theodorsen, General theory of aerodynamic instability and the mechanism of flutter, NACA
    Report 496 (1935); Bisplinghoff, Ashley and Halfman, Aeroelasticity (1955), 5.6.

    Examples
    --------
    >>> import keta
    >>> c = keta.wind.theodorsen(0.5)                 # tabulated: F = 0.5979, G = -0.1507
    >>> round(c.real, 4), round(c.imag, 4)
    (0.5979, -0.1507)
    """
    return complex(call("theodorsen", k))

@keywords
def sears(k: float) -> complex:
    """Sears' function S(k) of a flat plate crossing a sinusoidal gust.

    Parameters
    ----------
    k : float
        The reduced frequency omega b / U [-].

    Returns
    -------
    complex
        S(k) = (J0(k) - i J1(k)) C(k) + i J1(k).

    References
    ----------
    Sears, Some aspects of non-stationary airfoil theory and its practical application, Journal of
    the Aeronautical Sciences 8 (1941).

    Examples
    --------
    >>> import keta, math
    >>> J = lambda v, x: sum((-1) ** m * (x / 2) ** (2 * m + v) / (math.factorial(m) * math.factorial(m + v))
    ...                      for m in range(30))
    >>> C = keta.wind.theodorsen(0.5)
    >>> s = (J(0, 0.5) - 1j * J(1, 0.5)) * C + 1j * J(1, 0.5)
    >>> abs(keta.wind.sears(0.5) - s) < 1e-12
    True
    """
    return complex(call("sears", k))

@keywords
def admittance(kind: AdmittanceKind | str | Sequence[tuple[float, float]], k: float) -> float:
    """An aerodynamic admittance chi^2(k).

    Parameters
    ----------
    kind : keta.kinds.AdmittanceKind, str or sequence of (k, chi2)
        ``QUASI_STEADY`` (1), ``SEARS`` (|S(k)|^2), ``LIEPMANN`` (1 / (1 + 2 pi k)) or a table
        interpolated linearly (constant beyond its ends).
    k : float
        The reduced frequency omega b / U [-].

    Returns
    -------
    float
        [-].

    References
    ----------
    Liepmann, On the application of statistical concepts to the buffeting problem, Journal of the
    Aeronautical Sciences 19 (1952); Sears (1941).

    Examples
    --------
    >>> import keta, math
    >>> round(keta.wind.admittance("liepmann", 0.5), 12), round(1 / (1 + 2 * math.pi * 0.5), 12)
    (0.241453007005, 0.241453007005)
    >>> round(keta.wind.admittance("sears", 0.5), 12) == round(abs(keta.wind.sears(0.5)) ** 2, 12)
    True
    >>> keta.wind.admittance([(0.0, 1.0), (1.0, 0.5)], 0.5)
    0.75
    """
    if isinstance(kind, str):
        arg: object = coerce(AdmittanceKind, kind, "wind.admittance kind").value
    else:
        arg = [(float(a), float(b)) for a, b in kind]
    return float(call("admittance", arg, k))

@keywords
def scanlan_from_theodorsen(a: float, K: Sequence[float]) -> list[tuple[float, ...]]:
    """The flutter derivatives of a flat plate from Theodorsen's theory (C(k) in R. T. Jones'
    approximation 1 - 0.165 / (1 - 0.0455 i / k) - 0.335 / (1 - 0.3 i / k), k = K / 2).

    Parameters
    ----------
    a : float
        The position of the elastic axis, in half-chords aft of mid-chord [-].
    K : sequence of float
        The reduced frequencies B omega / U, B the chord [-].

    Returns
    -------
    list of (K, H1, H2, H3, H4, A1, A2, A3, A4)
        Scanlan's derivatives, rows for the ``scanlan`` table of ``m.wind.flutter``.

    References
    ----------
    Scanlan and Tomko, Airfoil and bridge deck flutter derivatives, Journal of the Engineering
    Mechanics Division 97 (1971); Jones, NACA Report 681 (1940).

    Examples
    --------
    >>> import keta, math
    >>> K = 0.5
    >>> ik = 1j / (K / 2)
    >>> C = 1 - 0.165 / (1 - 0.0455 * ik) - 0.335 / (1 - 0.3 * ik)
    >>> F, G = C.real, C.imag
    >>> row = keta.wind.scanlan_from_theodorsen(0.0, [K])[0]
    >>> round(row[1], 9), round(-2 * math.pi * F / K, 9)                       # H1
    (-8.834097527, -8.834097527)
    >>> round(row[3], 9), round(-math.pi / K ** 2 * (2 * F - G * K / 2), 9)    # H3
    (-18.277102554, -18.277102554)
    >>> round(row[5], 9), round(math.pi * F / (2 * K), 9)                      # A1
    (2.208524382, 2.208524382)
    """
    return [tuple(float(v) for v in r) for r in call("scanlan_from_theodorsen", a, [float(k) for k in K])]

@keywords
def vortex_critical_speed(natural_freq: float, width: float, *, strouhal: float = 0.18) -> float:
    """The critical wind speed of vortex shedding.

    Parameters
    ----------
    natural_freq : float
        The natural frequency of the mode [Hz].
    width : float
        The reference width b [m].
    strouhal : float
        The Strouhal number St [-].

    Returns
    -------
    float
        v_crit = n b / St [m/s].

    References
    ----------
    EN 1991-1-4:2005, Annex E, E.1.3.1, Expression (E.2).

    Examples
    --------
    >>> import keta
    >>> round(keta.wind.vortex_critical_speed(2.0, 3.0), 9), round(2.0 * 3.0 / 0.18, 9)
    (33.333333333, 33.333333333)
    """
    return float(call("vortex_critical_speed", natural_freq, width, strouhal))

@keywords
def scruton_number(mass_per_length: float, damping_ratio: float, *, rho: float = 1.25, width: float) -> float:
    """The Scruton number.

    Parameters
    ----------
    mass_per_length : float
        The equivalent mass per unit length m_e [kg/m].
    damping_ratio : float
        The critical damping ratio zeta; the logarithmic decrement is delta_s = 2 pi zeta [-].
    rho : float
        The air density [kg/m^3].
    width : float
        The reference width b [m].

    Returns
    -------
    float
        Sc = 2 delta_s m_e / (rho b^2) [-].

    References
    ----------
    EN 1991-1-4:2005, Annex E, E.1.3.3, Expression (E.4).

    Examples
    --------
    >>> import keta, math
    >>> round(keta.wind.scruton_number(1000.0, 0.01, width=2.0), 9)
    25.132741229
    >>> round(2 * (2 * math.pi * 0.01) * 1000.0 / (1.25 * 2.0 ** 2), 9)
    25.132741229
    """
    return float(call("scruton_number", mass_per_length, damping_ratio, rho, width))

@keywords
def vortex_amplitude_ratio(strouhal: float, scruton: float, *, K: float = 0.13, Kw: float = 0.6,
                           clat: float = 0.7) -> float:
    """The largest crosswind amplitude of vortex shedding, relative to the width (approach 1).

    Parameters
    ----------
    strouhal : float
        St [-].
    scruton : float
        Sc [-].
    K : float
        The mode shape factor [-].
    Kw : float
        The effective correlation length factor [-].
    clat : float
        The lateral force coefficient [-].

    Returns
    -------
    float
        y_F,max / b = K Kw clat / (St^2 Sc) [-].

    References
    ----------
    EN 1991-1-4:2005, Annex E, E.1.5.2.1, Expression (E.7).

    Examples
    --------
    >>> import keta
    >>> round(keta.wind.vortex_amplitude_ratio(0.18, 25.0), 12), round(0.13 * 0.6 * 0.7 / (0.18 ** 2 * 25.0), 12)
    (0.067407407407, 0.067407407407)
    """
    return float(call("vortex_amplitude_ratio", strouhal, scruton, K, Kw, clat))

@keywords
def lrc_loads(cov: Sequence[Sequence[float]], influence: Sequence[float], *, g: float) -> np.ndarray:
    """The load-response-correlation equivalent static loads of a peak response (Kasperski).

    Parameters
    ----------
    cov : n x n
        The covariance matrix C of the fluctuating loads [N^2].
    influence : n
        The influence coefficients I of the target response on each load.
    g : float
        The peak factor [-].

    Returns
    -------
    numpy.ndarray
        F = g C I / sqrt(I^T C I) [N]: its response I^T F is the peak g sigma.

    References
    ----------
    Kasperski, Extreme wind load distributions for linear and nonlinear design, Engineering
    Structures 14 (1992).

    Examples
    --------
    >>> import keta, math
    >>> F = keta.wind.lrc_loads([[1.0, 0.5], [0.5, 1.0]], [1.0, 1.0], g=3.5)
    >>> [round(float(f), 9) for f in F], round(3.5 * 1.5 / math.sqrt(3.0), 9)
    ([3.031088913, 3.031088913], 3.031088913)
    """
    return np.asarray(call("lrc_loads", [[float(v) for v in r] for r in cov], [float(v) for v in influence], g),
                      dtype=float)
