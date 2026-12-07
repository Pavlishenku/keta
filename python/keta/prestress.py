"""Prestress and the time-dependent behaviour of concrete: coded creep and shrinkage laws, the
hereditary integral, relaxation (EN 1992-1-1, BPEL 91, IP2), lump-sum and section losses, the
initial strain of a tendon and the isostatic decomposition of the prestress.

The sections are ``keta.rc.PolygonSection`` with ``keta.rc.Tendon`` objects. Ages in days.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable, Sequence
from typing import Any, Union

from keta import _keta, params
from keta._guard import MODULUS, STRENGTH, check_units, keywords
from keta._norms import call, record, wrap
from keta.params import Law
from keta.rc import PolygonSection, Tendon, _law, _section, _vec3

__all__ = ["ConcreteLaw", "concrete_law", "aaem_modulus", "volterra_strain", "volterra_stress",
           "relaxation_function", "fit_kelvin_chain", "log_time_grid", "KelvinChain", "bpel_relaxation", "bpel_mu0",
           "bpel_lump_sum", "ip2_relaxation", "ip2_lump_sum", "LumpSumLosses", "tendon_initial_strain",
           "sequential_tensioning_factor", "decomposition", "Decomposition", "TendonLoss", "SectionLosses",
           "section_prestress_losses", "section_losses", "section_loss_history"]

class ConcreteLaw:
    """A coded concrete law: modulus, strength, creep and shrinkage against age (``concrete_law``).

    Examples
    --------
    >>> import keta
    >>> law = keta.prestress.concrete_law(keta.params.Ec2CreepLaw(fck=35e6, rh=70, h_mm=300))
    >>> t, t0 = 10000.0, 28.0
    >>> law.compliance(t, t0) == 1 / law.E(t0) + law.phi(t, t0) / law.E_ref(t0)
    True
    """

    def __init__(self, raw: Any, code: str) -> None:
        self._raw = raw
        self.code = code

    def __repr__(self) -> str:
        return f"keta.prestress.ConcreteLaw({self.code!r})"

    def E(self, t: float) -> float:  # noqa: N802
        """The modulus at age t [Pa]."""
        return float(wrap(self._raw.E, t))

    def E_ref(self, t0: float = 28.0) -> float:  # noqa: N802
        """The modulus the creep coefficient refers to, for a loading at t0 [Pa]."""
        return float(wrap(self._raw.E_ref, t0))

    def Ev(self, t: float) -> float:  # noqa: N802
        """The deferred modulus of the BPEL and BHP laws, 3700 fcj^(1/3) MPa [Pa]."""
        return float(wrap(self._raw.Ev, t))

    def phi(self, t: float, t0: float) -> float:
        """The creep coefficient phi(t, t0) [-]."""
        return float(wrap(self._raw.phi, t, t0))

    def compliance(self, t: float, t0: float) -> float:
        """The creep function J(t, t0) = 1 / E(t0) + phi(t, t0) / E_ref(t0) [1/Pa]."""
        return float(wrap(self._raw.compliance, t, t0))

    def eps_sh(self, t: float, ts: float) -> float:
        """The shrinkage at age t, drying from ts (negative: shortening) [-]."""
        return float(wrap(self._raw.eps_sh, t, ts))

    def fc_mean(self, t: float) -> float:
        """The mean compressive strength at age t [Pa]."""
        return float(wrap(self._raw.fc_mean, t))

    def n_equiv(self) -> float:
        """The modular ratio of the law's equivalent deferred modulus [-]."""
        return float(wrap(self._raw.n_equiv))

def concrete_law(law: params.ConcreteLaw) -> ConcreteLaw:
    """A coded concrete law evaluated outside a model.

    Parameters
    ----------
    law : keta.params.ConcreteLaw
        A coded law (``keta.params.Ec2CreepLaw``, ``Bpel91CreepLaw``, ``Fib2010CreepLaw`` ...), the
        one given to ``m.materials.creep_law``.

    Returns
    -------
    ConcreteLaw

    Raises
    ------
    TypeError
        ``law`` is not a coded keta.params.ConcreteLaw.

    References
    ----------
    EN 1992-1-1:2004, Annex B; BPEL 91 révisé 99, annexe 1; fib Model Code 2010, 5.1.9.

    Examples
    --------
    >>> import keta
    >>> law = keta.prestress.concrete_law(keta.params.Ec2CreepLaw(fck=35e6, rh=70, h_mm=300))
    >>> round(law.phi(10000, 28), 4), round(keta.ec2.phi(10000, 28, 35e6, rh=70, h0=0.3), 4)
    (1.6335, 1.6335)
    """
    if not isinstance(law, params.ConcreteLaw):
        raise TypeError("prestress.concrete_law: a coded keta.params.ConcreteLaw (Ec2CreepLaw, Bpel91CreepLaw ...) "
                        f"is expected, got {law!r}")
    return ConcreteLaw(call("concrete_law", law.code, **law.parameters), law.code)

Compliance = Union[ConcreteLaw, Callable[[float, float], float]]

def _J(J: Compliance, where: str) -> Any:  # noqa: N802
    if isinstance(J, ConcreteLaw):
        return J._raw
    if callable(J):
        return J
    raise TypeError(f"{where}: a keta.prestress.ConcreteLaw or a callable J(t, t0) is expected, got {J!r}")

@keywords
def aaem_modulus(E: float, dphi: float, *, chi: float = 0.8) -> float:
    """The age-adjusted effective modulus of Trost and Bazant.

    Parameters
    ----------
    E : float
        The modulus at loading [Pa].
    dphi : float
        The creep coefficient of the interval [-].
    chi : float
        The ageing coefficient [-].

    Returns
    -------
    float
        E / (1 + chi dphi) [Pa].

    References
    ----------
    Bazant, Prediction of concrete creep effects using age-adjusted effective modulus method, ACI
    Journal 69 (1972); EN 1992-2:2005, Annex KK.

    Examples
    --------
    >>> import keta
    >>> round(keta.prestress.aaem_modulus(30e9, 2.0) / 1e9, 9), round(30 / (1 + 0.8 * 2.0), 9)
    (11.538461538, 11.538461538)
    """
    check_units("prestress.aaem_modulus", {"E": MODULUS}, {"E": E})
    return float(call("aaem_modulus", E, dphi, chi))

@keywords
def log_time_grid(t0: float, *, dt_min: float, dt_max: float, n: int) -> list[float]:
    """A time grid from t0 with steps growing geometrically from dt_min to dt_max.

    Parameters
    ----------
    t0 : float
        [days].
    dt_min, dt_max : float
        The first and last steps [days].
    n : int
        The number of steps.

    Returns
    -------
    list of float
        t0 first, increasing.

    References
    ----------
    Bazant, Numerically stable algorithm with increasing time steps for integral-type ageing creep,
    1st SMiRT (1971).

    Examples
    --------
    >>> import keta
    >>> t = keta.prestress.log_time_grid(28.0, dt_min=0.01, dt_max=1e4, n=60)
    >>> t[0], len(t) == 61, round(t[1] - t[0], 12)
    (28.0, True, 0.01)
    """
    return [float(v) for v in call("log_time_grid", t0, dt_min, dt_max, n)]

@keywords
def volterra_strain(J: Compliance, t: Sequence[float], sigma: Sequence[float]) -> list[float]:
    """The strain history of a stress history by the hereditary integral (trapezoidal rule).

    Parameters
    ----------
    J : ConcreteLaw or callable J(t, t0)
        The creep function [1/Pa].
    t : sequence of float
        The ages, t[0] > 0 [days].
    sigma : sequence of float
        The stresses, sigma[0] applied at t[0] [Pa].

    Returns
    -------
    list of float
        eps(t) = sum J(t, t_i) d sigma_i.

    References
    ----------
    Bazant, Mathematical modeling of creep and shrinkage of concrete (1988), chapter 2.

    Examples
    --------
    >>> import keta
    >>> law = keta.prestress.concrete_law(keta.params.Ec2CreepLaw(fck=35e6, rh=70, h_mm=300))
    >>> t = keta.prestress.log_time_grid(28.0, dt_min=0.01, dt_max=1e4, n=60)
    >>> eps = keta.prestress.volterra_strain(law, t, [-10e6] * len(t))     # a constant stress: sigma J
    >>> round(eps[-1] / (-10e6 * law.compliance(t[-1], 28.0)), 12)
    1.0
    """
    return [float(v) for v in call("volterra_strain", _J(J, "prestress.volterra_strain"), [float(v) for v in t],
                                   [float(v) for v in sigma])]

@keywords
def volterra_stress(J: Compliance, t: Sequence[float], eps: Sequence[float]) -> list[float]:
    """The stress history of a strain history (step-by-step inversion of the hereditary integral).

    Parameters
    ----------
    J : ConcreteLaw or callable J(t, t0)
    t : sequence of float
        [days].
    eps : sequence of float
        [-].

    Returns
    -------
    list of float
        [Pa].

    References
    ----------
    Bazant (1988), chapter 2.

    Examples
    --------
    >>> import keta, math
    >>> E1, E2, tau = 30e9, 15e9, 20.0                    # a standard solid
    >>> J = lambda t, t0: 1 / E1 + (1 - math.exp(-(t - t0) / tau)) / E2
    >>> t = keta.prestress.log_time_grid(10.0, dt_min=0.01, dt_max=200.0, n=400)
    >>> s = keta.prestress.volterra_stress(J, t, [1.0] * len(t))
    >>> tr = tau * E2 / (E1 + E2)
    >>> abs(s[-1] / (E1 / (E1 + E2) * (E2 + E1 * math.exp(-(t[-1] - 10) / tr))) - 1) < 1e-4
    True
    """
    return [float(v) for v in call("volterra_stress", _J(J, "prestress.volterra_stress"), [float(v) for v in t],
                                   [float(v) for v in eps])]

@keywords
def relaxation_function(J: Compliance, t0: float, t: Sequence[float]) -> list[float]:
    """The relaxation function R(t, t0): the stress under a unit strain imposed at t0.

    Parameters
    ----------
    J : ConcreteLaw or callable J(t, t0)
    t0 : float
        [days].
    t : sequence of float
        The ages, t[0] = t0 [days].

    Returns
    -------
    list of float
        [Pa].

    References
    ----------
    Bazant (1988), chapter 2.

    Examples
    --------
    >>> import keta, math
    >>> E1, E2, tau = 30e9, 15e9, 20.0
    >>> J = lambda t, t0: 1 / E1 + (1 - math.exp(-(t - t0) / tau)) / E2
    >>> t = keta.prestress.log_time_grid(10.0, dt_min=0.01, dt_max=200.0, n=400)
    >>> R = keta.prestress.relaxation_function(J, 10.0, t)
    >>> R[0], abs(R[-1] / (E1 * E2 / (E1 + E2)) - 1) < 1e-4     # E1 at once, the series modulus at the end
    (30000000000.0, True)
    """
    return [float(v) for v in call("relaxation_function", _J(J, "prestress.relaxation_function"), t0,
                                   [float(v) for v in t])]

@dataclasses.dataclass(frozen=True)
class KelvinChain:
    """A Kelvin chain fitted to a creep function: J(t0 + dt, t0) = a0 + sum a_i (1 - exp(-dt / tau_i)).

    Attributes
    ----------
    t0 : float
        [days].
    a0 : float
        J(t0, t0) [1/Pa].
    tau : tuple of float
        The retardation times [days].
    a : tuple of float
        The non-negative compliances [1/Pa].
    max_rel_error : float
        Over the fitted range [-].
    """

    t0: float
    a0: float
    tau: tuple[float, ...]
    a: tuple[float, ...]
    max_rel_error: float

@keywords
def fit_kelvin_chain(J: Compliance, t0: float, *, n_units: int = 8, tau_min: float = 0.01, decades: float = 1.0,
                     fit_min: float = 0.01, fit_max: float = 1e5, n_samples: int = 120) -> KelvinChain:
    """A non-negative Kelvin chain fitted to J(t0 + dt, t0), retardation times spaced by ``decades``.

    Parameters
    ----------
    J : ConcreteLaw or callable J(t, t0)
    t0 : float
        [days].
    n_units : int
    tau_min : float
        The first retardation time [days].
    decades : float
        The spacing of the times, in decades.
    fit_min, fit_max : float
        The range of dt fitted [days].
    n_samples : int

    Returns
    -------
    KelvinChain

    References
    ----------
    Bazant and Wu, Dirichlet series creep function for aging concrete, Journal of the Engineering
    Mechanics Division 99 (1973).

    Examples
    --------
    >>> import keta, math
    >>> E1, E2 = 30e9, 15e9
    >>> J = lambda t, t0: 1 / E1 + (1 - math.exp(-(t - t0) / 20.0)) / E2
    >>> c = keta.prestress.fit_kelvin_chain(J, 10.0, n_units=6, tau_min=0.02)    # 20 days among the times
    >>> c.a0 == 1 / E1, abs(c.a[c.tau.index(20.0)] * E2 - 1) < 1e-9, c.max_rel_error < 1e-12
    (True, True, True)
    """
    return record(KelvinChain, call("fit_kelvin_chain", _J(J, "prestress.fit_kelvin_chain"), t0, n_units, tau_min,
                                    decades, fit_min, fit_max, n_samples))

@keywords
def bpel_relaxation(t: float, sigma: float, *, fprg: float, rho1000: float) -> float:
    """The pure relaxation loss of BPEL 91.

    Parameters
    ----------
    t : float
        [days].
    sigma : float
        The initial stress of the tendon.
    fprg : float
        The guaranteed strength, unit of sigma.
    rho1000 : float
        The relaxation at 1000 h [%].

    Returns
    -------
    float
        k1 rho1000 (24 t / 1000)^(3/4 (1 - mu)) e^((10 mu - 7.5) / k2) sigma, mu = sigma / fprg
        (TBR: k1 = 6e-3, k2 = 1.10), unit of sigma.

    References
    ----------
    BPEL 91 révisé 99, annexe 2, article 3.

    Examples
    --------
    >>> import keta, math
    >>> s, f = 1400e6, 1860e6
    >>> mu = s / f
    >>> r = 6e-3 * 2.5 * (24 * 3000 / 1000) ** (0.75 * (1 - mu)) * math.exp((10 * mu - 7.5) / 1.10) * s
    >>> round(keta.prestress.bpel_relaxation(3000, s, fprg=f, rho1000=2.5), 3), round(r, 3)
    (47570506.22, 47570506.22)
    """
    return float(call("bpel_relaxation", t, sigma, fprg, rho1000))

@keywords
def bpel_mu0(rho1000: float) -> float:
    """The threshold mu0 of the BPEL lump-sum relaxation by the band of rho1000.

    Parameters
    ----------
    rho1000 : float
        [%].

    Returns
    -------
    float
        0.43 up to 2.5 %, 0.35 up to 8 %, 0.30 above [-].

    References
    ----------
    BPEL 91 révisé 99, article 3.3.2.

    Examples
    --------
    >>> import keta
    >>> keta.prestress.bpel_mu0(2.5), keta.prestress.bpel_mu0(5.0), keta.prestress.bpel_mu0(10.0)
    (0.43, 0.35, 0.3)
    """
    return float(call("bpel_mu0", rho1000))

@dataclasses.dataclass(frozen=True)
class LumpSumLosses:
    """The lump-sum losses of a tendon [Pa].

    Attributes
    ----------
    elastic : float
        The instantaneous loss by the elastic shortening.
    shrinkage, creep, relaxation : float
        The deferred losses by cause.
    viscoelastic : float
        Their combination by the rule of the code.
    total : float
        elastic + viscoelastic.
    """

    elastic: float
    shrinkage: float
    creep: float
    relaxation: float
    viscoelastic: float
    total: float

@keywords
def ip2_lump_sum(sigma_b: float, sigma_pi: float, *, fprg: float, Ep: float, rh: float, final_relaxation: float,
                 n: float = 6.0, eps_r: float | None = None) -> LumpSumLosses:
    """The lump-sum losses of the IP2 rules.

    Parameters
    ----------
    sigma_b : float
        The final concrete stress at the tendon, compression positive [Pa].
    sigma_pi : float
        The initial tendon stress [Pa].
    fprg : float
        The guaranteed strength [Pa].
    Ep : float
        [Pa].
    rh : float
        The relative humidity [%].
    final_relaxation : float
        The final pure relaxation [Pa].
    n : float
        The modular ratio.
    eps_r : float or None
        The shrinkage strain (None: 4e-4 below 65 % of humidity, 3e-4 above).

    Returns
    -------
    LumpSumLosses
        elastic n / 2 sigma_b, shrinkage eps_r Ep, creep 2 n sigma_b, viscoelastic = shrinkage + creep +
        relaxation (1 - (shrinkage + creep) / (sigma_pi - 0.55 fprg)).

    References
    ----------
    Instruction provisoire n° 2 (1973), articles 9 and 10.

    Examples
    --------
    >>> import keta
    >>> M = 1e6
    >>> r = keta.prestress.ip2_lump_sum(10 * M, 1400 * M, fprg=1860 * M, Ep=195000 * M, rh=70, final_relaxation=60 * M)
    >>> round(r.elastic / M, 9), round(r.shrinkage / M, 9), round(r.creep / M, 9)     # 3 x 10, 3e-4 Ep, 2 x 6 x 10
    (30.0, 58.5, 120.0)
    >>> round(r.viscoelastic / M, 9), round(178.5 + 60 * (1 - 178.5 / (1400 - 0.55 * 1860)), 9)
    (210.091511936, 210.091511936)
    """
    check_units("prestress.ip2_lump_sum", {"Ep": MODULUS}, {"Ep": Ep})
    return record(LumpSumLosses, call("ip2_lump_sum", sigma_b, sigma_pi, fprg, Ep, rh, final_relaxation, n, eps_r))

@keywords
def bpel_lump_sum(sigma_b: float, sigma_pi: float, *, fprg: float, Ep: float, rh: float, rho1000: float,
                  n: float = 6.0, eps_r: float | None = None, mu0: float | None = None) -> LumpSumLosses:
    """The lump-sum losses of the BPEL rules.

    Parameters
    ----------
    sigma_b, sigma_pi, fprg, Ep, rh, n
        As ``ip2_lump_sum``.
    rho1000 : float
        [%].
    eps_r : float or None
        None: 3e-4 below 65 % of humidity, 2e-4 above.
    mu0 : float or None
        None: ``bpel_mu0(rho1000)``.

    Returns
    -------
    LumpSumLosses
        elastic 3 sigma_b, shrinkage eps_r Ep, creep 2.5 n sigma_b, relaxation 6/100 rho1000
        (sigma_pi / fprg - mu0) sigma_pi (zero below mu0), viscoelastic = shrinkage + creep + 5/6 relaxation.

    References
    ----------
    BPEL 91 révisé 99, articles 3.3.21 to 3.3.24.

    Examples
    --------
    >>> import keta
    >>> M = 1e6
    >>> b = keta.prestress.bpel_lump_sum(10 * M, 1400 * M, fprg=1860 * M, Ep=195000 * M, rh=70, rho1000=2.5)
    >>> rel = 0.06 * 2.5 * (1400 / 1860 - 0.43) * 1400
    >>> round(b.relaxation / M, 9), round(rel, 9), round(b.viscoelastic / M, 9), round(39 + 150 + 5 / 6 * rel, 9)
    (67.764516129, 67.764516129, 245.470430108, 245.470430108)
    """
    check_units("prestress.bpel_lump_sum", {"Ep": MODULUS}, {"Ep": Ep})
    return record(LumpSumLosses, call("bpel_lump_sum", sigma_b, sigma_pi, fprg, Ep, rh, rho1000, n, eps_r, mu0))

@keywords
def ip2_relaxation(t: float, sigma_pi: float, *, rg: float, rho1000: float, rho3000: float) -> float:
    """The pure relaxation loss of IP2.

    Parameters
    ----------
    t : float
        [h].
    sigma_pi : float
        The initial stress.
    rg : float
        The guaranteed strength, unit of sigma_pi.
    rho1000, rho3000 : float
        The relaxations at 1000 h and 3000 h [%].

    Returns
    -------
    float
        Unit of sigma_pi.

    References
    ----------
    Instruction provisoire n° 2 (1973), article 9.2.

    Examples
    --------
    >>> import keta
    >>> r1000 = keta.prestress.ip2_relaxation(1000, 1400e6, rg=1860e6, rho1000=2.5, rho3000=3.0)
    >>> r3000 = keta.prestress.ip2_relaxation(3000, 1400e6, rg=1860e6, rho1000=2.5, rho3000=3.0)
    >>> 0 < r1000 < r3000
    True
    """
    return float(call("ip2_relaxation", t, sigma_pi, rg, rho1000, rho3000))

@keywords
def tendon_initial_strain(sigma_pm: float, *, sigma_cp: float = 0.0, Ecm: float = 0.0,
                          strand: Law | None = None) -> float:
    """The initial strain of a tendon at stress sigma_pm next to concrete at sigma_cp.

    Parameters
    ----------
    sigma_pm : float
        The tendon stress [Pa].
    sigma_cp : float
        The concrete stress at the tendon, compression negative [Pa].
    Ecm : float
        [Pa] (needed when sigma_cp is not zero).
    strand : keta.params.Law or None
        The tendon law (None: Y1860S7).

    Returns
    -------
    float
        Delta eps_p(0) = the strain of sigma_pm on the law - sigma_cp / Ecm [-].

    References
    ----------
    EN 1992-1-1:2004, 6.1(3), Figure 6.1 (Delta eps_p(0)).

    Examples
    --------
    >>> import keta
    >>> e = keta.prestress.tendon_initial_strain(1300e6, sigma_cp=-8e6, Ecm=35e9)
    >>> round(e, 12), round(1300e6 / 195e9 + 8e6 / 35e9, 12)           # elastic branch, Ep = 195 GPa
    (0.006895238095, 0.006895238095)
    """
    return float(call("tendon_initial_strain", sigma_pm, sigma_cp, Ecm, _law(strand, "strand")))

@keywords
def sequential_tensioning_factor(n_tendons: int) -> float:
    """The mean share of the elastic shortening lost by tendons post-tensioned in succession.

    Parameters
    ----------
    n_tendons : int

    Returns
    -------
    float
        (n - 1) / (2 n) [-].

    References
    ----------
    EN 1992-1-1:2004, 5.10.5.1(2), Expression (5.44).

    Examples
    --------
    >>> import keta
    >>> keta.prestress.sequential_tensioning_factor(1), keta.prestress.sequential_tensioning_factor(4), 3 / 8
    (0.0, 0.375, 0.375)
    """
    return float(call("sequential_tensioning_factor", n_tendons))

@dataclasses.dataclass(frozen=True)
class Decomposition:
    """The isostatic and hyperstatic parts of a prestress effect.

    Attributes
    ----------
    isostatic : (N, My, Mz)
        sum (-P, -P z, +P y), P = Ap sigma(eps_p0) [N, N m].
    hyperstatic : (N, My, Mz)
        total - isostatic.
    """

    isostatic: tuple[float, float, float]
    hyperstatic: tuple[float, float, float]

@keywords
def decomposition(tendons: Sequence[Tendon], *, total: Sequence[float] = (0.0, 0.0, 0.0),
                  strand: Law | None = None) -> Decomposition:
    """The isostatic action of the tendons on a section and the hyperstatic remainder of a total
    prestress effect from a frame analysis.

    Parameters
    ----------
    tendons : sequence of keta.rc.Tendon
    total : (N, My, Mz)
        The total effect of the prestress at the section.
    strand : keta.params.Law or None

    Returns
    -------
    Decomposition

    References
    ----------
    EN 1992-1-1:2004, 5.10.1(5) (P_m,t isostatic, hyperstatic effects 2.4.2.2).

    Examples
    --------
    >>> import keta
    >>> t = keta.rc.Tendon(0.0, -0.3, 1e-3, 1e6 / (1e-3 * 195e9))      # P = 1 MN at z = -0.3
    >>> d = keta.prestress.decomposition([t], total=(-1e6, 400e3, 0.0))
    >>> [round(v, 6) for v in d.isostatic], [round(v, 6) for v in d.hyperstatic]
    ([-1000000.0, 300000.0, 0.0], [0.0, 100000.0, 0.0])
    """
    for t in tendons:
        if not isinstance(t, Tendon):
            raise TypeError(f"prestress.decomposition: tendons are keta.rc.Tendon, got {t!r}")
    return record(Decomposition, call("prestress_decomposition", [t._raw() for t in tendons],
                                      _vec3(total, "total"), _law(strand, "strand")))

@dataclasses.dataclass(frozen=True)
class TendonLoss:
    """The time-dependent losses of a tendon (or the tension a bar loses) [Pa].

    Attributes
    ----------
    stress : float
        The stress at t0.
    elastic_shortening : float
        (Ep / Ecm) |sigma_c| under the prestress alone, not in the total.
    creep, shrinkage, relaxation : float
        The losses by cause.
    total : float
        Their sum, Expression (5.46) coupled between the steels.
    eps_p0_after : float
        The initial strain that gives the stress after the losses [-].
    """

    stress: float
    elastic_shortening: float
    creep: float
    shrinkage: float
    relaxation: float
    total: float
    eps_p0_after: float

def _relax(relaxation: Sequence[float]) -> list[float]:
    return [float(v) for v in relaxation]

def _no_bars(s: PolygonSection, where: str) -> None:
    if s.bars:
        raise TypeError(f"{where}: a section with bars takes prestress.section_losses")

@keywords
def section_prestress_losses(section: PolygonSection, *, Ecm: float, phi: float, eps_cs: float,
                             relaxation: Sequence[float] = (),
                             sustained: Sequence[float] = (0.0, 0.0, 0.0)) -> list[TendonLoss]:
    """The time-dependent losses of each tendon of a section without bars, Expression (5.46)
    coupled between the tendons.

    Parameters
    ----------
    section : keta.rc.PolygonSection
        Tendons only (``section_losses`` with bars).
    Ecm : float
        [Pa].
    phi : float
        phi(t, t0) [-].
    eps_cs : float
        The shrinkage between t0 and t, negative shortening [-].
    relaxation : sequence of float
        The pure relaxation loss of each tendon [Pa].
    sustained : (N, My, Mz)
        The action besides the prestress.

    Returns
    -------
    list of TendonLoss

    References
    ----------
    EN 1992-1-1:2004, 5.10.6(2), Expression (5.46).

    Examples
    --------
    >>> import keta
    >>> B, H, Ecm, Ep = 0.4, 0.8, 35e9, 195e9
    >>> A, I = B * H, B * H ** 3 / 12
    >>> rect = [[(-B / 2, -H / 2), (B / 2, -H / 2), (B / 2, H / 2), (-B / 2, H / 2)]]
    >>> ap, zp, sigma = 1500e-6, -0.3, 1300e6
    >>> sc = -ap * sigma * (1 / A + zp * zp / I)                  # the concrete at the tendon
    >>> t = keta.rc.Tendon(0.0, zp, ap, keta.prestress.tendon_initial_strain(sigma, sigma_cp=sc, Ecm=Ecm))
    >>> loss, = keta.prestress.section_prestress_losses(keta.rc.PolygonSection(rect, tendons=[t]), Ecm=Ecm,
    ...                                                 phi=2.1, eps_cs=-3.2e-4, relaxation=[45e6])
    >>> den = 1 + Ep / Ecm * ap / A * (1 + A / I * zp * zp) * (1 + 0.8 * 2.1)
    >>> round(loss.total, 3), round((3.2e-4 * Ep + 0.8 * 45e6 + Ep / Ecm * 2.1 * -sc) / den, 3)
    (244095704.383, 244095704.383)
    """
    s = _section(section, "prestress.section_prestress_losses")
    _no_bars(s, "prestress.section_prestress_losses")
    check_units("prestress.section_prestress_losses", {"Ecm": MODULUS}, {"Ecm": Ecm})
    rows = call("section_prestress_losses", s._rings(), s._tendons(), Ecm, phi, eps_cs, relaxation=_relax(relaxation),
                sustained=_vec3(sustained, "sustained"), strand=_law(s.strand, "strand"))
    return [record(TendonLoss, r) for r in rows]

@dataclasses.dataclass(frozen=True)
class SectionLosses:
    """The losses of a section with its passive bars.

    Attributes
    ----------
    tendons : tuple of TendonLoss
    bars : tuple of TendonLoss
        For a bar, its stress at t0, the tension it loses by cause and its strain after.
    concrete_change : (s0, sz, sy)
        The change of the concrete stress, s0 + sz z + sy y at (y, z) [Pa, Pa/m, Pa/m].
    """

    tendons: tuple[TendonLoss, ...]
    bars: tuple[TendonLoss, ...]
    concrete_change: tuple[float, float, float]

@keywords
def section_losses(section: PolygonSection, *, Ecm: float, phi: float, eps_cs: float,
                   relaxation: Sequence[float] = (), sustained: Sequence[float] = (0.0, 0.0, 0.0),
                   ageing: float = 0.8, relaxation_share: float = 0.8) -> SectionLosses:
    """The time-dependent losses of a section with its passive bars: every steel follows the
    concrete at its level, so the bars restrain the creep and the shrinkage (age-adjusted effective
    modulus).

    Parameters
    ----------
    section : keta.rc.PolygonSection
    Ecm, phi, eps_cs, relaxation, sustained
        As ``section_prestress_losses``.
    ageing : float
        The ageing coefficient [-].
    relaxation_share : float
        The share of the pure relaxation kept [-] (0.8 in Expression (5.46)).

    Returns
    -------
    SectionLosses

    References
    ----------
    EN 1992-1-1:2004, 5.10.6, Expression (5.46); Dilger, Creep analysis of prestressed concrete
    structures using creep-transformed section properties, PCI Journal 27 (1982).

    Examples
    --------
    >>> import keta
    >>> B, H, Ecm = 0.4, 0.8, 35e9
    >>> rect = [[(-B / 2, -H / 2), (B / 2, -H / 2), (B / 2, H / 2), (-B / 2, H / 2)]]
    >>> t = keta.rc.Tendon(0.0, -0.3, 1500e-6, 7e-3)
    >>> plain = keta.prestress.section_losses(keta.rc.PolygonSection(rect, tendons=[t]), Ecm=Ecm, phi=2.0,
    ...                                       eps_cs=-3e-4)
    >>> alone, = keta.prestress.section_prestress_losses(keta.rc.PolygonSection(rect, tendons=[t]), Ecm=Ecm,
    ...                                                  phi=2.0, eps_cs=-3e-4)
    >>> round(plain.tendons[0].total, 3) == round(alone.total, 3)      # without bars: Expression (5.46)
    True
    """
    s = _section(section, "prestress.section_losses")
    check_units("prestress.section_losses", {"Ecm": MODULUS}, {"Ecm": Ecm})
    d = call("section_losses", s._rings(), s._tendons(), Ecm, phi, eps_cs, relaxation=_relax(relaxation),
             sustained=_vec3(sustained, "sustained"), ageing=ageing, relaxation_share=relaxation_share,
             **s._service())
    return record(SectionLosses, d, convert={"tendons": lambda v: tuple(record(TendonLoss, r) for r in v),
                                             "bars": lambda v: tuple(record(TendonLoss, r) for r in v)})

@keywords
def section_loss_history(section: PolygonSection, *, ages: Sequence[float], fck: float, rh: float, h0: float,
                         t0: float = 28.0, cement: str = "N", t_shrink0: float = 3.0, autogenous: bool = True,
                         Ecm: float = 0.0, fpk: float = 1860e6, relaxation_class: int = 2, rho1000: float = 2.5,
                         sustained: Sequence[float] = (0.0, 0.0, 0.0)) -> list[tuple[float, list[TendonLoss]]]:
    """The losses accumulated from the transfer t0 to each age with the EN 1992-1-1 laws: Annex B
    creep and shrinkage, 3.3.2 relaxation on the tendon stress at t0.

    Parameters
    ----------
    section : keta.rc.PolygonSection
    ages : sequence of float
        [days].
    fck : float
        [Pa].
    rh : float
        [%].
    h0 : float
        The notional size 2 Ac / u [m].
    t0 : float
        The transfer [days].
    cement : str
        ``"S"``, ``"N"``, ``"R"``.
    t_shrink0 : float
        The start of drying [days].
    autogenous : bool
    Ecm : float
        0: the value of fck [Pa].
    fpk : float
        [Pa].
    relaxation_class : int
        1, 2 or 3.
    rho1000 : float
        [%].
    sustained : (N, My, Mz)

    Returns
    -------
    list of (age, list of TendonLoss)
        The bars, if any, follow the tendons in each list.

    References
    ----------
    EN 1992-1-1:2004, Annex B, 3.1.4, 3.3.2, 5.10.6.

    Examples
    --------
    >>> import keta
    >>> rect = [[(-0.2, -0.4), (0.2, -0.4), (0.2, 0.4), (-0.2, 0.4)]]
    >>> s = keta.rc.PolygonSection(rect, tendons=[keta.rc.Tendon(0.0, -0.3, 1500e-6, 7e-3)])
    >>> h = keta.prestress.section_loss_history(s, ages=[28.0, 365.0, 20000.0], fck=40e6, rh=70.0, h0=0.2,
    ...                                         Ecm=35e9)
    >>> [a for a, _ in h], abs(h[0][1][0].total) < 1e-3, h[2][1][0].total > h[1][1][0].total > 0
    ([28.0, 365.0, 20000.0], True, True)
    """
    s = _section(section, "prestress.section_loss_history")
    check_units("prestress.section_loss_history", {"fck": STRENGTH, "fpk": STRENGTH}, {"fck": fck, "fpk": fpk})
    rows = call("section_loss_history", s._rings(), s._tendons(), [float(a) for a in ages], fck, rh, h0, t0=t0,
                cement=cement, t_shrink0=t_shrink0, autogenous=autogenous, Ecm=Ecm, fpk=fpk,
                relaxation_class=relaxation_class, rho1000=rho1000, sustained=_vec3(sustained, "sustained"),
                **s._service())
    return [(float(a), [record(TendonLoss, r) for r in rs]) for a, rs in rows]
