"""EN 1992-1-1 (concrete): materials, shear, punching, torsion, cracking, stress limits.

Every value is in SI (Pa, m, N); a strength or a modulus given in MPa warns
(``keta.UnitWarning``). The sections of reinforced and prestressed concrete
are in ``keta.rc``; the creep laws of the codes in ``keta.prestress``.
"""

from __future__ import annotations

import dataclasses
import math

from keta._guard import MODULUS, STRENGTH, check_units, keywords
from keta._norms import call
from keta.errors import ModelError
from keta.params import ParabolaRectangleLaw

__all__ = ["ecm", "phi", "shrinkage", "nonlinear_creep_factor", "relaxation_ratio", "deferred_loss", "nu", "vrd_c",
           "vrd_max", "asw_s", "asw_min_s", "torsion_reinforcement", "punching", "brittle_failure_steel",
           "crack_width", "stress_limits", "bilinear_concrete", "Punching", "TorsionReinforcement", "CrackWidth",
           "StressLimits"]

@keywords
def ecm(fck: float) -> float:
    """Secant modulus of elasticity of concrete Ecm.

    Parameters
    ----------
    fck : float
        Characteristic cylinder strength [Pa].

    Returns
    -------
    float
        Ecm = 22 [(fck + 8 MPa) / 10]^0.3 GPa [Pa].

    References
    ----------
    EN 1992-1-1:2004, Table 3.1.

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa
    >>> round(keta.ec2.ecm(30 * MPa) / 1e9, 2)          # C30/37
    32.84
    >>> round(22 * ((30 + 8) / 10) ** 0.3, 2)            # the table's formula, by hand
    32.84
    """
    check_units("ec2.ecm", {"fck": STRENGTH}, {"fck": fck})
    return float(call("ec2_ecm", fck))

@keywords
def phi(t: float, t0: float, fck: float, *, rh: float = 70.0, h0: float = 0.3, cement: str = "N") -> float:
    """Creep coefficient phi(t, t0) of EN 1992-1-1 annex B.

    Parameters
    ----------
    t, t0 : float
        Age of the concrete and age at loading [days].
    fck : float
        Characteristic strength [Pa].
    rh : float
        Relative humidity of the environment [%].
    h0 : float
        Notional size 2 Ac / u [m].
    cement : {'S', 'N', 'R'}
        Cement class.

    Returns
    -------
    float
        phi(t, t0) [-].

    References
    ----------
    EN 1992-1-1:2004, annex B, eq. (B.1) to (B.8).

    Examples
    --------
    >>> import keta, math
    >>> from keta.units import MPa
    >>> round(keta.ec2.phi(10000, 28, 30 * MPa), 3)     # h0 = 300 mm, RH 70 %
    1.825
    >>> fcm = 38.0                                       # by hand, eq. (B.1) to (B.8), fcm > 35 MPa
    >>> a1, a2, a3 = (35 / fcm) ** 0.7, (35 / fcm) ** 0.2, (35 / fcm) ** 0.5
    >>> phi_rh = (1 + (1 - 0.70) / (0.1 * 300 ** (1 / 3)) * a1) * a2
    >>> beta_h = min(1.5 * (1 + (0.012 * 70) ** 18) * 300 + 250 * a3, 1500 * a3)
    >>> beta_c = ((10000 - 28) / (beta_h + 10000 - 28)) ** 0.3
    >>> round(phi_rh * 16.8 / math.sqrt(fcm) / (0.1 + 28 ** 0.2) * beta_c, 3)
    1.825
    """
    check_units("ec2.phi", {"fck": STRENGTH}, {"fck": fck})
    return float(call("ec2_phi", t, t0, fck, rh=rh, h0=h0, cement=cement))

@keywords
def shrinkage(t: float, fck: float, *, rh: float = 70.0, h0: float = 0.3, cement: str = "N", ts: float = 3.0,
              autogenous: bool = True) -> float:
    """Total shrinkage strain (drying from ts plus autogenous) at age t.

    Parameters
    ----------
    t : float
        Age [days].
    fck : float
        Characteristic strength [Pa].
    rh : float
        Relative humidity [%].
    h0 : float
        Notional size [m].
    cement : {'S', 'N', 'R'}
        Cement class.
    ts : float
        Age at the end of curing [days].
    autogenous : bool
        Include the autogenous strain.

    Returns
    -------
    float
        Strain, negative for a shortening [-].

    References
    ----------
    EN 1992-1-1:2004, 3.1.4 and annex B.2.

    Examples
    --------
    >>> import keta, math
    >>> from keta.units import MPa
    >>> round(keta.ec2.shrinkage(10000, 30 * MPa) * 1e6)   # micro-strain
    -316
    >>> eps_ca = 2.5 * (30 - 10) * 1e-6 * (1 - math.exp(-0.2 * 10000 ** 0.5))
    >>> round(keta.ec2.shrinkage(10000, 30 * MPa, ts=10000) * 1e6, 1), round(-eps_ca * 1e6, 1)   # autogenous alone
    (-50.0, -50.0)
    """
    check_units("ec2.shrinkage", {"fck": STRENGTH}, {"fck": fck})
    return float(call("ec2_shrinkage", t, fck, rh=rh, h0=h0, cement=cement, ts=ts, autogenous=autogenous))

@keywords
def nonlinear_creep_factor(sigma_c: float, fcm_t0: float) -> float:
    """The factor of the nonlinear creep above 0.45 fcm(t0).

    Parameters
    ----------
    sigma_c : float
        Concrete stress at loading [Pa] (its magnitude is used).
    fcm_t0 : float
        Mean strength at the age of loading [Pa].

    Returns
    -------
    float
        exp(1.5 (k_sigma - 0.45)), k_sigma = max(0.45, |sigma_c| / fcm(t0)) [-].

    References
    ----------
    EN 1992-1-1:2004, 3.1.4(4), eq. (3.7).

    Examples
    --------
    >>> import keta, math
    >>> from keta.units import MPa
    >>> round(keta.ec2.nonlinear_creep_factor(-24 * MPa, 40 * MPa), 6), round(math.exp(1.5 * (0.6 - 0.45)), 6)
    (1.252323, 1.252323)
    >>> keta.ec2.nonlinear_creep_factor(-10 * MPa, 40 * MPa)   # below 0.45 fcm: linear
    1.0
    """
    check_units("ec2.nonlinear_creep_factor", {"fcm_t0": STRENGTH}, {"fcm_t0": fcm_t0})
    return float(call("nonlinear_creep_factor", sigma_c, fcm_t0))

@keywords
def relaxation_ratio(t_hours: float, sigma_pi: float, fpk: float, *, cls: int = 2, rho1000: float = 2.5,
                     threshold: float | None = None, capped: bool = False) -> float:
    """The relaxation loss ratio d_sigma_pr / sigma_pi of a prestressing steel at t hours.

    Parameters
    ----------
    t_hours : float
        Time after tensioning [h].
    sigma_pi : float
        Initial stress [Pa] (any consistent unit: the ratio keeps it).
    fpk : float
        Characteristic tensile strength [Pa] (the unit of sigma_pi).
    cls : {1, 2, 3}
        Relaxation class.
    rho1000 : float
        Relaxation at 1000 h [%].
    threshold : float or None
        With ``capped``, the time beyond which the loss stays constant [h] (None: 5e5 h,
        the long-term value of 3.3.2(8)).
    capped : bool
        Apply the threshold.

    Returns
    -------
    float
        d_sigma_pr / sigma_pi [-].

    References
    ----------
    EN 1992-1-1:2004, 3.3.2(7), eq. (3.28) to (3.30).

    Examples
    --------
    >>> import keta, math
    >>> mu = 0.7                                          # sigma_pi = 0.7 fpk, class 2
    >>> by_hand = 0.66 * 2.5 * math.exp(9.1 * mu) * (5e5 / 1000) ** (0.75 * (1 - mu)) * 1e-5
    >>> round(keta.ec2.relaxation_ratio(5e5, 0.7, 1.0), 6), round(by_hand, 6)
    (0.039013, 0.039013)
    >>> keta.ec2.relaxation_ratio(1e6, 0.7, 1.0, capped=True) == keta.ec2.relaxation_ratio(5e5, 0.7, 1.0)
    True
    """
    if capped and threshold is None:
        threshold = 0.0
    return float(call("ec2_relaxation_ratio", t_hours, sigma_pi, fpk, cls=cls, rho1000=rho1000, seuil=threshold,
                      capped=capped))

@keywords
def deferred_loss(*, eps_cs: float, Ep: float, d_sigma_pr: float, Ecm: float, phi: float, sigma_c: float,  # noqa: N803
                  Ap: float, Ac: float, Ic: float, zcp: float) -> float:  # noqa: N803
    """The time-dependent loss of prestress of a tendon (creep, shrinkage, relaxation).

    Parameters
    ----------
    eps_cs : float
        Shrinkage strain (its magnitude is used) [-].
    Ep, Ecm : float
        Moduli of the tendon and of the concrete [Pa].
    d_sigma_pr : float
        Relaxation loss [Pa].
    phi : float
        Creep coefficient [-].
    sigma_c : float
        Concrete stress at the tendon under the quasi-permanent loads, compression positive [Pa].
    Ap, Ac : float
        Tendon and concrete areas [m^2].
    Ic : float
        Second moment of the concrete section [m^4].
    zcp : float
        Distance from the centroid to the tendon [m].

    Returns
    -------
    float
        The stress loss d_sigma_p,c+s+r [Pa].

    References
    ----------
    EN 1992-1-1:2004, 5.10.6(2), eq. (5.46).

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa, GPa
    >>> args = dict(eps_cs=-300e-6, Ep=195 * GPa, d_sigma_pr=60 * MPa, Ecm=35 * GPa, phi=2.0, sigma_c=8 * MPa,
    ...             Ap=3e-3, Ac=0.5, Ic=0.05, zcp=0.4)
    >>> num = 300e-6 * 195e9 + 0.8 * 60e6 + 195 / 35 * 2.0 * 8e6
    >>> den = 1 + 195 / 35 * 3e-3 / 0.5 * (1 + 0.5 * 0.4 ** 2 / 0.05) * (1 + 0.8 * 2.0)
    >>> round(keta.ec2.deferred_loss(**args) / 1e6, 4), round(num / den / 1e6, 4)
    (159.5812, 159.5812)
    """
    check_units("ec2.deferred_loss", {"Ep": MODULUS, "Ecm": MODULUS}, {"Ep": Ep, "Ecm": Ecm})
    return float(call("ec2_deferred_loss", eps_cs, Ep, d_sigma_pr, Ecm, phi, sigma_c, Ap, Ac, Ic, zcp))

@keywords
def nu(fck: float) -> float:
    """Strength reduction factor of concrete cracked in shear, nu.

    Parameters
    ----------
    fck : float
        Characteristic strength [Pa].

    Returns
    -------
    float
        nu = 0.6 (1 - fck / 250 MPa) [-].

    References
    ----------
    EN 1992-1-1:2004, 6.2.2(6), eq. (6.6N).

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa
    >>> keta.ec2.nu(30 * MPa), round(0.6 * (1 - 30 / 250), 12)
    (0.528, 0.528)
    """
    check_units("ec2.nu", {"fck": STRENGTH}, {"fck": fck})
    return float(call("nu_shear", fck))

@keywords
def vrd_c(*, bw: float, d: float, Asl: float, fck: float, gamma_c: float = 1.5, sigma_cp: float = 0.0,  # noqa: N803
          fcd: float = 0.0, din: bool = False) -> float:
    """Shear resistance of a member without shear reinforcement VRd,c.

    Parameters
    ----------
    bw : float
        Web width [m].
    d : float
        Effective depth [m].
    Asl : float
        Tensile reinforcement area [m^2].
    fck : float
        Characteristic strength [Pa].
    gamma_c : float
        Partial factor of concrete.
    sigma_cp : float
        Axial stress, compression positive [Pa].
    fcd : float
        Design strength [Pa], bounding sigma_cp at 0.2 fcd (0: no bound).
    din : bool
        The German national annex (DIN EN 1992-1-1/NA).

    Returns
    -------
    float
        VRd,c [N].

    References
    ----------
    EN 1992-1-1:2004, 6.2.2(1), eq. (6.2a) and (6.2b).

    Examples
    --------
    >>> import keta, math
    >>> from keta.units import MPa
    >>> bw, d, Asl, fck = 0.3, 0.5, 1.5e-3, 30.0
    >>> k = min(1 + math.sqrt(200 / 500), 2.0); rho = min(Asl / (bw * d), 0.02)
    >>> v = max(0.18 / 1.5 * k * (100 * rho * fck) ** (1 / 3), 0.035 * k ** 1.5 * math.sqrt(fck))
    >>> round(keta.ec2.vrd_c(bw=bw, d=d, Asl=Asl, fck=fck * MPa) / 1e3, 3), round(v * bw * d * 1e3, 3)
    (91.304, 91.304)
    """
    check_units("ec2.vrd_c", {"fck": STRENGTH}, {"fck": fck})
    return float(call("vrd_c", bw=bw, d=d, Asl=Asl, fck=fck, gamma_c=gamma_c, sigma_cp=sigma_cp, fcd=fcd, din=din))

@keywords
def vrd_max(*, bw: float, z: float, nu1: float, fcd: float, cot_theta: float, alpha_cw: float = 1.0) -> float:
    """Crushing resistance of the compression struts VRd,max.

    Parameters
    ----------
    bw : float
        Web width [m].
    z : float
        Lever arm [m].
    nu1 : float
        Strength reduction factor (``nu``) [-].
    fcd : float
        Design strength [Pa].
    cot_theta : float
        cot of the strut angle, 1 to 2.5.
    alpha_cw : float
        Coefficient of the stress state of the compression chord.

    Returns
    -------
    float
        VRd,max = alpha_cw bw z nu1 fcd / (cot + tan) [N].

    References
    ----------
    EN 1992-1-1:2004, 6.2.3(3), eq. (6.9).

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa
    >>> round(keta.ec2.vrd_max(bw=0.3, z=0.45, nu1=0.528, fcd=20 * MPa, cot_theta=2.0) / 1e3, 3)
    570.24
    >>> round(0.3 * 0.45 * 0.528 * 20e6 / (2.0 + 0.5) / 1e3, 3)
    570.24
    """
    check_units("ec2.vrd_max", {"fcd": STRENGTH}, {"fcd": fcd})
    return float(call("vrd_max", bw, z, nu1, fcd, cot_theta, alpha_cw=alpha_cw))

@keywords
def asw_s(*, VEd: float, z: float, fywd: float, cot_theta: float) -> float:  # noqa: N803
    """The shear reinforcement required, Asw / s.

    Parameters
    ----------
    VEd : float
        Design shear force [N].
    z : float
        Lever arm [m].
    fywd : float
        Design yield strength of the stirrups [Pa].
    cot_theta : float
        cot of the strut angle.

    Returns
    -------
    float
        Asw / s = VEd / (z fywd cot(theta)) [m^2/m].

    References
    ----------
    EN 1992-1-1:2004, 6.2.3(3), eq. (6.8).

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa, kN
    >>> round(keta.ec2.asw_s(VEd=400 * kN, z=0.45, fywd=435 * MPa, cot_theta=2.0) * 1e4, 4)   # cm2/m
    10.2171
    >>> round(400e3 / (0.45 * 435e6 * 2.0) * 1e4, 4)
    10.2171
    """
    check_units("ec2.asw_s", {"fywd": STRENGTH}, {"fywd": fywd})
    return float(call("asw_s", VEd, z, fywd, cot_theta))

@keywords
def asw_min_s(*, fck: float, fyk: float, bw: float, alpha: float = math.pi / 2) -> float:
    """The minimum shear reinforcement, Asw / s.

    Parameters
    ----------
    fck : float
        Characteristic strength of the concrete [Pa].
    fyk : float
        Characteristic yield strength of the stirrups [Pa].
    bw : float
        Web width [m].
    alpha : float
        Angle of the stirrups to the axis [rad].

    Returns
    -------
    float
        Asw / s = 0.08 sqrt(fck) / fyk bw sin(alpha) [m^2/m] (fck, fyk in MPa in the formula).

    References
    ----------
    EN 1992-1-1:2004, 9.2.2(5), eq. (9.4) and (9.5N).

    Examples
    --------
    >>> import keta, math
    >>> from keta.units import MPa
    >>> round(keta.ec2.asw_min_s(fck=30 * MPa, fyk=500 * MPa, bw=0.3) * 1e4, 4), round(0.08 * math.sqrt(30) / 500 * 0.3 * 1e4, 4)
    (2.6291, 2.6291)
    """
    check_units("ec2.asw_min_s", {"fck": STRENGTH, "fyk": STRENGTH}, {"fck": fck, "fyk": fyk})
    return float(call("asw_min_s", fck, fyk, bw, alpha=alpha))

@dataclasses.dataclass(frozen=True)
class TorsionReinforcement:
    """The torsion reinforcement of a thin-walled box.

    Attributes
    ----------
    Ak : float
        Area enclosed by the centre-line of the walls [m^2].
    uk : float
        Its perimeter [m].
    asw_s : float
        Stirrups Asw / s [m^2/m].
    asl : float
        Longitudinal reinforcement Asl [m^2] (eq. 6.28).
    TRd_max : float
        Crushing torque TRd,max [N m] (eq. 6.30; 0 without fcd and nu).
    """

    Ak: float  # noqa: N815
    uk: float
    asw_s: float
    asl: float
    TRd_max: float  # noqa: N815

@keywords
def torsion_reinforcement(*, TEd: float, b: float, h: float, tef: float, fyd: float, cot_theta: float = 1.0,  # noqa: N803
                          nu: float = 0.0, fcd: float = 0.0) -> TorsionReinforcement:
    """The torsion reinforcement of a thin-walled box section.

    Parameters
    ----------
    TEd : float
        Design torque [N m].
    b, h : float
        Outer dimensions [m].
    tef : float
        Effective wall thickness [m].
    fyd : float
        Design yield strength of the reinforcement [Pa].
    cot_theta : float
        cot of the strut angle.
    nu, fcd : float
        For TRd,max: the reduction factor and the design strength [Pa] (0: not computed).

    Returns
    -------
    TorsionReinforcement

    References
    ----------
    EN 1992-1-1:2004, 6.3.2, eq. (6.26) to (6.30).

    Examples
    --------
    >>> import keta, math
    >>> from keta.units import MPa, kN
    >>> r = keta.ec2.torsion_reinforcement(TEd=100 * kN, b=0.5, h=0.8, tef=0.12, fyd=435 * MPa, nu=0.528,
    ...                                    fcd=20 * MPa)
    >>> Ak = (0.5 - 0.12) * (0.8 - 0.12)
    >>> round(r.Ak, 4), round(Ak, 4), round(r.asw_s * 1e4, 4), round(100e3 / (2 * Ak * 435e6) * 1e4, 4)
    (0.2584, 0.2584, 4.4482, 4.4482)
    >>> round(r.TRd_max / 1e3, 2), round(2 * 0.528 * 20e6 * Ak * 0.12 * math.sin(math.pi / 4) ** 2 * 2 / 2 / 1e3, 2)
    (327.44, 327.44)
    """
    check_units("ec2.torsion_reinforcement", {"fyd": STRENGTH, "fcd": STRENGTH}, {"fyd": fyd, "fcd": fcd})
    d = call("torsion_reinforcement", TEd=TEd, b=b, h=h, tef=tef, fyd=fyd, cot_theta=cot_theta, nu=nu, fcd=fcd)
    return TorsionReinforcement(float(d["Ak"]), float(d["uk"]), float(d["asw_s"]), float(d["asl"]),
                                float(d["TRd_max"]))

@dataclasses.dataclass(frozen=True)
class Punching:
    """Punching shear at the basic control perimeter.

    Attributes
    ----------
    u1 : float
        The basic control perimeter [m].
    vRd_c : float
        The punching resistance without shear reinforcement [Pa] (eq. 6.47).
    vEd : float
        The design shear stress beta VEd / (u1 d) [Pa].
    """

    u1: float
    vRd_c: float  # noqa: N815
    vEd: float  # noqa: N815

@keywords
def punching(*, VEd: float, a: float, b: float, d: float, rho_ly: float, rho_lz: float, fck: float,  # noqa: N803
             beta: float = 1.0, gamma_c: float = 1.5, sigma_cp: float = 0.0) -> Punching:
    """Punching shear at the basic control perimeter of an interior a x b column.

    Parameters
    ----------
    VEd : float
        Design shear force [N].
    a, b : float
        Column dimensions [m].
    d : float
        Mean effective depth of the slab [m].
    rho_ly, rho_lz : float
        Reinforcement ratios in the two directions [-].
    fck : float
        Characteristic strength [Pa].
    beta : float
        Eccentricity factor (6.4.3(3)).
    gamma_c : float
        Partial factor of concrete.
    sigma_cp : float
        Mean normal stress, compression positive [Pa].

    Returns
    -------
    Punching

    References
    ----------
    EN 1992-1-1:2004, 6.4.2, 6.4.3 and 6.4.4, eq. (6.38) and (6.47).

    Examples
    --------
    >>> import keta, math
    >>> from keta.units import MPa, kN
    >>> p = keta.ec2.punching(VEd=1000 * kN, a=0.4, b=0.4, d=0.25, rho_ly=0.01, rho_lz=0.01, fck=30 * MPa)
    >>> round(p.u1, 6), round(2 * (0.4 + 0.4) + 4 * math.pi * 0.25, 6)
    (4.741593, 4.741593)
    >>> k = min(1 + math.sqrt(200 / 250), 2.0)
    >>> v = max(0.18 / 1.5 * k * (100 * 0.01 * 30) ** (1 / 3), 0.035 * k ** 1.5 * math.sqrt(30))
    >>> round(p.vRd_c / 1e6, 4), round(v, 4), round(p.vEd / 1e6, 4), round(1e6 / (p.u1 * 0.25) / 1e6, 4)
    (0.7064, 0.7064, 0.8436, 0.8436)
    """
    check_units("ec2.punching", {"fck": STRENGTH}, {"fck": fck})
    r = call("punching", VEd=VEd, a=a, b=b, d=d, rho_ly=rho_ly, rho_lz=rho_lz, fck=fck, beta=beta, gamma_c=gamma_c,
             sigma_cp=sigma_cp)
    return Punching(float(r["u1"]), float(r["vRd_c"]), float(r["vEd"]))

@keywords
def brittle_failure_steel(M_rep: float, z: float, fyk: float, *, Ap: float = 0.0, fptk: float = 0.0) -> float:  # noqa: N803
    """The minimum reinforcement against brittle failure of a prestressed member.

    Parameters
    ----------
    M_rep : float
        Cracking moment of the section without prestress [N m].
    z : float
        Lever arm [m].
    fyk : float
        Characteristic yield strength [Pa].
    Ap, fptk : float
        Bonded tendons counted: their area [m^2] and tensile strength [Pa].

    Returns
    -------
    float
        As,min = M_rep / (z fyk), or (M_rep / z - Ap min(0.4 fptk, 500 MPa)) / fyk with tendons, not below 0 [m^2].

    References
    ----------
    EN 1992-2:2005, 6.1(110), Expr. (6.101a) and (6.101b).

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa
    >>> round(keta.ec2.brittle_failure_steel(500e3, 0.9, 500 * MPa) * 1e4, 4), round(500e3 / (0.9 * 500e6) * 1e4, 4)
    (11.1111, 11.1111)
    >>> round(keta.ec2.brittle_failure_steel(500e3, 0.9, 500 * MPa, Ap=5e-4, fptk=1860 * MPa) * 1e4, 4)
    6.1111
    >>> round((500e3 / 0.9 - 5e-4 * 500e6) / 500e6 * 1e4, 4)
    6.1111
    """
    check_units("ec2.brittle_failure_steel", {"fyk": STRENGTH, "fptk": STRENGTH}, {"fyk": fyk, "fptk": fptk})
    return float(call("brittle_failure_steel", M_rep, z, fyk, Ap=Ap, fptk=fptk))

@dataclasses.dataclass(frozen=True)
class CrackWidth:
    """A crack width and its terms (EN 1992-1-1 7.3.4).

    Attributes
    ----------
    wk : float
        The crack width [m].
    s_r_max : float
        The maximum crack spacing [m] (eq. 7.11, or 7.14 when the bars are widely spaced).
    d_eps : float
        eps_sm - eps_cm (eq. 7.9) [-].
    sigma_s : float
        The steel stress of the cracked section [Pa].
    rho_p_eff : float
        The effective reinforcement ratio (eq. 7.10).
    Ac_eff, As, Ap : float
        The effective tension area and the reinforcement areas [m^2].
    xi1 : float
        The bond ratio of the tendons.
    h, d, x, hc_ef : float
        The section's depth, effective depth, neutral axis and effective height [m] (0 when given by terms).
    wide_spacing : bool
        Whether eq. 7.14 applies.
    """

    wk: float
    s_r_max: float
    d_eps: float
    sigma_s: float
    rho_p_eff: float
    Ac_eff: float  # noqa: N815
    As: float  # noqa: N815
    Ap: float  # noqa: N815
    xi1: float
    h: float
    d: float
    x: float
    hc_ef: float
    wide_spacing: bool

def crack_width_of(d: dict) -> CrackWidth:  # type: ignore[type-arg]
    return CrackWidth(float(d["wk"]), float(d["s_r_max"]), float(d["d_eps"]), float(d["sigma_s"]),
                      float(d["rho_p_eff"]), float(d["Ac_eff"]), float(d["As"]), float(d["Ap"]), float(d["xi1"]),
                      float(d["h"]), float(d["d"]), float(d["x"]), float(d["hc_ef"]), bool(d["wide_spacing"]))

@keywords
def crack_width(*, sigma_s: float, As: float, Ap: float, Ac_eff: float, h_minus_x: float, Es: float,  # noqa: N803
                fct_eff: float, alpha_e: float, cover: float = 0.03, bar_dia: float = 0.016, spacing: float = 0.0,
                k1: float = 0.8, k2: float = 0.5, k3: float = 3.4, k4: float = 0.425, kt: float = 0.6, xi: float = 0.0,
                tendon_dia: float = 0.0, xi1_squared: bool = False) -> CrackWidth:
    """The crack width from its terms.

    Parameters
    ----------
    sigma_s : float
        The steel stress of the cracked section [Pa].
    As, Ap : float
        The bars and the bonded tendons within Ac_eff [m^2].
    Ac_eff : float
        The effective tension area [m^2].
    h_minus_x : float
        The stretched depth [m] (read by eq. 7.14).
    Es : float
        The modulus of the bars [Pa].
    fct_eff : float
        The effective tensile strength [Pa].
    alpha_e : float
        Es / Ecm.
    cover, bar_dia, spacing : float
        [m] (spacing 0: not widely spaced).
    k1, k2, k3, k4, kt : float
        The coefficients of eq. 7.9 and 7.11.
    xi : float
        The bond ratio of the tendons (Table 6.2), tendon_dia [m]; ``xi1_squared`` counts xi1^2 in eq. 7.10.

    Returns
    -------
    CrackWidth

    References
    ----------
    EN 1992-1-1:2004, 7.3.4, Expr. (7.5), (7.8) to (7.14).

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa, GPa
    >>> w = keta.ec2.crack_width(sigma_s=200 * MPa, As=1e-3, Ap=0.0, Ac_eff=0.03, h_minus_x=0.4, Es=200 * GPa,
    ...                          fct_eff=2.9 * MPa, alpha_e=6.0)
    >>> rho = 1e-3 / 0.03
    >>> d_eps = max((200e6 - 0.6 * 2.9e6 / rho * (1 + 6.0 * rho)) / 200e9, 0.6 * 200e6 / 200e9)
    >>> sr = 3.4 * 0.03 + 0.8 * 0.5 * 0.425 * 0.016 / rho
    >>> round(w.wk * 1e3, 5), round(sr * d_eps * 1e3, 5)
    (0.1261, 0.1261)
    """
    check_units("ec2.crack_width", {"Es": MODULUS, "fct_eff": STRENGTH}, {"Es": Es, "fct_eff": fct_eff})
    return crack_width_of(call("crack_width_chain", sigma_s, As, Ap, Ac_eff, h_minus_x, Es, fct_eff, alpha_e, cover=cover,
                               bar_dia=bar_dia, spacing=spacing, k1=k1, k2=k2, k3=k3, k4=k4, kt=kt, xi=xi,
                               tendon_dia=tendon_dia, xi1_squared=xi1_squared))

@dataclasses.dataclass(frozen=True)
class StressLimits:
    """The stress limits of the serviceability checks [Pa].

    Attributes
    ----------
    concrete_characteristic : float
        k1 fck (characteristic combination, longitudinal cracks).
    concrete_quasi_permanent : float
        k2 fck (quasi-permanent combination, linear creep).
    bar : float
        k3 fyk.
    bar_imposed : float
        k4 fyk (stresses from an imposed deformation).
    tendon : float
        k5 fpk.
    """

    concrete_characteristic: float
    concrete_quasi_permanent: float
    bar: float
    bar_imposed: float
    tendon: float

@keywords
def stress_limits(fck: float, fyk: float, fpk: float, *, k1: float = 0.6, k2: float = 0.45, k3: float = 0.8,
                  k4: float = 1.0, k5: float = 0.75) -> StressLimits:
    """Stress limits of the serviceability checks.

    Parameters
    ----------
    fck, fyk, fpk : float
        Strengths of the concrete, the bars and the tendons [Pa].
    k1, k2, k3, k4, k5 : float
        The factors (the recommended values by default).

    Returns
    -------
    StressLimits

    References
    ----------
    EN 1992-1-1:2004, 7.2(2) to 7.2(5).

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa
    >>> s = keta.ec2.stress_limits(30 * MPa, 500 * MPa, 1860 * MPa)
    >>> s.concrete_characteristic / 1e6, s.concrete_quasi_permanent / 1e6, s.bar / 1e6, s.tendon / 1e6
    (18.0, 13.5, 400.0, 1395.0)
    """
    check_units("ec2.stress_limits", {"fck": STRENGTH, "fyk": STRENGTH, "fpk": STRENGTH},
                {"fck": fck, "fyk": fyk, "fpk": fpk})
    d = call("stress_limits", fck, fyk, fpk, k1=k1, k2=k2, k3=k3, k4=k4, k5=k5)
    return StressLimits(float(d["concrete_characteristic"]), float(d["concrete_quasi_permanent"]), float(d["bar"]),
                        float(d["bar_imposed"]), float(d["tendon"]))

@keywords
def bilinear_concrete(fck: float, fcd: float) -> ParabolaRectangleLaw:
    """The bilinear stress-strain relation of concrete for the section design, as a law.

    A line to fcd at eps_c3, then a plateau to eps_cu3 (Table 3.1 for fck):
    the parabola-rectangle of exponent 1, to give the fiber and polygonal
    sections of ``keta.rc``.

    Parameters
    ----------
    fck : float
        Characteristic strength [Pa] (selects eps_c3, eps_cu3).
    fcd : float
        Design strength [Pa].

    Returns
    -------
    keta.params.ParabolaRectangleLaw
        ``ParabolaRectangleLaw(fcd, eps_c2=eps_c3, eps_cu2=eps_cu3, n=1)``.

    References
    ----------
    EN 1992-1-1:2004, 3.1.7(2), Figure 3.4 and Table 3.1.

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa
    >>> law = keta.ec2.bilinear_concrete(30 * MPa, 20 * MPa)
    >>> law.kind, law.eps_c2, law.eps_cu2, law.n
    ('concrete_pr', 0.00175, 0.0035, 1.0)
    """
    check_units("ec2.bilinear_concrete", {"fck": STRENGTH, "fcd": STRENGTH}, {"fck": fck, "fcd": fcd})
    d = dict(call("bilinear_concrete", fck, fcd))
    if d.pop("kind") != "concrete_pr":  # pragma: no cover - the kernel's law
        raise ModelError("ec2.bilinear_concrete: the kernel returned another kind of law")
    return ParabolaRectangleLaw(fcd=float(d["fcd"]), eps_c2=float(d["eps_c2"]), eps_cu2=float(d["eps_cu2"]),
                                n=float(d["n"]))
