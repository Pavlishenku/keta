"""Fire: the nominal fire curves of EN 1991-1-2, the heating of steel members (EN 1993-1-2) and the
reduction factors and thermal strains of steel, concrete and reinforcement at elevated
temperature (EN 1993-1-2, EN 1992-1-2).

The thermo-mechanical analysis of a structure is ``m.fire``. Temperatures in degrees Celsius.
"""

from __future__ import annotations

from collections.abc import Sequence

from keta._enums import Aggregate, FireCurve, Forming, RebarClass, coerce
from keta._guard import keywords
from keta._norms import call
from keta.errors import ModelError

__all__ = ["gas_temperature", "steel_temperature_unprotected", "steel_temperature_protected", "steel_ky",
           "steel_kp", "steel_ke", "steel_critical_temperature", "concrete_kc", "concrete_eps_c1",
           "concrete_eps_cu1", "concrete_thermal_strain", "rebar_ks", "rebar_kE", "rebar_thermal_strain"]

def _curve(curve: FireCurve | str, where: str) -> str:
    c = coerce(FireCurve, curve, where).value
    if c == FireCurve.TABLE.value:
        raise ModelError(f"{where}: a user table is not a curve here; give a nominal curve")
    return c

@keywords
def gas_temperature(curve: FireCurve | str, t: float, *, table: Sequence[tuple[float, float]] | None = None) -> float:
    """The gas temperature of a fire curve.

    Parameters
    ----------
    curve : keta.kinds.FireCurve or str
        ``ISO834``: 20 + 345 log10(8 t + 1); ``EXTERNAL``: 660 (1 - 0.687 e^-0.32t - 0.313 e^-3.8t) + 20;
        ``HYDROCARBON``: 1080 (1 - 0.325 e^-0.167t - 0.675 e^-2.5t) + 20; ``HCM``: the increased
        hydrocarbon curve (1300 degC plateau); ``TABLE``: the user ``table``.
    t : float
        The time [min].
    table : sequence of (t [min], theta [degC]), optional
        The points of a ``TABLE`` curve, interpolated linearly.

    Returns
    -------
    float
        theta_g [degC].

    References
    ----------
    EN 1991-1-2:2002, 3.2.1 to 3.2.3, Expressions (3.4) to (3.6); arrêté du 22 mars 2004 (HCM curve).

    Examples
    --------
    >>> import keta, math
    >>> round(keta.fire.gas_temperature("iso834", 30), 6), round(20 + 345 * math.log10(8 * 30 + 1), 6)
    (841.79588, 841.79588)
    >>> h = 1080 * (1 - 0.325 * math.exp(-0.167 * 30) - 0.675 * math.exp(-2.5 * 30)) + 20
    >>> round(keta.fire.gas_temperature("hydrocarbon", 30), 6), round(h, 6)
    (1097.658513, 1097.658513)
    >>> keta.fire.gas_temperature("table", 30, table=[(0, 20), (60, 1020)])
    520.0
    """
    c = coerce(FireCurve, curve, "fire.gas_temperature curve").value
    if (c == FireCurve.TABLE.value) != (table is not None):
        raise ModelError("fire.gas_temperature: a table is given with curve 'table', and only then")
    rows = [(float(a), float(b)) for a, b in (table or [])]
    return float(call("fire_gas_temperature", c, t, rows))

@keywords
def steel_temperature_unprotected(curve: FireCurve | str, am_v: float, *, ksh: float = 1.0, duration: float = 60.0,
                                  dt: float = 5.0) -> list[tuple[float, float]]:
    """The temperature history of an unprotected steel member, by the incremental method.

    Each step: d theta = ksh (Am/V) / (c_a rho_a) h_net dt, h_net = 25 (theta_g - theta) +
    5.67e-8 x 0.7 ((theta_g + 273)^4 - (theta + 273)^4) (alpha_c = 50 for the hydrocarbon curves),
    theta_g at the end of the step, c_a(theta) of EN 1993-1-2 3.4.1.2, rho_a = 7850 kg/m^3.

    Parameters
    ----------
    curve : keta.kinds.FireCurve or str
        A nominal curve.
    am_v : float
        The section factor Am / V [1/m].
    ksh : float
        The shadow factor [-].
    duration : float
        [min].
    dt : float
        The time step (5 s at most) [s].

    Returns
    -------
    list of (t [s], theta [degC])
        From 20 degC at t = 0.

    References
    ----------
    EN 1993-1-2:2005, 4.2.5.1, Expression (4.25); EN 1991-1-2:2002, 3.1, Expression (3.1).

    Examples
    --------
    >>> import keta, math
    >>> h = keta.fire.steel_temperature_unprotected("iso834", 200.0)
    >>> tg = 20 + 345 * math.log10(8 * 5 / 60 + 1)                        # the first step
    >>> hnet = 25 * (tg - 20) + 5.67e-8 * 0.7 * ((tg + 273) ** 4 - 293.0 ** 4)
    >>> ca = 425 + 0.773 * 20 - 1.69e-3 * 20 ** 2 + 2.22e-6 * 20 ** 3
    >>> h[1][0], round(h[1][1], 9), round(20 + 200.0 / (ca * 7850) * hnet * 5, 9)
    (5.0, 20.683884525, 20.683884525)
    >>> h[-1][0], h[-1][1] < keta.fire.gas_temperature("iso834", 60)    # it lags the gas
    (3600.0, True)
    """
    th = call("steel_temperature_unprotected", _curve(curve, "fire.steel_temperature_unprotected curve"), am_v, ksh,
              duration, dt)
    return [(i * float(dt), float(v)) for i, v in enumerate(th)]

@keywords
def steel_temperature_protected(curve: FireCurve | str, ap_v: float, *, dp: float, lambda_p: float, rho_p: float,
                                cp_p: float, duration: float = 60.0, dt: float = 5.0) -> list[tuple[float, float]]:
    """The temperature history of a steel member with a fire protection, by the incremental method.

    Each step: d theta = lambda_p (Ap/V) / (dp c_a rho_a) (theta_g - theta) / (1 + phi / 3) dt -
    (e^(phi/10) - 1) d theta_g, phi = c_p rho_p / (c_a rho_a) dp Ap/V; no cooling while the gas heats.

    Parameters
    ----------
    curve : keta.kinds.FireCurve or str
        A nominal curve.
    ap_v : float
        The section factor Ap / V of the protected member [1/m].
    dp : float
        The thickness of the protection [m].
    lambda_p : float
        Its thermal conductivity [W/(m K)].
    rho_p : float
        Its density [kg/m^3].
    cp_p : float
        Its specific heat [J/(kg K)].
    duration : float
        [min].
    dt : float
        The time step (30 s at most) [s].

    Returns
    -------
    list of (t [s], theta [degC])

    References
    ----------
    EN 1993-1-2:2005, 4.2.5.2, Expression (4.27).

    Examples
    --------
    >>> import keta, math
    >>> h = keta.fire.steel_temperature_protected("iso834", 200.0, dp=0.02, lambda_p=0.1, rho_p=500.0, cp_p=1000.0)
    >>> ca = 425 + 0.773 * 20 - 1.69e-3 * 20 ** 2 + 2.22e-6 * 20 ** 3
    >>> phi = 1000.0 * 500.0 / (ca * 7850) * 0.02 * 200.0
    >>> tg = 20 + 345 * math.log10(8 * 5 / 60 + 1)
    >>> d = 0.1 * 200.0 / (0.02 * ca * 7850) * (tg - 20) / (1 + phi / 3) * 5 - (math.exp(phi / 10) - 1) * (tg - 20)
    >>> d < 0, h[1][1]                   # the first step would cool: held at 20 degC
    (True, 20.0)
    >>> round(h[-1][1], 6)
    418.518957
    """
    th = call("steel_temperature_protected", _curve(curve, "fire.steel_temperature_protected curve"), ap_v, dp,
              lambda_p, rho_p, cp_p, duration, dt)
    return [(i * float(dt), float(v)) for i, v in enumerate(th)]

@keywords
def steel_ky(theta: float) -> float:
    """The reduction factor of the effective yield strength of carbon steel.

    Parameters
    ----------
    theta : float
        The steel temperature [degC].

    Returns
    -------
    float
        k_y,theta = f_y,theta / f_y [-], interpolated linearly in Table 3.1.

    References
    ----------
    EN 1993-1-2:2005, 3.2.1, Table 3.1.

    Examples
    --------
    >>> import keta
    >>> keta.fire.steel_ky(400), keta.fire.steel_ky(500), keta.fire.steel_ky(450), (1.0 + 0.78) / 2
    (1.0, 0.78, 0.89, 0.89)
    """
    return float(call("steel_ky", theta))

@keywords
def steel_kp(theta: float) -> float:
    """The reduction factor of the proportional limit of carbon steel.

    Parameters
    ----------
    theta : float
        [degC].

    Returns
    -------
    float
        k_p,theta [-] (Table 3.1).

    References
    ----------
    EN 1993-1-2:2005, 3.2.1, Table 3.1.

    Examples
    --------
    >>> import keta
    >>> keta.fire.steel_kp(500), keta.fire.steel_kp(100)
    (0.36, 1.0)
    """
    return float(call("steel_kp", theta))

@keywords
def steel_ke(theta: float) -> float:
    """The reduction factor of the elastic modulus of carbon steel.

    Parameters
    ----------
    theta : float
        [degC].

    Returns
    -------
    float
        k_E,theta [-] (Table 3.1).

    References
    ----------
    EN 1993-1-2:2005, 3.2.1, Table 3.1.

    Examples
    --------
    >>> import keta
    >>> keta.fire.steel_ke(500), keta.fire.steel_ke(600)
    (0.6, 0.31)
    """
    return float(call("steel_ke", theta))

@keywords
def steel_critical_temperature(mu0: float) -> float:
    """The critical temperature of a steel member.

    Parameters
    ----------
    mu0 : float
        The degree of utilisation at time 0 [-].

    Returns
    -------
    float
        theta_a,cr = 39.19 ln(1 / (0.9674 mu0^3.833) - 1) + 482 [degC].

    References
    ----------
    EN 1993-1-2:2005, 4.2.4, Expression (4.22).

    Examples
    --------
    >>> import keta, math
    >>> round(keta.fire.steel_critical_temperature(0.5), 6)
    584.665256
    >>> round(39.19 * math.log(1 / (0.9674 * 0.5 ** 3.833) - 1) + 482, 6)
    584.665256
    """
    return float(call("steel_critical_temperature", mu0))

@keywords
def concrete_kc(theta: float, *, aggregate: Aggregate | str = Aggregate.SILICEOUS) -> float:
    """The reduction factor of the compressive strength of normal-weight concrete.

    Parameters
    ----------
    theta : float
        [degC].
    aggregate : keta.kinds.Aggregate or str

    Returns
    -------
    float
        k_c(theta) = f_c,theta / f_ck [-], interpolated in Table 3.1.

    References
    ----------
    EN 1992-1-2:2004, 3.2.2.1, Table 3.1.

    Examples
    --------
    >>> import keta
    >>> keta.fire.concrete_kc(500), keta.fire.concrete_kc(500, aggregate="calcareous")
    (0.6, 0.74)
    """
    return float(call("concrete_kc", theta, coerce(Aggregate, aggregate, "fire.concrete_kc aggregate").value))

@keywords
def concrete_eps_c1(theta: float) -> float:
    """The strain at the peak stress of concrete at elevated temperature.

    Parameters
    ----------
    theta : float
        [degC].

    Returns
    -------
    float
        eps_c1,theta [-] (Table 3.1).

    References
    ----------
    EN 1992-1-2:2004, 3.2.2.1, Table 3.1.

    Examples
    --------
    >>> import keta
    >>> keta.fire.concrete_eps_c1(20), keta.fire.concrete_eps_c1(400), keta.fire.concrete_eps_c1(600)
    (0.0025, 0.01, 0.025)
    """
    return float(call("concrete_eps_c1", theta))

@keywords
def concrete_eps_cu1(theta: float) -> float:
    """The ultimate strain of concrete at elevated temperature.

    Parameters
    ----------
    theta : float
        [degC].

    Returns
    -------
    float
        eps_cu1,theta [-] (Table 3.1).

    References
    ----------
    EN 1992-1-2:2004, 3.2.2.1, Table 3.1.

    Examples
    --------
    >>> import keta
    >>> keta.fire.concrete_eps_cu1(20), keta.fire.concrete_eps_cu1(400)
    (0.02, 0.03)
    """
    return float(call("concrete_eps_cu1", theta))

@keywords
def concrete_thermal_strain(theta: float, *, aggregate: Aggregate | str = Aggregate.SILICEOUS) -> float:
    """The thermal strain of concrete.

    Parameters
    ----------
    theta : float
        [degC].
    aggregate : keta.kinds.Aggregate or str
        Siliceous: -1.8e-4 + 9e-6 theta + 2.3e-11 theta^3 up to 700 degC, 14e-3 beyond;
        calcareous: -1.2e-4 + 6e-6 theta + 1.4e-11 theta^3 up to 805 degC, 12e-3 beyond.

    Returns
    -------
    float
        eps_c,th [-].

    References
    ----------
    EN 1992-1-2:2004, 3.3.1(1), Expressions (3.3) and (3.4).

    Examples
    --------
    >>> import keta
    >>> round(keta.fire.concrete_thermal_strain(400), 12), round(-1.8e-4 + 9e-6 * 400 + 2.3e-11 * 400 ** 3, 12)
    (0.004892, 0.004892)
    """
    return float(call("concrete_thermal_strain", theta,
                      coerce(Aggregate, aggregate, "fire.concrete_thermal_strain aggregate").value))

@keywords
def rebar_ks(theta: float, *, cls: RebarClass | str = RebarClass.N, forming: Forming | str = Forming.COLD) -> float:
    """The reduction factor of the characteristic strength of reinforcing steel (tension).

    Parameters
    ----------
    theta : float
        [degC].
    cls : keta.kinds.RebarClass or str
        ``N`` (Table 3.2a) or ``X`` (Table 3.2b).
    forming : keta.kinds.Forming or str
        ``HOT`` (hot rolled) or ``COLD`` (cold worked).

    Returns
    -------
    float
        k_s(theta) = f_sy,theta / f_yk [-].

    References
    ----------
    EN 1992-1-2:2004, 3.2.3, Tables 3.2a and 3.2b.

    Examples
    --------
    >>> import keta
    >>> keta.fire.rebar_ks(500), keta.fire.rebar_ks(500, forming="hot"), keta.fire.rebar_ks(500, cls="X")
    (0.67, 0.78, 0.7)
    """
    return float(call("rebar_ks", theta, coerce(RebarClass, cls, "fire.rebar_ks cls").value,
                      coerce(Forming, forming, "fire.rebar_ks forming").value))

@keywords
def rebar_kE(theta: float, *, cls: RebarClass | str = RebarClass.N, forming: Forming | str = Forming.COLD) -> float:  # noqa: N802
    """The reduction factor of the modulus of reinforcing steel.

    Parameters
    ----------
    theta : float
        [degC].
    cls : keta.kinds.RebarClass or str
    forming : keta.kinds.Forming or str

    Returns
    -------
    float
        E_s,theta / E_s [-].

    References
    ----------
    EN 1992-1-2:2004, 3.2.3, Table 3.2a.

    Examples
    --------
    >>> import keta
    >>> keta.fire.rebar_kE(400), keta.fire.rebar_kE(400, forming="hot")
    (0.56, 0.7)
    """
    return float(call("rebar_kE", theta, coerce(RebarClass, cls, "fire.rebar_kE cls").value,
                      coerce(Forming, forming, "fire.rebar_kE forming").value))

@keywords
def rebar_thermal_strain(theta: float) -> float:
    """The thermal strain of reinforcing steel.

    Parameters
    ----------
    theta : float
        [degC].

    Returns
    -------
    float
        -2.416e-4 + 1.2e-5 theta + 0.4e-8 theta^2 up to 750 degC, 11e-3 to 860 degC,
        -6.2e-3 + 2e-5 theta beyond [-].

    References
    ----------
    EN 1992-1-2:2004, 3.3.1(2), Expression (3.5).

    Examples
    --------
    >>> import keta
    >>> round(keta.fire.rebar_thermal_strain(400), 12), round(-2.416e-4 + 1.2e-5 * 400 + 0.4e-8 * 400 ** 2, 12)
    (0.0051984, 0.0051984)
    """
    return float(call("rebar_thermal_strain", theta))
