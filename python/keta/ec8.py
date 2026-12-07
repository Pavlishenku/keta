"""EN 1998-1 (earthquake): the elastic and design response spectra."""

from __future__ import annotations

from collections.abc import Sequence

from keta._guard import keywords
from keta._norms import call

__all__ = ["spectrum"]

@keywords
def spectrum(ag: float, *, S: float = 1.0, TB: float = 0.15, TC: float = 0.4, TD: float = 2.0,  # noqa: N803
             q: float | None = None, zeta: float = 0.05, beta: float = 0.2, plateau: float = 2.5,
             periods: Sequence[float] | None = None) -> list[tuple[float, float]]:
    """Response spectrum of EN 1998-1 as a table [(T, Sa)].

    Parameters
    ----------
    ag : float
        Design ground acceleration [m/s^2].
    S, TB, TC, TD : float
        Soil factor and corner periods [s].
    q : float or None
        Behaviour factor: the design spectrum (eq. 3.13 to 3.16); None: elastic.
    zeta : float
        Damping ratio of the elastic spectrum (correction eta).
    beta : float
        Lower bound factor of the design spectrum.
    plateau : float
        Plateau amplification (3.0 for the vertical spectrum).
    periods : sequence of float or None
        Periods of the table [s] (None: 0 to 4 s by 0.01 s plus TB, TC, TD).

    Returns
    -------
    list of (float, float)
        (T [s], Sa [m/s^2]), the ``spectrum`` of ``m.dynamics.response_spectrum``.

    References
    ----------
    EN 1998-1:2004, 3.2.2.2, eq. (3.2) to (3.5); 3.2.2.5, eq. (3.13) to (3.16).

    Examples
    --------
    >>> import keta, math
    >>> ag, S, TB, TC, TD = 2.0, 1.2, 0.15, 0.5, 2.0
    >>> eta = math.sqrt(10 / (5 + 100 * 0.05))
    >>> tab = dict(keta.ec8.spectrum(ag, S=S, TB=TB, TC=TC, TD=TD, periods=[0.0, 0.1, 0.3, 1.0, 3.0]))
    >>> [round(tab[t], 9) for t in (0.0, 0.1, 0.3, 1.0, 3.0)]
    [2.4, 4.8, 6.0, 3.0, 0.666666667]
    >>> [round(x, 9) for x in (ag * S, ag * S * (1 + 0.1 / TB * (eta * 2.5 - 1)), ag * S * eta * 2.5,
    ...                        ag * S * eta * 2.5 * TC / 1.0, ag * S * eta * 2.5 * TC * TD / 9.0)]
    [2.4, 4.8, 6.0, 3.0, 0.666666667]
    >>> d = dict(keta.ec8.spectrum(ag, S=S, TB=TB, TC=TC, TD=TD, q=3.0, periods=[0.3, 3.0]))
    >>> round(d[0.3], 9), round(ag * S * 2.5 / 3.0, 9), round(d[3.0], 9), max(ag * S * 2.5 / 3 * TC * TD / 9, 0.2 * ag)
    (2.0, 2.0, 0.4, 0.4)
    """
    out = call("ec8_spectrum", ag, S, TB, TC, TD, q=q, zeta=zeta, beta=beta, plateau=plateau,
               periods=None if periods is None else [float(t) for t in periods])
    return [(float(t), float(a)) for t, a in out]
