"""EN 1993 (steel): classification, buckling curves and reduction factors, plate buckling.

Every value is in SI (Pa, m); a strength given in MPa warns (``keta.UnitWarning``).
"""

from __future__ import annotations

import dataclasses

from keta._enums import BucklingKind, Curve, Part, coerce
from keta._guard import STRENGTH, check_units, keywords
from keta._norms import call

__all__ = ["epsilon", "chi", "buckling_curve", "section_class", "plate_reduction", "PlateReduction"]

@keywords
def epsilon(fy: float) -> float:
    """Material factor epsilon of the cross-section classification.

    Parameters
    ----------
    fy : float
        Yield strength [Pa].

    Returns
    -------
    float
        epsilon = sqrt(235 MPa / fy) [-].

    References
    ----------
    EN 1993-1-1:2005, Table 5.2.

    Examples
    --------
    >>> import keta, math
    >>> from keta.units import MPa
    >>> round(keta.ec3.epsilon(355 * MPa), 4), round(math.sqrt(235 / 355), 4)
    (0.8136, 0.8136)
    """
    check_units("ec3.epsilon", {"fy": STRENGTH}, {"fy": fy})
    return float(call("ec3_epsilon", fy))

@keywords
def chi(lambda_bar: float, curve: Curve | str, *, lateral_torsional_rolled: bool = False, lambda0: float = 0.4,
        beta: float = 0.75) -> float:
    """Buckling reduction factor chi.

    Parameters
    ----------
    lambda_bar : float
        Non-dimensional slenderness [-].
    curve : keta.kinds.Curve or str
        Buckling curve ``A0`` to ``D`` (imperfection factor 0.13 to 0.76); ``"B"`` and ``"b"`` alike.
    lateral_torsional_rolled : bool
        Lateral-torsional buckling of rolled sections, eq. (6.57).
    lambda0, beta : float
        Parameters of eq. (6.57).

    Returns
    -------
    float
        chi = 1 / (Phi + sqrt(Phi^2 - lambda^2)), Phi = 0.5 [1 + alpha (lambda - 0.2) + lambda^2].

    References
    ----------
    EN 1993-1-1:2005, 6.3.1.2, eq. (6.49), Table 6.1; 6.3.2.3, eq. (6.57).

    Examples
    --------
    >>> import keta, math
    >>> round(keta.ec3.chi(1.0, "b"), 4), round(keta.ec3.chi(1.0, keta.kinds.Curve.B), 4)
    (0.597, 0.597)
    >>> phi = 0.5 * (1 + 0.34 * (1.0 - 0.2) + 1.0 ** 2)
    >>> round(1 / (phi + math.sqrt(phi ** 2 - 1.0)), 4)
    0.597
    """
    c = coerce(Curve, curve, "ec3.chi curve").value
    return float(call("ec3_chi", lambda_bar, c, lateral_torsional_rolled=lateral_torsional_rolled, lambda0=lambda0,
                      beta=beta))

@keywords
def buckling_curve(h: float, b: float, tf: float, *, rolled: bool = True,
                   kind: BucklingKind | str = BucklingKind.FLEXURAL, about_y: bool = True) -> Curve:
    """Buckling curve of an I section.

    Parameters
    ----------
    h, b, tf : float
        Height, flange width and flange thickness [m].
    rolled : bool
        Rolled (True) or welded section.
    kind : keta.kinds.BucklingKind or str
        ``FLEXURAL`` (Table 6.2), ``LATERAL_TORSIONAL`` (Table 6.4) or ``LATERAL_TORSIONAL_ROLLED`` (Table 6.5).
    about_y : bool
        Buckling about the strong axis y-y.

    Returns
    -------
    keta.kinds.Curve

    References
    ----------
    EN 1993-1-1:2005, Tables 6.2, 6.4 and 6.5.

    Examples
    --------
    >>> import keta
    >>> keta.ec3.buckling_curve(0.300, 0.150, 0.0107).value    # IPE 300: h / b > 1.2, tf <= 40 mm
    'a'
    >>> keta.ec3.buckling_curve(0.300, 0.150, 0.0107, about_y=False).value
    'b'
    """
    k = coerce(BucklingKind, kind, "ec3.buckling_curve kind").value
    return Curve(call("ec3_buckling_curve", h, b, tf, rolled=rolled, kind=k, about_y=about_y))

@keywords
def section_class(c_t: float, fy: float, *, part: Part | str = Part.INTERNAL, alpha: float = 1.0, psi: float = 1.0,
                  tip_in_compression: bool = True) -> int:
    """Class (1 to 4) of a compression part of a cross-section.

    Parameters
    ----------
    c_t : float
        Slenderness c / t of the part [-].
    fy : float
        Yield strength [Pa].
    part : keta.kinds.Part or str
        ``INTERNAL`` part or ``OUTSTAND`` flange.
    alpha : float
        Compressed fraction under the plastic stress distribution.
    psi : float
        Ratio sigma2 / sigma1 of the elastic distribution.
    tip_in_compression : bool
        Outstands: the free edge in compression.

    Returns
    -------
    int
        The class 1, 2, 3 or 4.

    References
    ----------
    EN 1993-1-1:2005, Table 5.2.

    Examples
    --------
    >>> import keta
    >>> from keta.units import MPa
    >>> eps = keta.ec3.epsilon(355 * MPa)        # internal part in compression: limits 33, 38, 42 eps
    >>> [keta.ec3.section_class(r * eps, 355 * MPa) for r in (32.9, 37.9, 41.9, 42.1)]
    [1, 2, 3, 4]
    >>> [keta.ec3.section_class(r * eps, 355 * MPa, part="outstand") for r in (8.9, 13.9, 14.1)]
    [1, 3, 4]
    """
    check_units("ec3.section_class", {"fy": STRENGTH}, {"fy": fy})
    p = coerce(Part, part, "ec3.section_class part").value
    return int(call("ec3_class", c_t, fy, part=p, alpha=alpha, psi=psi, tip_in_compression=tip_in_compression))

@dataclasses.dataclass(frozen=True)
class PlateReduction:
    """The reduction of a plate in compression.

    Attributes
    ----------
    k_sigma : float
        The buckling factor (EN 1993-1-5 Tables 4.1 / 4.2).
    lambda_p : float
        The plate slenderness (4.4(2)).
    rho : float
        The reduction factor (eq. 4.2 / 4.3).
    """

    k_sigma: float
    lambda_p: float
    rho: float

@keywords
def plate_reduction(b_t: float, fy: float, *, psi: float = 1.0, part: Part | str = Part.INTERNAL,
                    max_compression_at_free_edge: bool = True) -> PlateReduction:
    """Effective width of a plate in compression.

    Parameters
    ----------
    b_t : float
        Slenderness b / t of the plate [-].
    fy : float
        Yield strength [Pa].
    psi : float
        Stress ratio across the plate.
    part : keta.kinds.Part or str
        ``INTERNAL`` element or ``OUTSTAND``.
    max_compression_at_free_edge : bool
        Outstands: where the largest compression is.

    Returns
    -------
    PlateReduction

    References
    ----------
    EN 1993-1-5:2006, 4.4.

    Examples
    --------
    >>> import keta, math
    >>> from keta.units import MPa
    >>> p = keta.ec3.plate_reduction(60, 355 * MPa)
    >>> lp = 60 / (28.4 * math.sqrt(235 / 355) * math.sqrt(4.0))
    >>> round(p.lambda_p, 4) == round(lp, 4), round(p.rho, 4), round((lp - 0.055 * 4) / lp ** 2, 4)
    (True, 0.6397, 0.6397)
    """
    check_units("ec3.plate_reduction", {"fy": STRENGTH}, {"fy": fy})
    d = call("ec3_plate_reduction", b_t, fy, psi=psi, part=coerce(Part, part, "ec3.plate_reduction part").value,
             max_compression_at_free_edge=max_compression_at_free_edge)
    return PlateReduction(float(d["k_sigma"]), float(d["lambda_p"]), float(d["rho"]))
