"""Parameter objects of the 2.0 API: validated frozen dataclasses.

They take the place of the option ``dict`` of the 1.x API: a misspelt field
is a ``TypeError`` at construction (naming the closest field), a value out
of its domain a ``keta.ModelError``, an implausible unit a ``keta.UnitWarning``.
"""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Callable, Sequence
from typing import Any, ClassVar, TypeVar

from keta._guard import MODULUS, STRENGTH, check_units, suggest
from keta.errors import ModelError

__all__ = ["Permanent", "Variable", "ConcreteLaw", "CreepAdjustment", "NoCreepLaw", "CourbonCreepLaw",
           "Bpel91CreepLaw", "BpelLightweightCreepLaw", "BhpCreepLaw", "Ceb90CreepLaw", "Ec2CreepLaw",
           "Ec2HighStrengthCreepLaw", "Ec2Gen2CreepLaw", "Fib2010CreepLaw", "B3CreepLaw", "Ip2CreepLaw", "Mc78CreepLaw",
           "CreepFunctions", "Damping", "CaseHistory", "GroundMotion",
           "HarmonicForce", "Substructure", "Device", "Friction", "PrestressSteel", "TendonSegment", "Tendon",
           "PhaseSupport", "Tension", "Hinge", "CableAction", "Phase", "Creep", "Stage", "Unknown", "Target",
           "Law", "ElasticLaw", "ParabolaRectangleLaw", "SteelLaw", "HardeningSteelLaw", "SarginLaw", "StrandLaw",
           "TensionSofteningConcreteLaw", "UhpfrcLaw", "KinematicSteelLaw", "KarsanJirsaConcreteLaw", "MixedSteelLaw",
           "AsymmetricVonMisesLaw", "SimoJuDamageLaw", "OliverPlasticDamageLaw", "KelvinChain", "CreepingLaw",
           "MohrCoulombLaw", "DruckerPragerLaw", "Drying", "DeviceLaw", "LeadRubberBearing", "FrictionPendulum",
           "BilinearHysteresis", "Response", "Convoy", "Vehicle", "SprungAxle", "AeroTable", "AeroSlopes", "WindSpec", "Backstay", "Suspension", "Exposure",
           "Rebar", "FireSection", "FireBar", "SoilZone", "SoilPlastic", "Soil", "EarthLayer", "FiberRebar",
           "FiberSection", "DisplacementControl", "FiberStage", "HingeFamily", "ArcControl", "Orthotropy", "Ply",
           "Laminate", "Conductivity", "ConductionFace", "ConductionLink", "Action", "CombinationRules", "DeckRules"]

T = TypeVar("T")

def _strict(dc: type[T]) -> type[T]:
    """Make the constructor of a dataclass name the closest field of an unknown keyword."""
    init = dc.__init__
    fields = [f.name for f in dataclasses.fields(dc)]  # type: ignore[arg-type]
    cls = dc

    def __init__(self: Any, *args: Any, **kwargs: Any) -> None:  # noqa: N807
        for k in kwargs:
            if k not in fields:
                raise TypeError(f"{cls.__name__}() got an unexpected keyword argument '{k}'{suggest(k, fields)}")
        init(self, *args, **kwargs)

    __init__.__doc__ = init.__doc__
    dc.__init__ = __init__  # type: ignore[method-assign]
    return dc

@_strict
@dataclasses.dataclass(frozen=True)
class Permanent:
    """A permanent action of the EN 1990 combinations: its case and partial factors.

    Attributes
    ----------
    case : keta.kinds.Case
        A case of kind ``PERMANENT`` (or ``SETTLEMENT``).
    gamma_sup, gamma_inf : float
        The unfavourable and favourable partial factors (EN 1990 Table A2.4(B)).
    """

    case: Any
    gamma_sup: float = 1.35
    gamma_inf: float = 1.0

_FAMILIES = ("traffic", "wind", "thermal", "snow")

@_strict
@dataclasses.dataclass(frozen=True)
class Variable:
    """A variable action of the EN 1990 combinations.

    Give either ``family`` (``"traffic"``, ``"wind"``, ``"thermal"``,
    ``"snow"``: the psi factors and the partial factor of the French annex of
    EN 1990 Annex A2, traffic gr1a included), or the three factors ``psi0``,
    ``psi1``, ``psi2`` with ``gamma_q`` (default 1.5, EN 1990 Table A2.4(B)).

    Attributes
    ----------
    case : keta.kinds.Case
        A case of kind ``VARIABLE``.
    family : str or None
        The family whose factors apply.
    psi0, psi1, psi2 : float or None
        The combination, frequent and quasi-permanent factors.
    gamma_q : float or None
        The partial factor of the action (None: the family's, or 1.5).
    """

    case: Any
    family: str | None = None
    psi0: float | None = None
    psi1: float | None = None
    psi2: float | None = None
    gamma_q: float | None = None

    def __post_init__(self) -> None:
        psis = (self.psi0, self.psi1, self.psi2)
        if self.family is not None:
            if self.family not in _FAMILIES:
                raise ModelError(f"Variable: unknown family {self.family!r} ({', '.join(_FAMILIES)})"
                                 f"{suggest(str(self.family), _FAMILIES)}")
            if any(p is not None for p in psis) or self.gamma_q is not None:
                raise ModelError("Variable: a family carries its factors: give the family, or psi0, psi1, psi2 "
                                 "and gamma_q, not both")
        elif any(p is None for p in psis):
            raise ModelError("Variable: give the family, or the three factors psi0, psi1, psi2")

    def _raw(self, cid: int) -> Any:
        if self.family is not None:
            return (cid, self.family)
        return {"case": cid, "name": self.case.name, "psi0": self.psi0, "psi1": self.psi1, "psi2": self.psi2,
                "gamma_q": 1.5 if self.gamma_q is None else self.gamma_q}

@_strict
@dataclasses.dataclass(frozen=True)
class CreepAdjustment:
    """Affinity coefficients of the terms of a coded creep law (``ConcreteLaw.adjustment``).

    Each coefficient multiplies one term of the law as published (1: the law
    as published), to fit it to measurements or to the prescriptions of a
    contract. A law reads only some of them (its docstring lists which); a
    coefficient other than 1 that the law does not read is refused.

    Attributes
    ----------
    modulus : float
        Multiplies the instantaneous modulus E(t) (default 1), > 0.
    shrinkage_autogenous, shrinkage_drying : float
        Multiply the autogenous and the drying shrinkage (default 1), >= 0.
    creep_basic, creep_drying : float
        Multiply the basic and the drying creep (default 1), >= 0.
    creep_kinetics : float
        Multiplies the kinetics coefficient of the basic creep (default 1), > 0.
    shrinkage_autogenous_kinetics, shrinkage_drying_kinetics, creep_basic_kinetics, creep_drying_kinetics : float
        Divide the age in the time function of their term (``Ec2Gen2CreepLaw``; default 1), > 0.
    """

    modulus: float = 1.0
    shrinkage_autogenous: float = 1.0
    shrinkage_drying: float = 1.0
    creep_basic: float = 1.0
    creep_drying: float = 1.0
    creep_kinetics: float = 1.0
    shrinkage_autogenous_kinetics: float = 1.0
    shrinkage_drying_kinetics: float = 1.0
    creep_basic_kinetics: float = 1.0
    creep_drying_kinetics: float = 1.0

    def __post_init__(self) -> None:
        for f in dataclasses.fields(self):
            v = getattr(self, f.name)
            if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
                raise ModelError(f"CreepAdjustment: {f.name} must be a finite number, got {v!r}")
            if f.name in ("shrinkage_autogenous", "shrinkage_drying", "creep_basic", "creep_drying"):
                if v < 0:
                    raise ModelError(f"CreepAdjustment: {f.name} must be >= 0, got {v!r}")
            elif not v > 0:
                raise ModelError(f"CreepAdjustment: {f.name} must be > 0, got {v!r}")

_CREEP_LAWS = ("NoCreepLaw, CourbonCreepLaw, Bpel91CreepLaw, BpelLightweightCreepLaw, BhpCreepLaw, Ceb90CreepLaw, "
               "Ec2CreepLaw, Ec2HighStrengthCreepLaw, Ec2Gen2CreepLaw, Fib2010CreepLaw, B3CreepLaw, Ip2CreepLaw, "
               "Mc78CreepLaw")
_CEMENTS = ("S", "N", "R", "RS")

class ConcreteLaw:
    """The base of the coded creep and shrinkage laws of a concrete (not built directly).

    A law is one of the classes below, one per set of parameters its code
    reads; it offers only those (a parameter the code does not read is a
    ``TypeError`` at construction), checks their ranges (``keta.ModelError``)
    and watches its strengths and moduli for an implausible unit
    (``keta.UnitWarning``). It is given to ``m.materials.creep_law`` (phased
    analyses) or evaluated by ``keta.prestress.concrete_law``. Ages in days.

    - ``NoCreepLaw``: a constant modulus, neither creep nor shrinkage;
    - ``CourbonCreepLaw``: Courbon's non-ageing creep, constant modulus;
    - ``Bpel91CreepLaw``, ``BpelLightweightCreepLaw``: BPEL 91 revised 99,
      ordinary and lightweight concrete;
    - ``BhpCreepLaw``: the French high-performance concrete recommendations;
    - ``Ceb90CreepLaw``: CEB-FIP Model Code 1990;
    - ``Ec2CreepLaw``: EN 1992-1-1:2004, 3.1.4 and Annex B;
    - ``Ec2HighStrengthCreepLaw``: EN 1992-2:2005, Annex B (40 to 90 MPa);
    - ``Ec2Gen2CreepLaw``: EN 1992-1-1:2023, Annex B;
    - ``Fib2010CreepLaw``: fib Model Code 2010, 5.1.9;
    - ``B3CreepLaw``: Bazant's B3 model (ACI 209.2R);
    - ``Ip2CreepLaw``: Instruction provisoire n° 2 (1973);
    - ``Mc78CreepLaw``: CEB-FIP Model Code 1978.

    The affinity coefficients of the terms go in an optional
    ``CreepAdjustment`` (field ``adjustment``).

    Attributes
    ----------
    code : str
        The kernel's name of the law (read only).
    parameters : dict
        Its parameters as the kernel names them (read only).
    """

    _code: ClassVar[str] = ""
    _strengths: ClassVar[tuple[str, ...]] = ()
    _moduli: ClassVar[tuple[str, ...]] = ()
    _adjustable: ClassVar[tuple[str, ...]] = ()
    _keys: ClassVar[dict[str, str]] = {}

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        if type(self) is ConcreteLaw:
            raise TypeError("keta.params.ConcreteLaw is the base of the coded creep laws: build one of "
                            f"{_CREEP_LAWS} (keta.params.ConcreteLaw.__doc__ lists their codes)")

    @property
    def code(self) -> str:
        """The kernel's name of the law."""
        return self._code

    @property
    def parameters(self) -> dict[str, Any]:
        """The parameters, as the kernel names them (an optional one left at None is left out)."""
        out: dict[str, Any] = {}
        for f in dataclasses.fields(self):  # type: ignore[arg-type]
            v = getattr(self, f.name)
            if f.name == "adjustment":
                if v is not None:
                    out.update({f"k_{k}": float(getattr(v, k)) for k in self._adjustable})
            elif v is not None and f.name != "silica_fume":
                out[self._keys.get(f.name, f.name)] = self._kernel_value(f.name, v)
        return out

    def _kernel_value(self, name: str, v: Any) -> Any:
        return v

    def __post_init__(self) -> None:
        values = {f.name: getattr(self, f.name) for f in dataclasses.fields(self)}  # type: ignore[arg-type]
        rules = {**{k: STRENGTH for k in self._strengths}, **{k: MODULUS for k in self._moduli}}
        check_units(type(self).__name__, rules, values, stacklevel=5)
        for name, v in values.items():
            if name in ("adjustment", "cement", "silica_fume", "silica", "secant", "cement_type"):
                continue
            if v is not None and (isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v)):
                raise ModelError(f"{type(self).__name__}: {name} must be a finite number, got {v!r}")
        self._validate()
        self._check_adjustment()

    def _validate(self) -> None:
        pass

    def _check_adjustment(self) -> None:
        adj = getattr(self, "adjustment", None)
        if adj is None:
            return
        if not isinstance(adj, CreepAdjustment):
            raise TypeError(f"{type(self).__name__}: adjustment is a keta.params.CreepAdjustment, got {adj!r}")
        for f in dataclasses.fields(adj):
            if f.name not in self._adjustable and getattr(adj, f.name) != 1.0:
                raise ModelError(f"{type(self).__name__}: the law does not read the adjustment {f.name} "
                                 f"(it reads {', '.join(self._adjustable)})")

    def _positive(self, *names: str) -> None:
        for name in names:
            v = getattr(self, name)
            if v is not None and not v > 0:
                raise ModelError(f"{type(self).__name__}: {name} must be > 0, got {v!r}")

    def _nonnegative(self, *names: str) -> None:
        for name in names:
            v = getattr(self, name)
            if v is not None and not v >= 0:
                raise ModelError(f"{type(self).__name__}: {name} must be >= 0, got {v!r}")

    def _range(self, name: str, lo: float, hi: float, unit: str = "", scale: float = 1.0) -> None:
        v = getattr(self, name) / scale
        if not lo <= v <= hi:
            raise ModelError(f"{type(self).__name__}: {name} must lie in [{lo:g}, {hi:g}]{unit}, got {v:g}{unit}")

    def _environment(self) -> None:
        """The checks shared by the laws of a drying concrete: rh, ros, es, er, ts_dry, cement."""
        rh = getattr(self, "rh", None)
        if rh is not None and not 0 < rh <= 100:
            raise ModelError(f"{type(self).__name__}: rh is a humidity in (0, 100] %, got {rh!r}")
        ros = getattr(self, "ros", None)
        if ros is not None and not 0 <= ros < 1:
            raise ModelError(f"{type(self).__name__}: ros is a ratio in [0, 1), got {ros!r}")
        for name in ("es", "h_mm", "rm_cm"):
            if hasattr(self, name):
                self._positive(name)
        for name in ("er", "ts_dry"):
            if hasattr(self, name):
                self._nonnegative(name)
        cement = getattr(self, "cement", None)
        if cement is not None and cement not in _CEMENTS:
            raise ModelError(f"{type(self).__name__}: cement is 'S', 'N', 'R' or 'RS', got {cement!r}"
                             f"{suggest(str(cement), _CEMENTS)}")

@_strict
@dataclasses.dataclass(frozen=True)
class NoCreepLaw(ConcreteLaw):
    """A constant modulus, neither creep nor shrinkage.

    Attributes
    ----------
    E : float
        The modulus [Pa], > 0.
    fcm : float
        Mean compressive strength [Pa] (default 35 MPa), > 0; read only by ``fc_mean`` of
        ``keta.prestress.concrete_law`` (no creep to make non-linear).
    adjustment : CreepAdjustment or None
        Reads ``modulus``.
    """

    _code = "DIRECT"
    _strengths = ("fcm",)
    _moduli = ("E",)
    _adjustable = ("modulus",)
    _keys = {"E": "e_direct", "fcm": "fc"}
    E: float  # noqa: N815
    fcm: float = 35e6
    adjustment: CreepAdjustment | None = None

    def _validate(self) -> None:
        self._positive("E", "fcm")

@_strict
@dataclasses.dataclass(frozen=True)
class CourbonCreepLaw(ConcreteLaw):
    """J. Courbon's non-ageing creep, phi(t, t0) = 2 (1 - exp(-0.006 (t - t0))), constant modulus, no shrinkage.

    Attributes
    ----------
    E : float
        The constant modulus [Pa], > 0.
    fcm : float
        Mean compressive strength [Pa] (default 35 MPa), > 0; read only by the
        non-linear creep (``m.materials.creep_law(..., nonlinear=True)``).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``creep_basic``.
    """

    _code = "COURBON"
    _strengths = ("fcm",)
    _moduli = ("E",)
    _adjustable = ("modulus", "creep_basic")
    _keys = {"E": "e_direct", "fcm": "fc"}
    E: float  # noqa: N815
    fcm: float = 35e6
    adjustment: CreepAdjustment | None = None

    def _validate(self) -> None:
        self._positive("E", "fcm")

@_strict
@dataclasses.dataclass(frozen=True)
class Bpel91CreepLaw(ConcreteLaw):
    """The creep and shrinkage of an ordinary concrete of BPEL 91 revised 99 (fc28 <= 60 MPa).

    Attributes
    ----------
    fc28 : float
        28-day characteristic strength [Pa], in (0, 60 MPa].
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    rm_cm : float
        Mean radius Ac / u [cm] (default 12.5), > 0.
    ros : float
        Bonded steel ratio As / B [-] (default 0), in [0, 1).
    er : float or None
        Final total shrinkage imposed, a positive magnitude [-] (default None: the law's).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_autogenous`` (the whole shrinkage), ``creep_basic``.
    """

    _code = "BPEL"
    _strengths = ("fc28",)
    _adjustable = ("modulus", "shrinkage_autogenous", "creep_basic")
    _keys = {"fc28": "fc"}
    fc28: float
    rh: float = 70.0
    rm_cm: float = 12.5
    ros: float = 0.0
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    def _validate(self) -> None:
        self._positive("fc28")
        self._range("fc28", 0.0, 60.0, " MPa", 1e6)
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class BpelLightweightCreepLaw(ConcreteLaw):
    """The creep and shrinkage of a lightweight concrete of BPEL 91 revised 99 (annex 5).

    Attributes
    ----------
    fc28 : float
        28-day characteristic strength [Pa], in (0, 60 MPa].
    dry_density : float
        Dry density of the concrete [kg/m^3] (default 1800), > 0.
    absorbed_water : float
        Water absorbed by the aggregate [l/m^3] (default 0), >= 0.
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    rm_cm : float
        Mean radius Ac / u [cm] (default 12.5), > 0.
    ros : float
        Bonded steel ratio As / B [-] (default 0), in [0, 1).
    er : float or None
        Final total shrinkage imposed, a positive magnitude [-] (default None: the law's).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_autogenous`` (the whole shrinkage), ``creep_basic``.
    """

    _code = "BPEL_BL"
    _strengths = ("fc28",)
    _adjustable = ("modulus", "shrinkage_autogenous", "creep_basic")
    _keys = {"fc28": "fc", "dry_density": "robs", "absorbed_water": "ea"}
    fc28: float
    dry_density: float = 1800.0
    absorbed_water: float = 0.0
    rh: float = 70.0
    rm_cm: float = 12.5
    ros: float = 0.0
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    def _kernel_value(self, name: str, v: Any) -> Any:
        return v / 1000.0 if name == "dry_density" else v

    def _validate(self) -> None:
        self._positive("fc28", "dry_density")
        self._nonnegative("absorbed_water")
        self._range("fc28", 0.0, 60.0, " MPa", 1e6)
        check_units(type(self).__name__, {"dry_density": "density"}, {"dry_density": self.dry_density}, stacklevel=6)
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class BhpCreepLaw(ConcreteLaw):
    """The creep and shrinkage of the French high-performance concrete recommendations (40 to 80 MPa).

    Attributes
    ----------
    fc28 : float
        28-day characteristic strength [Pa], in [40, 80] MPa.
    silica_fume : bool
        With silica fume (default False).
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    rm_cm : float
        Mean radius Ac / u [cm] (default 12.5), > 0.
    ros : float
        Bonded steel ratio As / B [-] (default 0), in [0, 1).
    ts_dry : float
        Age at the start of drying [days] (default 3), >= 0; read by the drying creep.
    er : float or None
        Final total shrinkage imposed, a positive magnitude [-] (default None: the law's).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_autogenous``, ``shrinkage_drying``, ``creep_basic``,
        ``creep_drying``, ``creep_kinetics``.
    """

    _strengths = ("fc28",)
    _adjustable = ("modulus", "shrinkage_autogenous", "shrinkage_drying", "creep_basic", "creep_drying",
                   "creep_kinetics")
    _keys = {"fc28": "fc"}
    fc28: float
    silica_fume: bool = False
    rh: float = 70.0
    rm_cm: float = 12.5
    ros: float = 0.0
    ts_dry: float = 3.0
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    @property
    def code(self) -> str:
        """The kernel's name of the law: BHP1 without silica fume, BHP2 with."""
        return "BHP2" if self.silica_fume else "BHP1"

    def _validate(self) -> None:
        self._range("fc28", 40.0, 80.0, " MPa", 1e6)
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class Ceb90CreepLaw(ConcreteLaw):
    """The creep and shrinkage of the CEB-FIP Model Code 1990 (2.1.6).

    Attributes
    ----------
    fck : float
        Characteristic strength [Pa] (fcm = fck + 8 MPa), > 0.
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    h_mm : float
        Notional size 2 Ac / u [mm] (default 250), > 0.
    er : float or None
        Final total shrinkage imposed, a positive magnitude [-] (default None: the law's).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_autogenous`` (the whole shrinkage), ``creep_basic``.
    """

    _code = "CEB"
    _strengths = ("fck",)
    _adjustable = ("modulus", "shrinkage_autogenous", "creep_basic")
    _keys = {"fck": "fc"}
    fck: float
    rh: float = 70.0
    h_mm: float = 250.0
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    def _validate(self) -> None:
        self._positive("fck")
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class Ec2CreepLaw(ConcreteLaw):
    """The creep and shrinkage of EN 1992-1-1:2004 (3.1.4, Annex B).

    Attributes
    ----------
    fck : float
        Characteristic strength [Pa] (fcm = fck + 8 MPa), > 0.
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    h_mm : float
        Notional size 2 Ac / u [mm] (default 250), > 0.
    cement : str
        Cement class ``"S"``, ``"N"``, ``"R"`` (default ``"N"``).
    er : float or None
        Final drying shrinkage imposed, a positive magnitude [-] (default None: the law's);
        the autogenous shrinkage is always computed.
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_autogenous``, ``shrinkage_drying``, ``creep_basic``.
    """

    _code = "EC2"
    _strengths = ("fck",)
    _adjustable = ("modulus", "shrinkage_autogenous", "shrinkage_drying", "creep_basic")
    _keys = {"fck": "fc"}
    fck: float
    rh: float = 70.0
    h_mm: float = 250.0
    cement: str = "N"
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    def _validate(self) -> None:
        self._positive("fck")
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class Ec2HighStrengthCreepLaw(ConcreteLaw):
    """The creep and shrinkage of high-strength concrete of EN 1992-2:2005, Annex B (40 to 90 MPa).

    Attributes
    ----------
    fck : float
        Characteristic strength [Pa], in [40, 90] MPa.
    silica_fume : bool
        With silica fume (default False).
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    h_mm : float
        Notional size 2 Ac / u [mm] (default 250), > 0.
    cement : str
        Cement class ``"S"``, ``"N"``, ``"R"`` (default ``"N"``).
    ros : float
        Bonded steel ratio As / B [-] (default 0), in [0, 1).
    es : float
        Modulus of the reinforcement for that reduction [Pa] (default 200 GPa), > 0.
    ts_dry : float
        Age at the start of drying [days] (default 3), >= 0; read by the drying creep.
    er : float or None
        Final drying shrinkage imposed, a positive magnitude [-] (default None: the law's).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_autogenous``, ``shrinkage_drying``, ``creep_basic``,
        ``creep_drying``, ``creep_kinetics``.
    """

    _strengths = ("fck",)
    _moduli = ("es",)
    _adjustable = ("modulus", "shrinkage_autogenous", "shrinkage_drying", "creep_basic", "creep_drying",
                   "creep_kinetics")
    _keys = {"fck": "fc"}
    fck: float
    silica_fume: bool = False
    rh: float = 70.0
    h_mm: float = 250.0
    cement: str = "N"
    ros: float = 0.0
    es: float = 200e9
    ts_dry: float = 3.0
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    @property
    def code(self) -> str:
        """The kernel's name of the law: EC2_BHP1 without silica fume, EC2_BHP2 with."""
        return "EC2_BHP2" if self.silica_fume else "EC2_BHP1"

    def _validate(self) -> None:
        self._range("fck", 40.0, 90.0, " MPa", 1e6)
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class Ec2Gen2CreepLaw(ConcreteLaw):
    """The creep and shrinkage of EN 1992-1-1:2023, Annex B.

    Attributes
    ----------
    fck : float
        Characteristic strength [Pa] (fcm = fck + 8 MPa), > 0.
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    h_mm : float
        Notional size 2 Ac / u [mm] (default 250), > 0.
    cement : str
        Cement class ``"S"``, ``"N"``, ``"R"``, ``"RS"`` (default ``"N"``).
    silica : bool
        With silica fume, which lowers the creep exponents (default False).
    ros : float
        Bonded steel ratio As / B [-] (default 0), in [0, 1).
    er : float or None
        Final drying shrinkage imposed, a positive magnitude [-] (default None: the law's).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_autogenous``, ``shrinkage_drying``, ``creep_basic``,
        ``creep_drying`` and the four kinetics coefficients.
    """

    _code = "EC2_2027"
    _strengths = ("fck",)
    _adjustable = ("modulus", "shrinkage_autogenous", "shrinkage_drying", "creep_basic", "creep_drying",
                   "shrinkage_autogenous_kinetics", "shrinkage_drying_kinetics", "creep_basic_kinetics",
                   "creep_drying_kinetics")
    _keys = {"fck": "fc"}
    fck: float
    rh: float = 70.0
    h_mm: float = 250.0
    cement: str = "N"
    silica: bool = False
    ros: float = 0.0
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    def _validate(self) -> None:
        self._positive("fck")
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class Fib2010CreepLaw(ConcreteLaw):
    """The creep and shrinkage of the fib Model Code 2010 (5.1.9).

    Attributes
    ----------
    fck : float
        Characteristic strength [Pa] (fcm = fck + 8 MPa), > 0.
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    h_mm : float
        Notional size 2 Ac / u [mm] (default 250), > 0.
    cement : str
        Cement class ``"S"`` (32.5 N), ``"N"`` (32.5 R, 42.5 N), ``"R"`` (42.5 R, 52.5 N/R) (default ``"N"``).
    ros : float
        Bonded steel ratio As / B [-] (default 0), in [0, 1).
    es : float
        Modulus of the reinforcement for that reduction [Pa] (default 200 GPa), > 0.
    secant : bool
        Apply the reduction alpha_i of the modulus (eq. 5.1-24) (default False: the tangent modulus).
    er : float or None
        Final drying shrinkage imposed, a positive magnitude [-] (default None: the law's).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_autogenous``, ``shrinkage_drying``, ``creep_basic``,
        ``creep_drying``, ``creep_kinetics``.
    """

    _code = "FIB2010"
    _strengths = ("fck",)
    _moduli = ("es",)
    _adjustable = ("modulus", "shrinkage_autogenous", "shrinkage_drying", "creep_basic", "creep_drying",
                   "creep_kinetics")
    _keys = {"fck": "fc", "secant": "fib_secant"}
    fck: float
    rh: float = 70.0
    h_mm: float = 250.0
    cement: str = "N"
    ros: float = 0.0
    es: float = 200e9
    secant: bool = False
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    def _validate(self) -> None:
        self._positive("fck")
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class B3CreepLaw(ConcreteLaw):
    """The creep and shrinkage of Bazant's B3 model (ACI 209.2R).

    Attributes
    ----------
    fck : float
        Characteristic strength [Pa] (fcm = fck + 8.3 MPa), > 0.
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    h_mm : float
        Notional size 2 Ac / u [mm] (default 250), > 0.
    ts_dry : float
        Age at the end of curing [days] (default 3), >= 0.
    cement_type : int
        ASTM cement type 1, 2 or 3 (default 1).
    shape_factor : float
        Cross-section shape factor ks (default 1: infinite slab; 1.15 cylinder, 1.25 prism,
        1.30 sphere, 1.55 cube), > 0.
    curing_factor : float
        Curing factor (default 1: water cured; 0.75 steam cured, 1.20 sealed), > 0.
    water, cement_content, aggregate : float
        Composition [kg/m^3] (default 205, 409, 1730): cement_content in [160, 720],
        water / cement in [0.35, 0.85], aggregate / cement in [2.5, 13.5].
    ros : float
        Bonded steel ratio As / B [-] (default 0), in [0, 1).
    er : float or None
        Final drying shrinkage imposed, a positive magnitude [-] (default None: the law's).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_drying``, ``creep_basic``, ``creep_drying``.
    """

    _code = "ACI_B3"
    _strengths = ("fck",)
    _adjustable = ("modulus", "shrinkage_drying", "creep_basic", "creep_drying")
    _keys = {"fck": "fc", "cement_type": "b3_cement_type", "shape_factor": "k_forme", "curing_factor": "k_cure",
             "cement_content": "cement_qty"}
    fck: float
    rh: float = 70.0
    h_mm: float = 250.0
    ts_dry: float = 3.0
    cement_type: int = 1
    shape_factor: float = 1.0
    curing_factor: float = 1.0
    water: float = 205.0
    cement_content: float = 409.0
    aggregate: float = 1730.0
    ros: float = 0.0
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    def _validate(self) -> None:
        self._positive("fck", "shape_factor", "curing_factor")
        if self.cement_type not in (1, 2, 3) or isinstance(self.cement_type, bool):
            raise ModelError(f"B3CreepLaw: cement_type is 1, 2 or 3, got {self.cement_type!r}")
        self._range("cement_content", 160.0, 720.0, " kg/m^3")
        for name, lo, hi, ratio in (("water", 0.35, 0.85, "water / cement"),
                                    ("aggregate", 2.5, 13.5, "aggregate / cement")):
            r = getattr(self, name) / self.cement_content
            if not lo <= r <= hi:
                raise ModelError(f"B3CreepLaw: {ratio} must lie in [{lo:g}, {hi:g}], got {r:g}")
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class Ip2CreepLaw(ConcreteLaw):
    """The creep and shrinkage of the Instruction provisoire n° 2 (1973).

    Attributes
    ----------
    fc28 : float
        28-day strength [Pa], > 0.
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    rm_cm : float
        Mean radius Ac / u [cm] (default 12.5), > 0.
    theta : float
        Ambient temperature of the fictitious ages [°C] (default 20), > -10.
    kb : float
        Concrete coefficient kb (default 1), > 0.
    ros : float
        Bonded steel ratio As / B [-] (default 0), in [0, 1).
    es : float
        Modulus of the reinforcement for that reduction [Pa] (default 200 GPa), > 0.
    er : float or None
        Final total shrinkage imposed, a positive magnitude [-] (default None: the law's).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_autogenous`` (the whole shrinkage), ``creep_basic``.
    """

    _code = "IP2"
    _strengths = ("fc28",)
    _moduli = ("es",)
    _adjustable = ("modulus", "shrinkage_autogenous", "creep_basic")
    _keys = {"fc28": "fc"}
    fc28: float
    rh: float = 70.0
    rm_cm: float = 12.5
    theta: float = 20.0
    kb: float = 1.0
    ros: float = 0.0
    es: float = 200e9
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    def _validate(self) -> None:
        self._positive("fc28", "kb")
        if not self.theta > -10:
            raise ModelError(f"Ip2CreepLaw: theta must be > -10 °C, got {self.theta!r}")
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class Mc78CreepLaw(ConcreteLaw):
    """The creep and shrinkage of the CEB-FIP Model Code 1978.

    Attributes
    ----------
    fck : float
        Characteristic strength [Pa] (fcm = fck + 8 MPa), > 0.
    phi_f2 : float
        The coefficient phi_f2(h0) of the code's figure e.2 [-], > 0 (required: not tabulated).
    rh : float
        Ambient relative humidity [%] (default 70), in (0, 100].
    rm_cm : float
        Mean radius Ac / u [cm] (default 12.5), > 0.
    theta : float
        Ambient temperature of the fictitious ages [°C] (default 20), > -10.
    k1_consistency : float
        Consistency coefficient k1 (default 1: normal; 1.25 soft, 0.75 firm), > 0.
    cement : str
        ``"S"`` or ``"N"`` normal or slow, ``"R"`` rapid, ``"RS"`` rapid high strength (default ``"N"``).
    er : float or None
        Final total shrinkage imposed, a positive magnitude [-] (default None: the law's).
    adjustment : CreepAdjustment or None
        Reads ``modulus``, ``shrinkage_autogenous`` (the whole shrinkage), ``creep_basic``.
    """

    _code = "MC78"
    _strengths = ("fck",)
    _adjustable = ("modulus", "shrinkage_autogenous", "creep_basic")
    _keys = {"fck": "fc"}
    fck: float
    phi_f2: float
    rh: float = 70.0
    rm_cm: float = 12.5
    theta: float = 20.0
    k1_consistency: float = 1.0
    cement: str = "N"
    er: float | None = None
    adjustment: CreepAdjustment | None = None

    def _validate(self) -> None:
        self._positive("fck", "phi_f2", "k1_consistency")
        if not self.theta > -10:
            raise ModelError(f"Mc78CreepLaw: theta must be > -10 °C, got {self.theta!r}")
        self._environment()

@_strict
@dataclasses.dataclass(frozen=True)
class CreepFunctions:
    """A creep law given by functions (``m.materials.creep_law``).

    Attributes
    ----------
    phi : callable
        phi(t, t0), the creep coefficient (ages in days).
    E_ref : callable
        E_ref(t0) [Pa], the modulus the coefficient refers to.
    shrinkage : callable or None
        eps_sh(t), the shrinkage strain at the age t [days].
    """

    phi: Callable[[float, float], float]
    E_ref: Callable[[float], float]  # noqa: N815
    shrinkage: Callable[[float, float], float] | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class Damping:
    """The damping of a dynamic analysis: exactly one of the three forms.

    Attributes
    ----------
    zeta : float or None
        One modal damping ratio for every mode (0.02 = 2 %).
    per_mode : sequence of float or None
        One ratio per mode, in their order (modal superposition only).
    rayleigh : (float, float) or None
        Rayleigh damping C = alpha M + beta K: (alpha [1/s], beta [s]).
    """

    zeta: float | None = None
    per_mode: Sequence[float] | None = None
    rayleigh: tuple[float, float] | None = None

    def __post_init__(self) -> None:
        given = [x is not None for x in (self.zeta, self.per_mode, self.rayleigh)]
        if sum(given) != 1:
            raise ModelError("Damping: give exactly one of zeta=, per_mode=, rayleigh=")
        if self.zeta is not None and not 0 <= self.zeta < 1:
            raise ModelError(f"Damping: zeta is a ratio in [0, 1), got {self.zeta!r}")

    def _kwargs(self) -> dict[str, Any]:
        """The keywords of the sweeps (harmonic, psd, spectrum)."""
        if self.zeta is not None:
            return {"zeta": float(self.zeta)}
        if self.per_mode is not None:
            return {"zetas": [float(x) for x in self.per_mode]}
        assert self.rayleigh is not None
        return {"rayleigh": (float(self.rayleigh[0]), float(self.rayleigh[1]))}

    def _object(self) -> Any:
        """The damping object of the time histories."""
        if self.zeta is not None:
            return float(self.zeta)
        if self.per_mode is not None:
            return {"per_mode": [float(x) for x in self.per_mode]}
        assert self.rayleigh is not None
        return {"rayleigh": (float(self.rayleigh[0]), float(self.rayleigh[1]))}

@_strict
@dataclasses.dataclass(frozen=True)
class CaseHistory:
    """A load case driven by a piecewise-linear time function.

    Attributes
    ----------
    case : keta.kinds.Case
        The case whose load vector is applied.
    times : sequence of float
        The times of the function [s], ascending.
    values : sequence of float
        Its values (the factor of the case's loads) at those times.
    """

    case: Any
    times: Sequence[float]
    values: Sequence[float]

    def __post_init__(self) -> None:
        if len(self.times) != len(self.values) or not self.times:
            raise ModelError("CaseHistory: times and values are two non-empty sequences of the same length")

@_strict
@dataclasses.dataclass(frozen=True)
class GroundMotion:
    """A ground acceleration along a global direction.

    Attributes
    ----------
    direction : str
        ``"dx"``, ``"dy"`` or ``"dz"``.
    accelerations : sequence of float
        The acceleration at each time step [m/s^2] (relative displacements are returned).
    """

    direction: str
    accelerations: Sequence[float]

    def __post_init__(self) -> None:
        if str(self.direction).lower() not in ("dx", "dy", "dz"):
            raise ModelError(f"GroundMotion: direction 'dx', 'dy' or 'dz', got {self.direction!r}"
                             f"{suggest(str(self.direction), ('dx', 'dy', 'dz'))}")

@_strict
@dataclasses.dataclass(frozen=True)
class HarmonicForce:
    """A harmonic force amplitude sin(omega t) on one DOF of a node.

    Attributes
    ----------
    node : keta.kinds.Node
    dof : str
        ``"dx"`` ... ``"rz"``.
    amplitude : float
        [N or N m].
    omega : float
        [rad/s].
    """

    node: Any
    dof: str
    amplitude: float
    omega: float

@_strict
@dataclasses.dataclass(frozen=True)
class Substructure:
    """A superelement of a substructured modal analysis.

    Attributes
    ----------
    bars, shells : sequences of entities
        Its elements.
    n_modes : int
        Its fixed-interface modes kept (0: Guyan condensation only).
    """

    bars: Sequence[Any] = ()
    shells: Sequence[Any] = ()
    n_modes: int = 0

@_strict
@dataclasses.dataclass(frozen=True)
class Device:
    """A seismic device on an elastic link, for the nonlinear time history.

    Attributes
    ----------
    link : keta.kinds.Link
    dof : str
        The link-frame component (``"dx"`` ... ``"rz"``).
    law : DeviceLaw or None
        The hysteresis of the component: ``LeadRubberBearing``, ``FrictionPendulum`` or
        ``BilinearHysteresis`` (None: the link's own linear spring only).
    C : float
        Viscous coefficient of a damper beside the law [N (s/m)^alpha_c], >= 0 (0: none).
    alpha_c : float
        Velocity exponent of the damper F = C |v|^alpha_c [-], > 0.
    v_lin : float
        The damper law is linearised below this velocity [m/s], > 0.
    """

    link: Any
    dof: str
    law: DeviceLaw | None = None
    C: float = 0.0  # noqa: N815
    alpha_c: float = 1.0
    v_lin: float = 1e-4

    def __post_init__(self) -> None:
        if self.law is not None and not isinstance(self.law, DeviceLaw):
            raise TypeError(f"Device: law is a LeadRubberBearing, FrictionPendulum or BilinearHysteresis "
                            f"(keta.params), got {self.law!r}")
        if not self.C >= 0:
            raise ModelError(f"Device: C must be >= 0, got {self.C!r}")
        if not self.alpha_c > 0 or not self.v_lin > 0:
            raise ModelError(f"Device: alpha_c and v_lin must be > 0, got {self.alpha_c!r} and {self.v_lin!r}")

    def _raw(self) -> dict[str, Any]:
        d: dict[str, Any] = {"law": "none"} if self.law is None else self.law._raw()
        d.update(C=float(self.C), alpha_c=float(self.alpha_c), v_lin=float(self.v_lin))
        return d

class DeviceLaw:
    """The base of the hysteresis laws of a ``Device`` (not built directly): ``LeadRubberBearing``,
    ``FrictionPendulum``, ``BilinearHysteresis``. Forces in N and displacements in m on a
    translation (N m and rad on a rotation)."""

    _kind: ClassVar[str] = ""

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        if type(self) is DeviceLaw:
            raise TypeError("keta.params.DeviceLaw is the base of the device laws: build a LeadRubberBearing, "
                            "FrictionPendulum or BilinearHysteresis")

    @property
    def kind(self) -> str:
        """The kernel's name of the law."""
        return self._kind

    def _raw(self) -> dict[str, Any]:
        return {"law": self._kind, **{f.name: float(getattr(self, f.name))
                                      for f in dataclasses.fields(self)}}  # type: ignore[arg-type]

    def _positive(self, *names: str) -> None:
        for name in names:
            v = getattr(self, name)
            if not v > 0:
                raise ModelError(f"{type(self).__name__}: {name} must be > 0, got {v!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class LeadRubberBearing(DeviceLaw):
    """A lead-rubber bearing: a bilinear hysteresis with kinematic hardening, elastic k1 up to the
    yield displacement Qd / (k1 - k2), then the post-elastic k2 on the line of intercept Qd at zero
    displacement.

    Attributes
    ----------
    k1 : float
        Elastic stiffness [N/m], > 0.
    Qd : float
        Characteristic strength, the force of the post-elastic branch at zero displacement [N], > 0.
    k2 : float
        Post-elastic stiffness [N/m], in [0, k1).
    """

    _kind = "lrb"
    k1: float
    Qd: float  # noqa: N815
    k2: float

    def __post_init__(self) -> None:
        self._positive("k1", "Qd")
        if not 0 <= self.k2 < self.k1:
            raise ModelError(f"LeadRubberBearing: k2 in [0, k1), got k2 = {self.k2!r}, k1 = {self.k1!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class FrictionPendulum(DeviceLaw):
    """A friction pendulum (curved surface slider): a bilinear hysteresis, the friction force mu W
    reached at the displacement dy, then the restoring stiffness W / R.

    Attributes
    ----------
    W : float
        Vertical load on the slider [N], > 0.
    R : float
        Radius of the sliding surface [m], > 0.
    mu : float
        Friction coefficient [-], > 0.
    dy : float
        Displacement at which the friction is mobilised [m] (default 1e-3), > 0.
    """

    _kind = "fps"
    W: float  # noqa: N815
    R: float  # noqa: N815
    mu: float
    dy: float = 1e-3

    def __post_init__(self) -> None:
        self._positive("W", "R", "mu", "dy")

@_strict
@dataclasses.dataclass(frozen=True)
class BilinearHysteresis(DeviceLaw):
    """A bilinear hysteresis with kinematic hardening (elastic-perfectly plastic when alpha = 0).

    Attributes
    ----------
    k : float
        Elastic stiffness [N/m], > 0.
    fy : float
        Yield force [N], > 0.
    alpha : float
        Post-yield stiffness over k [-], in [0, 1).
    """

    _kind = "bilinear"
    k: float
    fy: float
    alpha: float = 0.0

    def __post_init__(self) -> None:
        self._positive("k", "fy")
        if not 0 <= self.alpha < 1:
            raise ModelError(f"BilinearHysteresis: alpha in [0, 1), got {self.alpha!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class Friction:
    """The friction losses of a tendon (EN 1992-1-1 5.10.5.2).

    Attributes
    ----------
    mu : float
        Friction coefficient [1/rad].
    k : float
        Unintentional angular displacement (wobble) [rad/m].
    slip : float
        Anchorage draw-in [m].
    phi_abs : float
        Line friction exp(-phi_abs s) independent of mu [1/m].
    """

    mu: float = 0.19
    k: float = 0.01
    slip: float = 0.006
    phi_abs: float = 0.0

@_strict
@dataclasses.dataclass(frozen=True)
class PrestressSteel:
    """The steel of a tendon, for its elastic and deferred losses.

    Attributes
    ----------
    Ep : float
        Modulus [Pa].
    Ap : float
        Area [m^2] (0: a force-only tendon, no loss).
    fpk : float
        Characteristic tensile strength [Pa] (0: no relaxation).
    rho1000 : float
        Relaxation at 1000 h [%].
    relaxation_class : int
        EN 1992-1-1 3.3.2 class 1, 2 or 3.
    relaxation : str
        ``"ec2"`` (EN 1992-1-1 3.3.2) or ``"bpel"`` (BPEL 91 annex 2, equivalent time).
    relax_teb_days : float
        Heat-cured pretension: the equivalent time of the curing [days] (EN 1992-1-1 10.3.2).
    thermal_loss : float
        Heat-cured pretension: the thermal loss [Pa].
    """

    Ep: float = 195e9  # noqa: N815
    Ap: float = 0.0  # noqa: N815
    fpk: float = 0.0
    rho1000: float = 2.5
    relaxation_class: int = 2
    relaxation: str = "ec2"
    relax_teb_days: float = 0.0
    thermal_loss: float = 0.0

    def __post_init__(self) -> None:
        check_units("PrestressSteel", {"Ep": MODULUS, "fpk": STRENGTH}, {"Ep": self.Ep, "fpk": self.fpk})
        if self.relaxation not in ("ec2", "bpel"):
            raise ModelError(f"PrestressSteel: relaxation 'ec2' or 'bpel', got {self.relaxation!r}")
        if self.relaxation_class not in (1, 2, 3):
            raise ModelError(f"PrestressSteel: relaxation_class 1, 2 or 3, got {self.relaxation_class!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class TendonSegment:
    """A cubic piece of a tendon's eccentricity: e(s) = c0 + c1 ds + c2 ds^2 + c3 ds^3, ds = s - s0.

    Attributes
    ----------
    s0, s1 : float
        Its range along the chain [m].
    cy, cz : tuple of float
        The coefficients of e_y and e_z in each bar's section frame.
    """

    s0: float
    s1: float
    cy: Sequence[float] = (0.0, 0.0, 0.0, 0.0)
    cz: Sequence[float] = (0.0, 0.0, 0.0, 0.0)

@_strict
@dataclasses.dataclass(frozen=True)
class Tendon:
    """A prestressing tendon along a chain of bars (``m.tendons.add``).

    Attributes
    ----------
    P0 : float
        The jacking force at the active anchor(s) [N].
    profile : sequence of (s, e_y, e_z)
        The eccentricity, piecewise linear along the chain (s from its origin
        [m], eccentricities in each bar's section frame [m]); or ``segments``.
    segments : sequence of TendonSegment
        Contiguous cubic pieces in place of ``profile`` (exact curvature).
    jack : keta.kinds.Jack or str
        The jacked end(s): ``START``, ``END`` or ``BOTH``.
    friction : Friction
    steel : PrestressSteel
    s_begin, s_end : float
        The part of the chain the tendon runs along [m] (s_end None: to the end).
    name : str
    exact_angle : bool
        N = P cos(slope) in place of the small-slope N = P.
    non_simul : int
        n units tensioned one after the other ((n - 1) / 2n of their own elastic loss).
    free_runs : sequence of (s0, s1)
        Intervals where the tendon runs free of its duct (external tendon): no wobble there.
    force_profile : sequence of (s, P)
        The force given point by point, which replaces friction, wobble and draw-in.
    """

    P0: float  # noqa: N815
    profile: Sequence[tuple[float, float, float]] = ()
    segments: Sequence[TendonSegment] | None = None
    jack: str = "start"
    friction: Friction = dataclasses.field(default_factory=Friction)
    steel: PrestressSteel = dataclasses.field(default_factory=PrestressSteel)
    s_begin: float = 0.0
    s_end: float | None = None
    name: str = ""
    exact_angle: bool = False
    non_simul: int = 1
    free_runs: Sequence[tuple[float, float]] = ()
    force_profile: Sequence[tuple[float, float]] = ()

    def __post_init__(self) -> None:
        if self.segments is not None and self.profile:
            raise ModelError("Tendon: give the profile or the segments, not both")

    def _raw(self) -> dict[str, Any]:
        f, st = self.friction, self.steel
        out: dict[str, Any] = {
            "P0": float(self.P0), "profile": [list(map(float, p)) for p in self.profile],
            "jack": str(getattr(self.jack, "value", self.jack)), "mu": f.mu, "k": f.k, "slip": f.slip,
            "Ep": st.Ep, "Ap": st.Ap, "fpk": st.fpk, "rho1000": st.rho1000, "relaxation_class": st.relaxation_class,
            "s_begin": self.s_begin, "s_end": -1.0 if self.s_end is None else self.s_end, "name": self.name,
            "exact_angle": self.exact_angle, "phi_abs": f.phi_abs, "non_simul": self.non_simul,
            "relaxation": st.relaxation, "relax_teb_days": st.relax_teb_days, "thermal_loss": st.thermal_loss,
            "free_runs": [tuple(map(float, r)) for r in self.free_runs],
            "force_profile": [tuple(map(float, r)) for r in self.force_profile]}
        if self.segments is not None:
            out["segments"] = [{"s0": s.s0, "s1": s.s1, "cy": tuple(s.cy), "cz": tuple(s.cz)} for s in self.segments]
        return out

@_strict
@dataclasses.dataclass(frozen=True)
class PhaseSupport:
    """A support added by a phase: the node and its blocked DOFs (``"dx dy dz"``)."""

    node: Any
    block: str = "dx dy dz"

@_strict
@dataclasses.dataclass(frozen=True)
class Tension:
    """A tensioning action of a phase.

    Attributes
    ----------
    tendon : keta.kinds.Tendon
    fraction : float
        The fraction of its jacking force.
    mode : str
        ``"jack"`` (post-tensioning), ``"bed"`` (pretensioning bed) or ``"release"``.
    unbonded : bool
    group : int
        Tendons of one group are tensioned together.
    """

    tendon: Any
    fraction: float = 1.0
    mode: str = "jack"
    unbonded: bool = False
    group: int = 0

    def __post_init__(self) -> None:
        if self.mode not in ("jack", "bed", "release"):
            raise ModelError(f"Tension: mode 'jack', 'bed' or 'release', got {self.mode!r}"
                             f"{suggest(str(self.mode), ('jack', 'bed', 'release'))}")

@_strict
@dataclasses.dataclass(frozen=True)
class Hinge:
    """A hinge placed or closed by a phase at an end of a bar (``end`` 1: origin, 2: end) on the
    local DOFs it releases (``"rz"``)."""

    bar: Any
    end: int = 1
    dofs: str = "rz"

    def __post_init__(self) -> None:
        if isinstance(self.end, bool) or self.end not in (1, 2):
            raise ModelError(f"Hinge: end 1 (origin) or 2 (end), got {self.end!r}")

_CABLE_ACTIONS = ("length", "horizontal", "end_tension", "thermal", "rupture")

@_strict
@dataclasses.dataclass(frozen=True)
class CableAction:
    """An action on a catenary cable by a phase: ``kind`` ``"length"`` (L0 [m]), ``"horizontal"``
    (H [N]), ``"end_tension"`` [N], ``"thermal"`` (dT [K]) or ``"rupture"``."""

    cable: Any
    kind: str
    value: float = 0.0

    def __post_init__(self) -> None:
        if self.kind not in _CABLE_ACTIONS:
            raise ModelError(f"CableAction: kind {', '.join(_CABLE_ACTIONS)}, got {self.kind!r}"
                             f"{suggest(str(self.kind), _CABLE_ACTIONS)}")

@_strict
@dataclasses.dataclass(frozen=True)
class Phase:
    """A phase of a staged construction (``m.construction.phased``), at its date.

    Attributes
    ----------
    time : float
        The date of the phase [days].
    name : str
        Its name (default ``"phase <n>"``).
    activate, deactivate : sequences of bars
    add_supports : sequence of PhaseSupport
    remove_supports : sequence of nodes
    cases : sequence of cases
        The load cases applied in the phase and kept.
    tension : sequence of Tension
    inject : sequence of tendons
        Tendons grouted in the phase.
    inject_partial : sequence of (tendon, s0, s1)
    activate_age : mapping bar -> float
        The age of the concrete of a bar at its activation [days].
    regime : str
        ``"linear"`` or ``"second_order"``.
    imperfection : mapping node -> 6 floats
    modify_sections : mapping bar -> section
    place_hinges, close_hinges : sequences of Hinge
    cable_actions : sequence of CableAction
    """

    time: float
    name: str | None = None
    activate: Sequence[Any] = ()
    deactivate: Sequence[Any] = ()
    add_supports: Sequence[PhaseSupport] = ()
    remove_supports: Sequence[Any] = ()
    cases: Sequence[Any] = ()
    tension: Sequence[Tension] = ()
    inject: Sequence[Any] = ()
    inject_partial: Sequence[tuple[Any, float, float]] = ()
    activate_age: Any = None
    regime: str = "linear"
    imperfection: Any = None
    modify_sections: Any = None
    place_hinges: Sequence[Hinge] = ()
    close_hinges: Sequence[Hinge] = ()
    cable_actions: Sequence[CableAction] = ()

    def __post_init__(self) -> None:
        if self.regime not in ("linear", "second_order"):
            raise ModelError(f"Phase: regime 'linear' or 'second_order', got {self.regime!r}"
                             f"{suggest(str(self.regime), ('linear', 'second_order'))}")

_CREEP_ENGINES = ("exact", "kelvin", "aaem", "incremental")

@_strict
@dataclasses.dataclass(frozen=True)
class Creep:
    """The creep of a staged construction.

    Attributes
    ----------
    engine : str
        ``"exact"`` (default), ``"kelvin"``, ``"aaem"`` or ``"incremental"``.
    substeps_per_decade : int
        The time steps per decade of age between the phases.
    along_bar : bool
        Creep evaluated along each bar (not only at its middle).
    """

    engine: str = "exact"
    substeps_per_decade: int = 4
    along_bar: bool = False

    def __post_init__(self) -> None:
        if self.engine not in _CREEP_ENGINES:
            raise ModelError(f"Creep: engine {', '.join(_CREEP_ENGINES)}, got {self.engine!r}"
                             f"{suggest(str(self.engine), _CREEP_ENGINES)}")

@_strict
@dataclasses.dataclass(frozen=True)
class Stage:
    """A stage of a staged construction in large displacements: the bars activated, the case
    whose loads are added, the unstrained lengths of cables {cable: L0}."""

    activate: Sequence[Any] = ()
    case: Any = None
    cable_l0: Any = None

@_strict
@dataclasses.dataclass(frozen=True)
class Unknown:
    """An unknown of a tuning: a cable (its unstrained length), a bar (its lack of fit) or a case
    (its factor), with bounds, a cost and a reference value."""

    of: Any
    lower: float = float("-inf")
    upper: float = float("inf")
    cost: float = 0.0
    ref: float = 0.0

_TARGET_MODES = ("equal", "at_most", "at_least", "fit")

@_strict
@dataclasses.dataclass(frozen=True)
class Target:
    """A target of a tuning.

    ``of`` a node with ``comp`` a DOF (``"dz"``: its displacement) or a
    reaction component (``"fz"``); a bar with an internal force (``"My"``) at
    the station ``at`` (relative, among the 11 of the analysis); a cable
    (``comp`` ``"tension"``, at its origin ``at=0`` or its end ``at=1``); a link with a
    link-frame component.

    Attributes
    ----------
    of : entity
    comp : str
    value : float
    mode : str
        ``"equal"``, ``"at_most"``, ``"at_least"`` or ``"fit"`` (least squares).
    weight : float
    at : float
        The station of a bar force (relative; 1.0 the end); the end of a cable tension (0 or 1).
    """

    of: Any
    comp: str
    value: float = 0.0
    mode: str = "equal"
    weight: float = 1.0
    at: float = 0.0

    def __post_init__(self) -> None:
        if self.mode not in _TARGET_MODES:
            raise ModelError(f"Target: mode {', '.join(_TARGET_MODES)}, got {self.mode!r}"
                             f"{suggest(str(self.mode), _TARGET_MODES)}")

def _clean(d: dict[str, Any]) -> dict[str, Any]:
    """The items of a parameter object that were given (None: the kernel's default)."""
    return {k: v for k, v in d.items() if v is not None}

class Law:
    """The base of the typed material laws (not built directly).

    A law is one of the classes below, one per kind the kernel knows, its
    parameters checked at construction (required fields, positivity, ranges)
    and its strengths and moduli watched for an implausible unit
    (``keta.UnitWarning``). SI units: stresses and moduli [Pa], strains [-].
    Tension is positive, compression negative.

    Uniaxial laws (fiber sections ``FiberSection``, ``FiberRebar``, the
    sections of ``keta.rc``, ``keta.rc.uniaxial_path``):

    - memoryless: ``ElasticLaw``, ``ParabolaRectangleLaw``, ``SteelLaw``,
      ``HardeningSteelLaw``, ``SarginLaw``, ``StrandLaw``,
      ``TensionSofteningConcreteLaw``, ``UhpfrcLaw``;
    - with history (``m.material_nonlinear.fiber_frame`` and
      ``keta.rc.uniaxial_path``): ``KinematicSteelLaw``,
      ``KarsanJirsaConcreteLaw``, ``MixedSteelLaw``, and, for
      ``uniaxial_path`` only, ``AsymmetricVonMisesLaw``, ``SimoJuDamageLaw``,
      ``OliverPlasticDamageLaw``;
    - ``CreepingLaw``: a law of a fiber frame given creep (a Kelvin chain) and
      shrinkage.

    Frictional laws of the continua (``m.material_nonlinear.continuum_nonlinear``):
    ``MohrCoulombLaw``, ``DruckerPragerLaw``.

    Attributes
    ----------
    kind : str
        The kernel's name of the law (read only).
    parameters : dict
        Its parameters as the kernel names them (read only; the fields left at
        None are left out).
    """

    _kind: ClassVar[str] = ""
    _strengths: ClassVar[tuple[str, ...]] = ()
    _moduli: ClassVar[tuple[str, ...]] = ()

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        if type(self) is Law:
            raise TypeError("keta.params.Law is the base of the typed laws: build an ElasticLaw, "
                            "ParabolaRectangleLaw, KinematicSteelLaw ... (keta.params.Law.__doc__ lists them)")

    @property
    def kind(self) -> str:
        """The kernel's name of the law."""
        return self._kind

    @property
    def parameters(self) -> dict[str, Any]:
        """The parameters given, as the kernel names them."""
        out: dict[str, Any] = {}
        for f in dataclasses.fields(self):  # type: ignore[arg-type]
            v = getattr(self, f.name)
            if v is None:
                continue
            out[f.name] = float(v) if isinstance(v, bool) else v
        return out

    def _raw(self) -> dict[str, Any]:
        return {"kind": self.kind, **self.parameters}

    def _check(self) -> None:
        """Units, then the signs and ranges of the subclass (``_validate``)."""
        values = {f.name: getattr(self, f.name) for f in dataclasses.fields(self)}  # type: ignore[arg-type]
        rules = {**{k: STRENGTH for k in self._strengths}, **{k: MODULUS for k in self._moduli}}
        check_units(type(self).__name__, rules, values, stacklevel=6)
        self._validate()

    def __post_init__(self) -> None:
        self._check()

    def _validate(self) -> None:
        pass

    def _positive(self, *names: str) -> None:
        for name in names:
            v = getattr(self, name)
            if v is not None and not v > 0:
                raise ModelError(f"{type(self).__name__}: {name} must be > 0, got {v!r}")

    def _nonnegative(self, *names: str) -> None:
        for name in names:
            v = getattr(self, name)
            if v is not None and not v >= 0:
                raise ModelError(f"{type(self).__name__}: {name} must be >= 0, got {v!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class ElasticLaw(Law):
    """A linear elastic law, sigma = E eps, in tension and compression.

    Attributes
    ----------
    E : float
        Young's modulus [Pa], > 0.
    """

    _kind = "elastic"
    _moduli = ("E",)
    E: float  # noqa: N815

    def _validate(self) -> None:
        self._positive("E")

@_strict
@dataclasses.dataclass(frozen=True)
class ParabolaRectangleLaw(Law):
    """The parabola-rectangle law of concrete in compression, no tension (EN 1992-1-1 3.1.7(1)).

    In compression (negative strains, the strain parameters given as positive
    magnitudes): sigma = -fcd (1 - (1 - |eps| / eps_c2)^n) for |eps| <= eps_c2,
    the plateau -fcd from eps_c2 to the ultimate strain eps_cu2; no tension.

    Attributes
    ----------
    fcd : float
        Design compressive strength [Pa], > 0.
    eps_c2 : float
        Strain at the peak [-] (default 2e-3), 0 < eps_c2 < eps_cu2.
    eps_cu2 : float
        Ultimate strain [-] (default 3.5e-3).
    n : float
        Exponent of the parabola (default 2), > 0.
    """

    _kind = "concrete_pr"
    _strengths = ("fcd",)
    fcd: float
    eps_c2: float = 2e-3
    eps_cu2: float = 3.5e-3
    n: float = 2.0

    def _validate(self) -> None:
        self._positive("fcd", "eps_c2", "n")
        if not self.eps_cu2 > self.eps_c2:
            raise ModelError(f"ParabolaRectangleLaw: eps_cu2 must exceed eps_c2, got {self.eps_cu2!r} <= {self.eps_c2!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class SteelLaw(Law):
    """An elastic-perfectly plastic steel, symmetric (EN 1992-1-1 3.2.7(2) b, horizontal branch).

    For the sections of ``keta.rc`` (memoryless).

    Attributes
    ----------
    E : float
        Young's modulus [Pa], > 0.
    fy : float
        Yield strength [Pa], > 0.
    eps_u : float
        Ultimate strain [-], beyond which the stress drops to zero (default 0: no limit), >= 0.
    """

    _kind = "steel"
    _strengths = ("fy",)
    _moduli = ("E",)
    E: float  # noqa: N815
    fy: float
    eps_u: float = 0.0

    def _validate(self) -> None:
        self._positive("E", "fy")
        self._nonnegative("eps_u")

@_strict
@dataclasses.dataclass(frozen=True)
class HardeningSteelLaw(Law):
    """The design reinforcing steel with an inclined top branch (EN 1992-1-1 Figure 3.8, curve B).

    Attributes
    ----------
    E : float
        Young's modulus [Pa], > 0.
    fy : float
        Design yield strength fyk / gamma_s [Pa], > 0.
    k : float
        Ratio (ft / fy)_k [-], > 1.
    eps_uk : float
        Characteristic strain at maximum force [-], > 0.
    eps_ud : float
        Design strain bound [-], 0 < eps_ud <= eps_uk.
    """

    _kind = "steel_hardening"
    _strengths = ("fy",)
    _moduli = ("E",)
    E: float  # noqa: N815
    fy: float
    k: float
    eps_uk: float
    eps_ud: float

    def _validate(self) -> None:
        self._positive("E", "fy", "eps_uk", "eps_ud")
        if not self.k > 1:
            raise ModelError(f"HardeningSteelLaw: k = (ft / fy)_k must be > 1, got {self.k!r}")
        if self.eps_ud > self.eps_uk:
            raise ModelError(f"HardeningSteelLaw: eps_ud must not exceed eps_uk, got {self.eps_ud!r} > {self.eps_uk!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class SarginLaw(Law):
    """The Sargin law of concrete for the structural analysis (EN 1992-1-1 3.1.5, Expression (3.14)).

    Give ``fck`` alone (fcm, Ecm, eps_c1, eps_cu1 then from Table 3.1), or the
    four ``fcm``, ``Ecm``, ``eps_c1``, ``eps_cu1``.

    Attributes
    ----------
    fck : float or None
        Characteristic strength [Pa].
    fcm : float or None
        Mean strength [Pa].
    Ecm : float or None
        Secant modulus [Pa].
    eps_c1, eps_cu1 : float or None
        Strain at the peak and ultimate strain [-] (positive magnitudes).
    """

    _kind = "sargin"
    _strengths = ("fck", "fcm")
    _moduli = ("Ecm",)
    fck: float | None = None
    fcm: float | None = None
    Ecm: float | None = None  # noqa: N815
    eps_c1: float | None = None
    eps_cu1: float | None = None

    def _validate(self) -> None:
        four = (self.fcm, self.Ecm, self.eps_c1, self.eps_cu1)
        if self.fck is not None:
            if any(v is not None for v in four):
                raise ModelError("SarginLaw: give fck alone, or fcm, Ecm, eps_c1 and eps_cu1, not both")
        elif any(v is None for v in four):
            raise ModelError("SarginLaw: give fck, or the four fcm, Ecm, eps_c1 and eps_cu1")
        self._positive("fck", "fcm", "Ecm", "eps_c1", "eps_cu1")

@_strict
@dataclasses.dataclass(frozen=True)
class StrandLaw(Law):
    """The design law of a prestressing steel (EN 1992-1-1 3.3.6(7), Figure 3.10).

    Attributes
    ----------
    Ep : float
        Modulus [Pa] (195 GPa strands, 205 GPa bars), > 0.
    fp01k : float
        Characteristic 0.1 % proof stress [Pa], > 0.
    fpk : float
        Characteristic tensile strength [Pa], > fp01k.
    eps_uk : float
        Characteristic strain at maximum load [-], > 0.
    eps_ud : float
        Design strain bound [-] (0.9 eps_uk recommended; default 0: none), >= 0.
    inclined : bool
        The inclined top branch (default) or the horizontal plateau.
    gamma_s : float
        Partial factor (default 1.15), > 0.
    """

    _kind = "strand"
    _strengths = ("fp01k", "fpk")
    _moduli = ("Ep",)
    Ep: float  # noqa: N815
    fp01k: float
    fpk: float
    eps_uk: float
    eps_ud: float = 0.0
    inclined: bool = True
    gamma_s: float = 1.15

    def _validate(self) -> None:
        self._positive("Ep", "fp01k", "fpk", "eps_uk", "gamma_s")
        self._nonnegative("eps_ud")
        if not self.fpk > self.fp01k:
            raise ModelError(f"StrandLaw: fpk > fp01k is required, got fpk = {self.fpk!r}, fp01k = {self.fp01k!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class TensionSofteningConcreteLaw(Law):
    """Concrete with the parabola-rectangle in compression and a linear tension softening.

    Tension: Et eps up to ``ft``, then a linear softening to zero over the
    strain 2 Gf / (ft lc) beyond the peak (the fracture energy spread over the
    crack band of width ``lc``).

    Attributes
    ----------
    fcd : float
        Compressive strength [Pa], > 0.
    Et : float
        Tensile modulus [Pa], > 0.
    ft : float
        Tensile strength [Pa], > 0.
    Gf : float
        Fracture energy [N/m], > 0.
    lc : float
        Crack band width [m], > 0.
    eps_c2, eps_cu2, n : float
        The compression branch of ``ParabolaRectangleLaw`` (defaults 2e-3, 3.5e-3, 2).
    """

    _kind = "concrete_tension_softening"
    _strengths = ("fcd", "ft")
    _moduli = ("Et",)
    fcd: float
    Et: float  # noqa: N815
    ft: float
    Gf: float  # noqa: N815
    lc: float
    eps_c2: float = 2e-3
    eps_cu2: float = 3.5e-3
    n: float = 2.0

    def _validate(self) -> None:
        self._positive("fcd", "Et", "ft", "Gf", "lc", "eps_c2", "n")
        if not self.eps_cu2 > self.eps_c2:
            raise ModelError("TensionSofteningConcreteLaw: eps_cu2 must exceed eps_c2")

@_strict
@dataclasses.dataclass(frozen=True)
class UhpfrcLaw(Law):
    """The design (ULS) law of an ultra-high performance fibre-reinforced concrete, class T3 (NF P18-710).

    Compression Ecm eps to fcd = alpha_cc fck / gamma_c, plateau to eps_cud
    (Fig. 3.202); tension to fctk_el / gamma_cf at its elastic strain, then to
    fctfk / (gamma_cf K) at ``eps_u_lim`` (Fig. 3.206), zero beyond.

    Attributes
    ----------
    fck, fcm : float
        Characteristic and mean compressive strengths [Pa], > 0.
    Ecm : float
        Modulus [Pa], > 0.
    fctm : float
        Mean tensile strength [Pa], > 0.
    K : float
        Orientation factor of the fibres [-], > 0.
    fctk_el : float
        Characteristic elastic-limit tensile strength [Pa], > 0.
    fctfk : float
        Characteristic post-cracking strength [Pa], > 0.
    eps_u_lim : float
        Limit strain of the tension branch [-], > 0.
    gamma_c, gamma_cf : float
        Partial factors (defaults 1.5 and 1.3), > 0.
    alpha_cc : float
        Long-term factor (default 0.85), > 0.
    """

    _kind = "bfup_t3"
    _strengths = ("fck", "fcm", "fctm", "fctk_el", "fctfk")
    _moduli = ("Ecm",)
    fck: float
    fcm: float
    Ecm: float  # noqa: N815
    fctm: float
    K: float  # noqa: N815
    fctk_el: float
    fctfk: float
    eps_u_lim: float
    gamma_c: float = 1.5
    gamma_cf: float = 1.3
    alpha_cc: float = 0.85

    def _validate(self) -> None:
        self._positive("fck", "fcm", "Ecm", "fctm", "K", "fctk_el", "fctfk", "eps_u_lim", "gamma_c", "gamma_cf",
                       "alpha_cc")

@_strict
@dataclasses.dataclass(frozen=True)
class KinematicSteelLaw(Law):
    """A bilinear steel with linear kinematic hardening (history: Bauschinger effect).

    sigma = E (eps - eps_p), |sigma - alpha| <= fy, the elastoplastic tangent
    b E; unloading at E, an elastic range 2 fy wide.

    Attributes
    ----------
    E : float
        Young's modulus [Pa], > 0.
    fy : float
        Yield strength [Pa], > 0.
    b : float
        Hardening ratio, the plastic tangent over E [-], 0 <= b < 1.
    """

    _kind = "steel_kinematic"
    _strengths = ("fy",)
    _moduli = ("E",)
    E: float  # noqa: N815
    fy: float
    b: float = 0.0

    def _validate(self) -> None:
        self._positive("E", "fy")
        if not 0 <= self.b < 1:
            raise ModelError(f"KinematicSteelLaw: b must be in [0, 1), got {self.b!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class KarsanJirsaConcreteLaw(Law):
    """Concrete in compression on the parabola-rectangle envelope, unloading and reloading on the
    Karsan-Jirsa line to its residual strain (history); no tension.

    Attributes
    ----------
    fcd : float
        Compressive strength of the envelope [Pa], > 0.
    """

    _kind = "concrete_kj"
    _strengths = ("fcd",)
    fcd: float

    def _validate(self) -> None:
        self._positive("fcd")

@_strict
@dataclasses.dataclass(frozen=True)
class MixedSteelLaw(Law):
    """A steel with linear mixed (isotropic and kinematic) hardening (history).

    The yield stress grows by H per unit plastic strain, a share ``iso`` of it
    isotropic, the rest kinematic; the elastoplastic tangent is E H / (E + H).

    Attributes
    ----------
    E : float
        Young's modulus [Pa], > 0.
    fy : float
        Initial yield strength [Pa], > 0.
    H : float
        Plastic modulus [Pa], >= 0.
    iso : float
        Isotropic share [-], in [0, 1] (1: isotropic, 0: kinematic).
    """

    _kind = "steel_mixed"
    _strengths = ("fy",)
    _moduli = ("E",)
    E: float  # noqa: N815
    fy: float
    H: float  # noqa: N815
    iso: float = 1.0

    def _validate(self) -> None:
        self._positive("E", "fy")
        self._nonnegative("H")
        if not 0 <= self.iso <= 1:
            raise ModelError(f"MixedSteelLaw: iso must be in [0, 1], got {self.iso!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class AsymmetricVonMisesLaw(Law):
    """A uniaxial modified von Mises law: distinct tension and compression yield stresses with their own
    isotropic hardening on one effective plastic strain (``keta.rc.uniaxial_path`` only).

    Attributes
    ----------
    E : float
        Young's modulus [Pa], > 0.
    ft0, fc0 : float
        Initial yield stresses in tension and in compression (magnitudes) [Pa], > 0.
    Ht, Hc : float
        Their hardening moduli [Pa], >= 0.
    """

    _kind = "asym_von_mises"
    _strengths = ("ft0", "fc0")
    _moduli = ("E",)
    E: float  # noqa: N815
    ft0: float
    Ht: float  # noqa: N815
    fc0: float
    Hc: float  # noqa: N815

    def _validate(self) -> None:
        self._positive("E", "ft0", "fc0")
        self._nonnegative("Ht", "Hc")

@_strict
@dataclasses.dataclass(frozen=True)
class SimoJuDamageLaw(Law):
    """An elastic-damage law (Simo and Ju): d = 1 - r0 (1 - A) / r - A exp(B (r0 - r)), r the largest
    sqrt(sigma^2 / E) of the history, sigma = (1 - d) E eps (``keta.rc.uniaxial_path`` only).

    Attributes
    ----------
    E : float
        Young's modulus [Pa], > 0.
    r0 : float
        Initial damage threshold [Pa^0.5], > 0.
    A, B : float
        The shape parameters of the damage evolution [-] and [Pa^-0.5].
    """

    _kind = "damage_simo_ju"
    _moduli = ("E",)
    E: float  # noqa: N815
    r0: float
    A: float  # noqa: N815
    B: float  # noqa: N815

    def _validate(self) -> None:
        self._positive("E", "r0")

@_strict
@dataclasses.dataclass(frozen=True)
class OliverPlasticDamageLaw(Law):
    """A plastic-damage law (Oliver): exponential damage of threshold r0 (beta = 1 in tension, 1 / n in
    compression) with isotropic plasticity of the nominal stress |sigma| <= fy + h ebar
    (``keta.rc.uniaxial_path`` only).

    Attributes
    ----------
    E : float
        Young's modulus [Pa], > 0.
    fy : float
        Initial yield stress [Pa], > 0.
    h : float
        Plastic hardening modulus [Pa], >= 0.
    r0 : float
        Initial damage threshold [Pa^0.5], > 0.
    A : float
        Damage shape parameter [-].
    n : float
        Ratio of the compressive to the tensile threshold [-], > 0.
    """

    _kind = "plastic_damage_oliver"
    _strengths = ("fy",)
    _moduli = ("E",)
    E: float  # noqa: N815
    fy: float
    h: float
    r0: float
    A: float  # noqa: N815
    n: float

    def _validate(self) -> None:
        self._positive("E", "fy", "r0", "n")
        self._nonnegative("h")

@_strict
@dataclasses.dataclass(frozen=True)
class KelvinChain:
    """The creep of a fiber: a non-aging Kelvin chain, the creep strain sum a_i s (1 - exp(-t / tau_i))
    under a constant driving stress s (EN 1992-1-1 3.1.4(4) nonlinear creep beyond 0.45 fck when
    ``fck`` > 0).

    Attributes
    ----------
    a : sequence of float
        The compliances of the units [1/Pa], >= 0, at most 6.
    tau : sequence of float
        Their retardation times [days], > 0, as many as ``a``.
    fck : float
        Characteristic strength [Pa] for the nonlinear creep (default 0: linear).
    """

    a: Sequence[float]
    tau: Sequence[float]
    fck: float = 0.0

    def __post_init__(self) -> None:
        if len(self.a) != len(self.tau) or not 1 <= len(self.a) <= 6:
            raise ModelError(f"KelvinChain: a and tau paired, 1 to 6 units, got {len(self.a)} and {len(self.tau)}")
        if any(not x >= 0 for x in self.a) or any(not t > 0 for t in self.tau):
            raise ModelError("KelvinChain: compliances a >= 0 and times tau > 0")
        if self.fck:
            check_units("KelvinChain", {"fck": STRENGTH}, {"fck": self.fck})

    def _raw(self) -> dict[str, Any]:
        return {"a": [float(x) for x in self.a], "tau": [float(t) for t in self.tau], "fck": float(self.fck)}

@_strict
@dataclasses.dataclass(frozen=True)
class CreepingLaw(Law):
    """A law of a fiber frame (``m.material_nonlinear.fiber_frame``) given creep and shrinkage.

    The creep strain of the Kelvin chain and the shrinkage of the table enter
    the law as imposed strains, integrated over the time steps of the stages.

    Attributes
    ----------
    law : keta.params.Law
        The mechanical law (any uniaxial law of a fiber frame).
    creep : KelvinChain or None
        The creep of the fibers.
    shrinkage : sequence of (age [days], strain [-])
        The shrinkage strain against the age of the concrete (negative:
        shortening), piecewise linear, counted from the activation.
    """

    law: Law
    creep: KelvinChain | None = None
    shrinkage: Sequence[tuple[float, float]] = ()

    def __post_init__(self) -> None:
        if not isinstance(self.law, Law) or isinstance(self.law, CreepingLaw):
            raise TypeError(f"CreepingLaw: law is a typed keta.params law (not a CreepingLaw), got {self.law!r}")
        if self.creep is not None and not isinstance(self.creep, KelvinChain):
            raise TypeError(f"CreepingLaw: creep is a keta.params.KelvinChain, got {self.creep!r}")
        if self.creep is None and not self.shrinkage:
            raise ModelError("CreepingLaw: give the creep, the shrinkage or both")

    @property
    def kind(self) -> str:
        return self.law.kind

    @property
    def parameters(self) -> dict[str, Any]:
        d = dict(self.law.parameters)
        if self.creep is not None:
            d["creep"] = self.creep._raw()
        if self.shrinkage:
            d["shrink"] = [(float(t), float(e)) for t, e in self.shrinkage]
        return d

_FRICTION_FITS = ("outer", "inner", "plane_strain")

def _frictional(law: Law, c: float, phi: float, psi: float | None) -> None:
    name = type(law).__name__
    if not c >= 0:
        raise ModelError(f"{name}: c must be >= 0 [Pa], got {c!r}")
    if not 0 <= phi < math.pi / 2:
        raise ModelError(f"{name}: phi in [0, pi/2) [rad], got {phi!r}")
    if psi is not None and not 0 <= psi <= phi:
        raise ModelError(f"{name}: psi in [0, phi] [rad], got {psi!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class MohrCoulombLaw(Law):
    """A Mohr-Coulomb frictional material of the continua (associated when psi = phi).

    Attributes
    ----------
    c : float
        Cohesion [Pa], >= 0.
    phi : float
        Friction angle [rad], in [0, pi/2).
    psi : float or None
        Dilatancy angle [rad], in [0, phi] (None: phi, associated).
    H : float
        Hardening modulus of the cohesion against the effective plastic strain [Pa] (default 0).
    """

    _kind = "mohr_coulomb"
    c: float = 0.0
    phi: float = 0.0
    psi: float | None = None
    H: float = 0.0  # noqa: N815

    def _validate(self) -> None:
        _frictional(self, self.c, self.phi, self.psi)

@_strict
@dataclasses.dataclass(frozen=True)
class DruckerPragerLaw(Law):
    """A Drucker-Prager frictional material of the continua, its cone fitted on the Mohr-Coulomb one.

    Attributes
    ----------
    c : float
        Cohesion [Pa], >= 0.
    phi : float
        Friction angle [rad], in [0, pi/2).
    psi : float or None
        Dilatancy angle [rad], in [0, phi] (None: phi, associated).
    H : float
        Hardening modulus of the cohesion [Pa] (default 0).
    fit : str
        ``"outer"`` (the cone through the compressive meridians, default),
        ``"inner"`` (the tensile meridians) or ``"plane_strain"``.
    """

    _kind = "drucker_prager"
    c: float = 0.0
    phi: float = 0.0
    psi: float | None = None
    H: float = 0.0  # noqa: N815
    fit: str = "outer"

    def _validate(self) -> None:
        _frictional(self, self.c, self.phi, self.psi)
        if self.fit not in _FRICTION_FITS:
            raise ModelError(f"DruckerPragerLaw: fit {', '.join(_FRICTION_FITS)}, got {self.fit!r}"
                             f"{suggest(str(self.fit), _FRICTION_FITS)}")

_DRYING_FACES = ("ymin", "ymax", "zmin", "zmax")

@_strict
@dataclasses.dataclass(frozen=True)
class Drying:
    """The drying of a rectangular fiber section (Bazant-Najjar diffusion of the humidity h on the fiber
    grid), each fiber shrinking by eps_inf ((1 - h^3) - (1 - h0^3)).

    Attributes left None take the kernel's default.

    Attributes
    ----------
    faces : sequence of str
        The exposed faces among ``"ymin"``, ``"ymax"``, ``"zmin"``, ``"zmax"``.
    h_env : float or None
        Ambient relative humidity [-] in [0, 1] (default 0.6).
    h0 : float or None
        Initial relative humidity [-] in [0, 1] (default 1).
    D1 : float or None
        Diffusivity at saturation [m^2/day] (default 1e-5), > 0.
    alpha0, hc, n : float or None
        The Bazant-Najjar shape of the diffusivity (defaults 0.05, 0.75, 15).
    surface : float or None
        Surface emissivity [m/day] (default 0: h = h_env on the face).
    eps_inf : float or None
        Ultimate shrinkage at h = 0 [-] (default -500e-6).
    substeps : int or None
        Diffusion steps per time step (default 1).
    """

    faces: Sequence[str]
    h_env: float | None = None
    h0: float | None = None
    D1: float | None = None  # noqa: N815
    alpha0: float | None = None
    hc: float | None = None
    n: float | None = None
    surface: float | None = None
    eps_inf: float | None = None
    substeps: int | None = None

    def __post_init__(self) -> None:
        if isinstance(self.faces, str) or not self.faces:
            raise ModelError("Drying: faces is a sequence of 'ymin', 'ymax', 'zmin', 'zmax'")
        for f in self.faces:
            if f not in _DRYING_FACES:
                raise ModelError(f"Drying: unknown face {f!r}{suggest(str(f), _DRYING_FACES)}")
        for name in ("h_env", "h0"):
            v = getattr(self, name)
            if v is not None and not 0 <= v <= 1:
                raise ModelError(f"Drying: {name} is a relative humidity in [0, 1], got {v!r}")
        for name in ("D1", "substeps"):
            v = getattr(self, name)
            if v is not None and not v > 0:
                raise ModelError(f"Drying: {name} must be > 0, got {v!r}")

    def _raw(self) -> dict[str, Any]:
        d = _clean({f.name: getattr(self, f.name) for f in dataclasses.fields(self)})
        d["faces"] = list(self.faces)
        return d

@_strict
@dataclasses.dataclass(frozen=True)
class Response:
    """The response of an influence line or surface.

    ``of`` a node: ``comp`` a DOF (``"dz"``: its displacement) or a reaction
    component (``"fz"``); ``of`` a bar: an internal force (``"My"``) or a DOF
    of its section (``"dz"``) at ``at`` (relative) or ``at_m`` [m] along it.
    """

    of: Any
    comp: str
    at: float | None = None
    at_m: float | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class Convoy:
    """A convoy of axles and distributed segments, for the extremes on an influence line.

    Attributes
    ----------
    axles : sequence of (offset [m], load [N])
    segments : sequence of (start [m], length [m], total load [N])
        Uniformly distributed loads over a length.
    """

    axles: Sequence[tuple[float, float]] = ()
    segments: Sequence[tuple[float, float, float]] = ()

    def _raw(self) -> dict[str, Any]:
        return {"axles": [tuple(map(float, a)) for a in self.axles],
                "segments": [tuple(map(float, s)) for s in self.segments]}

@_strict
@dataclasses.dataclass(frozen=True)
class Vehicle:
    """A vehicle of a multi-vehicle extreme on an influence line: its axles and the lengths, beyond
    the span of its axles, that it occupies (no other vehicle there) and where it removes the
    concomitant UDL (inside the occupancy).

    Attributes
    ----------
    convoy : Convoy
        Its axles (offset from the reference [m], load [N]); no segment.
    occ_back, occ_front : float
        The occupancy behind the least offset and beyond the largest [m].
    rem_back, rem_front : float
        The UDL removal, the same way [m].
    """

    convoy: Convoy
    occ_back: float = 0.0
    occ_front: float = 0.0
    rem_back: float = 0.0
    rem_front: float = 0.0

    def _raw(self) -> dict[str, Any]:
        if not isinstance(self.convoy, Convoy):
            raise TypeError(f"Vehicle: a keta.params.Convoy is expected, got {self.convoy!r}")
        if self.convoy.segments:
            raise ModelError("Vehicle: point axles only (the convoy has distributed segments)")
        return {"axles": self.convoy._raw()["axles"], "occ_back": float(self.occ_back),
                "occ_front": float(self.occ_front), "rem_back": float(self.rem_back),
                "rem_front": float(self.rem_front)}

@_strict
@dataclasses.dataclass(frozen=True)
class SprungAxle:
    """An axle of a vehicle on its suspension, for the vehicle-bridge interaction of
    ``m.dynamics.rail_speed_sweep``.

    Attributes
    ----------
    offset : float
        Its distance behind the first axle, >= 0 [m].
    m_wheel, m_body : float
        The unsprung and the sprung masses [kg].
    k : float
        The suspension stiffness [N/m].
    c : float
        The suspension damping [N s/m].
    """

    offset: float
    m_wheel: float
    m_body: float
    k: float
    c: float = 0.0

    def _raw(self) -> dict[str, float]:
        if self.offset < 0:
            raise ModelError(f"SprungAxle: the offset behind the first axle is >= 0, got {self.offset}")
        return {"offset": -float(self.offset), "m_wheel": float(self.m_wheel), "m_body": float(self.m_body),
                "k": float(self.k), "c": float(self.c)}

@_strict
@dataclasses.dataclass(frozen=True)
class AeroTable:
    """Aerodynamic coefficients tabulated against the incidence alpha [rad]."""

    alpha: Sequence[float]
    cd: Sequence[float]
    cl: Sequence[float]
    cm: Sequence[float]

    def _raw(self) -> dict[str, Any]:
        return {"alpha": list(self.alpha), "cd": list(self.cd), "cl": list(self.cl), "cm": list(self.cm)}

@_strict
@dataclasses.dataclass(frozen=True)
class AeroSlopes:
    """Aerodynamic coefficients at the mean incidence and their slopes dCl/dalpha, dCm/dalpha [1/rad]."""

    cd: float
    cl: float
    cm: float
    dcl: float = 0.0
    dcm: float = 0.0

    def _raw(self) -> dict[str, Any]:
        return {"cd": self.cd, "cl": self.cl, "cm": self.cm, "dcl": self.dcl, "dcm": self.dcm}

@_strict
@dataclasses.dataclass(frozen=True)
class WindSpec:
    """A turbulent wind on a deck (EN 1991-1-4 profile, spectra, coherence, aerodynamics).

    Attributes left None take the kernel's default. ``vb`` basic wind speed
    [m/s], ``z0`` roughness length [m], ``zmin`` [m], ``rho`` air density
    [kg/m^3], ``co`` orography factor, ``kI`` turbulence factor, ``spectrum``
    ``"EN1991"`` or ``"von_karman"``, ``rv``, ``rw`` the ratios of the v and w
    turbulence, ``lv``, ``lw`` their length scales [m], ``coherence`` [[Cy, Cz]
    x 3], ``wind_dir`` (x, y, z), ``B`` deck width [m], ``aero`` an AeroTable
    or AeroSlopes, ``alpha0`` mean incidence [rad], ``admittance``,
    ``aeroelastic``, ``zeta`` structural damping, ``n_log``, ``per_mode``,
    ``duration`` [s].
    """

    vb: float | None = None
    z0: float | None = None
    zmin: float | None = None
    rho: float | None = None
    co: float | None = None
    kI: float | None = None  # noqa: N815
    spectrum: str | None = None
    rv: float | None = None
    rw: float | None = None
    lv: float | None = None
    lw: float | None = None
    coherence: Any = None
    wind_dir: tuple[float, float, float] | None = None
    B: float | None = None  # noqa: N815
    aero: AeroTable | AeroSlopes | None = None
    alpha0: float | None = None
    admittance: Any = None
    aeroelastic: bool | None = None
    zeta: float | None = None
    n_log: int | None = None
    per_mode: Any = None
    duration: float | None = None

    def _raw(self) -> dict[str, Any]:
        d = _clean({f.name: getattr(self, f.name) for f in dataclasses.fields(self)})
        if "aero" in d:
            d["aero"] = d["aero"]._raw()
        return d

@_strict
@dataclasses.dataclass(frozen=True)
class Backstay:
    """A side span of a suspension cable to an anchorage: the anchor point (x, y, z), the saddle
    regime ``"clamped"`` or ``"frictionless"``, its horizontal tension [N] (None: free), an existing
    anchor node."""

    anchor: tuple[float, float, float]
    regime: str = "clamped"
    back_h: float | None = None
    anchor_node: Any = None

@_strict
@dataclasses.dataclass(frozen=True)
class Suspension:
    """A suspension main cable and its hangers (``m.suspension``).

    Attributes
    ----------
    left, right : (x, y, z)
        The saddles [m].
    hanger_x : sequence of float
        The abscissae of the hangers from the left saddle [m].
    hanger_load : sequence of float
        The load each hanger carries [N].
    hanger_deck_nodes : sequence of nodes
        The deck node of each hanger.
    cable_material, cable_section, hanger_material, hanger_section : entities
    target_sag : float or None
        The sag of the cable [m]; or ``target_h``, its horizontal tension [N].
    hanger_kind : str
        ``"truss"`` or ``"beam"``.
    left_node, right_node : nodes or None
        Existing saddle (or tower-top) nodes; None: new nodes, fixed if ``fix_saddles``.
    deck_bars : sequence of bars
    back_left, back_right : Backstay or None
    hanger_deck : sequence of (x, z)
        The deck points of the hangers when they are not straight below.
    hanger_weight : float
        The weight of a hanger [N/m] (``hanger_load`` then the load at the cable node).
    """

    left: tuple[float, float, float]
    right: tuple[float, float, float]
    hanger_x: Sequence[float]
    hanger_load: Sequence[float]
    hanger_deck_nodes: Sequence[Any]
    cable_material: Any
    cable_section: Any
    hanger_material: Any
    hanger_section: Any
    target_sag: float | None = None
    target_h: float | None = None
    hanger_kind: str = "truss"
    left_node: Any = None
    right_node: Any = None
    fix_saddles: bool = True
    deck_bars: Sequence[Any] = ()
    back_left: Backstay | None = None
    back_right: Backstay | None = None
    hanger_deck: Sequence[tuple[float, float]] = ()
    hanger_weight: float = 0.0

@_strict
@dataclasses.dataclass(frozen=True)
class Exposure:
    """A fire exposure: ``kind`` ``"iso834"``, ``"hydrocarbon"``, ``"hcm"``, ``"adiabatic"``,
    ``"constant"`` (``temp``), ``"gas_table"`` or ``"wall_table"`` (``table``), with a
    protection and a convection."""

    kind: str
    temp: float | None = None
    table: Any = None
    protection: Any = None
    convection: Any = None

    def _raw(self) -> dict[str, Any]:
        return _clean({"kind": self.kind, "temp": self.temp, "table": self.table, "protection": self.protection,
                       "convection": self.convection})

@_strict
@dataclasses.dataclass(frozen=True)
class Rebar:
    """A reinforcement bar group of a fire section: ``diameter`` [m] or ``area`` [m^2], ``count``,
    ``placement`` ``"sup"`` / ``"inf"`` / ``"local"`` with ``cover`` [m] or (y, z) [m], ``fyk``,
    ``E`` [Pa], the steel class ``cls`` and the ``forming``."""

    count: int = 1
    diameter: float | None = None
    area: float | None = None
    placement: str = "inf"
    cover: float | None = None
    y: float | None = None
    z: float | None = None
    fyk: float | None = None
    E: float | None = None  # noqa: N815
    cls: str | None = None
    forming: str | None = None

    def _raw(self) -> dict[str, Any]:
        return _clean({f.name: getattr(self, f.name) for f in dataclasses.fields(self)})

@_strict
@dataclasses.dataclass(frozen=True)
class FireSection:
    """The heated section of a fire bar: ``kind`` ``"slab"``, ``"rectangle"`` or ``"perimeter"``,
    ``thickness`` and ``width`` [m], the exposed faces {"sup", "inf", "pz", "mz": exposure index (from
    1)}, a ``polygon``, per-segment exposures, the ``mesh`` size."""

    kind: str
    thickness: float | None = None
    width: float | None = None
    exposures: Any = None
    polygon: Any = None
    segment_exposures: Any = None
    mesh: Any = None

    def _raw(self) -> dict[str, Any]:
        d = _clean({f.name: getattr(self, f.name) for f in dataclasses.fields(self)})
        if "exposures" in d and isinstance(d["exposures"], dict):
            d["exposures"] = {k: int(v) - 1 for k, v in d["exposures"].items()}
        if "segment_exposures" in d:
            d["segment_exposures"] = [int(v) - 1 for v in d["segment_exposures"]]
        return d

@_strict
@dataclasses.dataclass(frozen=True)
class FireBar:
    """A bar exposed to fire: its heated section, the concrete ``fck`` [Pa], ``tension`` (the concrete
    tension strength counted), ``aggregate``, ``moisture`` [%], ``lambda_alpha``, its rebars."""

    bar: Any
    section: FireSection
    fck: float | None = None
    tension: bool | None = None
    aggregate: str | None = None
    moisture: float | None = None
    lambda_alpha: str | None = None
    rebars: Sequence[Rebar] = ()

    def __post_init__(self) -> None:
        check_units("FireBar", {"fck": STRENGTH}, {"fck": self.fck})

@_strict
@dataclasses.dataclass(frozen=True)
class SoilZone:
    """A zone of a soil along a bar, up to the abscissa ``xl`` [m] (the last zone to the bar end):
    the moduli ``kfx``, ``kfy``, ``kfz`` [Pa] and ``kmx`` [N m/rad per m]."""

    kfx: float = 0.0
    kfy: float = 0.0
    kfz: float = 0.0
    kmx: float = 0.0
    xl: float | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class SoilPlastic:
    """The pseudo-plastic thresholds of a soil: ``side`` ``"pos"``, ``"neg"`` or ``"both"``, ``ffx``,
    ``ffy``, ``ffz`` [N/m], ``fmx`` [N m/m]."""

    side: str = "both"
    ffx: float | None = None
    ffy: float | None = None
    ffz: float | None = None
    fmx: float | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class Soil:
    """The zoned, possibly pseudo-plastic soil of a bar (``m.soil.pse``)."""

    zones: Sequence[SoilZone]
    plastic: SoilPlastic | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class EarthLayer:
    """A soil layer of a retaining wall's earth-pressure springs (``m.supports.earth_pressure``).

    ``top``, ``bottom`` [m] along ``up``; ``sv_top`` the vertical stress at its top [Pa]; ``gamma``
    [N/m^3]; ``Ka``, ``K0``, ``Kp`` the pressure coefficients; ``c`` the cohesion [Pa] with ``Kac``,
    ``Kpc``; the subgrade modulus kh = kh_A + kh_B (top - y)^kh_kappa [N/m^3].
    """

    top: float
    bottom: float
    gamma: float
    Ka: float  # noqa: N815
    K0: float  # noqa: N815
    Kp: float  # noqa: N815
    sv_top: float = 0.0
    c: float = 0.0
    Kac: float = 0.0  # noqa: N815
    Kpc: float = 0.0  # noqa: N815
    kh_A: float = 0.0  # noqa: N815
    kh_B: float = 0.0  # noqa: N815
    kh_kappa: float = 1.0

@_strict
@dataclasses.dataclass(frozen=True)
class FiberRebar:
    """A rebar of a fiber section.

    Attributes
    ----------
    y, z : float
        Its position in the section [m].
    A : float
        Its area [m^2], > 0.
    law : Law
        Its law (``SteelLaw``, ``KinematicSteelLaw``, ``MixedSteelLaw`` ...).
    eps0 : float
        Its initial strain [-] (the section functions of ``keta.rc`` only).
    """

    y: float
    z: float
    A: float  # noqa: N815
    law: Law
    eps0: float = 0.0

    def __post_init__(self) -> None:
        if not isinstance(self.law, Law):
            raise TypeError(f"FiberRebar: law is a typed keta.params law (SteelLaw, KinematicSteelLaw ...), "
                            f"got {self.law!r}")
        if not self.A > 0:
            raise ModelError(f"FiberRebar: A must be > 0 [m^2], got {self.A!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class FiberSection:
    """A rectangular fiber section.

    Attributes
    ----------
    b, h : float
        Its width (along y) and height (along z) [m], > 0.
    ny, nz : int
        The fibers across b and across h, >= 1.
    law : Law
        The law of its fibers (a ``CreepingLaw`` to give them creep and shrinkage in the stages of
        ``m.material_nonlinear.fiber_frame``): ElasticLaw, KinematicSteelLaw, MixedSteelLaw,
        KarsanJirsaConcreteLaw, SarginLaw, HardeningSteelLaw, StrandLaw, TensionSofteningConcreteLaw or
        UhpfrcLaw, the laws a fiber frame follows (its rebars likewise).
    rebars : sequence of FiberRebar
    drying : Drying or None
        The drying of the section (``m.material_nonlinear.fiber_frame`` stages).
    """

    b: float
    h: float
    ny: int
    nz: int
    law: Law
    rebars: Sequence[FiberRebar] = ()
    drying: Drying | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.law, Law):
            raise TypeError(f"FiberSection: law is a typed keta.params law (ElasticLaw, ParabolaRectangleLaw ...), "
                            f"got {self.law!r}")
        if self.drying is not None and not isinstance(self.drying, Drying):
            raise TypeError(f"FiberSection: drying is a keta.params.Drying, got {self.drying!r}")
        if not (self.b > 0 and self.h > 0 and self.ny >= 1 and self.nz >= 1):
            raise ModelError(f"FiberSection: b, h > 0 [m] and ny, nz >= 1, got {self.b!r}, {self.h!r}, {self.ny!r}, "
                             f"{self.nz!r}")

@_strict
@dataclasses.dataclass(frozen=True)
class DisplacementControl:
    """A displacement control of a fiber frame: the node, its DOF, the targets of the legs [m, rad],
    the steps per leg."""

    node: Any
    dof: str
    targets: Sequence[float]
    steps_per_leg: int = 10

@_strict
@dataclasses.dataclass(frozen=True)
class FiberStage:
    """A stage of a fiber frame: bars activated, the case and its load steps, a duration [days] in
    time steps (creep and shrinkage between the stages), the activation age."""

    activate: Sequence[Any] = ()
    case: Any = None
    load_steps: int = 1
    duration: float = 0.0
    time_steps: int = 1
    activation_age: float | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class HingeFamily:
    """M-theta laws of a link component following its axial force: [(theta, M)] laws tabulated at
    the ascending axial forces N."""

    link: Any
    N: Sequence[float]  # noqa: N815
    laws: Sequence[tuple[tuple[float, float], ...]]
    dof: str = "rz"
    axial_dof: str = "dx"

@_strict
@dataclasses.dataclass(frozen=True)
class ArcControl:
    """An arc-length control of a link-law path: the arc length, the steps, psi, the stop
    displacement and the sign of the first step."""

    length: float
    steps: int = 100
    psi: float = 0.0
    stop: float | None = None
    sign: int = 1

@_strict
@dataclasses.dataclass(frozen=True)
class Orthotropy:
    """An orthotropic shell material: Ex, Ey [Pa], nu_xy, Gxy, Gxz, Gyz [Pa], the angle of its axes [rad]."""

    Ex: float  # noqa: N815
    Ey: float  # noqa: N815
    nu_xy: float
    Gxy: float  # noqa: N815
    Gxz: float  # noqa: N815
    Gyz: float  # noqa: N815
    angle: float = 0.0

@_strict
@dataclasses.dataclass(frozen=True)
class Ply:
    """A ply of a laminate: thickness [m], E1, E2 [Pa], nu12, G12, G13, G23 [Pa], angle [rad]."""

    t: float
    E1: float  # noqa: N815
    E2: float  # noqa: N815
    nu12: float
    G12: float  # noqa: N815
    G13: float  # noqa: N815
    G23: float  # noqa: N815
    angle: float = 0.0

@_strict
@dataclasses.dataclass(frozen=True)
class Laminate:
    """A laminated shell: its plies from the bottom face, ``z_bottom`` the level of that face from the
    mid-surface [m] (None: centred)."""

    plies: Sequence[Ply]
    z_bottom: float | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class Conductivity:
    """The conductivity of a material in a conduction: ``k`` (isotropic) or ``kx``, ``ky``, ``kz``
    (orthotropic) [W/m/K], ``k1`` its temperature slope, ``capacity`` [J/m^3/K] for a transient."""

    k: float | None = None
    kx: float | None = None
    ky: float | None = None
    kz: float | None = None
    k1: float | None = None
    capacity: float | None = None

    def _raw(self) -> dict[str, Any]:
        return _clean(dataclasses.asdict(self))

@_strict
@dataclasses.dataclass(frozen=True)
class ConductionFace:
    """A face condition of a conduction: the element, its face (from 1), an incoming flux ``q``
    [W/m^2], a convection ``h`` [W/m^2/K] toward ``u_env``."""

    element: Any
    face: int
    q: float | None = None
    h: float | None = None
    u_env: float | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class ConductionLink:
    """A conductance ``k`` [W/K] between two nodes, or between a node and the environment at ``u_env``
    (``b`` None)."""

    a: Any
    k: float
    b: Any = None
    u_env: float | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class Action:
    """The EN 1990 factors of one case in ``m.combinations.extreme``; its nature is the case's kind
    (permanent, settlement or variable). Left None: the rules' value (permanent, settlement).

    Attributes
    ----------
    case : keta.kinds.Case
    gamma_sup, gamma_inf : float or None
        The unfavourable and favourable partial factors.
    psi0, psi1, psi2 : float or None
        The factors of a variable action (required for one).
    exclusive : str or None
        A tag: of the actions sharing it, one at most acts (alternative settlements).
    may_lead : bool or None
        Whether a variable action may lead.
    """

    case: Any
    gamma_sup: float | None = None
    gamma_inf: float | None = None
    psi0: float | None = None
    psi1: float | None = None
    psi2: float | None = None
    exclusive: str | None = None
    may_lead: bool | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class CombinationRules:
    """The partial factors of an annex for ``m.combinations.extreme`` (None: EN 1990's)."""

    gamma_G_sup: float | None = None  # noqa: N815
    gamma_G_inf: float | None = None  # noqa: N815
    gamma_set_sup: float | None = None
    gamma_set_inf: float | None = None
    xi: float | None = None
    eq610ab: bool | None = None

@_strict
@dataclasses.dataclass(frozen=True)
class DeckRules:
    """How ``keta.files.run_deck`` and ``from_deck`` compute where keta and the program the deck
    format comes from differ.

    By default keta applies its own exact reading; each field set to ``True`` takes that
    program's rule instead, to compare a replay with its listings. ``DeckRules.legacy()`` sets
    them all.

    Attributes
    ----------
    convoy_grid_only : bool
        Live-load convoys moved on the step grid of the deck only, not also on the breakpoints of
        the influence line (keta: the exact extremum, equal or above the grid's).
    legacy_creep : bool
        Creep of a construction sequence by the equivalent-time method (keta: the linear
        superposition with the creep law itself).
    legacy_losses : bool
        Tendon losses of a construction sequence in one pass (keta: solved by the structure until
        the losses of every tendon converge).
    legacy_spectrum : bool
        Response spectra computed as that program computes them, its anomalies included (keta:
        EN 1998-1).
    legacy_cables : bool
        That program's own cable rules: its polygon, the jacking loss of sequential tensioning,
        the soil state of a staged soil computation.
    legacy_fire : bool
        Fire computation with every bar carried at the hot centroid of the first one, as that
        program does (keta: each bar at its own hot centroid).
    legacy_bar_end : bool
        The end section of each bar read where that program reads it, a millionth of the length
        before the end, so a load lying in that last millionth is left out of it (keta: the end
        exactly).
    """

    convoy_grid_only: bool = False
    legacy_creep: bool = False
    legacy_losses: bool = False
    legacy_spectrum: bool = False
    legacy_cables: bool = False
    legacy_fire: bool = False
    legacy_bar_end: bool = False

    def __post_init__(self) -> None:
        for f in dataclasses.fields(self):
            if not isinstance(getattr(self, f.name), bool):
                raise TypeError(f"DeckRules.{f.name}: True or False, got {getattr(self, f.name)!r}")

    @classmethod
    def legacy(cls) -> DeckRules:
        """Every rule of the program the deck format comes from."""
        return cls(convoy_grid_only=True, legacy_creep=True, legacy_losses=True, legacy_spectrum=True,
                   legacy_cables=True, legacy_fire=True, legacy_bar_end=True)
