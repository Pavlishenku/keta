"""The choices of the 2.0 API as string enums (re-exported by keta.kinds).

Each member is also its string (``BarKind.BEAM == "beam"``); a function
accepts the member or the string, compared without regard to case, and
refuses any other value naming the closest one.
"""

from __future__ import annotations

import enum
from typing import Any, Literal, TypeVar

from keta._guard import suggest
from keta.errors import ModelError

E = TypeVar("E", bound="Choice")

class Choice(str, enum.Enum):
    """A choice of the API: a member, equal to its string value."""

    def __str__(self) -> str:
        return str(self.value)

    @classmethod
    def _missing_(cls, value: object) -> Any:
        if isinstance(value, str):
            for m in cls:
                if m.value.lower() == value.lower():
                    return m
        return None

def coerce(cls: type[E], value: Any, where: str) -> E:
    """The member of ``cls`` for a member or its string, else a ModelError."""
    if isinstance(value, cls):
        return value
    if isinstance(value, str):
        try:
            return cls(value)
        except ValueError:
            pass
    allowed = [m.value for m in cls]
    hint = suggest(value, allowed) if isinstance(value, str) else ""
    raise ModelError(f"{where}: {value!r} is not a {cls.__name__} ({', '.join(allowed)}){hint}")

class BarKind(Choice):
    """The kind of a bar."""

    BEAM = "beam"
    TRUSS = "truss"
    CABLE = "cable"

class CaseKind(Choice):
    """The nature of the action of a load case (EN 1990 § 4.1.1)."""

    PERMANENT = "permanent"
    VARIABLE = "variable"
    ACCIDENTAL = "accidental"
    SEISMIC = "seismic"
    SETTLEMENT = "settlement"

class Frame(Choice):
    """The frame of a load on a bar."""

    GLOBAL = "global"
    LOCAL = "local"
    PROJECTED = "projected"

class Dof(Choice):
    """A degree of freedom of a node, global axes."""

    DX = "dx"
    DY = "dy"
    DZ = "dz"
    RX = "rx"
    RY = "ry"
    RZ = "rz"

DOFS: tuple[str, ...] = ("dx", "dy", "dz", "rx", "ry", "rz")
DofName = Literal["dx", "dy", "dz", "rx", "ry", "rz"]
"""The name of a degree of freedom, a key of ``m.supports.configure(uplift=, cap=)``: annotate a
mapping built apart as ``dict[keta.kinds.DofName, float]``."""

class Component(Choice):
    """An internal-force component of a bar, local axes.

    Sign convention: ``My > 0`` stretches the fibre ``+z``, ``Mz > 0``
    compresses the fibre ``+y`` (both are the moment vector's components on
    the local axes); ``N > 0`` is tension.
    """

    N = "N"
    VY = "Vy"
    VZ = "Vz"
    T = "T"
    MY = "My"
    MZ = "Mz"

COMPONENTS: tuple[str, ...] = ("N", "Vy", "Vz", "T", "My", "Mz")

class State(Choice):
    """A limit state of the EN 1990 combinations (§ 6.4.3, § 6.5.3)."""

    ULS = "uls"
    CHARACTERISTIC = "characteristic"
    FREQUENT = "frequent"
    QUASI_PERMANENT = "quasi_permanent"

class ElementKind(Choice):
    """The kind of a continuum element."""

    PLANE_STRESS = "plane_stress"
    PLANE_STRAIN = "plane_strain"
    AXISYMMETRIC = "axisymmetric"
    SOLID = "solid"

class BarMassKind(Choice):
    """The distribution of a line mass added to a bar."""

    UNIFORM = "uniform"
    LINEAR = "linear"
    PARABOLIC = "parabolic"
    NONE = "none"
    AUTO = "auto"

class AreaLoadMode(Choice):
    """How an area load is handed to the bars bounding a panel."""

    TWO_WAY = "two_way"
    ONE_WAY = "one_way"

class SurfaceFrame(Choice):
    """The frame of a surface pressure on shells."""

    GLOBAL = "global"
    NORMAL = "normal"
    PROJECTED = "projected"

class Taper(Choice):
    """The law of a tapered bar."""

    LIN_Y = "lin_y"
    LIN_Z = "lin_z"
    PARA = "para"

class ShearAreas(Choice):
    """The shear areas of the parametric sections."""

    ENERGY = "energy"
    SHAPE_FACTOR = "shape_factor"

class Jack(Choice):
    """The jacked end(s) of a tendon."""

    START = "start"
    END = "end"
    BOTH = "both"

class EigenMethod(Choice):
    """The eigensolver of a modal analysis."""

    AUTO = "auto"
    DENSE = "dense"
    LANCZOS = "lanczos"

class SpectrumRule(Choice):
    """The modal combination rule of a response-spectrum analysis."""

    SRSS = "srss"
    CQC = "cqc"
    TEN_PERCENT = "10%"
    DOUBLE_SUM = "double_sum"
    ABS = "abs"
    NRL = "nrl"

class Scheme(Choice):
    """The time integration of a linear time history."""

    AVERAGE = "average"
    LINEAR = "linear"
    HHT = "hht"

class Theory(Choice):
    """The theory of the non-uniform torsion."""

    FIRST = "first"
    SECOND = "second"

class Curve(Choice):
    """A buckling curve of EN 1993-1-1 (imperfection factor 0.13 to 0.76)."""

    A0 = "a0"
    A = "a"
    B = "b"
    C = "c"
    D = "d"

class Part(Choice):
    """A compression part of a steel cross-section."""

    INTERNAL = "internal"
    OUTSTAND = "outstand"

class BucklingKind(Choice):
    """The buckling of an I section whose curve is sought (EN 1993-1-1 Tables 6.2, 6.4, 6.5)."""

    FLEXURAL = "flexural"
    LATERAL_TORSIONAL = "lateral_torsional"
    LATERAL_TORSIONAL_ROLLED = "lateral_torsional_rolled"

class AdjustmentClass(Choice):
    """The adjustment factors alpha of EN 1991-2 LM1 (French national annex classes)."""

    CLASS1 = "class1"
    CLASS2 = "class2"

class RailModel(Choice):
    """A railway load model of EN 1991-2 (6.3, 6.4.6)."""

    LM71 = "LM71"
    SW0 = "SW0"
    SW2 = "SW2"
    HSLM = "HSLM"

class Sleeper(Choice):
    """The sleepers under a rail axle spread through the ballast (EN 1991-2 6.3.6.2)."""

    MONOBLOC = "monobloc"
    TWIN_BLOCK = "twin_block"

class TrafficMix(Choice):
    """A railway traffic mix of EN 1991-2 Annex D (D.3)."""

    STANDARD = "standard"
    HEAVY = "heavy"
    LIGHT = "light"

class Direction(Choice):
    """The direction of a footbridge mode under pedestrians."""

    VERTICAL = "vertical"
    LONGITUDINAL = "longitudinal"
    LATERAL = "lateral"

class FootbridgeClass(Choice):
    """The class of a footbridge by its traffic (Setra 2006, 2.1): I (urban, very dense) to IV (seldom used)."""

    I = "I"      # noqa: E741
    II = "II"
    III = "III"
    IV = "IV"

class FireCurve(Choice):
    """A nominal fire curve of EN 1991-1-2 (3.2), the HCM curve, or a user table."""

    ISO834 = "iso834"
    EXTERNAL = "external"
    HYDROCARBON = "hydrocarbon"
    HCM = "hcm"
    TABLE = "table"

class Aggregate(Choice):
    """The aggregate of a concrete at elevated temperature (EN 1992-1-2)."""

    SILICEOUS = "siliceous"
    CALCAREOUS = "calcareous"

class RebarClass(Choice):
    """The class of reinforcement at elevated temperature (EN 1992-1-2, Tables 3.2a and 3.2b)."""

    N = "N"
    X = "X"

class Forming(Choice):
    """The forming of reinforcing steel."""

    HOT = "hot"
    COLD = "cold"

class SpectrumForm(Choice):
    """The form of a turbulence spectrum."""

    EN1991 = "EN1991"
    VON_KARMAN = "von_karman"

class WindComponent(Choice):
    """A component of the wind turbulence."""

    U = "u"
    V = "v"
    W = "w"

class AdmittanceKind(Choice):
    """An aerodynamic admittance chi^2(K)."""

    QUASI_STEADY = "quasi_steady"
    SEARS = "sears"
    LIEPMANN = "liepmann"

class DirectionalRule(Choice):
    """The combination of the effects of the seismic directions (EN 1998-1 4.3.3.5)."""

    SRSS = "srss"
    THIRTY_PERCENT = "30%"
