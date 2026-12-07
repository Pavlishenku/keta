"""The kinds of objects of a model and the choices of the API.

* the **entities** a model hands back (``Node``, ``Bar``, ``Section``,
  ``Material``, ``Case``, ``Combination``, ``Support`` ...), for annotations
  and ``isinstance``; they are created by the model's collections only;
* the **collections** (``Nodes``, ``Bars`` ... ``Chain``);
* the **choices**, string enums whose members are also their strings
  (``BarKind.BEAM == "beam"``); a function accepts the member or the string,
  compared without regard to case.
"""

from __future__ import annotations

from keta._cases import Case
from keta._containers import (
    BarChain,
    Bars,
    Cables,
    Cases,
    Chain,
    Collection,
    Combinations,
    Elements,
    Links,
    Masses,
    Materials,
    NodeChain,
    Nodes,
    Sections,
    Shells,
    Supports,
    Tendons,
)
from keta._entities import (
    Bar,
    Cable,
    Combination,
    Constraint,
    Element,
    Entity,
    GroundSpring,
    Link,
    Mass,
    Material,
    Node,
    RigidLink,
    Section,
    Shell,
    ShellTendon,
    SkewSupport,
    Support,
    Tendon,
)
from keta._enums import (
    AreaLoadMode,
    BarKind,
    BarMassKind,
    CaseKind,
    Choice,
    Component,
    Dof,
    DofName,
    ElementKind,
    Frame,
    Jack,
    ShearAreas,
    State,
    SurfaceFrame,
    Taper,
    EigenMethod,
    SpectrumRule,
    Scheme,
    Theory,
    Curve,
    Part,
    BucklingKind,
    AdjustmentClass,
    RailModel,
    Sleeper,
    TrafficMix,
    Direction,
    FootbridgeClass,
    FireCurve,
    Aggregate,
    RebarClass,
    Forming,
    SpectrumForm,
    WindComponent,
    AdmittanceKind,
    DirectionalRule,
)

__all__ = [
    "Entity", "Node", "Bar", "Section", "Material", "Case", "Combination", "Support", "Cable", "Link",
    "RigidLink", "Constraint", "SkewSupport", "GroundSpring", "Shell", "Element", "Tendon", "ShellTendon", "Mass",
    "Collection", "Nodes", "Bars", "Sections", "Materials", "Supports", "Cases", "Combinations", "Cables",
    "Links", "Shells", "Elements", "Tendons", "Masses", "Chain", "NodeChain", "BarChain",
    "Choice", "BarKind", "CaseKind", "Frame", "Dof", "DofName", "Component", "State", "ElementKind", "BarMassKind",
    "AreaLoadMode", "SurfaceFrame", "Taper", "ShearAreas", "Jack", "EigenMethod", "SpectrumRule", "Scheme", "Theory", "Curve", "Part",
    "BucklingKind", "AdjustmentClass", "RailModel", "Sleeper", "TrafficMix", "Direction", "FootbridgeClass",
    "FireCurve", "Aggregate", "RebarClass", "Forming", "SpectrumForm", "WindComponent", "AdmittanceKind",
    "DirectionalRule",
]
