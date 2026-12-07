"""keta's exceptions and warnings.

Every error keta raises is a :class:`KetaError`. The classes also derive from
the built-in exception of the same nature, so ``except ValueError`` still
catches a mechanism and ``except KeyError`` a missing entity::

    KetaError
    ├── ModelError(KetaError, ValueError)     invalid argument, data or analysis
    │   ├── MechanismError                    singular stiffness; .node, .dof
    │   ├── ConvergenceError                  no convergence; .iterations, .residual, .load_factor,
    │   │                                     .criterion
    │   └── UnknownKeyError                   a key a parameter object does not have
    ├── NotFoundError(KetaError, KeyError)    no entity of that id or name; .kind, .id
    └── IdKindError(KetaError, TypeError)     an entity of the wrong kind, or an int
                                              where an entity is expected

    UnitWarning(UserWarning)                  a value implausible in SI units

The warnings follow the standard filters: ``warnings.simplefilter("error",
keta.UnitWarning)`` turns them into errors, ``"ignore"`` silences them.
"""

from __future__ import annotations

import dataclasses
from typing import Any

__all__ = [
    "KetaError",
    "ModelError",
    "MechanismError",
    "ConvergenceError",
    "ConvergenceCriterion",
    "UnknownKeyError",
    "NotFoundError",
    "IdKindError",
    "UnitWarning",
]

class KetaError(Exception):
    """Base class of every error raised by keta."""

class ModelError(KetaError, ValueError):
    """An invalid argument, invalid model data or a failed analysis (a ValueError)."""

class MechanismError(ModelError):
    """The stiffness is singular: the model contains a mechanism.

    Attributes
    ----------
    node : keta.kinds.Node or None
        A node of the mechanism, when the solver could name one.
    dof : str or None
        Its free degree of freedom, one of ``"dx" "dy" "dz" "rx" "ry" "rz"``.
    """

    def __init__(self, message: str, *, node: Any = None, dof: str | None = None) -> None:
        super().__init__(message)
        self.node = node
        self.dof = dof

@dataclasses.dataclass(frozen=True)
class ConvergenceCriterion:
    """The quantity an iteration stopped on when it is not an out-of-balance force.

    Attributes
    ----------
    name : str
        What is measured (``"support states changed by the last iteration"``,
        ``"closure gap |lx - dx| + |lz - dz|"``).
    value : float
        Its value at the iterate the solver stopped on.
    unit : str
        Its unit (``"m"``, ``"-"`` ...).
    """

    name: str
    value: float
    unit: str

class ConvergenceError(ModelError):
    """An iterative analysis (nonlinear, cables, link laws ...) did not converge.

    Attributes
    ----------
    iterations : int or None
        The iterations made before giving up.
    residual : float or None
        The norm of the out-of-balance forces [N, N m] at the iterate the solver stopped on, as the
        solver measures it (the largest component for the Newton of large displacements, the
        second order, the cable statics; the Euclidean norm for the link laws and the fiber frames);
        None where the solver holds none (an active set, a closure gap).
    load_factor : float or None
        The load factor reached.
    criterion : ConvergenceCriterion or None
        The named quantity the solver stopped on where ``residual`` has no meaning (the supports of
        a unilateral support set still changing state, the closure gap of a catenary); None where
        the solver fills ``residual`` or names nothing.
    """

    def __init__(self, message: str, *, iterations: int | None = None, residual: float | None = None,
                 load_factor: float | None = None, criterion: ConvergenceCriterion | None = None) -> None:
        super().__init__(message)
        self.iterations = iterations
        self.residual = residual
        self.load_factor = load_factor
        self.criterion = criterion

class UnknownKeyError(ModelError):
    """A key a parameter object or a mapping argument does not have."""

class NotFoundError(KetaError, KeyError):
    """No entity of that id or name (a KeyError).

    Attributes
    ----------
    kind : str or None
        The kind of entity looked for (``"node"``, ``"case"`` ...).
    id : int or str or None
        The id or the name that was not found.
    """

    def __init__(self, message: str, *, kind: str | None = None, id: int | str | None = None) -> None:  # noqa: A002
        super().__init__(message)
        self.kind = kind
        self.id = id

    def __str__(self) -> str:
        return str(self.args[0]) if self.args else ""

class IdKindError(KetaError, TypeError):
    """An entity of the wrong kind (a material passed as a section), or an int
    where an entity is expected."""

class UnitWarning(UserWarning):
    """A value implausible in keta's SI units (a stress of 355 Pa: 355 MPa meant?)."""

def _from_extension(e: BaseException, node_of: Any = None) -> BaseException:
    """keta's exception for an error of the extension, by its type, never its message: the
    kernel's typed failures (``keta._keta._MechanismError``, ``ConvergenceError``) with their
    fields, a KeyError as a NotFoundError, any other ValueError or RuntimeError as a ModelError.
    ``node_of(id)``: the entity of a node id, for MechanismError.node (None: the id stays None)."""
    from keta import _keta

    if isinstance(e, KetaError):
        return e
    msg = str(e.args[0]) if e.args else str(e)
    if isinstance(e, _keta._MechanismError):
        nid, dof = getattr(e, "node", None), getattr(e, "dof", None)
        node = node_of(int(nid)) if (node_of is not None and nid is not None) else None
        names = ("dx", "dy", "dz", "rx", "ry", "rz")
        return MechanismError(msg, node=node, dof=None if dof is None else names[int(dof)])
    if isinstance(e, _keta._ConvergenceError):
        it, res, lam, cr = (getattr(e, k, None) for k in ("iterations", "residual", "load_factor", "criterion"))
        return ConvergenceError(msg, iterations=None if it is None else int(it),
                                residual=None if res is None else float(res),
                                load_factor=None if lam is None else float(lam),
                                criterion=None if cr is None else ConvergenceCriterion(str(cr[0]), float(cr[1]),
                                                                                       str(cr[2])))
    if isinstance(e, _keta._UnknownKeyError):
        return UnknownKeyError(msg)
    if isinstance(e, KeyError):
        return NotFoundError(msg)
    if isinstance(e, (ValueError, RuntimeError)):
        return ModelError(msg)
    return e
