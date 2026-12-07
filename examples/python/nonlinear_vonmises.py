"""keta example: snap-through of a shallow von Mises two-bar toggle (arc-length).

A shallow two-bar frame ("von Mises truss") pushed down at its apex is the
classic snap-through example: the load rises to a limit (fold) point, then the
apex snaps through to an inverted shape while the load *falls* — a branch a
load-controlled solver cannot follow (its tangent goes singular at the fold).
Cylindrical arc-length continuation traces the whole equilibrium path THROUGH
the fold, stamping the LDL^T inertia at every point and flagging the two
crossings where it flips (the fold, then the unloading-valley minimum).

The apex is restrained to the symmetric subspace (vertical only), so the
discrete path lies on the hand-derived scalar curve P(w) and its fold is the
closed-form limit load. The reference load is set to that closed-form fold, so
the trace's load peak sits at lambda ~ 1. The points of the trace are numbered
from 1.

Run after building the extension:
    cmake --build build --target keta_python   (then PYTHONPATH=build/python)
    python examples/python/nonlinear_vonmises.py
"""

from __future__ import annotations

import math

import keta
from keta.kinds import CaseKind
from keta.units import GPa, kN

C = 4.0
H = 1.0
E = 210 * GPa
SX = 1.0e-2
IY = 1.0e-5
IX = 2.0e-5

def apex_load(w: float) -> float:
    """Hand-derived apex load P(w) for downward apex descent w (the closed form
    the symmetric discrete path lies on)."""
    l0 = math.hypot(C, H)
    hn = H - w
    ln = math.hypot(C, hn)
    delta = math.atan(H / C) - math.atan2(hn, C)
    return 2.0 * (
        (E * SX / l0) * (ln - l0) * (-hn / ln)
        + (12.0 * E * IY / l0) * math.sin(delta) * math.cos(delta) * C / (ln * ln)
    )

def fold_load() -> tuple[float, float]:
    """The limit (fold) load: maximise P(w) on [0, H] by ternary search."""
    lo, hi = 0.0, H
    for _ in range(300):
        m1 = lo + (hi - lo) / 3.0
        m2 = hi - (hi - lo) / 3.0
        if apex_load(m1) < apex_load(m2):
            lo = m1
        else:
            hi = m2
    w = 0.5 * (lo + hi)
    return w, apex_load(w)

w_lim, p_lim = fold_load()

m = keta.Model()
steel = m.materials.steel()
sec = m.sections.props(A=SX, Iy=IY, Iz=IY, J=IX)
n1 = m.nodes.add(-C, 0.0, 0.0)
n2 = m.nodes.add(C, 0.0, 0.0)
apex = m.nodes.add(0.0, 0.0, H)
m.bars.add(n1, apex, section=sec, material=steel)
m.bars.add(n2, apex, section=sec, material=steel)

m.supports.fix(n1)
m.supports.fix(n2)
m.supports.roller(apex, free="dz")

push = m.cases.add("apex load", kind=CaseKind.VARIABLE)
push.point(apex, fz=-p_lim)

problems = m.validate()
assert not problems, problems

trace = m.stability.arc_length(push, arc_length=0.01, max_steps=600, stop_load_factor=1.3)
crossings = trace.crossings
points = range(1, len(trace) + 1)
lam = dict(zip(points, (float(v) for v in trace.load_factors)))
print(f"arc-length trace: {len(trace)} points, lambda in [{min(lam.values()):.4f}, {max(lam.values()):.4f}], "
      f"{len(crossings)} crossing(s)")

def descent(point: int) -> float:
    """The apex descent w = -uz(apex) at a point of the trace [m]."""
    return -trace.displacement(point, apex).uz

valley = crossings[1] if len(crossings) >= 2 else len(trace) + 1
peak = max(range(1, valley), key=lambda i: lam[i])

print("\n   pt      w (m)     lambda    n_neg   note")
print("  ---------------------------------------------")
marks = set(range(1, len(trace) + 1, 12)) | set(crossings) | {peak}
for i in sorted(marks):
    note = ""
    if i == peak:
        note = "<- fold (limit load)"
    elif i in crossings:
        note = "<- inertia crossing"
    print(f"  {i:4d}   {descent(i):8.4f}   {lam[i]:8.4f}   {trace.negative_pivots(i):3d}    {note}")

print(f"\nload peak (fold)    : lambda = {lam[peak]:.4f} at w = {descent(peak):.4f} m")
print(f"closed-form fold    : lambda = 1.0000 at w = {w_lim:.4f} m  (P_lim = {p_lim / kN:.1f} kN)")
print(f"minimum lambda      : {min(lam.values()):.4f}   (unloading valley, load reversed)")
print(f"inertia crossings   : {crossings}")
for c in crossings:
    print(f"   at point {c:3d}: w = {descent(c):.4f} m, lambda = {lam[c]:.4f}, "
          f"n_neg {trace.negative_pivots(c - 1)} -> {trace.negative_pivots(c)}")

assert 1 < peak < valley - 1, "fold peak must be interior on the first branch"
assert abs(lam[peak] - 1.0) < 0.05, "peak lambda ~ 1 at the closed-form fold"
assert min(lam.values()) < 0.0, "the unloading valley must reverse the load"
assert len(crossings) == 2, f"a snap-through fold has two crossings, got {crossings}"
print("\nOK: the arc-length trace folds through the limit point (rise, peak, "
      "fall, recover) with two inertia crossings.")
