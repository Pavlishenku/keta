"""Files: the model's JSON, saved results, exported scripts, imports.

``to_json`` / ``from_json`` write and read keta's model JSON; a model read
back from the JSON a model wrote belongs to that model's lineage (its
entities stay valid in it). ``export_script`` writes a model as a Python
script that re-solves it; ``import_dxf`` reads the outline of a section
drawn in a DXF file; ``from_deck`` / ``run_deck`` replay an input deck of the
legacy text format.
"""

from __future__ import annotations

import dataclasses
import json
from typing import Any

from keta import _keta
from keta._enums import CaseKind
from keta._model import Model, _Lineage, translate
from keta.params import DeckRules

__all__ = ["to_json", "from_json", "read_results", "results_info", "ResultsInfo", "export_script", "import_dxf",
           "DxfOutline", "from_deck", "run_deck", "DeckInfo"]

_KEY = "keta_python"

def to_json(model: Model) -> str:
    """The model as keta's model JSON, with the case kinds, the material grades and the lineage."""
    if not isinstance(model, Model):
        raise TypeError(f"to_json: a keta.Model is expected, got {model!r}")
    data = json.loads(model._call(model._raw.to_json))
    meta = model._meta
    data[_KEY] = {
        "lineage": model._lineage.key,
        "case_kinds": {str(k): v.value for k, v in meta["case_kinds"].items()},
        "materials": {str(k): v for k, v in meta["materials"].items()},
        "combination_sets": {str(k): v for k, v in meta["combination_sets"].items()},
        "options": {"shear_areas": model.shear_areas.value, "gravity": model.gravity,
                    "selective_bar_mass": model.selective_bar_mass},
    }
    return json.dumps(data)

def from_json(text: str) -> Model:
    """A model from keta's model JSON (``to_json``); of the writer's lineage when it carries one."""
    data = json.loads(text)
    extra = data.pop(_KEY, None)
    try:
        raw = _keta.Model.from_json(json.dumps(data))
    except (ValueError, KeyError, RuntimeError) as e:
        raise translate(e) from None
    m = Model.__new__(Model)
    meta: dict[str, Any] = {"case_kinds": {}, "materials": {}, "combination_sets": {}}
    opts: dict[str, Any] = {}
    if extra:
        meta["case_kinds"] = {int(k): CaseKind(v) for k, v in extra.get("case_kinds", {}).items()}
        meta["materials"] = {int(k): v for k, v in extra.get("materials", {}).items()}
        meta["combination_sets"] = {int(k): v for k, v in extra.get("combination_sets", {}).items()}
        opts = extra.get("options", {})
    lineage = _Lineage.of(extra["lineage"]) if extra and "lineage" in extra else _Lineage.new()
    m._setup(raw, lineage, meta)
    from keta._enums import ShearAreas

    m._shear = ShearAreas(opts.get("shear_areas", "energy"))
    m._gravity = float(opts.get("gravity", 9.80665))
    m._selective = bool(opts.get("selective_bar_mass", False))
    if m._selective:
        raw.set_bar_mass_selective(True)
    return m

def read_results(model: Model, path: str) -> Any:
    """The results saved by ``Results.save``, read back bit for bit, on the model they belong to."""
    from keta.results import Results

    if not isinstance(model, Model):
        raise TypeError(f"read_results: a keta.Model is expected, got {model!r}")
    return Results(model._call(model._raw.read_results, str(path)), model)

@dataclasses.dataclass(frozen=True)
class ResultsInfo:
    """The header of a result store written by ``Results.save``.

    Attributes
    ----------
    schema_version : int
        The version of the store's schema.
    generator : str
        The program that wrote it (``"keta <version>"``).
    note : str
        The note given to ``save``.
    sign_convention : str
        The sign convention of the stored values.
    cases, combinations : int
        The number of stored cases and combinations.
    """

    schema_version: int
    generator: str
    note: str
    sign_convention: str
    cases: int
    combinations: int

def results_info(path: str) -> ResultsInfo:
    """The header of a result store written by ``Results.save``, without reading its values."""
    try:
        d = _keta.results_info(str(path))
    except (ValueError, KeyError, RuntimeError) as e:
        raise translate(e) from None
    return ResultsInfo(int(d["schema_version"]), str(d["generator"]), str(d["note"]), str(d["sign_convention"]),
                       int(d["cases"]), int(d["combinations"]))

def export_script(model: Model, *, results: Any = None, stations: int = 11) -> str:
    """The model as a Python script of this package that re-solves it.

    Catalogue sections keep their designation, the others are given by their properties; each
    case is created with its kind. With ``results`` (``m.analyze(stations=...)`` of this model,
    the same ``stations``), the script asserts the reaction sums, the peak displacement and two
    spot forces of every case and combination to 1e-6 of their scale. A model the script cannot
    express (cables, tendons, shells, tapered bars ...) is refused with the list of its features.
    """
    from keta.results import Results

    if not isinstance(model, Model):
        raise TypeError(f"export_script: a keta.Model is expected, got {model!r}")
    raw_results = None
    if results is not None:
        if not isinstance(results, Results) or results._m is not model:
            raise TypeError("export_script: results are the keta.results.Results of this model")
        raw_results = results._raw
    kinds = {c.id: c.kind.value for c in model.cases}
    args = []
    if model.shear_areas.value != "energy":
        args.append(f"shear_areas={model.shear_areas.value!r}")
    if model.gravity != 9.80665:
        args.append(f"gravity={model.gravity!r}")
    if model.selective_bar_mass:
        args.append("selective_bar_mass=True")
    return str(model._call(model._raw.export_script, raw_results, stations, case_kinds=kinds,
                           model_args=", ".join(args)))

@dataclasses.dataclass(frozen=True)
class DxfOutline:
    """The outline of a section read from a DXF drawing, counter-clockwise [m].

    Attributes
    ----------
    outer : tuple of (y, z)
        The largest closed contour.
    holes : tuple of tuples of (y, z)
        The other closed contours, its openings.
    """

    outer: tuple[tuple[float, float], ...]
    holes: tuple[tuple[tuple[float, float], ...], ...]

def import_dxf(source: str, *, scale: float = 1.0, arc_sagitta: float = 0.0, is_path: bool = False) -> DxfOutline:
    """The outline of a section drawn in a DXF text (ASCII: closed LWPOLYLINE / POLYLINE with their
    arcs, CIRCLE), or in the file ``source`` with ``is_path``.

    ``scale`` converts the drawing unit to metres (1e-3 for millimetres); ``arc_sagitta`` is the
    largest chord-to-arc distance of the polygonised arcs in drawing units (0: a thousandth of each
    radius). The outline goes to ``m.sections.polygon`` or ``keta.sections.polygon``.
    """
    try:
        d = _keta.import_dxf(str(source), scale=scale, arc_sagitta=arc_sagitta, is_path=is_path)
    except (ValueError, KeyError, RuntimeError) as e:
        raise translate(e) from None
    def pts(ring: Any) -> tuple[tuple[float, float], ...]:
        return tuple((float(y), float(z)) for y, z in ring)

    return DxfOutline(pts(d["outer"]), tuple(pts(h) for h in d["holes"]))

@dataclasses.dataclass(frozen=True)
class DeckInfo:
    """What the replay of an input deck reported.

    Attributes
    ----------
    title : str
        The deck's title.
    warnings : tuple of str
        The statements ignored or reinterpreted.
    exec_requested : bool
        The deck asks for a static execution.
    exec_modal, exec_buckling : bool
        It asks for a modal, a buckling analysis.
    study_steps : int
        The study stations it asks for per bar.
    """

    title: str
    warnings: tuple[str, ...]
    exec_requested: bool
    exec_modal: bool
    exec_buckling: bool
    study_steps: int

def _deck_options(rules: DeckRules | None, threads: int | None, write_files: bool, name: str) -> dict[str, Any]:
    """The keywords of the extension for ``rules``, ``threads`` and ``write_files``."""
    if rules is None:
        rules = DeckRules()
    if not isinstance(rules, DeckRules):
        raise TypeError(f"{name}: rules is a keta.params.DeckRules, got {rules!r}")
    if not isinstance(write_files, bool):
        raise TypeError(f"{name}: write_files is True or False, got {write_files!r}")
    if threads is not None and (isinstance(threads, bool) or not isinstance(threads, int) or threads < 1):
        raise ValueError(f"{name}: threads is a count >= 1 or None (every hardware thread), got {threads!r}")
    return {"pas_conv": rules.convoy_grid_only, "fluage_legacy": rules.legacy_creep, "pertes_legacy": rules.legacy_losses,
            "spectre_legacy": rules.legacy_spectrum, "cables_legacy": rules.legacy_cables, "feu_legacy": rules.legacy_fire,
            "fin_barre_legacy": rules.legacy_bar_end, "threads": threads or 0, "write_files": write_files}

def from_deck(source: str, *, gravity: float = 1.0, is_path: bool = False, rules: DeckRules | None = None,
              write_files: bool = False, threads: int | None = None) -> tuple[Model, DeckInfo]:
    """A model replayed from an input deck of the legacy text format.

    Parameters
    ----------
    source : str
        The deck's text, or a file path with ``is_path`` (its includes resolved next to it).
    gravity : float
        Scales the self-weight of the deck.
    is_path : bool
        ``source`` is a file path; a file that is not UTF-8 is read as latin-1.
    rules : keta.params.DeckRules, optional
        Where keta and the program of the format differ, whose rule to apply (default: keta's).
    write_files : bool
        False (default): the replay writes no file, its output commands included; True: they
        write their files as ``run_deck`` does.
    threads : int, optional
        Workers of the construction sequences (default: every hardware thread).

    Returns
    -------
    (keta.Model, DeckInfo)
        Each load case of the deck a case, each combination a combination.
    """
    options = _deck_options(rules, threads, write_files, "from_deck")
    try:
        raw, info = _keta.import_legacy(str(source), gravity=gravity, is_path=is_path, **options)
    except (ValueError, KeyError, RuntimeError) as e:
        raise translate(e) from None
    m = Model.__new__(Model)
    m._setup(raw, _Lineage.new(), {"case_kinds": {}, "materials": {}, "combination_sets": {}})
    from keta._enums import ShearAreas

    m._shear, m._gravity, m._selective = ShearAreas.ENERGY, 9.80665, False
    return m, DeckInfo(str(info["title"]), tuple(str(w) for w in info["warnings"]), bool(info["exec_requested"]),
                       bool(info["exec_modal"]), bool(info["exec_buckling"]), int(info["etude_pas"]))

def run_deck(source: str, *, tables: str = "keta", gravity: float = 1.0, rules: DeckRules | None = None,
             write_files: bool = True, threads: int | None = None) -> str:
    """The console listing of an input deck replayed (its results tables, its listings).

    Parameters
    ----------
    source : str
        The deck's text; its includes are read from the working directory, as latin-1 unless
        they are UTF-8.
    tables : str
        ``"keta"`` in keta's layout, ``"legacy"`` in the layout and sign conventions of the
        program the format comes from.
    gravity : float
        Scales the self-weight of the deck.
    rules : keta.params.DeckRules, optional
        Where keta and that program differ, whose rule to apply (default: keta's).
    write_files : bool
        True (default): the output commands of the deck write their files, in latin-1 as that
        program writes them; False: their text is appended to the listing instead.
    threads : int, optional
        Workers of the construction sequences (default: every hardware thread).
    """
    if tables not in ("keta", "legacy"):
        raise ValueError(f"run_deck: tables 'keta' or 'legacy', got {tables!r}")
    options = _deck_options(rules, threads, write_files, "run_deck")
    try:
        return str(_keta.run_legacy(str(source), legacy_edition=tables == "legacy", gravity=gravity, **options))
    except (ValueError, KeyError, RuntimeError) as e:
        raise translate(e) from None
