# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

"""Verification of live NajaEDA designs through the shared native engine."""

from __future__ import annotations

import importlib.util
import os
import sys
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Any, Mapping, TypeVar

from . import _native
from . import najaeda as _najaeda
from .result import PropertyCheckResult, VerificationResult

PathLike = str | os.PathLike[str]
_EnumType = TypeVar("_EnumType", bound=Enum)


class VerificationMode(str, Enum):
    LEC = "lec"
    SEC = "sec"


class Solver(str, Enum):
    KISSAT = "kissat"
    CADICAL = "cadical"
    GLUCOSE = "glucose"


class SecEngine(str, Enum):
    PDR = "pdr"
    K_INDUCTION = "k_induction"
    IMC = "imc"
    # For check_properties() only: it searches for failures and proves nothing.
    BMC = "bmc"


class SecEncoding(str, Enum):
    DUAL_RAIL_STEADY = "dual_rail_steady"
    BINARY = "binary"


@dataclass(frozen=True, slots=True)
class VerificationOptions:
    """Verification settings shared by the two designs.

    ``set_as_boundary`` pairs top-relative paths to leaf instances, whose
    models have no child instances. Hierarchical paths to leaves are valid;
    selecting a nonleaf instance is rejected.

    ``sec_reset_ports`` pairs top-level reset input names with their asserted
    value and ``sec_reset_cycles`` holds them for that many SEC cycles; both
    are given together. ``sec_reset_clocks`` names the clocks that run in the
    reset, when the designs have more than one. ``sec_reset_search_query_limit``
    is the count of solver queries that the search for a difference after the
    reset gets for each output that is not proved: 20000 when not given, and 0
    sets no limit. ``btor2_export_path`` writes
    the prepared SEC obligation before solving, and ``btor2_dump_only`` stops
    after the export with ``VerificationStatus.EXPORTED``.

    ``signal_correspondence_step`` is the number of clock cycles one step of
    the SEC signal correspondence spans (1 when not given).
    ``sec_memory_bit_limit`` is the largest memory with a write port, in bits,
    that SEC models: the native default when not given, and 0 sets no limit.
    ``sec_compare_at_rising_edge`` names a clock: SEC then compares the outputs
    only at its rising edges, and not in every step.
    ``ignore_unconnected_ports`` leaves top-level ports with nothing connected
    out of the comparison. ``cnf_export_path`` writes the CNF of a LEC
    comparison and ``po_cnf_export_path`` names the folder of one CNF per
    output.

    The files about a run are the standalone program's. ``cex_report`` writes
    the counterexample report of a difference. ``export_schematic_trace``
    writes that report with the schematic items as ``schematic_trace.json``:
    under ``cex`` of the run folder for SEC, in the current folder for LEC.
    ``output_dir`` is the SEC run folder: ``results.json`` and, for a
    difference, ``cex`` with the waveform and a debug script.
    ``design1_sources`` and ``design2_sources`` name the files the designs
    were loaded from, for the report and, when both are given, for the replay
    testbench.
    """

    mode: VerificationMode | str = VerificationMode.LEC
    solver: Solver | str = Solver.KISSAT
    max_k: int | None = None
    sec_engine: SecEngine | str | None = None
    sec_encoding: SecEncoding | str | None = None
    allow_boundary_mismatch: bool = False
    report_skipped_outputs: bool = False
    log_file: PathLike | None = None
    log_level: str | None = None
    set_as_boundary: (
        list[tuple[str, str]] | tuple[tuple[str, str], ...]
    ) = ()
    learn_internal_relations: bool = True
    allow_x_equality_in_internal_relations: bool = True
    binary_relation_round: bool = True
    signal_correspondence: bool = True
    latch_abstraction: bool = True
    data_latch_model: bool = True
    sec_reset_cycles: int | None = None
    sec_reset_ports: (
        list[tuple[str, bool]] | tuple[tuple[str, bool], ...]
    ) = ()
    btor2_export_path: PathLike | None = None
    btor2_dump_only: bool = False
    signal_correspondence_step: int | None = None
    ignore_unconnected_ports: bool = False
    cnf_export_path: PathLike | None = None
    po_cnf_export_path: PathLike | None = None
    cex_report: PathLike | None = None
    export_schematic_trace: bool = False
    output_dir: PathLike | None = None
    design1_sources: list[PathLike] | tuple[PathLike, ...] = ()
    design2_sources: list[PathLike] | tuple[PathLike, ...] = ()
    sec_reset_clocks: list[str] | tuple[str, ...] = ()
    sec_reset_search_query_limit: int | None = None
    sec_memory_bit_limit: int | None = None
    sec_compare_at_rising_edge: str | None = None


@dataclass(frozen=True, slots=True)
class PropertyCheckOptions:
    """Settings of a property check, as in the standalone program.

    ``sec_engine`` and ``max_k`` select the proof engine and its bound.
    ``max_cycles`` is given instead of ``max_k`` to search that many cycles
    after the reset; ``max_k`` counts the reset cycles too.
    ``vacuity_query_limit`` is the count of solver queries that ``pdr`` gives
    each search of the vacuity check of a proved assertion: 100000 when
    ``None``, and no limit when 0.
    ``sec_reset_ports`` pairs top-level reset input names with their asserted
    value and ``sec_reset_cycles`` holds them for that many cycles before the
    properties are checked; both are given together.

    ``output_dir`` receives the run folder: ``run.log``, ``results.json`` and,
    for every failed assertion and covered cover, a folder with its waveform
    and a debug script.
    ``sources`` names the files the design was loaded from: with them the
    folder also gets the replay testbench, which the script runs on those
    files. ``cex_vcd_dir`` receives a copy of every waveform.
    Without them nothing is written: the returned result holds the verdicts,
    the waveforms and the testbenches.
    """

    solver: Solver | str = Solver.KISSAT
    max_k: int | None = None
    sec_engine: SecEngine | str | None = None
    sec_reset_cycles: int | None = None
    sec_reset_ports: (
        list[tuple[str, bool]] | tuple[tuple[str, bool], ...]
    ) = ()
    output_dir: PathLike | None = None
    cex_vcd_dir: PathLike | None = None
    sources: list[PathLike] | tuple[PathLike, ...] = ()
    log_file: PathLike | None = None
    log_level: str | None = None
    vacuity_query_limit: int | None = None
    max_cycles: int | None = None


NativeDesign = _native.NativeDesign


class DesignFormat(str, Enum):
    VERILOG = "verilog"
    SYSTEMVERILOG = "systemverilog"
    VHDL = "vhdl"
    NAJA_IF = "naja_if"


_FORMAT_BY_SUFFIX = {
    ".v": DesignFormat.VERILOG,
    ".sv": DesignFormat.SYSTEMVERILOG,
    ".vhd": DesignFormat.VHDL,
    ".vhdl": DesignFormat.VHDL,
}


def load_design(
    files: PathLike | list[PathLike] | tuple[PathLike, ...] = (),
    *,
    format: DesignFormat | str | None = None,
    top: str | None = None,
    liberty: PathLike | list[PathLike] | tuple[PathLike, ...] = (),
    primitives: PathLike | list[PathLike] | tuple[PathLike, ...] = (),
    properties: bool = False,
    **loader_options: Any,
) -> NativeDesign:
    """Load a design from its files and return its handle.

    ``files`` is one path or several. ``format`` is read from the file names
    when not given: ``.v`` is a gate-level netlist, ``.sv`` is RTL, ``.vhd``
    and ``.vhdl`` are VHDL, and a folder is a Naja IF snapshot. Verilog RTL in
    ``.v`` files needs ``format="systemverilog"``.

    ``liberty`` names the Liberty files of the cells the design instantiates.
    ``primitives`` names built-in primitive sets (``"xilinx"``, ``"yosys"``)
    or ``.py`` primitive files, the same as in a YAML run. Both are loaded
    before the design. ``top`` names the top module when the files hold more
    than one candidate.

    ``properties=True`` keeps the assert, assume and cover statements of a
    SystemVerilog design for :func:`check_properties`.

    Every other keyword goes unchanged to the NajaEDA loader of that format,
    for example ``flist``, ``defines`` and ``blackbox_unknown_modules`` for
    SystemVerilog or ``preprocess_enabled`` for a gate-level netlist.

    Each call loads into a database of its own, so two designs may use the
    same module names. A failed load leaves nothing of the design behind.
    """

    from .najaeda import netlist

    paths = _path_list(files, "files")
    design_format = _design_format(format, paths, loader_options)
    top = _optional_text(top, "top")
    if _boolean(properties, "properties"):
        if design_format is not DesignFormat.SYSTEMVERILOG:
            raise ValueError("properties=True needs a SystemVerilog design")
        loader_options.update(keep_ast_link=True, preserve_assertions=True)
    liberty_files = _path_list(liberty, "liberty")
    primitive_sets = _path_list(primitives, "primitives")
    # NajaEDA takes these two on the call and the others in its settings.
    call_options = {
        name: loader_options[name]
        for name in ("library", "progress")
        if name in loader_options
    }
    settings = {
        name: value
        for name, value in loader_options.items()
        if name not in call_options
    }

    universe = _najaeda.naja.NLUniverse.get()
    if universe is None:
        universe = _najaeda.naja.NLUniverse.create()
    previous = universe.getTopDB()
    # The loaders fill the selected database. A snapshot names its own one.
    database = None
    if design_format is not DesignFormat.NAJA_IF or liberty_files or primitive_sets:
        database = _najaeda.naja.NLDB.create(universe)
        universe.setTopDB(database)
    try:
        if liberty_files:
            netlist.load_liberty(liberty_files)
        for entry in primitive_sets:
            if entry.endswith(".py"):
                _load_primitive_file(entry)
            else:
                netlist.load_primitives(entry)
        if design_format is DesignFormat.VERILOG:
            try:
                netlist.load_gate_level_verilog(
                    paths,
                    netlist.GateLevelVerilogConfig(**settings),
                    **call_options,
                )
            except RuntimeError as error:
                # Several root modules: the files are loaded and only the
                # choice among them is missing, which ``top`` makes below.
                if top is None or "No top design was found" not in str(error):
                    raise
        elif design_format is DesignFormat.SYSTEMVERILOG:
            netlist.load_system_verilog(
                paths,
                netlist.SystemVerilogConfig(top=top, **settings),
                **call_options,
            )
        elif design_format is DesignFormat.VHDL:
            netlist.load_vhdl(paths, top, **loader_options)
        else:
            if len(paths) != 1:
                raise ValueError("a Naja IF snapshot is one folder")
            netlist.load_naja_if(paths[0], **loader_options)
        design = universe.getTopDesign()
        if top is not None and design_format in (
            DesignFormat.VERILOG,
            DesignFormat.NAJA_IF,
        ):
            design = _design_named(universe.getTopDB(), top)
            universe.setTopDesign(design)
        if design is None:
            raise ValueError("no top design was found in the input files")
    except BaseException:
        if database is not None:
            # NajaEDA keeps its selection on a destroyed database, so the
            # selection moves first: back, or to a new database.
            universe.setTopDB(
                previous
                if previous is not None
                else _najaeda.naja.NLDB.create(universe)
            )
            database.destroy()
        raise
    return from_najaeda(design)


def _load_primitive_file(path: str) -> None:
    """Create the cells of a primitive file in the selected database.

    The file is the one a YAML run takes: it imports ``naja``, may import
    other files of its folder, and defines ``constructPrimitives(lib)``. Both
    imports are set up only while it runs, with this package's own ``naja``.
    A file may define ``load(db)`` instead, which creates its own library.
    """

    from .najaeda import netlist

    if not os.path.isfile(path):
        raise FileNotFoundError(f"the primitive file does not exist: {path}")
    spec = importlib.util.spec_from_file_location("user_module", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules["user_module"] = module
    search_path = list(sys.path)
    previous = sys.modules.get("naja")
    sys.path.append(os.path.dirname(os.path.abspath(path)))
    sys.modules["naja"] = _najaeda.naja
    try:
        spec.loader.exec_module(module)
        if hasattr(module, "load"):
            module.load(_najaeda.naja.NLUniverse.get().getTopDB())
        elif hasattr(module, "constructPrimitives"):
            module.constructPrimitives(netlist.get_primitives_library())
        else:
            raise RuntimeError(f"{path} must define constructPrimitives(lib)")
    finally:
        sys.path[:] = search_path
        if previous is None:
            sys.modules.pop("naja", None)
        else:
            sys.modules["naja"] = previous


def _path_list(value: object, label: str) -> list[str]:
    if isinstance(value, (str, os.PathLike)):
        value = [value]
    elif not isinstance(value, (list, tuple)):
        raise TypeError(f"{label} must be a path or a list of paths")
    return [
        _argument_string(item, f"{label}[{index}]")
        for index, item in enumerate(value)
    ]


def _design_format(
    value: DesignFormat | str | None,
    paths: list[str],
    loader_options: Mapping[str, Any],
) -> DesignFormat:
    if value is not None:
        return DesignFormat(_enum_value(value, DesignFormat, "format"))
    if not paths:
        if loader_options.get("flist"):
            return DesignFormat.SYSTEMVERILOG
        raise ValueError("no input files were given")
    found = {
        DesignFormat.NAJA_IF
        if os.path.isdir(path)
        else _FORMAT_BY_SUFFIX.get(Path(path).suffix.lower())
        for path in paths
    }
    if len(found) != 1 or None in found:
        raise ValueError(
            "the format cannot be read from the file names; pass format"
        )
    (design_format,) = found
    return design_format


def _design_named(database: Any, name: str) -> Any:
    for library in database.getLibraries():
        design = library.getSNLDesign(name)
        if design is not None:
            return design
    raise ValueError(f"no module named {name!r} in the input files")


def from_najaeda(design: object) -> NativeDesign:
    """Capture a live NajaEDA design as a stable, zero-copy native handle.

    ``design`` may be a raw ``najaeda.naja.SNLDesign`` or a high-level
    ``najaeda.netlist.Instance``.  An ``Instance`` is resolved to its current
    model when this function is called, so later changes to NajaEDA's selected
    top design do not retarget the returned handle.  The native netlist is not
    cloned or serialized, and later edits to that same design remain visible.
    """

    if isinstance(design, _najaeda.naja.SNLDesign):
        raw_design = design
    else:
        from .najaeda import netlist

        if not isinstance(design, netlist.Instance):
            raise TypeError(
                "design must be a kepler_formal.najaeda.naja.SNLDesign or "
                "kepler_formal.najaeda.netlist.Instance"
            )
        universe = _najaeda.naja.NLUniverse.get()
        if universe is None:
            raise ReferenceError("the NajaEDA instance has no live universe")
        try:
            identity = design.get_model_id()
            raw_design = universe.getSNLDesign(identity)
        except (AttributeError, RuntimeError) as error:
            raise ReferenceError(
                "the NajaEDA instance no longer resolves to a live design"
            ) from error
        if raw_design is None:
            raise ReferenceError(
                "the NajaEDA instance no longer resolves to a live design"
            )
    return _native.from_najaeda(raw_design, design)


def verify_designs(
    design1: NativeDesign | object,
    design2: NativeDesign | object,
    *,
    options: VerificationOptions | None = None,
) -> VerificationResult:
    """Compare two live NajaEDA designs without files, copying, or rebuilding.

    Each argument must be a :class:`NativeDesign` or a raw
    ``najaeda.naja.SNLDesign``.  Capture high-level ``Instance`` objects first
    with :func:`from_najaeda`; this freezes which model the instance denotes,
    while retaining the original object for the synchronous native call.
    Selected instance pins act as logical verification boundaries; the native
    designs are analyzed directly without modification.
    The caller owns both netlists; verification leaves them available for
    further edits and calls, including when verification reports an error.
    """

    native_options = _build_native_design_options(options)
    first = _as_native_design(design1, "design1")
    second = _as_native_design(design2, "design2")
    return VerificationResult._from_native(
        _native.verify_designs(first, second, native_options)
    )


def property_checking_available() -> bool:
    """Whether this build can check properties: every build can."""

    return _native.property_checking_available()


def check_properties(
    design: NativeDesign | object,
    *,
    options: PropertyCheckOptions | None = None,
) -> PropertyCheckResult:
    """Check the assert, assume and cover statements of a design in memory.

    NajaEDA must have loaded the design from SystemVerilog with
    ``preserve_assertions=True`` and ``keep_ast_link=True``, in this process.
    ``design`` is a :class:`NativeDesign` or a raw ``najaeda.naja.SNLDesign``,
    as for :func:`verify_designs`; the netlist is analyzed in place and left
    unchanged.
    """

    native_options = _build_native_property_options(options)
    native_design = _as_native_design(design, "design")
    return PropertyCheckResult._from_native(
        _native.check_properties(native_design, native_options)
    )


def _build_native_property_options(
    options: PropertyCheckOptions | None,
) -> Mapping[str, Any]:
    if options is None:
        settings = PropertyCheckOptions()
    elif isinstance(options, PropertyCheckOptions):
        settings = options
    else:
        raise TypeError("options must be a PropertyCheckOptions instance or None")

    if settings.max_k is not None:
        if isinstance(settings.max_k, bool) or not isinstance(settings.max_k, int):
            raise TypeError("max_k must be an integer")
        if settings.max_k < 0:
            raise ValueError("max_k must be non-negative")
    max_cycles = _optional_positive_int(settings.max_cycles, "max_cycles")
    if max_cycles is not None and settings.max_k is not None:
        raise ValueError(
            "max_k and max_cycles both limit the search: give one of them"
        )
    limit = settings.vacuity_query_limit
    if limit is not None:
        if isinstance(limit, bool) or not isinstance(limit, int):
            raise TypeError("vacuity_query_limit must be an integer")
        if limit < 0:
            raise ValueError("vacuity_query_limit must be non-negative")
    sec_reset_cycles = _optional_positive_int(
        settings.sec_reset_cycles, "sec_reset_cycles"
    )
    sec_reset_ports = _reset_ports(settings.sec_reset_ports)
    if (sec_reset_cycles is None) != (not sec_reset_ports):
        raise ValueError(
            "sec_reset_cycles and sec_reset_ports must be given together"
        )
    log_level = _optional_text(settings.log_level, "log_level")
    if log_level not in {None, "debug", "info"}:
        raise ValueError("log_level must be 'debug', 'info', or None")

    return {
        "solver": _enum_value(settings.solver, Solver, "solver"),
        "max_k": 32 if settings.max_k is None else settings.max_k,
        "sec_engine": (
            SecEngine.PDR.value
            if settings.sec_engine is None
            else _enum_value(settings.sec_engine, SecEngine, "sec_engine")
        ),
        "sec_reset_cycles": sec_reset_cycles,
        "sec_reset_ports": sec_reset_ports,
        "output_dir": _optional_path(settings.output_dir, "output_dir"),
        "cex_vcd_dir": _optional_path(settings.cex_vcd_dir, "cex_vcd_dir"),
        "sources": _source_paths(settings.sources, "sources"),
        "log_file": _optional_path(settings.log_file, "log_file"),
        "log_level": log_level,
        "vacuity_query_limit": limit,
        "max_cycles": max_cycles,
    }


def _as_native_design(value: object, label: str) -> NativeDesign:
    if isinstance(value, NativeDesign):
        return value
    if isinstance(value, _najaeda.naja.SNLDesign):
        return from_najaeda(value)

    from .najaeda import netlist

    if isinstance(value, netlist.Instance):
        raise TypeError(
            f"{label} is a najaeda.netlist.Instance; capture it with "
            "from_najaeda() before changing the current top design"
        )
    raise TypeError(
        f"{label} must be a NativeDesign or kepler_formal.najaeda.naja.SNLDesign"
    )


def _build_native_design_options(
    options: VerificationOptions | None,
) -> Mapping[str, Any]:
    if options is None:
        settings = VerificationOptions()
    elif isinstance(options, VerificationOptions):
        settings = options
    else:
        raise TypeError("options must be a VerificationOptions instance or None")

    mode = _enum_value(settings.mode, VerificationMode, "mode")
    solver = _enum_value(settings.solver, Solver, "solver")
    allow_boundary_mismatch = _boolean(
        settings.allow_boundary_mismatch, "allow_boundary_mismatch"
    )
    report_skipped_outputs = _boolean(
        settings.report_skipped_outputs, "report_skipped_outputs"
    )
    set_as_boundary = _boundary_pairs(settings.set_as_boundary)
    if settings.max_k is not None:
        if isinstance(settings.max_k, bool) or not isinstance(settings.max_k, int):
            raise TypeError("max_k must be an integer")
        if settings.max_k < 0:
            raise ValueError("max_k must be non-negative")
    if mode == VerificationMode.LEC.value and any(
        value is not None
        for value in (settings.max_k, settings.sec_engine, settings.sec_encoding)
    ):
        raise ValueError("SEC engine, encoding, and max_k cannot be used with LEC")
    signal_correspondence_step = _optional_positive_int(
        settings.signal_correspondence_step, "signal_correspondence_step"
    )
    if mode == VerificationMode.LEC.value and (
        settings.learn_internal_relations is not True
        or settings.allow_x_equality_in_internal_relations is not True
        or settings.binary_relation_round is not True
        or settings.signal_correspondence is not True
        or signal_correspondence_step is not None
    ):
        raise ValueError("Internal relation options are only supported for SEC")
    if mode == VerificationMode.LEC.value and (
        settings.latch_abstraction is not True
        or settings.data_latch_model is not True
    ):
        raise ValueError("Latch model options are only supported for SEC")
    sec_reset_cycles = _optional_positive_int(
        settings.sec_reset_cycles, "sec_reset_cycles"
    )
    sec_reset_ports = _reset_ports(settings.sec_reset_ports)
    btor2_export_path = _optional_path(
        settings.btor2_export_path, "btor2_export_path"
    )
    btor2_dump_only = _boolean(settings.btor2_dump_only, "btor2_dump_only")
    sec_reset_clocks = _reset_clocks(settings.sec_reset_clocks)
    if mode == VerificationMode.LEC.value and (
        sec_reset_cycles is not None or sec_reset_ports or sec_reset_clocks
    ):
        raise ValueError("SEC reset bootstrap is only supported for SEC")
    if mode == VerificationMode.LEC.value and (
        btor2_export_path is not None or btor2_dump_only
    ):
        raise ValueError("BTOR2 export is only supported for SEC")
    if (sec_reset_cycles is None) != (not sec_reset_ports):
        raise ValueError(
            "sec_reset_cycles and sec_reset_ports must be given together"
        )
    if sec_reset_clocks and not sec_reset_ports:
        raise ValueError("sec_reset_clocks requires sec_reset_ports")
    search_limit = _optional_non_negative_int(
        settings.sec_reset_search_query_limit, "sec_reset_search_query_limit"
    )
    if search_limit is not None and not sec_reset_ports:
        raise ValueError("sec_reset_search_query_limit requires sec_reset_ports")
    memory_limit = _optional_non_negative_int(
        settings.sec_memory_bit_limit, "sec_memory_bit_limit"
    )
    if mode == VerificationMode.LEC.value and memory_limit is not None:
        raise ValueError("sec_memory_bit_limit is only supported for SEC")
    compared_clock = _optional_text(
        settings.sec_compare_at_rising_edge, "sec_compare_at_rising_edge"
    )
    if mode == VerificationMode.LEC.value and compared_clock is not None:
        raise ValueError("sec_compare_at_rising_edge is only supported for SEC")
    if btor2_dump_only and btor2_export_path is None:
        raise ValueError("btor2_dump_only requires btor2_export_path")
    if mode == VerificationMode.SEC.value and allow_boundary_mismatch:
        raise ValueError("allow_boundary_mismatch is only supported for LEC")
    cnf_export_path = _optional_path(settings.cnf_export_path, "cnf_export_path")
    po_cnf_export_path = _optional_path(
        settings.po_cnf_export_path, "po_cnf_export_path"
    )
    if mode == VerificationMode.SEC.value and (
        cnf_export_path is not None or po_cnf_export_path is not None
    ):
        raise ValueError("CNF export is only supported for LEC")
    cex_report = _optional_path(settings.cex_report, "cex_report")
    export_schematic_trace = _boolean(
        settings.export_schematic_trace, "export_schematic_trace"
    )
    output_dir = _optional_path(settings.output_dir, "output_dir")
    if mode == VerificationMode.LEC.value and output_dir is not None:
        raise ValueError("output_dir is only supported for SEC")
    if (
        mode == VerificationMode.SEC.value
        and export_schematic_trace
        and output_dir is None
    ):
        raise ValueError("export_schematic_trace requires output_dir for SEC")

    sec_engine = (
        SecEngine.PDR.value
        if settings.sec_engine is None
        else _enum_value(settings.sec_engine, SecEngine, "sec_engine")
    )
    sec_encoding = (
        SecEncoding.DUAL_RAIL_STEADY.value
        if settings.sec_encoding is None
        else _enum_value(settings.sec_encoding, SecEncoding, "sec_encoding")
    )
    log_file = _optional_path(settings.log_file, "log_file")
    log_level = _optional_text(settings.log_level, "log_level")
    if log_level not in {None, "debug", "info"}:
        raise ValueError("log_level must be 'debug', 'info', or None")

    return {
        "mode": mode,
        "solver": solver,
        "max_k": 32 if settings.max_k is None else settings.max_k,
        "sec_engine": sec_engine,
        "sec_encoding": sec_encoding,
        "learn_internal_relations": _boolean(
            settings.learn_internal_relations, "learn_internal_relations"),
        "allow_x_equality_in_internal_relations": _boolean(
            settings.allow_x_equality_in_internal_relations,
            "allow_x_equality_in_internal_relations"),
        "binary_relation_round": _boolean(
            settings.binary_relation_round, "binary_relation_round"),
        "signal_correspondence": _boolean(
            settings.signal_correspondence, "signal_correspondence"),
        "latch_abstraction": _boolean(
            settings.latch_abstraction, "latch_abstraction"),
        "data_latch_model": _boolean(
            settings.data_latch_model, "data_latch_model"),
        "sec_reset_cycles": sec_reset_cycles,
        "sec_reset_ports": sec_reset_ports,
        "sec_reset_clocks": sec_reset_clocks,
        "sec_reset_search_query_limit": search_limit,
        "sec_memory_bit_limit": memory_limit,
        "sec_compare_at_rising_edge": compared_clock,
        "btor2_export_path": btor2_export_path,
        "btor2_dump_only": btor2_dump_only,
        "signal_correspondence_step": (
            1 if signal_correspondence_step is None else signal_correspondence_step
        ),
        "ignore_unconnected_ports": _boolean(
            settings.ignore_unconnected_ports, "ignore_unconnected_ports"),
        "cnf_export_path": cnf_export_path,
        "po_cnf_export_path": po_cnf_export_path,
        "cex_report": cex_report,
        "export_schematic_trace": export_schematic_trace,
        "output_dir": output_dir,
        "design1_sources": _source_paths(
            settings.design1_sources, "design1_sources"),
        "design2_sources": _source_paths(
            settings.design2_sources, "design2_sources"),
        "allow_boundary_mismatch": allow_boundary_mismatch,
        "set_as_boundary": set_as_boundary,
        "report_skipped_outputs": report_skipped_outputs,
        "log_file": log_file,
        "log_level": log_level,
    }


def _enum_value(value: _EnumType | str, enum_type: type[_EnumType], label: str) -> str:
    try:
        return enum_type(value).value
    except (TypeError, ValueError) as error:
        choices = ", ".join(item.value for item in enum_type)
        raise ValueError(f"{label} must be one of: {choices}") from error


def _argument_string(value: PathLike, label: str) -> str:
    try:
        raw = os.fspath(value)
    except TypeError as error:
        raise TypeError(f"{label} must be a string or path-like object") from error
    if not isinstance(raw, str):
        raise TypeError(f"{label} must resolve to a string")
    return raw


def _raw_path(value: PathLike, label: str) -> str:
    raw = _argument_string(value, label)
    if not raw:
        raise ValueError(f"{label} must not be empty")
    return str(Path(raw).expanduser().resolve())


def _optional_path(value: PathLike | None, label: str) -> str | None:
    if value is None:
        return None
    return _raw_path(value, label)


def _source_paths(value: object, label: str) -> list[str]:
    if not isinstance(value, (list, tuple)):
        raise TypeError(f"{label} must be a list or tuple of paths")
    return [
        _raw_path(source, f"{label}[{index}]")
        for index, source in enumerate(value)
    ]


def _optional_text(value: str | None, label: str) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str):
        raise TypeError(f"{label} must be a string")
    if not value:
        raise ValueError(f"{label} must not be empty")
    return value


def _boundary_pairs(value: object) -> list[tuple[str, str]]:
    if not isinstance(value, (list, tuple)):
        raise TypeError("set_as_boundary must be a list or tuple of path pairs")
    result: list[tuple[str, str]] = []
    for index, pair in enumerate(value):
        if not isinstance(pair, (list, tuple)):
            raise TypeError(
                f"set_as_boundary[{index}] must be a list or tuple of two paths"
            )
        if len(pair) != 2:
            raise ValueError(
                f"set_as_boundary[{index}] must contain exactly two paths"
            )
        paths: list[str] = []
        for side, path in enumerate(pair):
            label = f"set_as_boundary[{index}][{side}]"
            if not isinstance(path, str):
                raise TypeError(f"{label} must be a string")
            if not path:
                raise ValueError(f"{label} must not be empty")
            if "\0" in path:
                raise ValueError(f"{label} cannot contain NUL bytes")
            paths.append(path)
        result.append((paths[0], paths[1]))
    return result


def _boolean(value: bool, label: str) -> bool:
    if not isinstance(value, bool):
        raise TypeError(f"{label} must be a bool")
    return value


def _optional_positive_int(value: int | None, label: str) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{label} must be an integer")
    if value <= 0:
        raise ValueError(f"{label} must be positive")
    return value


def _optional_non_negative_int(value: int | None, label: str) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{label} must be an integer")
    if value < 0:
        raise ValueError(f"{label} must be non-negative")
    return value


def _reset_clocks(value: object) -> list[str]:
    if not isinstance(value, (list, tuple)):
        raise TypeError("sec_reset_clocks must be a list or tuple of names")
    result: list[str] = []
    for index, name in enumerate(value):
        label = f"sec_reset_clocks[{index}]"
        if not isinstance(name, str):
            raise TypeError(f"{label} must be a string")
        if not name:
            raise ValueError(f"{label} must not be empty")
        if "\0" in name:
            raise ValueError(f"{label} cannot contain NUL bytes")
        if name in result:
            raise ValueError(f"duplicate reset clock `{name}`")
        result.append(name)
    return result


def _reset_ports(value: object) -> list[tuple[str, bool]]:
    if not isinstance(value, (list, tuple)):
        raise TypeError(
            "sec_reset_ports must be a list or tuple of (name, active_value) pairs"
        )
    result: list[tuple[str, bool]] = []
    names: set[str] = set()
    for index, pair in enumerate(value):
        label = f"sec_reset_ports[{index}]"
        if not isinstance(pair, (list, tuple)):
            raise TypeError(f"{label} must be a (name, active_value) pair")
        if len(pair) != 2:
            raise ValueError(
                f"{label} must contain exactly a name and an active value"
            )
        name, active = pair
        if not isinstance(name, str):
            raise TypeError(f"{label}[0] must be a string")
        if not name:
            raise ValueError(f"{label}[0] must not be empty")
        if "\0" in name:
            raise ValueError(f"{label}[0] cannot contain NUL bytes")
        if not isinstance(active, bool):
            raise TypeError(f"{label}[1] must be a bool")
        if name in names:
            raise ValueError(f"duplicate reset port `{name}`")
        names.add(name)
        result.append((name, active))
    return result
