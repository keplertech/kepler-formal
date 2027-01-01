# Python API

Kepler Formal provides a native CPython package named `kepler_formal`. The
package calls the same C++ LEC and SEC engine as the `kepler-formal` executable
and returns an owning, structured result after each run.

This is a direct, in-process binding. It does not start the command-line
executable, use a subprocess, or communicate through MCP or another service.
NajaEDA loads or creates the netlists; Kepler borrows those live designs for
verification without serializing, cloning, or rebuilding them. The package
carries its own NajaEDA, as `kepler_formal.najaeda`: the single native netlist
runtime shared by both APIs. No installed `najaeda` package is needed.

## Build and install

For local regression without wheels or publishing, use the
[source regression runner](python-regression.md). It compiles both Python
packages from this checkout and tests their shared runtime.

The build links the NajaEDA package built from `thirdparty/naja`, which ships
the headers matching its libraries under `najaeda/sdk/include`, and copies
that package's Python files and extension module into `kepler_formal.najaeda`.
Build both packages from this recursive checkout in one virtual environment,
with the native build dependencies installed:

```bash
python -m pip install 'scikit-build-core>=0.11.3,<0.12' build wheel
python -m pip install --no-build-isolation ./thirdparty/naja
python -m pip install --no-build-isolation .
```

A package installed this way loads the Naja libraries of the NajaEDA it was
built with, which has to stay installed. A wheel is complete: its repair step
copies those libraries in. On Windows only a repaired wheel can be imported.

Wheel CI runs on relevant pull requests, pushes to `main`, `v*` tags, and manual
runs. For every Python/platform combination it builds the NajaEDA of this
checkout, builds Kepler Formal against it, copies the Naja libraries into the
wheel, and tests the wheel with no NajaEDA installed. A manual `publish`
request uploads those same wheels once all of them pass; see
[release instructions](python-release.md).

`BUILD_KEPLER_PYTHON=ON` is a Python-only CMake build. Build the standalone
executable separately with `BUILD_KEPLER_PYTHON=OFF`; it continues to use the
vendored Naja and does not depend on an installed NajaEDA package.

The Python binding calls the shared verification engine with existing NajaEDA
designs. Source loading and configuration parsing belong to the standalone
executable; the Python extension does not link that file driver.

The build uses `scikit-build-core`, following NajaEDA's package layout. Native
build dependencies are the same as for the CMake build. The wheel matrix covers
Linux x86_64/aarch64, macOS arm64, and Windows AMD64; see the exact Python
versions in [wheel coverage](python-release.md#wheel-coverage).

Windows source builds require clang-cl with the MSVC SDK environment, CMake,
Ninja, and the vcpkg dependencies installed by `ci/windows_setup.ps1`. Building
the Windows NajaEDA also requires pregenerated Verilog parser sources
and `PREGENERATED_PARSER_SOURCES=ON`; the wheel workflow generates these sources
on Linux. It is configured with
`-DCMAKE_PROJECT_naja_INCLUDE=<checkout>/src/python/KeplerNajaParserExport.cmake`,
which makes its library export the SystemVerilog parser that property checking
reads. Ordinary MSVC `cl.exe` is not supported for KF's bundled solver
sources.

Maintainers can publish tested wheels using the manual
[Python release workflow](python-release.md).

## NajaEDA inside the package

`kepler_formal.najaeda` is NajaEDA itself, built from the sources of this
repository and shipped in the wheel: its Python modules, its extension module
and the Naja libraries. Kepler's native extension links those same libraries,
so there is one native runtime and one universe. At import the extension
checks the version and git hash of that NajaEDA, the exported Python types,
and the identity of the active universe, and rejects any mismatch before
accepting designs.

```python
import kepler_formal
from kepler_formal import najaeda
from kepler_formal.najaeda import naja, netlist
```

A `najaeda` package installed on its own is neither needed nor used. Next to
a wheel it is a second, separate runtime with its own universe: a design
created through it is not a design of this package, and `verify_designs()`
and `check_properties()` refuse it with a `TypeError`. Create and load
designs through `kepler_formal.najaeda`. The exception is a Python
primitive file given to `load_design()`: it writes `import naja`, as in a YAML
run, and gets the module of this package.

## Load designs from files

`load_design()` reads a design from its files and returns the handle that
`verify_designs()` and `check_properties()` take. A script needs no other
import:

```python
from kepler_formal import load_design, verify_designs

design0 = load_design(["top.v", "blocks.v"], liberty=["cells.lib"])
design1 = load_design("design1.v", liberty=["cells.lib"])
result = verify_designs(design0, design1)
print(result.status, result.reason)
```

Each call loads into a database of its own, so two designs may use the same
module names. NajaEDA does the loading: every input it reads can be given
here.

| Argument | Meaning |
| --- | --- |
| `files` | One path or a list of paths |
| `format` | `verilog` (gate-level netlist), `systemverilog` (Verilog or SystemVerilog RTL), `vhdl` or `naja_if` (snapshot folder). Read from the file names when omitted: `.v`, `.sv`, `.vhd` or `.vhdl`, a folder |
| `top` | Top module, when the files hold several candidates or a module below the top is the one to check |
| `liberty` | Liberty files of the cells the design instantiates |
| `primitives` | Built-in primitive sets, `xilinx` or `yosys`, or `.py` [primitive files](python-primitives.md) |
| `properties` | `True` keeps the `assert`, `assume` and `cover` statements of a SystemVerilog design for `check_properties()` |

Every other keyword argument goes unchanged to the NajaEDA loader of that
format, so all its options are available: for SystemVerilog `flist`,
`defines`, `blackbox_unknown_modules`, `frontend_options`,
`diagnostics_report_path` and the rest of `SystemVerilogConfig`; for a
gate-level netlist the fields of `GateLevelVerilogConfig`, such as
`preprocess_enabled`; for VHDL `diagnostics_report_path` and `library`.

```python
from kepler_formal import check_properties, load_design

design = load_design(
    flist="rtl.f", top="core", defines=["SYNTHESIS"], properties=True
)
result = check_properties(design)
```

Verilog RTL in `.v` files needs `format="systemverilog"`: without it a `.v`
file is read as a gate-level netlist. A failed load raises the loader's error
and leaves nothing of the design behind. A snapshot folder goes back to the
database it was saved from, so it is loaded before any other design, and two
snapshots saved from the same database cannot be loaded side by side.

The designs are kept in the shared NajaEDA universe described above, together
with any design loaded through NajaEDA itself, and the last one loaded is its
current top.

## Load in NajaEDA, verify in Kepler

Use NajaEDA to load each design into the same live universe, then pass the raw
`SNLDesign` objects to `verify_designs()`:

```python
from kepler_formal.najaeda import naja
from kepler_formal import VerificationOptions, verify_designs

universe = naja.NLUniverse.create()
design0_db = naja.NLDB.create(universe)
design0_db.loadGateLevelVerilog(["design0.v"])
design0 = design0_db.getTopDesign()

design1_db = naja.NLDB.create(universe)
design1_db.loadGateLevelVerilog(["design1.v"])
design1 = design1_db.getTopDesign()

result = verify_designs(
    design0,
    design1,
    options=VerificationOptions(log_file="verification.log"),
)
print(result.status, result.reason)
# Both designs remain available for edits and further verification calls.
```

Load libraries and primitives through NajaEDA before verification. Existing
in-memory designs can be passed directly; no loading step is required.
The caller owns the designs, databases, and universe. Kepler does not destroy
them on success, non-equivalence, or an error.

For a high-level `najaeda.netlist.Instance`, capture its current model with
`from_najaeda()` before changing the selected top:

```python
from kepler_formal.najaeda import netlist
from kepler_formal import from_najaeda

universe.setTopDesign(design0)
design0_handle = from_najaeda(netlist.get_top())
universe.setTopDesign(design1)
design1_handle = from_najaeda(netlist.get_top())
result = verify_designs(design0_handle, design1_handle)
```

`from_najaeda(Instance)` resolves the instance's current model immediately.
Changing NajaEDA's selected top later does not retarget the returned
`NativeDesign`. The handle retains the original Python object and its resolved
raw `SNLDesign`; its `source` and `najaeda_design` properties expose those two
objects. It retains the Python wrappers, not ownership of the native design or
universe. It is not a netlist snapshot: edits to the captured native design
remain visible to later calls, and explicit Naja destruction invalidates it.

`verify_designs()` also accepts raw `SNLDesign` objects and captures them for
the call. It deliberately rejects a high-level `Instance`; call
`from_najaeda(instance)` while the intended model is current so the selection
cannot change implicitly. If the design or its universe is destroyed, using
the handle raises `ReferenceError`.

`VerificationOptions` controls the mode, solver, SEC engine/encoding/bound,
internal relations, latch models, reset bootstrap, BTOR2 export, boundary
handling, reports, and logging. Source formats, libraries, and preprocessing
are configured through NajaEDA when loading designs.

The call is synchronous, serialized, and holds Python's GIL. Do not mutate,
delete, or reset the shared NajaEDA universe from another native thread while
verification is running. Kepler temporarily selects and analyzes the borrowed
designs, then restores the caller's universe top selections, DNL, ordering
metadata, expression caches, configuration, and logger references.

YAML/JSON configuration and file-based verification remain available through
the standalone `kepler-formal` executable. The Python package exposes
`load_design()` to read a design from files, and `from_najaeda()`,
`verify_designs()` and `check_properties()` for existing netlists.

## Verification options

Enum fields accept either the exported enum member or its exact string value.

| Field | Default | Meaning |
| --- | --- | --- |
| `mode` | `VerificationMode.LEC` | `lec` or `sec` |
| `solver` | `Solver.KISSAT` | `kissat`, `cadical`, or `glucose` |
| `max_k` | native default (32 for SEC) | Non-negative SEC bound, in clock cycles |
| `sec_engine` | native default (`pdr`) | `pdr`, `k_induction`, or `imc` |
| `sec_encoding` | native default (`dual_rail_steady`) | `dual_rail_steady` or `binary` |
| `learn_internal_relations` | `True` | Learn proved internal register equalities for SEC |
| `allow_x_equality_in_internal_relations` | `True` | Allow internal X/X relations without changing the final output property |
| `binary_relation_round` | `True` | Switch for the binary passes of dual-rail SEC: retry unproved internal relations in binary semantics and constrain the proved pairs on the rails, and run signal correspondence on the binary functions |
| `signal_correspondence` | `True` | Try outputs the register relations leave open by signal correspondence; state signal correspondence runs first |
| `latch_abstraction` | `True` | Phase-abstract clock-driven latches; `False` keeps every latch output opaque |
| `data_latch_model` | `True` | Model data-enabled latches as step-transparent state; `False` leaves them opaque |
| `sec_reset_cycles` | `None` | Hold the listed reset ports asserted for this many clock cycles at the start |
| `sec_reset_ports` | `()` | `(name, active_value)` pairs naming top-level reset inputs and their asserted value: `("rst_n", False)` for an active-low reset, `("rst", True)` for an active-high one |
| `sec_reset_clocks` | `()` | Names of the clocks that run during the reset, when the designs have more than one |
| `sec_reset_search_query_limit` | native default (20000) | Count of solver queries that the search for a difference after the reset gets for each output that is not proved; 0 sets no limit |
| `sec_memory_bit_limit` | native default (1024) | Largest memory with a write port, in bits, that SEC models; 0 sets no limit |
| `sec_compare_at_rising_edge` | `None` | Name of a clock: outputs are compared only at its rising edges, not in every step |
| `btor2_export_path` | `None` | Write the prepared SEC obligation as BTOR2 to this path before solving |
| `btor2_dump_only` | `False` | Stop after the BTOR2 export; the result status is `EXPORTED` |
| `allow_boundary_mismatch` | `False` | Permit supported extracted-boundary mismatches |
| `report_skipped_outputs` | `False` | Ask the native engine to write detailed skipped-output reports |
| `log_file` | `None` | Requested native log path; LEC selects a default path when omitted |
| `log_level` | `info` | Native log level (`debug` enables debug logging) |
| `set_as_boundary` | `()` | Ordered `(design1_path, design2_path)` instance-path pairs to treat as shared boundaries |
| `signal_correspondence_step` | native default (1) | Clock cycles one induction step of the SEC signal correspondence spans |
| `ignore_unconnected_ports` | `False` | Leave top-level input and inout ports whose net reaches nothing out of the comparison |
| `cnf_export_path` | `None` | Write the CNF of the LEC comparison to this file |
| `po_cnf_export_path` | `None` | Write one CNF per compared output of a LEC run into this folder |
| `cex_report` | `None` | Write the counterexample report of a difference to this file |
| `export_schematic_trace` | `False` | Write the counterexample report with its schematic items as `schematic_trace.json` |
| `output_dir` | `None` | SEC run folder; nothing is written when omitted |
| `design1_sources`, `design2_sources` | `()` | Files the designs were loaded from, for the report and the replay testbench |

`max_k`, `sec_engine`, and `sec_encoding` are SEC-only and are rejected when
`mode` is LEC. Internal relation and latch model options may be changed only
in SEC mode, and reset bootstrap and BTOR2 export are rejected for LEC.
`allow_boundary_mismatch` is supported only for LEC.
`signal_correspondence_step`, `sec_memory_bit_limit`, `sec_compare_at_rising_edge`
and `output_dir` are SEC-only, and the two CNF exports are LEC-only. In SEC `export_schematic_trace` needs `output_dir`.
`log_file`, `btor2_export_path` and the other paths are expanded and resolved
relative to the current working directory.

### Files of a run and counterexamples

The files are the ones the standalone program writes; a call writes a file
only when its option is given.

- `cex_report` matches `--cex-report`: the JSON counterexample report of a
  difference, in LEC and SEC. See [Counterexample report](cex-report.md).
- `export_schematic_trace` matches `--export-schematic-trace`: the same report
  with the schematic items, as `schematic_trace.json`. SEC writes it under
  `cex` of the run folder, LEC in the current working directory.
- `output_dir` matches `--output-dir` for SEC: `results.json` and, for a
  difference, `cex/trace.vcd` and `cex/debug.sh`. `cex/replay.sv` is written
  when `design1_sources` and `design2_sources` are both given, as it replays
  the trace on those files.
- `cnf_export_path` and `po_cnf_export_path` write the CNF of a LEC run.
  Their folders are created; a path that cannot be created is an `ERROR`.

A SEC difference is also returned as data, with no option: the step in
`bound`, the differing outputs in `mismatches`, the trace as VCD text in
`waveform` and the replay testbench in `testbench`.

```python
result = verify_designs(
    design0,
    design1,
    options=VerificationOptions(
        mode=VerificationMode.SEC,
        output_dir="sec-run",
        cex_report="sec-run/counterexample.json",
    ),
)
if result.status is VerificationStatus.DIFFERENT:
    for item in result.mismatches:
        print(result.bound, item.output, item.design1, item.design2)
```

### Reset bootstrap and BTOR2 export

`sec_reset_cycles` and `sec_reset_ports` are given together and match the
CLI's `--sec-reset-cycles` and `--sec-reset-port`; see
[SEC reset bootstrap](sec-reset-bootstrap.md). The cycle count must be
positive, and port names must be non-empty and unique. `sec_reset_clocks`
matches `--sec-reset-clock`, and `sec_reset_search_query_limit` matches
`--sec-reset-search-query-limit`.

`btor2_export_path` matches `--dump-btor2`. With `btor2_dump_only=True` the
call returns `VerificationStatus.EXPORTED` with `exit_code` 6 and no proof
verdict; see [BTOR2 export](btor2-export.md).

```python
exported = verify_designs(
    design0,
    design1,
    options=VerificationOptions(
        mode=VerificationMode.SEC,
        sec_reset_cycles=4,
        sec_reset_ports=[("rst_n", False)],
        btor2_export_path="obligation.btor2",
        btor2_dump_only=True,
    ),
)
assert exported.status is VerificationStatus.EXPORTED
```

### Treat selected instances as shared boundaries

Use `set_as_boundary` to remove paired block implementations from the proof
and verify surrounding logic through their exposed interfaces. Each item pairs
the instance path in `design1` with its corresponding path in `design2`. Paths
are slash-separated and relative to the supplied top designs. The selected
instances must be leaves: their models must have no child instances after
loading/elaboration. Hierarchical paths to leaves are valid, but selecting a
nonleaf instance is rejected:

```python
options = VerificationOptions(
    set_as_boundary=[
        ("subsystem/memory", "u_subsystem/u_memory"),
        ("clocking/gate", "u_clocking/icg"),
    ],
    log_file="boundary-verification.log",
)
result = verify_designs(design0, design1, options=options)
```

The outer collection and each pair may be a list or tuple. Every pair must
contain exactly two non-empty strings. Pair order is significant and duplicate
or overlapping selections are rejected by native boundary validation.

For each selected instance, Kepler treats its input pins as extra compared
outputs, so the proof checks that the two designs drive the block identically.
It treats the instance's output pins as shared inputs, so both sides see the
same unconstrained block response, without traversing the block's internals.
Scalar and bus pin names, directions, widths, and ranges must match across each
pair. `allow_boundary_mismatch` does not relax this selected-boundary interface
check. Input pins must be connected, with exactly one driver on nonconstant
input nets. Unused output pins are allowed; inout pins and aliased,
constant-connected or multiply driven output nets are rejected. Direct internal
constant-wire ties are rejected, but primitive truth-table constants are supported.

Boundary selection works for both LEC and SEC without cloning or rewiring
the netlists. The caller's designs, connectivity, selected tops, and cached
DNL remain unchanged and can be reused afterward. This option belongs to the
live-design API. The Python extension does not expose file loading or
command-line configuration parsing.

## Statuses and errors

Always use `result.status` for the semantic outcome:

| Status | Meaning |
| --- | --- |
| `EQUIVALENT` | LEC found no difference, or SEC completed a proof of equivalence under the selected model and encoding. |
| `DIFFERENT` | LEC found a difference, or SEC found a counterexample. |
| `PARTIALLY_PROVED` | SEC proved some observed outputs, but not all of them, or LEC found no difference but could not compare every output. |
| `INCONCLUSIVE` | SEC completed without either a full proof or a counterexample, commonly because a bound or engine limit was reached. |
| `UNSUPPORTED` | The selected SEC workflow cannot analyze the design pair, or LEC could not compare any output. |
| `EXPORTED` | `btor2_dump_only` wrote the BTOR2 obligation and no proof engine ran. |
| `ERROR` | An operational step failed before a semantic verdict was produced; inspect `reason`. |

`DIFFERENT`, `PARTIALLY_PROVED`, `INCONCLUSIVE`, `UNSUPPORTED`, `EXPORTED`, and
ordinary native `ERROR` outcomes are returned as values. For an `ERROR`, inspect `reason`,
the native log output, and `exit_code`; some early failures can provide only a
general reason.

Invalid arguments raise `TypeError` or `ValueError`; destroyed designs raise
`ReferenceError`. Native runtime-safety failures and unexpected binding
exceptions raise `RuntimeError`. Handles remain reusable after failed calls
while their caller-owned designs remain live.

`exit_code` is the code of the standalone program, one per result in every
mode: 0 equivalent, 1 partially proved, 2 inconclusive, 3 different, 4 error,
5 unsupported and 6 exported.

## Result fields

`VerificationResult` is a frozen, value-only dataclass:

| Field or property | Meaning |
| --- | --- |
| `status` | A `VerificationStatus` semantic outcome |
| `exit_code` | The exit code of the standalone program for the same result |
| `input_format` | `naja_design` for live-design verification |
| `verification` | Selected `lec` or `sec` mode |
| `log_file` | The actual log path selected by the engine, or `None` if no log was created |
| `bound` | The step of the difference, or the bound of the proof, in steps; a clock cycle is at least two steps. Zero for LEC or when unavailable |
| `reason` | Engine detail or an operational error explanation, when available |
| `covered_outputs` | Outputs included in the comparison |
| `total_outputs` | Existing outputs, compared or not |
| `proven_outputs` | Outputs reported proved by the SEC engine; for LEC without a difference, the outputs compared |
| `unproven_outputs` | Names of not-yet-proved outputs when the engine reports per-output proof progress, and of the SEC outputs that are not proved because they can be unknown |
| `skipped_observed_outputs` | Observed-output names excluded because of extraction or coverage limitations |
| `mismatches` | `OutputMismatch(output, design1, design2)` for every output that differs in the counterexample; LEC fills it only when a counterexample file is asked for |
| `waveform` | The trace of a SEC difference as VCD text, or `None` |
| `testbench` | A SystemVerilog testbench that replays that trace, or `None` |
| `output_dir` | The SEC run folder that was written, or `None` |
| `equivalent` | `True` only when `status is EQUIVALENT` |
| `conclusive` | `True` only for `EQUIVALENT` or `DIFFERENT` |
| `coverage_percent` | `100 * covered_outputs / total_outputs`, or `None` when `total_outputs` is zero |

LEC fills the output counters and `skipped_observed_outputs`, where each entry
also gives the reason. Early failures normally leave the counters at zero and
the name tuples empty.

### Extraction coverage is not proof progress

`covered_outputs / total_outputs` measures whether observed outputs survived
extraction and were included in the problem. Consequently,
`coverage_percent` is **not** “percent proved.” An output can be covered but
remain unproved.

`proven_outputs` and `unproven_outputs` describe proof progress. Some engine
paths report only an aggregate count; for equivalent or partial results the
binding then uses `covered_outputs` as the best available proved count. The
engine may not provide corresponding names, so an empty `unproven_outputs`
tuple does not by itself mean that every output was proved. Check `status`
first. `skipped_observed_outputs` belongs to extraction coverage, not to the
set of covered-but-unproved outputs.

### Outputs that are X

SEC compares an output from the declared start values of its registers, or from
the end of a declared reset. An output with a register behind it that has no
known value there is not proved: no start value is declared for the register, no
reset reaches it, or an `x` literal or a net without a driver is behind it.
`status` is then `PARTIALLY_PROVED`, or `INCONCLUSIVE` when no output is left,
and `reason` says it in words. See
[sec-reset-bootstrap.md](sec-reset-bootstrap.md) for the rule and its sources.

## Check properties

`check_properties()` checks the `assert`, `assume` and `cover` statements of
one design, as `kepler-formal -sv -v fpv` does. See
[Property checking](property-checking.md) for the supported properties and
the meaning of each verdict.

Load the design from SystemVerilog with NajaEDA, asking it to keep the
assertions and the parsed source, then pass the top design:

```python
from kepler_formal.najaeda import naja
from kepler_formal import PropertyCheckOptions, check_properties

universe = naja.NLUniverse.create()
database = naja.NLDB.create(universe)
database.loadSystemVerilog(
    ["counter.sv"], keep_ast_link=True, preserve_assertions=True
)
result = check_properties(
    database.getTopDesign(),
    options=PropertyCheckOptions(
        sec_reset_cycles=1,
        sec_reset_ports=[("rst", True)],
    ),
)
print(result.status, result.reason)
for item in result.properties:
    print(item.name, item.kind.value, item.status.value, item.bound)
```

Both load switches are needed. Without `preserve_assertions` the design holds
no property and the result is `UNSUPPORTED` with the reason
`no properties found`. Without `keep_ast_link` every property is reported
`unsupported`. `load_design()` sets both with `properties=True`. The parsed
source belongs to its database: check the design in
the process that loaded it, before the database is destroyed or loaded again.

| Field | Default | Meaning |
| --- | --- | --- |
| `solver` | `Solver.KISSAT` | `kissat`, `cadical`, or `glucose` |
| `max_k` | 32 | Proof and search bound of the engine, in steps from the start of the reset |
| `max_cycles` | `None` | The bound in cycles after the reset, instead of `max_k` |
| `sec_engine` | `pdr` | `pdr`, `k_induction`, `imc`, or `bmc`, which searches for failures and proves nothing |
| `vacuity_query_limit` | 100000 | With `pdr`, the count of solver queries that each search of the vacuity check of a proved assertion gets; 0 sets no limit |
| `sec_reset_cycles` | `None` | Cycles the reset ports are held active before the properties are checked, at most 4096 |
| `sec_reset_ports` | `()` | `(name, active_value)` pairs naming top-level reset inputs and the value that puts the design in reset: `("rst_n", False)` for an active-low reset, `("rst", True)` for an active-high one. The port has this value in the reset cycles and the other value afterwards |
| `output_dir` | `None` | Run folder: `run.log`, `results.json` and one folder per failed assertion or covered cover with `trace.vcd`, `debug.sh` and, when `sources` is given, `replay.sv` |
| `cex_vcd_dir` | `None` | Folder that also receives the waveform of every failed assertion and covered cover, as one flat set of files |
| `sources` | `()` | Files the design was loaded from, which the replay testbench and `debug.sh` run on |
| `log_file` | `None` | Log path; `run.log` of the run folder when omitted |
| `log_level` | `info` | `debug` or `info` |

The two reset fields are given together. Without `output_dir` and
`cex_vcd_dir` the call writes no file: the result carries everything.

`PropertyCheckResult` is a frozen, value-only dataclass:

| Field or property | Meaning |
| --- | --- |
| `status` | `EQUIVALENT` when every property holds, `DIFFERENT` when an assertion fails or a cover is unreachable, `PARTIALLY_PROVED`, `INCONCLUSIVE`, `UNSUPPORTED` or `ERROR` otherwise |
| `exit_code` | The code of the standalone program for the same verdicts: 0 to 5 |
| `properties` | One `PropertyResult` per statement |
| `reason` | The one-line count of verdicts, or why nothing was checked |
| `log_file`, `output_dir` | The paths that were written, or `None` |
| `passed` | `True` only when `status is EQUIVALENT` |
| `with_status(status)` | The properties with that verdict |

A `PropertyResult` has `name`, `kind` (`assert`, `assume`, `cover`), `status`
(`proved`, `failed`, `covered`, `unreachable`, `assumed`, `inconclusive`,
`unsupported`), `source` (file and line), `bound`, `vacuous` (set for a proved
assertion whose left side was checked for a match, and `True` for one that is
disabled in every step), `detail` (the trace or the reason), for a failed
assertion or a covered cover `waveform` (VCD text) and `testbench`, and
`file_name`, the name to give the files of the property: the name with `.`
between the levels of a hierarchical name instead of `/`, without characters
that a file name cannot hold, and unique in the result.
A statement without a label is named after its kind and line, for example
`assert_line12`; the name is in the result only, the design keeps the
instance unnamed.

The call follows the rules of `verify_designs()`: the design is borrowed and
left as it was, calls are serialized, and invalid options raise `TypeError`
or `ValueError`.

### Where property checking is available

On every platform the package is built for: Linux, macOS and Windows.
Reading a property needs the SystemVerilog parser that loaded the design, and
the NajaEDA inside the package exports it. `property_checking_available()`
returns `True`.

## Lifetime, global state, and concurrency

Results contain only Python strings, integers, tuples, and enums, so they remain
valid after verification and after the caller later destroys the designs.
`NativeDesign` retains live NajaEDA wrappers and is valid only while the
captured design remains in the
active shared universe. The binding restores the Kepler solver/report settings
and spdlog logger references that it changes.

Kepler and Naja still use global design, solver, and logging state. The binding
therefore has these constraints:

- Verification calls are synchronous, serialized by a process-wide mutex, and
  not reentrant.
- The binding intentionally keeps Python's GIL for the entire native run.
  Other Python threads cannot execute Python code until verification returns.
  On free-threaded CPython, importing the binding normally enables the GIL.
  If it is forcibly disabled with `PYTHON_GIL=0` or `-X gil=0`, verification
  raises `RuntimeError`; use `PYTHON_GIL=1` or `-X gil=1` instead.
- The API does not currently provide an in-process timeout or cancellation
  hook. A caller that needs hard cancellation or crash isolation should place
  the Python call in a separately managed process.
- `verify_designs()` uses the shared live NajaEDA universe. Do not concurrently
  read, mutate, delete, or reset that universe from native threads. Destroying
  a captured design or calling `netlist.reset()` invalidates its handles.
- Kepler temporarily installs a process-global spdlog default/named logger and
  restores the previous loggers after the run. The mutex protects Kepler calls,
  but it cannot protect unrelated native threads. A host with C++ threads that
  concurrently use spdlog's global default logger must coordinate those
  threads or run verification in an isolated process.
