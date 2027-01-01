# SEC Flag Specification

This document describes the user-facing surface for Sequential Equivalence
Checking (SEC). SEC supports both gate-level sequential netlists and RTL-level
Verilog/SystemVerilog designs through the same extracted transition-system
model.

## Scope

This page covers the flags, YAML keys, reports, and debug environment variables
that affect Sequential Equivalence Checking (SEC). General input-format,
library, logging, solver, CNF export, and LEC flags remain documented in
[flags-spec.md](flags-spec.md).
How SEC models clocks, and what a step is, is documented in
[sec-clock-handling.md](sec-clock-handling.md).
User-driven reset sequences are documented in
[sec-reset-bootstrap.md](sec-reset-bootstrap.md).
Prepared equivalence-model export is documented in
[btor2-export.md](btor2-export.md).

Sequential primitive support and latch opacity are documented in
[sec-sequential-models.md](sec-sequential-models.md), latch handling in
[sec-latch-support.md](sec-latch-support.md), and the expansion of
combinational primitives in
[sec-primitive-expansion.md](sec-primitive-expansion.md).

Supported SEC flows:

| Flow | Typical inputs |
| --- | --- |
| Gate-level SEC | Sequential gate-level Verilog/SystemVerilog netlists with Liberty/Python primitive libraries as needed. |
| RTL-level SEC | RTL Verilog/SystemVerilog sources, including SystemVerilog flists with explicit tops. |
| SystemVerilog-to-Verilog SEC (`sv2v`) | SystemVerilog design 1 and Verilog design 2 for RTL-vs-gate comparison. |

## CLI Shape

SEC is selected with `-v sec` or `--verification sec`. LEC remains the default
verification mode when no SEC selector is provided.

```sh
kepler-formal -verilog \
  -v sec \
  -k 4 \
  --sec-engine pdr \
  --sec-encoding dual_rail_steady \
  --report-skipped-pos \
  design0.v design1.v library.lib
```

The SEC selector flags are accepted before or after the input format flag:

```sh
kepler-formal -v sec --sec-engine k_induction --sec-encoding binary -k 8 -verilog design0.v design1.v
kepler-formal -verilog design0.v design1.v -v sec --sec-engine imc --sec-encoding dual_rail_steady -k 8
```

For SystemVerilog, SEC uses the normal SystemVerilog source options:

```sh
kepler-formal -sv \
  --sv_design1_flist design0.f \
  --sv_design1_top top0 \
  --sv_design2_flist design1.f \
  --sv_design2_top top1 \
  -v sec \
  --sec-engine pdr \
  --sec-encoding dual_rail_steady \
  -k 32
```

For RTL-vs-gate runs where design 1 is SystemVerilog and design 2 is Verilog,
use `-sv2v`:

```sh
kepler-formal -sv2v \
  --design1 rtl_pkg.sv rtl_top.sv \
  --design2 gate_top.v \
  -v sec \
  -k 32 \
  --sec-engine pdr \
  --sec-encoding dual_rail_steady \
  --liberty stdcells.lib
```

## YAML Shape

When `--config` or `-c` is present, YAML config mode is exclusive with other
command-line options.

```yaml
format: systemverilog
verification: sec
sec_engine: pdr
sec_encoding: dual_rail_steady
max_k: 32
compact_mode: true
report_skipped_pos: true
solver: kissat
sv_design1_flist: design0.f
sv_design1_top: cva6
sv_design2_flist: design1.f
sv_design2_top: cva6
liberty_files:
  - NangateOpenCellLibrary_typical.lib
```

## SEC Flags And Keys

| CLI flag | YAML key | Default | Values | Effect |
| --- | --- | --- | --- | --- |
| `-v <lec\|sec>`, `--verification <lec\|sec>` | `verification: <lec\|sec>` | `lec` | `lec`, `sec` | Selects combinational LEC or sequential SEC. Values are lowercase. |
| `-k <n>`, `--max-k <n>` | `max_k: <n>` | `32` | Non-negative integer | Sets the SEC proof/search bound, in clock cycles. A cycle is two steps of the comparison; results count steps, see [sec-clock-handling.md](sec-clock-handling.md). |
| `--sec-engine <engine>` | `sec_engine: <engine>` | `pdr` | `k_induction`, `imc`, `pdr` | Selects the top-level SEC proof engine. Engine names are lowercase. |
| `--sec-encoding <mode>` | `sec_encoding: <mode>` | `dual_rail_steady` | `binary`, `dual_rail_steady` | Selects the values the proof works on. Omit the key/flag to use the dual-rail default. |
| `--learn-internal-relations <bool>` | `learn_internal_relations: <bool>` | `true` | `true`, `false`, `1`, `0` | Discover and prove internal register equalities before the output proof. |
| `--allow-x-equality-in-internal-relations <bool>` | `allow_x_equality_in_internal_relations: <bool>` | `true` | `true`, `false`, `1`, `0` | Allow X/X in proved internal ternary relations only. Has no effect when learning is disabled or encoding is binary. |
| `--binary-relation-round <bool>` | `binary_relation_round: <bool>` | `true` | `true`, `false`, `1`, `0` | Retry unproved internal relations on the binary next-state functions, constrain the proved pairs on the rails and discharge outputs equal in binary semantics, and let signal correspondence run on the binary functions; see [sec-dual-rail-binary-passes.md](sec-dual-rail-binary-passes.md). Has no effect when learning is disabled or the encoding is binary. |
| `--signal-correspondence <bool>` | `signal_correspondence: <bool>` | `true` | `true`, `false`, `1`, `0` | Try the outputs the register relations leave open by signal correspondence, which relates signals and not only registers and starts from the state the reset bootstrap leaves, first on the binary functions (with `binary_relation_round`) and then on the rail values; see [sec-internal-relations.md](sec-internal-relations.md). Has no effect when learning is disabled, X equality in internal relations is disallowed or the encoding is binary. With it on, state signal correspondence runs first: it proves outputs by a relation between the registers and signals of the two designs, from one start state it chooses among those the unknown registers allow; see [sec-state-signal-correspondence.md](sec-state-signal-correspondence.md). |
| `--signal-correspondence-step <n>` | `signal_correspondence_step: <n>` | `1` | Positive integer | Clock cycles one induction step of the runs of signal correspondence on the binary functions spans. Above 1 the registers are compared every `n` cycles and the outputs at every cycle, for two designs that order the work of one multi-cycle operation differently, such as one instruction of a processor; `n` is then the length of that operation. Any `n` is sound; a wrong one only proves less. The rail runs keep one cycle per step. See [sec-internal-relations.md](sec-internal-relations.md). |
| `--sec-memory-bit-limit <n>` | `sec_memory_bit_limit: <n>` | `1024` | Non-negative integer | The largest memory with a write port, in bits, that SEC models; each bit becomes a flip-flop. Outputs behind a larger memory are left out and the log names it. `0` sets no limit. See [Memories](sec-sequential-models.md#memories-with-write-ports). |
| `--sec-compare-at-rising-edge <clock>` | `sec_compare_at_rising_edge: <clock>` | Not set: outputs are compared in every step | A top-level clock input | Compares the outputs only where this clock rises, with the values just before the edge. The proof then says nothing about the time between two edges. See [Comparing at a rising edge only](sec-clock-handling.md#comparing-at-a-rising-edge-only). |
| `--sec-reset-cycles <n>` | `sec_reset.cycles: <n>` | omitted | Positive integer | Holds user-listed reset ports active for `n` clock cycles. The comparison starts where they end; see [sec-reset-bootstrap.md](sec-reset-bootstrap.md). |
| `--sec-reset-port <name=0\|1>` | `sec_reset.ports` | omitted | Repeatable reset port assignment | Adds a top-level reset input and asserted value. Repeat for multiple reset ports. |
| `--sec-reset-clock <name>` | `sec_reset.clocks: [<name>, ...]` | the clock, if there is only one | Repeatable top-level input name | Names a clock that runs during the reset. Needed with several clocks; see [sec-reset-bootstrap.md](sec-reset-bootstrap.md#semantics). |
| `--sec-reset-search-query-limit <n>` | `sec_reset.search_query_limit: <n>` | `20000` | Non-negative integer | The count of solver queries that the search for a difference after the reset gets for each output that is not proved. `0` sets no limit. Needs a declared reset; see [sec-reset-bootstrap.md](sec-reset-bootstrap.md#where-the-comparison-starts). |
| `--dump-btor2 <file>` | `btor2_export: true`, `btor2_export_path: <file>` | disabled; YAML path `miter.btor2` when enabled | Non-empty file path | Writes the prepared bit-level equivalence obligation before solving. Includes both designs, startup/reset semantics, and the mismatch property for covered outputs. |
| `--dump-only` | `dump_only: true` | `false` | boolean | Stops after BTOR2 export. Requires export to be enabled. Success is an export result, not a proof verdict. |
| `--output-dir <dir>` | `output_dir: <dir>` | `kepler_formal_results` | Non-empty directory path | Folder that receives the files of the run. See [Files Of A Run](#files-of-a-run). |
| `--export-schematic-trace <bool>` | `export_schematic_trace: <bool>` | `false` | `true`, `false`, `1`, `0` | Writes the [schematic trace](cex-report.md#schematic-trace) of a difference into the folder of the counterexample. |
| `--compact` | `compact_mode: true` | `false` | boolean | Enables compact SEC extraction: design 1 is extracted and released before design 2 is loaded; identical SEC inputs can reuse the extracted design 1 model. |
| `--set-as-boundary <design1-path> <design2-path>` | `set_as_boundary: [[design1_path, design2_path], ...]` | omitted | Repeatable paired top-relative leaf-instance paths | Treats each paired leaf instance as a verification boundary. The underscore spelling `--set_as_boundary` is accepted as a compatibility alias. |
| `--report-skipped-pos` | `report_skipped_pos: true` | `false` | boolean | Enables skipped-output reporting and writes SEC boundary reporting when entries exist. |
| `--latch-abstraction <bool>` | `latch_abstraction: <bool>` | `true` | `true`, `false`, `1`, `0` | Model latches; see [sec-latch-support.md](sec-latch-support.md). `false` makes every latch output opaque, and disables the data-enabled latch model with it. |
| `--data-latch-model <bool>` | `data_latch_model: <bool>` | `true` | `true`, `false`, `1`, `0` | Model latches whose enable is not a clock phase as step-transparent state in property checking, as described in [sec-latch-support.md](sec-latch-support.md). `false` leaves them opaque there. Has no effect when two designs are compared. |

Accepted values for `sec_engine`:

| Engine | Accepted value |
| --- | --- |
| `k_induction` | `k_induction` |
| `imc` | `imc` |
| `pdr` | `pdr` |

Accepted values for `sec_encoding`:

| Encoding | Accepted value | Meaning |
| --- | --- | --- |
| Dual-rail steady-state mode | `dual_rail_steady` | Default SEC mode. Every value has two rails, may-be-one and may-be-zero, so that unknown values can be represented. |
| Binary mode | `binary` | 0/1 values. Every register behind a compared output has a known value [where the comparison starts](sec-reset-bootstrap.md), so both modes compare the same outputs. |

There is no `default` token for `sec_encoding`. To use the default, omit
`--sec-encoding` or omit `sec_encoding` from YAML. Tests, scripts, and regression
flows that require stable behavior should always spell out either `binary` or
`dual_rail_steady` explicitly.

Reset bootstrap is optional. When enabled, both `cycles` and at least one reset
port are required. See [sec-reset-bootstrap.md](sec-reset-bootstrap.md) for the
full YAML shape and CLI examples.

## Engine Semantics

| Engine | Current behavior |
| --- | --- |
| `k_induction` | Explicit classic k-induction flow: bounded base-case search followed by induction-step proof over the extracted SEC transition system. |
| `imc` | Interpolation-Based Model Checking flow over the same extracted SEC problem. It uses the shared base-case search and exact interpolant strengthening where applicable. |
| `pdr` | Property Directed Reachability flow over the extracted SEC transition system. |

All engines use the same extracted SEC model: aligned environment inputs,
state bits, observed outputs, next-state formulas, initial-state information,
and complemented-state relations.

SEC only aligns environment inputs and observed top outputs across the two
designs. It must not use matching internal instance, net, or flop names as a
cross-design equivalence assumption. Internal names may still be used inside a
single extracted design for diagnostics, state updates, and local recovery
heuristics.

Opaque internal elements always use strict per-output handling. If backward
cone construction reaches any internal cell or pin without usable SEC
semantics, traversal for that top-level output stops and the entire output is
removed from the proof surface. SEC never substitutes a free, shared, or
design-local proof symbol for that element. Other modeled outputs remain
eligible for proof, so the result is partial when only some outputs are skipped
and unsupported when no aligned verifiable output remains.

User-defined boundaries provide an explicit alternative when the behavior of a
paired leaf block is intentionally outside the SEC obligation. Each selected
instance's model must have no child instances; hierarchical paths to leaves
are supported, but selecting a nonleaf instance is rejected. For a
selected instance, its input pins are additional observed outputs and its
output pins are shared environment inputs. SEC therefore proves
that the surrounding designs drive the block identically and remain equivalent
for every possible value returned by the abstracted block. Interface names,
directions, widths, and bit ranges are validated across the paired paths before
proof. An input pin unconnected on both sides has no driving cone and is
skipped; one unconnected on a single side is rejected. Verification treats the
selected leaf pins as boundaries without
cloning or rewiring the netlists. The behavior is the same in normal and compact
SEC, for `v`, `sv`, and `sv2v` inputs. Compact self-model reuse is
disabled when any paired left/right instance paths differ.

Example:

```sh
kepler-formal -v sec -verilog rtl.v gate.v \
  --set-as-boundary u_subsystem/u_sram u_subsystem/u_sram_macro
```

```yaml
set_as_boundary:
  - [u_subsystem/u_sram, u_subsystem/u_sram_macro]
```

`/` separates hierarchy levels. A literal slash inside an instance name is
written `\/` (the SDC escaping convention used by OpenSTA), so a flattened
netlist leaf written `\u_block/u_leaf ` in Verilog is selected by
`u_block\/u_leaf`, while `u_block/u_leaf` always names instance `u_leaf`
inside instance `u_block`. Paths are never
reinterpreted.

User-defined boundaries cannot currently be combined with scope extraction or
scope cleaning.

## Files Of A Run

Every SEC run writes its verdict into one folder: `kepler_formal_results` in
the current directory, or the folder `--output-dir <dir>` names. The folder is
created when it is missing. The log, the skipped-output reports and the
counterexample report stay where they are. LEC has no such folder.

```text
kepler_formal_results/
  results.json            the verdict of the run
  cex/                    only when the designs differ
    trace.vcd             the counterexample as a waveform of both designs
    replay.sv             a testbench that replays it on the two sources
    debug.sh              a script that runs the testbench and opens the waveform
    schematic_trace.json  only with --export-schematic-trace true
```

`results.json` gives the status, the engine, the encoding, the bound, the exit
code and the counts of the outputs: total, checked, proved and skipped. For a
difference it also gives the step (`cycle`) and the outputs that differ, with the value
of each in the two designs, and the folder of the counterexample.

`trace.vcd` shows the two designs side by side, under the scopes `design1`
and `design2`: the inputs, which take the same values in both, the registers
and the outputs, step by step. A step is a moment in which any input may change,
clocks included (see [sec-clock-handling.md](sec-clock-handling.md)), so a clock
cycle is at least two steps. The steps of a declared reset come
first. A register its design gives no first value starts unknown in the waveform,
and an unknown value is shown as `x`.
Example: with a reset of one cycle, which is 3 steps, and a difference at step 1
the waveform has five steps, and the outputs part in the last one.

`replay.sv` holds both designs, driven by the same inputs. It gives the
registers the first values the trace knows and, in the last step, compares
the registers and the compared outputs with the trace, on the bits the trace
knows. `debug.sh` takes no argument. It builds the testbench with Verilator,
each design in a library of its own so that the two may use the same module
names, runs it and opens the waveform of the simulation in the viewer
`KEPLER_FORMAL_WAVEFORM_VIEWER` names, or else in `surfer` or `gtkwave`.
Verilator and the viewer are separate programs, started only by the script.
Without Verilator, without a testbench, or when the simulation does not follow
the trace, the script opens `trace.vcd`.

The testbench is written when both designs are SystemVerilog sources, every
input of the comparison is a port of its top design, and the two designs
declare their ports alike. A netlist, a VHDL or Python design, a compact run
and a run with boundaries get the waveform and the script only.

The log names what to open in two lines, `Waveform: <file>` and
`Debug: <file>`. A folder left by an earlier run is not removed. Two runs at
the same time in one directory need a folder each. When the folder cannot be
written, a run without `--output-dir` warns and keeps its verdict, like a run
that cannot write its log; with `--output-dir` it stops with an error.

## Bounds And Results

`max_k` is parsed as a non-negative integer.

In `dual_rail_steady`, `01` represents binary zero, `10` represents binary one,
and `11` represents X. All three engines prove the same steady-state property:
a bad state exists only when both designs' outputs are binary-defined and
opposite. Cycles where either output is X are outside this property. A proof in
this encoding therefore establishes equivalence under the steady-state
abstraction; it does not establish that either output becomes binary-defined.

A cell output is X only when an X input can change it. Each cell is evaluated
from the prime implicants of its truth table, so a known reset, enable or mux
select decides the output whatever the other inputs are. For `out = rst OR s`,
`rst = 1` gives `out = 1` even when `s` is X. Cells with more than ten relevant
inputs are evaluated row by row instead, and can report X where the value is in
fact decided. The same prime implicant form is what LEC writes to an exported
CNF.

In `dual_rail_steady`, PDR first tries the outputs in batches. A batch that is
not decided within its probe limits is split, down to single outputs. A
single-output proof has a cumulative solver budget of 1,000,000 conflicts,
40,000,000 decisions and 500,000,000 ticks. A design with 50 or fewer outputs
to prove gets `100 / outputs` times that budget, rounded down and at most five
times, so its total allowance never exceeds that of a 100-output design. An
output that exhausts its budget is reported inconclusive, and the other outputs
are still checked.

Internal relation learning is enabled by default. Matching state names and
shared next-state drivers generate candidates, never assumptions. Candidates
must hold at the original initial state and their surviving conjunction must
pass a one-step induction check. A pair whose two next-state expressions are
the same under the hypotheses is proved by that comparison; the others are
decided by SAT. A refuted candidate is removed and dependents are rechecked.
Only the certified equalities are added to the shared problem used by KI, IMC,
PDR, and BTOR2 export. Each design-1 register is then read as its proved
design-0 partner and the two cones of every observed output are hashed under
that merge: an output whose cones become one formula is proved there, with no
engine query (van Eijk, TCAD 2000), and only the remaining outputs reach the
engine. The SAT part is bounded (about 8 million transition
expression nodes and bounded queries) and the whole pass runs at most 64
refinement rounds; an unfinished proof adds no relations. See
[SEC Internal Relation Learning](sec-internal-relations.md).
Exact IMC reuses the certified conjunction in interpolation, reachable-state
enumeration, and invariant validation. With learning disabled, the conjunction
is absent and these queries retain their original constraints.

With `allow_x_equality_in_internal_relations: true`, an internal relation accepts
0/0, 1/1, and X/X, but never X/0 or X/1. Both rails must agree. Disabling the option
also requires the related registers to remain binary-defined. No relation equates
the underlying unknown Boolean choices merely because both registers are X.
Disabling `learn_internal_relations` disables this optional pass; structural
Q/QN relations remain part of the extracted circuit model. Neither option relaxes
the final output property.

The YAML spelling `learn_ineternal_relations` is accepted as an alias for
`learn_internal_relations`; specifying both spellings is an error.

The algorithm follows the candidate/refinement and inductive correspondence
approach in [Mishchenko et al., ICCAD 2008](https://people.eecs.berkeley.edu/~alanmi/publications/2008/iccad08_seq.pdf).
Candidates come from pin names, output-net names and shared drivers, and are
propagated to a fixed point by merging proved pairs and rehashing the
transitions (van Eijk, IEEE TCAD 19(7), 2000; Kuehlmann, Paruthi, Krohm and
Ganai, IEEE TCAD 21(12), 2002). See `docs/sec-internal-relations.md`.
The ternary representation follows [Khasidashvili and Hanna, 2003](https://people.eecs.berkeley.edu/~alanmi/courses/2007_290N/papers/sec_intel_bmc03.pdf).
The X option applies only to the internal candidate check; the existing output
property and selected engine are unchanged. Turning off both switches retains
the pre-learning SEC path.

SEC result handling is currently:

| Result | Exit code | Meaning |
| --- | --- | --- |
| Proved | `0` | All checked outputs were proved equivalent. |
| Partially proved | `1` | Some outputs were proved; all remaining outputs are inconclusive. |
| Inconclusive | `2` | SEC produced neither a proof nor a counterexample. An output that can be unknown counts as inconclusive when the matching registers do not prove it; see [sec-reset-bootstrap.md](sec-reset-bootstrap.md). |
| Counterexample found | `3` | SEC found a definitive mismatch. |
| Error | `4` | The run stopped before a result, for example on a wrong option. |
| Unsupported | `5` | The extracted model was incomplete or unsupported for SEC. |
| Exported (`dump_only`) | `6` | BTOR2 was written; no proof engine ran. The log reports the path and output coverage. |

The log always prints:

```text
SEC max_k: <n>
SEC engine: <engine>
SEC encoding: binary|dual_rail_steady
Compact mode: enabled|disabled
Skipped PO reports: enabled|disabled
```

## Boundary And Skipped Reports

When `--report-skipped-pos` or `report_skipped_pos: true` is enabled, SEC may
write the following files in the current working directory:

| File | Producer | Contents |
| --- | --- | --- |
| `boundary_terms.txt` | SEC | Top-level SEC input/output surface and skip annotations when present. |
| `skipped_no_driver_pos.txt` | shared cone builder | Outputs skipped because the relevant iso has no driver. |
| `skipped_multi_driver_pos.txt` | shared cone builder | Outputs skipped because the relevant iso has multiple drivers. A bidirectional port with one three-state driver is compared and is not listed (`docs/sec-sequential-models.md`, section "Bidirectional Ports"). |
| `skipped_logical_loop_pos.txt` | shared cone builder | Outputs skipped because the relevant cone contains a logical loop. |
| `skipped_opaque_cells_pos.txt` | SEC | One entry per ignored top-level output whose backward cone reached an opaque internal cell or pin. Each entry names the output, cell, pin, and reason. |

`boundary_terms.txt` starts with a category legend. Current categories are:

| Role | Meaning |
| --- | --- |
| `top_input` | Original top-level input term. |
| `top_output` | Original top-level output term. |

Skipped outputs are also summarized in the main run log, including no-driver,
multi-driver, logical-loop and opaque internal skips, and outputs
that are not proved because they can be unknown.

A sequential cell pin that has no net at all is recorded as a connectivity
skip with the reason `its pin is not connected`. The state behind it and the
outputs depending on that state are skipped and reported like a pin on an
undriven net, and the rest of the design is still proved.

## Compact SEC

Compact SEC is intended for large designs where holding both elaborated designs
at the same time can be too expensive.

Current behavior:

1. Load and extract design 1.
2. Release design 1's database.
3. If design 2 has the same SEC input specification and every configured
   boundary pair uses the same path on both sides, reuse the immutable design 1
   extracted model for design 2.
4. Otherwise load and extract design 2, release it, then run the proof over the
   two extracted models.

Compact SEC can reduce peak memory. The tradeoff is that counterexample cone
traceback may be less detailed because the elaborated design database can be
released before witness formatting.

## Diagnostic Environment Variables

These are debug-only controls, not stable public flags.

| Environment variable | Effect |
| --- | --- |
| `KEPLER_SEC_DIAG=1` | Prints SEC extraction, alignment, boundary, proof-problem, and engine-progress diagnostics to stderr/log output. |
| `KEPLER_SEC_PDR_TRACE=1` | Prints PDR-specific problem and frame traces. Most useful together with `--sec-engine pdr`. |
| `KEPLER_SEC_SUMMARY_STATS=1` | Prints one-line problem summaries, including the internal relation candidates and the rail equalities proved. |
| `KEPLER_SEC_PDR_STATS=1` | Prints PDR statistics, including the budget each single-output dual-rail proof used. |
| `KEPLER_SEC_PDR_DUAL_RAIL_SINGLETON_CONFLICT_BUDGET=<n>`, `..._DECISION_BUDGET=<n>`, `..._TICK_BUDGET=<n>` | Replace one limit of the dual-rail PDR single-output budget with an absolute value. The scaling for designs with few outputs is not applied to a replaced limit. |

## Related Non-SEC Inputs

SEC still depends on the normal front-end and library flags:

| CLI/YAML | Why it matters for SEC |
| --- | --- |
| `-verilog`, `format: verilog` | Verilog SEC input mode. |
| `-sv`, `-systemverilog`, `format: systemverilog` | SystemVerilog SEC input mode. |
| `-sv2v`, `format: sv2v` | Mixed SEC input mode: design 1 is SystemVerilog RTL and design 2 is Verilog gate-level netlist. |
| `--design1`, `--design2`, `input_paths` | Source lists for the two compared designs. |
| `--sv_design1_flist`, `--sv_design2_flist` | Per-design SystemVerilog file lists. In `sv2v` mode, only `--sv_design1_flist` is accepted. |
| `--sv_design1_top`, `--sv_design2_top` | Per-design SystemVerilog top names. In `sv2v` mode, only `--sv_design1_top` is accepted. |
| `--sv_single_unit`, `sv_single_unit` | Compile each design's SystemVerilog sources as one slang compilation unit so macros carry over between files. Off by default. |
| `--verilog_design1_top`, `--verilog_design2_top` | Per-design Verilog top names. In `sv2v` mode, only `--verilog_design2_top` is accepted. |
| `--liberty`, `--lib`, `liberty_files` | Liberty primitives, including structured memory information used during SEC extraction. |
| `py_tech_files` | Python primitive loaders. Must be provided through YAML, not through `--liberty`. |
| `solver: kissat|glucose|cadical` | SAT solver used by the selected SEC engine. This selector is YAML-only. |
| `log_file` | Run log path. SEC defaults to `miter_log_<n>.txt` when no path is provided. |

## Known Construction Notes

- `pdr` is the default SEC engine. Tests, scripts, and regression flows can
  still choose an explicit engine (`k_induction`, `imc`, or `pdr`) when
  comparing behavior.
- `dual_rail_steady` is the default SEC encoding. New tests and regressions should
  still set `sec_encoding` explicitly when they depend on a specific mode.
- `report_skipped_pos` still has historical LEC naming even though SEC also uses
  it to gate `boundary_terms.txt`.
- The exact contents of SEC diagnostics and boundary reports are expected to
  evolve as memory modeling and boundary extraction mature.
