# Full Flag Specification

This document captures the current command-line and YAML configuration
surface accepted by `kepler-formal`.

The stable top-level overview remains in [README.md](../README.md).
The SEC-specific flag surface is documented separately in
[sec-flags-spec.md](sec-flags-spec.md).

## Verification modes

`kepler-formal` supports full equivalence checking flows:

| Mode | Typical use | Inputs |
| --- | --- | --- |
| `lec` | Gate-level combinational equivalence checking | Verilog or Naja IF netlists plus Liberty/Python primitive libraries as needed. |
| `sec` | Gate-level sequential equivalence checking | Sequential Verilog/SystemVerilog netlists plus Liberty/Python primitive libraries as needed. |
| `sec` | RTL-level sequential equivalence checking | RTL Verilog/SystemVerilog sources, including SystemVerilog flists with explicit tops. |
| `sec` | SystemVerilog-to-Verilog RTL-vs-gate checking (`sv2v`) | SystemVerilog design 1 and Verilog design 2, plus Liberty/Python primitive libraries as needed. |
| `sec` | VHDL RTL-level sequential equivalence checking (`vhdl`) | VHDL sources for both designs, in any order. Under development; see [VHDL support](vhdl/README.md). |
| `fpv` | Property checking of one design | SystemVerilog sources with `assert`, `assume` and `cover` statements. It has its own small flag set; see [property checking](property-checking.md). |
| `lec`, `sec` | Designs built by Python scripts (`python`) | One or more scripts per design that create the design with the Naja Python API, plus Liberty/Python primitive libraries. See [Python design input](python-design-input.md). |

LEC is the default. Select SEC with `-v sec`, `--verification sec`, or
`verification: sec` in YAML.

## Miter log

The verdict of a LEC difference names the miter log the run wrote, and that
log gives the size of each SAT problem and the time it took:

```text
Starting solver: <v> variables, <c> clauses, <n> outputs compared
SAT solver finished: UNSAT in <s> s
```

## Binary flags

| Flag | Meaning |
| --- | --- |
| `--verification <lec\|sec>`, `-v <lec\|sec>` | Select LEC or SEC. Defaults to `lec`. |
| `--max-k <n>`, `-k <n>` | Set the SEC proof/search bound. Defaults to `32`; SEC only. |
| `--sec-engine <k_induction\|imc\|pdr>` | Select the SEC engine. Defaults to `pdr`; SEC only. |
| `--sec-encoding <binary\|dual_rail_steady>` | Select the SEC encoding. Defaults to `dual_rail_steady`; SEC only. |
| `--learn-internal-relations <bool>` | Learn certified internal register relations. Defaults to `true`; SEC only. |
| `--allow-x-equality-in-internal-relations <bool>` | Permit X/X in internal relations only. Defaults to `true`; SEC only. |
| `--binary-relation-round <bool>` | Switch for the binary passes of dual-rail SEC: retry unproved internal relations in binary semantics and constrain the proved pairs on the rails, and run signal correspondence on the binary functions. Defaults to `true`; SEC only. |
| `--signal-correspondence <bool>` | Try outputs the register relations leave open by signal correspondence; state signal correspondence runs first. Defaults to `true`; SEC only. |
| `--signal-correspondence-step <n>` | Clock cycles one induction step of the binary signal correspondence runs spans; registers are compared every `n` cycles, outputs every cycle. Defaults to `1`; SEC only. |
| `--sec-memory-bit-limit <n>` | Largest memory with a write port, in bits, that SEC models. Defaults to `1024`; `0` sets no limit; SEC only. |
| `--sec-compare-at-rising-edge <clock>` | Compare the outputs only at the rising edges of this clock, not in every step; SEC only. See [sec-clock-handling.md](sec-clock-handling.md#comparing-at-a-rising-edge-only). |
| `--sec-reset-cycles <n>` | Hold user-listed reset ports active for the first `n` clock cycles; SEC only. |
| `--sec-reset-port <name=0\|1>` | Add a top-level reset port asserted value. Repeat for multiple reset ports; SEC only. |
| `--sec-reset-clock <name>` | Name a clock that runs during the reset, when the designs have several. Repeat for more; SEC only. |
| `--sec-reset-search-query-limit <n>` | Solver queries that the search for a difference after the reset gets for each output that is not proved. Defaults to `20000`; `0` sets no limit; SEC only. |
| `--cex-report <file>` | Write a [JSON counterexample report](cex-report.md) on SEC or LEC differences only. |
| `--export-schematic-trace <bool>` | Write the [schematic trace](cex-report.md#schematic-trace) of a SEC or LEC difference: the counterexample report with the schematic items. Defaults to `false`. |
| `--output-dir <dir>` | Folder that receives the [files of a SEC run](sec-flags-spec.md#files-of-a-run). Defaults to `kepler_formal_results`; SEC only. |
| `--dump-btor2 <file>` | Write the prepared SEC equivalence obligation as BTOR2 before solving; SEC only. See [BTOR2 export](btor2-export.md). |
| `--dump-only` | Stop after successful BTOR2 export; requires `--dump-btor2`. Exit code `6` indicates export success, without a proof verdict. |
| `--allow-boundary-mismatch` | Allow LEC to continue when top-level inputs or sequential-element outputs do not match by name. Without this flag, a mismatch stops the run before SAT solving. LEC only. |
| `--ignore-unconnected-ports <bool>` | Leave top-level input and inout ports whose net reaches no cell pin and no other port out of the compared ports, for example the supply ports of a power-aware netlist. The ignored ports are logged. A port that drives logic is never ignored. Defaults to `false`. LEC and SEC. |
| `--set-as-boundary <design1-path> <design2-path>` | Treat the paired leaf instances as a proof boundary. Repeat the flag for multiple instance pairs. The compatibility alias `--set_as_boundary` is also accepted. |
| `-verilog` | Use Verilog Format. |
| `-naja_if` | Use naja-if format. |
| `-systemverilog`, `-sv` | Use SystemVerilog format for both designs. Requires SEC verification. |
| `-sv2v` | Use mixed SystemVerilog-to-Verilog format for SEC RTL-vs-gate comparison: design 1 is parsed as SystemVerilog, design 2 is parsed as Verilog. |
| `-vhdl` | Use VHDL format for both designs. Requires SEC verification. |
| `-python`, `-py` | Build both designs from Python scripts through the Naja Python API. |
| `--design1_format <format>`, `--design2_format <format>` | Without a format flag, the format of each design: `verilog` (the default), `systemverilog`, `vhdl`, `python` or `naja_if` (aliases `v`, `sv`, `vhd`, `py`). Not valid together with a format flag. See [Per-design formats](#per-design-formats). |
| `--help`, `-h` | Print usage and exit. |
| `--version`, `-V` | Print the embedded Kepler Formal and Naja versions and Git hashes to stdout and exit successfully. Use as a standalone option. |
| `--config <file>`, `-c <file>` | Load a YAML config file. Config mode cannot be combined with other command-line options. |
| `--design1 <file...>` | Explicit source list for design 1 in multi-file Verilog mode. |
| `--design2 <file...>` | Explicit source list for design 2 in multi-file Verilog mode. |
| `--liberty <file...>`, `--lib <file...>` | Liberty library files. |
| `--verilog_preprocessing` | Enable preprocessing for Verilog inputs. |
| `--sv_design1_flist <file>`, `--sv_design2_flist <file>` | Per-design SystemVerilog file lists. Only design 1 is valid in `sv2v` mode. |
| `--sv_design1_top <top>`, `--sv_design2_top <top>` | Per-design SystemVerilog top modules. Only design 1 is valid in `sv2v` mode. |
| `--sv_single_unit` | Compile all SystemVerilog sources of each design, including flist entries, as one slang compilation unit so a macro defined in one file is visible in later files. Default: one unit per file. |
| `--verilog_design1_top <top>`, `--verilog_design2_top <top>` | Per-design Verilog top modules. Only design 2 is valid in `sv2v` mode. |
| `--vhdl_design1_top <top>`, `--vhdl_design2_top <top>` | Per-design VHDL top entities. Only valid in `vhdl` mode. |
| `--python_design1_top <top>`, `--python_design2_top <top>` | Per-design top modules of Python-built designs. Only valid in `python` mode. |
| `--compact` | Reduce peak memory. In SEC, extract and release design 1 before loading design 2. |
| `--report-skipped-pos` | Emit skipped-PO reports in the current working directory. |
| `--latch-abstraction <bool>` | Model latches. Defaults to `true`; `false` makes every latch output opaque, data-enabled latches included. SEC and property checking only; see [sec-latch-support.md](sec-latch-support.md). |
| `--data-latch-model <bool>` | Model data-enabled latches (enable is data logic, not a clock phase) as step-transparent state. Defaults to `true`; `false` leaves such latches opaque. Property checking only; see [sec-latch-support.md](sec-latch-support.md). |

## YAML config flags

| Key | Type | Meaning |
| --- | --- | --- |
| `format` | string | Input format for both designs: `verilog`, `v`, `naja_if`, `systemverilog`, `sv`, `sv2v`, `vhdl`, `vhd`, `python`, or `py`. If omitted, each design uses its own format, which defaults to `verilog`. |
| `design1_format`, `design2_format` | string | Format of each design when `format` is omitted: `verilog` (the default), `systemverilog`, `vhdl`, `python` or `naja_if`. See [Per-design formats](#per-design-formats). |
| `verification` | string | `lec`, `sec` or `fpv`. Defaults to `lec`. With `fpv` the config takes `design`, `max_k` or `max_cycles`, `sec_engine`, `sec_reset` and `output_dir` only; see [property checking](property-checking.md#cli). |
| `max_k` | integer | SEC proof/search bound. Defaults to `32`. |
| `sec_engine` | string | `k_induction`, `imc`, or `pdr`. Defaults to `pdr`. |
| `sec_encoding` | string | `binary` or `dual_rail_steady`. Defaults to `dual_rail_steady`. |
| `learn_internal_relations` | bool | Learn certified internal register relations. Defaults to `true`. Alias: `learn_ineternal_relations`. |
| `allow_x_equality_in_internal_relations` | bool | Permit X/X in internal relations only. Defaults to `true`; never relaxes final output equality. |
| `binary_relation_round` | bool | Switch for the binary passes of dual-rail SEC: retry unproved internal relations in binary semantics and constrain the proved pairs on the rails, and run signal correspondence on the binary functions. Defaults to `true`. |
| `signal_correspondence` | bool | Try outputs the register relations leave open by signal correspondence; state signal correspondence runs first. Defaults to `true`. |
| `signal_correspondence_step` | integer | Clock cycles one induction step of the binary signal correspondence runs spans. Defaults to `1`. |
| `sec_memory_bit_limit` | integer | Same as `--sec-memory-bit-limit`. Defaults to `1024`. |
| `sec_compare_at_rising_edge` | string | Same as `--sec-compare-at-rising-edge`. |
| `sec_reset` | map | Optional SEC reset bootstrap. See [sec-reset-bootstrap.md](sec-reset-bootstrap.md). |
| `cex_report` | string | Non-empty [JSON counterexample](cex-report.md) destination; no file is written for other verdicts. |
| `export_schematic_trace` | bool | Defaults to `false`. Same as `--export-schematic-trace`. |
| `output_dir` | string | Non-empty folder for the files of a SEC run. Defaults to `kepler_formal_results`. |
| `btor2_export` | bool | Enable SEC BTOR2 export before solving. Defaults to `false`. |
| `btor2_export_path` | string | Non-empty BTOR2 output path. Defaults to `miter.btor2` when enabled; requires `btor2_export: true`. |
| `dump_only` | bool | Stop after BTOR2 export without running a proof engine. Defaults to `false`; requires `btor2_export: true`. |
| `allow-boundary-mismatch` | bool | Allow an LEC boundary mismatch. Defaults to `false`; ignored for SEC. |
| `ignore_unconnected_ports` | bool | Defaults to `false`. Same as `--ignore-unconnected-ports`. |
| `set_as_boundary` | list[list[string, string]] | Paired, top-relative instance paths to turn into proof boundaries, for example `[[u_core/u_mem, u_core/u_mem_impl]]`. |
| `design0`, `design1` | map | One design each, given together in place of `input_paths`: `format` (`design1_format` and `design2_format` are not valid with them), `files` (list) and `liberty` (list). The Liberty files of both form one list that both designs use, with no file twice. See [Per-design formats](#per-design-formats). |
| `design` | map | The one design of `verification: fpv`: `format` (`systemverilog`) and `files` (list). |
| `input_paths` | list | Required for normal runs without `design0` and `design1`. Accepts either `[design0, design1]` or `[[design0_file...], [design1_file...]]`. The nested form is for multi-file Verilog. |
| `liberty_files` | list[string] | Liberty libraries loaded through `SNLLibertyConstructor`. |
| `py_tech_files` | list[string] | Python primitive loaders loaded through `SNLPyLoader`. |
| `verilog_preprocessing` | bool | Enable preprocessing for Verilog inputs. |
| `log_level` | string | `debug` and `info` are handled explicitly. Other values currently fall back to `info`. |
| `log_file` | string | Output path for the miter log file. If omitted, the tool writes `miter_log_<n>.txt` in the current working directory. |
| `use_scopes` | bool | Enable scoped verification for `naja_if` inputs. |
| `clean_scopes` | bool | Clean extracted scopes before scoped verification. Used with `use_scopes`. |
| `cnf_export` | bool | Enable CNF export. |
| `cnf_export_path` | string | Output path for CNF export. Defaults to `miter.cnf`, or `miter_<scope>.cnf` in scoped `naja_if` mode. |
| `po_cnf_export` | bool | Enable per-primary-output CNF export for each compared top. |
| `po_cnf_export_path` | string | Output directory for per-PO CNF export. Defaults to `po_cnfs`, or `po_cnfs_<scope>` in scoped `naja_if` mode. |
| `compact_mode` | bool | Same behavior as `--compact`. |
| `report_skipped_pos` | bool | Same behavior as `--report-skipped-pos`. |
| `latch_abstraction` | bool | Defaults to `true`. Same as `--latch-abstraction`. |
| `data_latch_model` | bool | Defaults to `true`. Same as `--data-latch-model`. |
| `sv_design1_flist`, `sv_design2_flist` | string | Per-design SystemVerilog file lists. Only design 1 is valid in `sv2v` mode. |
| `sv_design1_top`, `sv_design2_top` | string | Per-design SystemVerilog top modules. Only design 1 is valid in `sv2v` mode. |
| `sv_single_unit` | bool | Same behavior as `--sv_single_unit`. |
| `verilog_design1_top`, `verilog_design2_top` | string | Per-design Verilog top modules. Only design 2 is valid in `sv2v` mode. |
| `vhdl_design1_top`, `vhdl_design2_top` | string | Per-design VHDL top entities. Only valid in `vhdl` mode. |
| `python_design1_top`, `python_design2_top` | string | Per-design top modules of Python-built designs. Only valid in `python` mode. |
| `solver` | string | SAT solver selection: `kissat`, `glucose`, or `cadical`. Defaults to `kissat`. |

Example:

```yaml
format: verilog
verification: lec
input_paths:
  - [design0_part1.v, design0_part2.v]
  - [design1_part1.v, design1_part2.v]
liberty_files:
  - library_file0.lib
  - library_file1.lib
py_tech_files:
  - primitives.py
verilog_preprocessing: true
solver: kissat
compact_mode: true
report_skipped_pos: true
cnf_export: true
cnf_export_path: ./miter.cnf
po_cnf_export: true
po_cnf_export_path: ./po_cnfs
```

SEC `sv2v` example:

```yaml
format: sv2v
verification: sec
max_k: 32
sec_engine: pdr
sec_encoding: dual_rail_steady
input_paths:
  - [rtl_pkg.sv, rtl_top.sv]
  - [gate_top.v]
liberty_files:
  - stdcells.lib
solver: kissat
compact_mode: true
report_skipped_pos: true
```

## Per-design formats

A format flag, or the `format` config key, fixes the format of both designs,
or for `sv2v` a SystemVerilog design followed by a Verilog one. Without it,
each design is parsed with its own format, in any combination and order:

```sh
kepler-formal -v sec \
  --design1_format vhdl --design2_format verilog \
  --design1 rtl/pkg.vhd rtl/top.vhd --design2 netlist.v \
  --liberty cells.lib
```

```yaml
design2_format: systemverilog
verification: sec
input_paths:
  - [netlist.v]
  - [rtl/top.sv]
liberty_files: [cells.lib]
```

The same run with one section per design:

```yaml
verification: sec
design0:
  files: [netlist.v]
  liberty: [cells.lib]
design1:
  format: systemverilog
  files: [rtl/top.sv]
```

- A design format is `verilog`, `systemverilog`, `vhdl`, `python` or
  `naja_if`. A design that names none is Verilog, so a run with no format at
  all compares two Verilog netlists. `sv2v` names a pair of formats and is not
  a design format.
- A design format cannot be combined with a format flag or the `format` key.
- Two designs of the same format run exactly as with that format's flag.
- With two different formats, each design is loaded as in the mode of its
  format. The per-format options apply to the design that uses the format:
  `--vhdl_design1_top` needs design 1 to be VHDL, `--sv_design2_flist` needs
  design 2 to be SystemVerilog, and so on. An option given for a design of
  another format is rejected.
- A run with a SystemVerilog or a VHDL design requires SEC, as with the flags
  of those formats.
- Next to a design of another format, a SystemVerilog design is parsed with
  stubs for the loaded Liberty and Python primitives, as design 1 of `sv2v`
  is, so it can instantiate them.
- With two different formats the result reports both as its input format,
  for example `vhdl+verilog`.

## User-defined instance boundaries

`--set-as-boundary` removes a selected instance from the proof obligation while
keeping the surrounding logic visible. Paths are slash-separated and relative
to each design's selected top. Pair entries may use different paths when the
corresponding instances have different names or hierarchy in the two designs:

```sh
kepler-formal -verilog design0.v design1.v \
  --set-as-boundary u_core/u_mem u_core/u_mem_impl \
  --set-as-boundary u_io/u_phy u_io/u_phy_gate
```

Only leaf instances are supported: each selected instance's model must have no
child instances. A hierarchical path such as `u_core/u_mem` is valid when its
target is a leaf; selecting the nonleaf `u_core` itself is rejected. Leaf status
is determined after loading/elaboration, not from the source module's name.

For each selected instance, input pins act as additional compared outputs.
This proves that both surrounding designs drive the abstracted block the same
way. Output pins act as additional shared inputs, so the proof considers
all possible values produced by the abstracted block without checking its
implementation. Original top-level ports and all logic outside the selected
instances remain part of the normal equivalence result. These are logical
verification boundaries: no netlist instances, ports, or connections are changed.

The two sides must expose matching pin names, bit ranges, and directions at
each paired boundary. An instance input pin left unconnected on both sides has
no driving cone and is skipped (abstracts that model power pins as logic inputs
are the common case); one unconnected on a single side is rejected. Nonconstant
input nets must have exactly one driver; unused output pins are allowed.
Inout pins, aliased, constant-connected or multiply driven output nets,
duplicate paths, and selections where one path is an ancestor of another are
rejected. This includes direct internal constant-wire ties; a constant truth
table in a primitive model is supported.
Kepler Formal validates these conditions before starting the proof. Boundary
selection supports both LEC and SEC, including compact mode, and all input
formats (`v`, `sv`, and `sv2v`; SV formats require SEC). Paths use elaborated
instance names, which can differ from source names for generated SV scopes.
`/` separates hierarchy levels. A literal slash inside an instance name is
written `\/` (the SDC escaping convention used by OpenSTA), so a flattened
netlist leaf written `\u_block/u_leaf ` in Verilog is selected by
`u_block\/u_leaf`, while `u_block/u_leaf` always names instance `u_leaf`
inside instance `u_block`. Paths are never
reinterpreted.
Boundary selection cannot currently be combined with `use_scopes` or `clean_scopes`.

The equivalent YAML form is:

```yaml
set_as_boundary:
  - [u_core/u_mem, u_core/u_mem_impl]
  - [u_io/u_phy, u_io/u_phy_gate]
```

## LEC results

| Result | Exit code | Meaning |
| --- | --- | --- |
| Equivalent | `0` | Every output was compared and is the same in both designs. |
| Partially proved | `1` | The outputs compared are the same; others were not compared. |
| Different | `3` | An output differs, whether or not others were skipped. |
| Error | `4` | The run stopped before a result. |
| Unsupported | `5` | No output could be compared. |

An output is a top-level output or a cell pin where the compared logic ends: the
input of a register, of a memory or of a black box. LEC cannot compare one when,
in either design:

- nothing drives it, or a net without a driver feeds its logic;
- its net has several drivers;
- its logic holds a combinational loop;
- its logic reads the constant `1'bx` or `1'bz`;
- it is a top-level output that the other design does not have.

A warning lists each of these outputs with the reason and the design. Example:
`z` has no driver in the second netlist, `y` is the same in both.

```text
LEC did not compare 1 of 2 outputs:
  - z: nothing connected to it (design1)
LEC partially proved equivalence: 1/2 outputs compared.
```

Two kinds of cell pins are not counted, because there is nothing to compare: a
pin that both designs leave unconnected, such as a power pin, and a pin of a
cell that only one design has.
