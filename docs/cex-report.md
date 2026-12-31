<!-- Copyright 2024-2026 keplertech.io -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Counterexample reports

**CEX** stands for **counterexample**: an input sequence that demonstrates a
difference between the two designs.

`--cex-report <file>` (YAML `cex_report: <file>`) writes JSON when SEC or LEC
finds a difference. Equivalent, partially proved, inconclusive, unsupported,
and export-only runs do not create or replace the file. Parent directories
are created on a difference. A report write failure is an execution error.

```sh
kepler-formal -sv -v sec --design1 reference.sv --design2 candidate.sv \
  --cex-report results/counterexample.json
```

The format marker is `"format": "kepler-formal-cex", "version": 1`. The report
contains:

- `tool`: Kepler and Naja versions/hashes. IDs require the same Naja elaboration.
- `command`, `arguments`, `working_directory`: a shell-escaped command, the exact
  argument tokens, and the original working directory relative to the report.
- `verdict`, `engine`, `first_bad_cycle`: `different`, the selected engine, and
  the zero-based step of the trace in which the outputs differ. A step is a
  moment in which inputs may change, and a clock cycle is at least two of them
  (see [sec-clock-handling.md](sec-clock-handling.md)); the field names keep
  `cycle`. LEC uses step zero.
- `designs`: **reference is `--design1`, candidate is `--design2`**. Each records
  its format, elaborated top, ordered input file paths, Liberty files,
  Python technology files, defines, and selected black-box boundary paths.
  SystemVerilog also records the frontend's resolved source files, dependencies
  (including headers), frontend-exposed per-unit include directories, undefines,
  flist, and compilation unit setting. Global include search paths are retained
  in the flist; replay that flist to preserve their order and settings.
  File and directory paths are relative to the report folder,
  with absolute paths used when no relative path exists (for example another
  Windows drive). Source-location annotations retain frontend spelling.
- `inputs`: every step through the bad one, with port values as bit
  strings, highest bit index first. Inputs outside the solved cone are completed
  with zero. The value of a clock is its level in that step. `reset.inputs`
  separately records the steps before, which give the registers known values;
  replay them before step zero. `reset.cycles` and `reset.ports` record the
  requested reset setup, in clock cycles.
- `mismatches`: output port, bit, step (`cycle`), and `values.reference` /
  `values.candidate`. Dual-rail values are decoded from each design's rails;
  only binary-defined mismatches are reported. SEC report recovery solves the
  full checked-output cone after finding a difference, so the trace and all
  listed values belong to one SAT assignment. Outputs excluded from SEC
  coverage are outside this report.

## Schematic trace

The report holds no schematic items. `--export-schematic-trace true` (YAML
`export_schematic_trace: true`) writes them in a file of their own, the
schematic trace: the report above with two more fields. SEC writes it as
`cex/schematic_trace.json` in the [folder of the run](sec-flags-spec.md#files-of-a-run),
LEC as `schematic_trace.json` in the current directory. It needs no
`--cex-report`.

- `items`: candidate diagnosis items; `reference_items`: reference diagnosis items.
  Each carries an `id_path` of instance IDs, matching `path` names (`""` at an
  anonymous level), `term_id`, `terminal`, and `bit`. Differing outputs have
  severity `error`. Boundary outputs point to the original cut instance and
  pin, rather than a generated verification port. Fan-in instances (or top-level input pins) have severity
  `info` and a `step` number, limited to twelve steps and twelve pins per step
  per mismatch. Sequential outputs also carry their `register` net name and
  source location when available.

Load the recorded design with the same Naja version, top, files, preprocessor
options, technology libraries, and compilation-unit setting before resolving
IDs. IDs alone are not portable across different elaborations. A `term_id` identifies a terminal on
the model reached by `id_path`; `bit` selects a bus bit. A top-level pin has an
empty `id_path` and `path`.

The `items` array follows naja-schematic's diagnosis format. A schematic trace
can be passed as `--diagnosis schematic_trace.json` when opening the recorded
candidate, or to `naja_schematic.diagnosis_response(report)` in Python. To
inspect the reference, use `reference_items` with the reference elaboration.

Both files retain the elaborated designs, so a requested `--compact` run logs
that it is retaining them. Scoped verification and scope cleaning are rejected
with `--cex-report` and with `--export-schematic-trace`, since their
transformed object IDs would not identify the recorded whole design.

The C4004 regression `regress/c4004_rtl/rtl_01_vs_03_bug_step8.yaml` enables a
report and a schematic trace in `regress-output/`; the normal regression runner supplies SEC mode and
its engine settings. With `engine=pdr sec-encoding=dual_rail_steady max-k=16`,
the counterexample first differs at cycle 8.
