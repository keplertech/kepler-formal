Kepler Formal Python package
============================

``kepler-formal`` provides ``kepler_formal``, a native Python interface to the
same LEC and SEC engine used by the Kepler Formal executable.
``load_design()`` reads each design from its files; Kepler verifies the loaded
designs directly in process. Results are owning Python values.

Quick start
-----------

Load both designs, then verify them:

.. code-block:: python

   from kepler_formal import VerificationOptions, load_design, verify_designs

   reference = load_design("reference.v")
   implementation = load_design("implementation.v")

   result = verify_designs(
       reference,
       implementation,
       options=VerificationOptions(log_file="verification.log"),
   )
   print(result.status, result.reason)
   # Both designs remain available for repeated verification.

Each call gives its design a database of its own, so the two designs may use
the same module names. A check neither copies nor destroys them. YAML/JSON
configuration remains in the standalone ``kepler-formal`` executable.

Loading designs
---------------

``load_design()`` takes one file or a list of files and returns the handle
that the checks take:

.. code-block:: python

   from kepler_formal import load_design

   snapshot = load_design("design_snapshot")
   gates = load_design(["top.v", "blocks.v"], liberty=["cells.lib"])
   mapped = load_design("mapped.v", primitives="xilinx")
   rtl = load_design(flist="rtl.f", top="core", defines=["SYNTHESIS"])
   block = load_design(["core.vhd", "alu.vhd"], top="core")

- ``format``: ``verilog`` for a gate-level netlist, ``systemverilog`` for
  Verilog or SystemVerilog RTL, ``vhdl``, or ``naja_if`` for a snapshot
  folder. It is read from the file names when omitted (``.v``, ``.sv``,
  ``.vhd`` or ``.vhdl``, a folder); Verilog RTL in ``.v`` files needs
  ``format="systemverilog"``.
- ``top``: the top module, when the files hold several candidates.
- ``liberty``: the Liberty files of the cells the design instantiates.
- ``primitives``: built-in primitive sets (``xilinx``, ``yosys``) or ``.py``
  primitive files.
- ``properties=True``: keeps the assert, assume and cover statements of a
  SystemVerilog design for ``check_properties()``.
- Any other keyword is an option of the loader of that format, such as
  ``flist``, ``defines`` or ``blackbox_unknown_modules`` for SystemVerilog
  and ``preprocess_enabled`` for a gate-level netlist.

A failed load raises an error and leaves nothing of the design behind. A
snapshot folder is loaded before any other design.

The package depends on ``najaeda``, the netlist runtime it shares. A design
built or edited in memory with it is accepted as well, through
``from_najaeda()``; ``docs/python-api.md`` describes that path and the
lifetime of a handle.

Options and results
-------------------

``VerificationOptions`` selects ``VerificationMode``, ``Solver``, ``SecEngine``,
and ``SecEncoding`` and provides ``max_k``, ``allow_boundary_mismatch``,
``report_skipped_outputs``, ``log_file``, ``log_level``, and
``set_as_boundary``. Enum fields accept their exact string values. SEC engine,
encoding, and bound options require SEC; boundary-mismatch handling requires
LEC.

``set_as_boundary`` accepts ordered pairs of slash-separated instance paths,
one path relative to each supplied top design. Only leaf instances, whose models
have no child instances, may be selected. Hierarchical paths to leaves are
supported; nonleaf selections are rejected. For every selected instance,
its inputs become additional compared outputs and its outputs become shared
unconstrained inputs. Corresponding pin interfaces must match. These logical
verification boundaries work for both LEC and SEC without cloning or rewiring
the designs; the original designs and any caller-owned DNL remain reusable
after the call.

Use ``result.status`` for the verdict: the historical native ``exit_code`` is
not mode-independent, and LEC returns zero for both equivalent and different
designs. Non-equivalence, partial proof, inconclusive, unsupported, and ordinary
operational-error outcomes are returned as values. Invalid arguments raise
``TypeError`` or ``ValueError``; destroyed designs raise ``ReferenceError``;
runtime-safety failures and unexpected binding exceptions raise ``RuntimeError``.

``VerificationResult`` contains the status, mode, actual log path, SEC bound,
reason, extraction/proof counters, and output-name tuples. Its ``input_format``
is ``naja_design``. The result is frozen and remains valid after the caller
later destroys the designs.

``signal_correspondence_step``, ``ignore_unconnected_ports``, the CNF exports
of LEC (``cnf_export_path``, ``po_cnf_export_path``) and the files of a run
(``cex_report``, ``export_schematic_trace``, the SEC run folder ``output_dir``)
are options too. A SEC difference is returned as data: ``mismatches``,
``waveform`` (VCD text) and ``testbench``.

``coverage_percent`` is ``100 * covered_outputs / total_outputs``. It measures
observed-output extraction coverage. ``proven_outputs`` and
``unproven_outputs`` describe proof progress when the engine reports it;
per-output names are not available on every engine path. Check ``status``
for the verdict. ``skipped_observed_outputs`` identifies outputs excluded by
extraction or coverage limitations.

Property checking
-----------------

``check_properties()`` checks the assert, assume and cover statements of one
SystemVerilog design, loaded with ``properties=True``:

.. code-block:: python

   from kepler_formal import PropertyCheckOptions, check_properties, load_design

   result = check_properties(
       load_design("counter.sv", properties=True),
       options=PropertyCheckOptions(
           sec_reset_cycles=1, sec_reset_ports=[("rst", True)]
       ),
   )
   for item in result.properties:
       print(item.name, item.status.value)

Each ``PropertyResult`` has the verdict of one statement, and for a failed
assertion its waveform and a replay testbench. ``output_dir`` writes the run
folder of the standalone program. Property checking needs a NajaEDA runtime
that exports its SystemVerilog parser; ``property_checking_available()`` tells
whether this package has it, and ``check_properties()`` raises
``NotImplementedError`` when it does not.

Process constraints
-------------------

Verification calls are synchronous, serialized, non-reentrant, and hold
Python's GIL until the run finishes. Do not concurrently read, mutate, delete,
or reset the shared NajaEDA universe from native threads. There is no
in-process timeout or cancellation hook; callers that require hard cancellation
or crash isolation should manage the Python invocation in a separate process.

Kepler restores the caller's top selections, DNL, ordering metadata, expression
caches, configuration, and logger references after each call. It temporarily
replaces spdlog's process-global default logger; unrelated native threads using
that logger must be coordinated.

See ``docs/python-api.md`` for build instructions, the option table,
result-field semantics, and lifecycle details.
