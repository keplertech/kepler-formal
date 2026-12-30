# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from kepler_formal import najaeda
from kepler_formal.najaeda import netlist

from kepler_formal import (
    PropertyCheckOptions,
    PropertyKind,
    PropertyStatus,
    VerificationStatus,
    _native,
    check_properties,
    from_najaeda,
    property_checking_available,
)

RESET = {"sec_reset_cycles": 1, "sec_reset_ports": [("rst", True)]}


def counter(properties):
    """A counter that stops at 2, with the given property statements."""
    return (
        "module top(input logic clk, input logic rst, input logic up,\n"
        "           output logic [1:0] n);\n"
        "  always_ff @(posedge clk) begin\n"
        "    if (rst) n <= 2'd0;\n"
        "    else if (up && n != 2'd2) n <= n + 2'd1;\n"
        "  end\n"
        "  default clocking cb @(posedge clk); endclocking\n"
        "  default disable iff (rst);\n" + properties + "endmodule\n"
    )


class PropertyCheckOptionsTest(unittest.TestCase):
    def test_invalid_options_are_refused_before_the_design_is_read(self):
        # The message names the option: a missing design is a TypeError too.
        cases = (
            (TypeError, "max_k", {"max_k": True}),
            (ValueError, "max_k", {"max_k": -1}),
            (TypeError, "max_cycles", {"max_cycles": True}),
            (ValueError, "max_cycles", {"max_cycles": 0}),
            (ValueError, "give one of them", {"max_cycles": 4, "max_k": 4}),
            (TypeError, "vacuity_query_limit", {"vacuity_query_limit": True}),
            (ValueError, "vacuity_query_limit", {"vacuity_query_limit": -1}),
            (ValueError, "solver", {"solver": "other"}),
            (ValueError, "sec_engine", {"sec_engine": "other"}),
            (ValueError, "given together", {"sec_reset_cycles": 1}),
            (ValueError, "given together", {"sec_reset_ports": [("rst", True)]}),
            (ValueError, "sec_reset_cycles",
             {"sec_reset_cycles": 0, "sec_reset_ports": [("rst", True)]}),
            (TypeError, "sec_reset_ports",
             {"sec_reset_cycles": 1, "sec_reset_ports": [("rst", 1)]}),
            (TypeError, "sources", {"sources": "top.sv"}),
            (ValueError, "sources", {"sources": [""]}),
            (ValueError, "output_dir", {"output_dir": ""}),
            (ValueError, "log_level", {"log_level": "trace"}),
        )
        for error, pattern, settings in cases:
            with self.subTest(settings=settings), self.assertRaisesRegex(
                error, pattern
            ):
                check_properties(None, options=PropertyCheckOptions(**settings))
        with self.assertRaisesRegex(TypeError, "options must be"):
            check_properties(None, options={"max_k": 4})

    def test_every_build_checks_properties(self):
        self.assertTrue(property_checking_available())

    def test_a_design_is_required(self):
        with self.assertRaises(TypeError):
            check_properties(None)


class PropertyCheckingTest(unittest.TestCase):
    def setUp(self):
        netlist.reset()
        self.temporary = tempfile.TemporaryDirectory(
            prefix="kepler_formal_python_fpv_"
        )
        self.root = Path(self.temporary.name)
        self.universe = najaeda.naja.NLUniverse.create()

    def tearDown(self):
        netlist.reset()
        self.temporary.cleanup()

    def _load(self, text, name="top.sv", **arguments):
        self.source = self.root / name
        self.source.write_text(text, encoding="utf-8")
        database = najaeda.naja.NLDB.create(self.universe)
        arguments.setdefault("keep_ast_link", True)
        arguments.setdefault("preserve_assertions", True)
        arguments.setdefault(
            "diagnostics_report_path", str(self.root / f"{name}.diagnostics")
        )
        database.loadSystemVerilog([str(self.source)], **arguments)
        return database.getTopDesign()

    def test_every_verdict_is_reported(self):
        design = self._load(counter(
            "  a_max:     assert property (n <= 2'd2);\n"
            "  a_low_bad: assert property (n <= 2'd1);\n"
            "  m_pause:   assume property (up |=> !up);\n"
            "  c_two:     cover property (n == 2'd2);\n"
            "  c_three:   cover property (n == 2'd3);\n"
            "  a_product: assert property ((n * n) <= 4'd4);\n"
            "  a_far:     assert property ($past(n, 5000) == n);\n"
        ))
        result = check_properties(design, options=PropertyCheckOptions(**RESET))

        # A failed assertion or an unreachable cover is a definitive failure.
        self.assertEqual(VerificationStatus.DIFFERENT, result.status)
        self.assertEqual(3, result.exit_code)
        self.assertFalse(result.passed)
        self.assertEqual(
            "7 properties: 2 proved, 1 failed, 1 covered, 1 unreachable, "
            "1 assumed, 0 inconclusive, 1 unsupported",
            result.reason,
        )
        self.assertIsNone(result.output_dir)
        self.assertIsNone(result.log_file)
        verdicts = {item.name: item for item in result.properties}
        self.assertEqual(
            {
                "a_max": (PropertyKind.ASSERT, PropertyStatus.PROVED),
                "a_low_bad": (PropertyKind.ASSERT, PropertyStatus.FAILED),
                "m_pause": (PropertyKind.ASSUME, PropertyStatus.ASSUMED),
                "c_two": (PropertyKind.COVER, PropertyStatus.COVERED),
                "c_three": (PropertyKind.COVER, PropertyStatus.UNREACHABLE),
                "a_product": (PropertyKind.ASSERT, PropertyStatus.PROVED),
                "a_far": (PropertyKind.ASSERT, PropertyStatus.UNSUPPORTED),
            },
            {name: (item.kind, item.status) for name, item in verdicts.items()},
        )
        self.assertEqual(
            ("a_low_bad",),
            tuple(item.name for item in result.with_status("failed")),
        )
        for item in result.properties:
            self.assertRegex(item.source, r"top\.sv:\d+$")
            self.assertEqual(item.name, item.file_name)

        # Only the failed assertion and the covered cover carry a waveform and
        # a replay testbench.
        for name in ("a_low_bad", "c_two"):
            traced = verdicts[name]
            self.assertGreater(traced.bound, 0, name)
            self.assertTrue(
                traced.waveform.startswith("$version kepler-formal $end"), name
            )
            self.assertIn("module", traced.testbench, name)
            self.assertTrue(traced.detail, name)
        self.assertTrue(verdicts["a_far"].detail)
        for name in ("a_max", "c_three", "m_pause"):
            self.assertIsNone(verdicts[name].waveform, name)
            self.assertIsNone(verdicts[name].testbench, name)

    def test_proved_properties_pass_with_every_engine(self):
        design = from_najaeda(self._load(counter(
            "  a_max: assert property (n <= 2'd2);\n"
            "  c_two: cover property (n == 2'd2);\n"
        )))
        for engine in ("pdr", "k_induction", "imc"):
            with self.subTest(engine=engine):
                output = self.root / engine
                log = self.root / f"{engine}.log"
                with mock.patch.object(
                    _native, "check_properties",
                    wraps=_native.check_properties,
                ) as call:
                    result = check_properties(
                        design,
                        options=PropertyCheckOptions(
                            sec_engine=engine, max_k=8, solver="cadical",
                            output_dir=output, log_file=log,
                            log_level="debug", **RESET
                        ),
                    )
                self.assertTrue(result.passed, result.reason)
                self.assertEqual(0, result.exit_code)
                self.assertEqual(VerificationStatus.EQUIVALENT, result.status)
                # The settings reach the engine, not its defaults.
                sent = call.call_args.args[1]
                self.assertEqual("cadical", sent["solver"])
                self.assertEqual("debug", sent["log_level"])
                report = json.loads(
                    (output / "results.json").read_text(encoding="utf-8")
                )
                self.assertEqual(engine, report["engine"])
                self.assertEqual(8, report["max_k"])
                self.assertEqual(str(log.resolve()), result.log_file)
                self.assertIn("FPV summary", log.read_text(encoding="utf-8"))

    def test_a_bounded_search_counts_cycles_after_the_reset(self):
        design = from_najaeda(self._load(counter(
            "  a_low_bad: assert property (n <= 2'd1);\n"
        )))
        for cycles, status in (
            (3, PropertyStatus.FAILED), (2, PropertyStatus.INCONCLUSIVE)
        ):
            with self.subTest(cycles=cycles):
                output = self.root / f"bmc{cycles}"
                result = check_properties(
                    design,
                    options=PropertyCheckOptions(
                        sec_engine="bmc", max_cycles=cycles,
                        output_dir=output, **RESET
                    ),
                )
                self.assertEqual(status, result.properties[0].status)
                report = json.loads(
                    (output / "results.json").read_text(encoding="utf-8")
                )
                self.assertEqual("bmc", report["engine"])
                self.assertEqual(cycles, report["max_cycles"])

    def test_a_vacuous_proof_is_told(self):
        design = self._load(counter(
            "  a_never: assert property (n == 2'd3 |-> up);\n"
            "  a_real:  assert property (n == 2'd2 |=> n == 2'd2);\n"
        ))
        result = check_properties(design, options=PropertyCheckOptions(**RESET))
        self.assertTrue(result.passed, result.reason)
        verdicts = {item.name: item.vacuous for item in result.properties}
        self.assertEqual({"a_never": True, "a_real": False}, verdicts)

    def test_the_vacuity_check_stops_at_its_query_limit(self):
        design = from_najaeda(self._load(counter(
            "  a_never: assert property (n == 2'd3 |-> up);\n"
        )))
        for limit, vacuous in ((None, True), (0, True), (1, None)):
            with self.subTest(limit=limit):
                result = check_properties(
                    design,
                    options=PropertyCheckOptions(
                        vacuity_query_limit=limit, **RESET
                    ),
                )
                self.assertTrue(result.passed, result.reason)
                (item,) = result.properties
                self.assertEqual(vacuous, item.vacuous)
                if vacuous is None:
                    self.assertIn("vacuity not decided", item.detail)

    def test_the_run_folder_matches_the_returned_verdicts(self):
        design = self._load(counter(
            "  a_max:     assert property (n <= 2'd2);\n"
            "  a_low_bad: assert property (n <= 2'd1);\n"
        ))
        output = self.root / "new" / "run"
        waves = self.root / "waves"
        result = check_properties(design, options=PropertyCheckOptions(
            output_dir=output, cex_vcd_dir=waves, sources=[self.source], **RESET
        ))
        self.assertEqual(3, result.exit_code)
        self.assertEqual(str(output.resolve()), result.output_dir)
        self.assertEqual(str((output / "run.log").resolve()), result.log_file)
        self.assertIn("FPV summary: 2 properties",
                      (output / "run.log").read_text(encoding="utf-8"))

        report = json.loads((output / "results.json").read_text(encoding="utf-8"))
        self.assertEqual("fpv", report["verification"])
        self.assertEqual("top", report["top"])
        self.assertEqual(3, report["exit_code"])
        self.assertEqual(
            {item.name: item.status.value for item in result.properties},
            {item["name"]: item["status"] for item in report["properties"]},
        )
        failed = result.with_status(PropertyStatus.FAILED)[0]
        self.assertEqual("a_low_bad", failed.file_name)
        folder = output / failed.file_name
        self.assertEqual(failed.waveform,
                         (folder / "trace.vcd").read_text(encoding="utf-8"))
        self.assertEqual(failed.testbench,
                         (folder / "replay.sv").read_text(encoding="utf-8"))
        self.assertIn(str(self.source.resolve()),
                      (folder / "debug.sh").read_text(encoding="utf-8"))
        self.assertEqual(failed.waveform,
                         (waves / "a_low_bad.vcd").read_text(encoding="utf-8"))
        self.assertFalse((output / "a_max").exists())

    def test_a_run_folder_without_sources_has_no_replay_testbench(self):
        design = self._load(counter(
            "  a_low_bad: assert property (n <= 2'd1);\n"
        ))
        output = self.root / "run"
        result = check_properties(design, options=PropertyCheckOptions(
            output_dir=output, **RESET
        ))
        failed = result.with_status(PropertyStatus.FAILED)[0]
        self.assertEqual("a_low_bad", failed.file_name)
        folder = output / failed.file_name
        self.assertTrue((folder / "trace.vcd").is_file())
        self.assertTrue((folder / "debug.sh").is_file())
        # Nothing to replay the trace on: the testbench stays in the result.
        self.assertFalse((folder / "replay.sv").exists())
        self.assertIn("module", failed.testbench)

    def test_a_design_without_properties_is_unsupported(self):
        design = self._load(counter(""))
        result = check_properties(design, options=PropertyCheckOptions(**RESET))
        self.assertEqual(VerificationStatus.UNSUPPORTED, result.status)
        self.assertEqual(5, result.exit_code)
        self.assertEqual("no properties found", result.reason)
        self.assertEqual((), result.properties)

    def test_a_design_loaded_without_its_parsed_form_is_unsupported(self):
        design = self._load(
            counter("  a_max: assert property (n <= 2'd2);\n"),
            keep_ast_link=False,
        )
        result = check_properties(design, options=PropertyCheckOptions(**RESET))
        self.assertEqual(5, result.exit_code)
        self.assertEqual(
            [PropertyStatus.UNSUPPORTED],
            [item.status for item in result.properties],
        )
        self.assertIn("keepASTLink", result.properties[0].detail)

    def test_repeated_checks_leave_the_design_and_the_selection_alone(self):
        design = self._load(counter("  a_max: assert property (n <= 2'd2);\n"))
        top_before = self.universe.getTopDesign()
        instances_before = len(list(design.getInstances()))
        options = PropertyCheckOptions(**RESET)
        reasons = {check_properties(design, options=options).reason
                   for _ in range(3)}
        self.assertEqual(
            {"1 properties: 1 proved, 0 failed, 0 covered, 0 unreachable, "
             "0 assumed, 0 inconclusive, 0 unsupported"},
            reasons,
        )
        self.assertEqual(top_before, self.universe.getTopDesign())
        self.assertEqual(instances_before, len(list(design.getInstances())))

    def test_an_assertion_without_a_label_is_named_in_the_result_only(self):
        design = self._load(counter(
            "  assert property (n <= 2'd2);\n"
            "  a_max: assert property (n <= 2'd2);\n"
        ))
        names_before = sorted(
            instance.getName() for instance in design.getInstances()
        )
        result = check_properties(design, options=PropertyCheckOptions(**RESET))
        self.assertTrue(result.passed, result.reason)
        self.assertEqual(
            ["a_max", "assert_line9"],
            sorted(item.name for item in result.properties),
        )
        self.assertEqual(
            names_before,
            sorted(instance.getName() for instance in design.getInstances()),
        )
        self.assertIn("", names_before)

    def test_an_unknown_reset_port_is_an_error(self):
        design = self._load(counter("  a_max: assert property (n <= 2'd2);\n"))
        result = check_properties(design, options=PropertyCheckOptions(
            sec_reset_cycles=1, sec_reset_ports=[("missing", True)]
        ))
        self.assertNotEqual(0, result.exit_code)
        self.assertFalse(result.passed)
        self.assertIn("missing", result.reason)


if __name__ == "__main__":
    unittest.main()
