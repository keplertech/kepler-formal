# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

import os
import tempfile
import unittest
from pathlib import Path

from kepler_formal import najaeda
from kepler_formal.najaeda import netlist

from kepler_formal import (
    SecEncoding,
    VerificationMode,
    VerificationOptions,
    VerificationStatus,
    verify_designs,
)


class PythonApiTest(unittest.TestCase):
    def setUp(self):
        netlist.reset()
        self.temporary = tempfile.TemporaryDirectory(
            prefix="kepler_formal_python_test_"
        )
        self.root = Path(self.temporary.name)
        self.universe = najaeda.naja.NLUniverse.create()
        self.reference = self._load(
            "reference", "assign y = a;"
        )
        self.equivalent = self._load(
            "equivalent", "wire n; assign n = a; assign y = n;"
        )
        self.different = self._load("different", "assign y = 1'b0;")

    def _load(self, name, body):
        source = self.root / f"{name}.v"
        source.write_text(
            f"module top(input a, output y); {body} endmodule\n",
            encoding="utf-8",
        )
        database = najaeda.naja.NLDB.create(self.universe)
        database.loadGateLevelVerilog([str(source)])
        return database.getTopDesign()

    def tearDown(self):
        netlist.reset()
        self.temporary.cleanup()

    def _options(self, name):
        return VerificationOptions(log_file=self.root / name)

    def test_equivalent_and_different_lec_are_structured(self):
        passed = verify_designs(
            self.reference, self.equivalent, options=self._options("passed.log")
        )
        self.assertEqual(VerificationStatus.EQUIVALENT, passed.status)
        self.assertTrue(passed.equivalent)
        self.assertTrue(passed.conclusive)
        self.assertEqual("naja_design", passed.input_format)
        self.assertEqual(str((self.root / "passed.log").resolve()), passed.log_file)
        self.assertTrue((self.root / "passed.log").is_file())

        failed = verify_designs(
            self.reference, self.different, options=self._options("different.log")
        )
        self.assertEqual(VerificationStatus.DIFFERENT, failed.status)
        self.assertFalse(failed.equivalent)
        self.assertEqual(3, failed.exit_code)

    def test_lec_names_the_outputs_it_did_not_compare(self):
        def load(name, ports, body):
            source = self.root / f"{name}.v"
            source.write_text(
                f"module top(input a, {ports}); {body} endmodule\n", encoding="utf-8"
            )
            database = najaeda.naja.NLDB.create(self.universe)
            database.loadGateLevelVerilog([str(source)])
            return database.getTopDesign()

        partial = verify_designs(
            load("both0", "output y, output z", "assign y = a;"),
            load("both1", "output y, output z", "assign y = a;"),
            options=self._options("partial.log"),
        )
        self.assertEqual(VerificationStatus.PARTIALLY_PROVED, partial.status)
        self.assertEqual(1, partial.exit_code)
        self.assertEqual((1, 2), (partial.covered_outputs, partial.total_outputs))
        self.assertEqual(
            ("z: nothing connected to it (design0)",),
            partial.skipped_observed_outputs,
        )

        nothing = verify_designs(
            load("none0", "output z", ""),
            load("none1", "output z", ""),
            options=self._options("nothing.log"),
        )
        self.assertEqual(VerificationStatus.UNSUPPORTED, nothing.status)
        self.assertEqual(5, nothing.exit_code)

    def test_repeated_runs_preserve_the_callers_loaded_designs(self):
        top_before = self.universe.getTopDesign()
        statuses = []
        for index, candidate in enumerate(
            (self.equivalent, self.different, self.equivalent)
        ):
            statuses.append(verify_designs(
                self.reference, candidate,
                options=self._options(f"repeat_{index}.log"),
            ).status)
            self.assertIs(najaeda.naja.NLUniverse.get(), self.universe)
            self.assertIs(self.universe.getTopDesign(), top_before)
            self.assertEqual("top", self.reference.getName())
            self.assertEqual("top", candidate.getName())
        self.assertEqual(
            [VerificationStatus.EQUIVALENT, VerificationStatus.DIFFERENT,
             VerificationStatus.EQUIVALENT],
            statuses,
        )

    def test_sec_counterexample_does_not_report_proved_outputs(self):
        result = verify_designs(
            self.reference,
            self.different,
            options=VerificationOptions(
                mode=VerificationMode.SEC,
                sec_encoding=SecEncoding.BINARY,
                max_k=2,
                log_file=self.root / "different-sec.log",
            ),
        )
        self.assertEqual(VerificationStatus.DIFFERENT, result.status)
        self.assertEqual(3, result.exit_code)
        self.assertEqual(1, result.total_outputs)
        self.assertEqual(1, result.covered_outputs)
        self.assertEqual(0, result.proven_outputs)

    def test_skipped_net_diagnostics_preserve_borrowed_nets(self):
        conflicting_nets = []
        for design in (self.reference, self.equivalent):
            conflicting = najaeda.naja.SNLScalarNet.create(design, "conflicting_net")
            for name in ("driver0", "driver1"):
                driver = najaeda.naja.SNLScalarTerm.create(
                    design, najaeda.naja.SNLTerm.Direction.Input, name
                )
                driver.setNet(conflicting)
            output = najaeda.naja.SNLScalarTerm.create(
                design, najaeda.naja.SNLTerm.Direction.Output, "conflicting_output"
            )
            output.setNet(conflicting)
            conflicting_nets.append(conflicting)
        top_before = self.universe.getTopDesign()
        previous_directory = Path.cwd()
        try:
            os.chdir(self.root)
            result = verify_designs(
                self.reference, self.equivalent,
                options=VerificationOptions(
                    log_file=self.root / "skipped-nets.log",
                    report_skipped_outputs=True,
                ),
            )
        finally:
            os.chdir(previous_directory)

        self.assertEqual(VerificationStatus.PARTIALLY_PROVED, result.status)
        self.assertEqual(
            ("conflicting_output: a net with several drivers (design0)",),
            result.skipped_observed_outputs,
        )
        self.assertTrue((self.root / "skipped_multi_driver_pos.txt").is_file())
        self.assertIs(self.universe.getTopDesign(), top_before)
        for design, conflicting in zip((self.reference, self.equivalent), conflicting_nets):
            self.assertEqual("conflicting_net", conflicting.getName())
            self.assertIs(design.getScalarTerm("conflicting_output").getNet(), conflicting)
        repeated = verify_designs(
            self.reference, self.equivalent, options=self._options("after-report.log")
        )
        self.assertEqual(VerificationStatus.PARTIALLY_PROVED, repeated.status)

    def test_sec_internal_relation_switches(self):
        for learn in (False, True):
            for allow_x in (False, True):
                with self.subTest(learn=learn, allow_x=allow_x):
                    result = verify_designs(
                        self.reference, self.equivalent,
                        options=VerificationOptions(
                            mode=VerificationMode.SEC,
                            learn_internal_relations=learn,
                            allow_x_equality_in_internal_relations=allow_x,
                            log_file=self.root / f"relations-{learn}-{allow_x}.log"))
                    self.assertEqual(VerificationStatus.EQUIVALENT, result.status)

    def test_internal_relation_option_validation(self):
        invalid_options = (
            (TypeError, "learn_internal_relations", VerificationOptions(
                mode=VerificationMode.SEC, learn_internal_relations="false")),
            (TypeError, "allow_x_equality", VerificationOptions(
                mode=VerificationMode.SEC, allow_x_equality_in_internal_relations=1)),
            (ValueError, "SEC", VerificationOptions(learn_internal_relations=False)),
        )
        for error_type, message, options in invalid_options:
            with self.subTest(options=options):
                with self.assertRaisesRegex(error_type, message):
                    verify_designs(self.reference, self.equivalent, options=options)

    def test_sec_model_switches(self):
        for binary_round in (False, True):
            for latch in (False, True):
                for data_latch in (False, True):
                    with self.subTest(binary_round=binary_round, latch=latch,
                                      data_latch=data_latch):
                        result = verify_designs(
                            self.reference, self.equivalent,
                            options=VerificationOptions(
                                mode=VerificationMode.SEC,
                                binary_relation_round=binary_round,
                                latch_abstraction=latch,
                                data_latch_model=data_latch,
                                log_file=self.root / "models.log"))
                        self.assertEqual(VerificationStatus.EQUIVALENT, result.status)

    def test_sec_reset_bootstrap(self):
        result = verify_designs(
            self.reference, self.equivalent,
            options=VerificationOptions(
                mode=VerificationMode.SEC,
                sec_reset_cycles=2,
                sec_reset_ports=[("a", True)],
                log_file=self.root / "reset.log"))
        self.assertEqual(VerificationStatus.EQUIVALENT, result.status)
        missing = verify_designs(
            self.reference, self.equivalent,
            options=VerificationOptions(
                mode=VerificationMode.SEC,
                sec_reset_cycles=2,
                sec_reset_ports=[("a", True)],
                sec_reset_clocks=["b"],
                log_file=self.root / "reset-clock.log"))
        self.assertEqual(VerificationStatus.UNSUPPORTED, missing.status)
        self.assertIn("`b` was not found", missing.reason)

    def test_btor2_export(self):
        exported = self.root / "obligation.btor2"
        result = verify_designs(
            self.reference, self.equivalent,
            options=VerificationOptions(
                mode=VerificationMode.SEC,
                btor2_export_path=exported,
                btor2_dump_only=True,
                log_file=self.root / "export.log"))
        self.assertEqual(VerificationStatus.EXPORTED, result.status)
        self.assertEqual(6, result.exit_code)
        self.assertFalse(result.conclusive)
        self.assertTrue(exported.is_file())
        self.assertIn("proof not run", result.reason)

        exported.unlink()
        proved = verify_designs(
            self.reference, self.equivalent,
            options=VerificationOptions(
                mode=VerificationMode.SEC,
                btor2_export_path=exported,
                log_file=self.root / "export-and-prove.log"))
        self.assertEqual(VerificationStatus.EQUIVALENT, proved.status)
        self.assertTrue(exported.is_file())

    def test_sec_only_option_validation(self):
        sec = VerificationMode.SEC
        invalid_options = (
            (ValueError, "SEC", VerificationOptions(binary_relation_round=False)),
            (ValueError, "SEC", VerificationOptions(signal_correspondence=False)),
            (ValueError, "SEC", VerificationOptions(latch_abstraction=False)),
            (ValueError, "SEC", VerificationOptions(data_latch_model=False)),
            (ValueError, "SEC", VerificationOptions(
                sec_reset_cycles=1, sec_reset_ports=[("a", True)])),
            (ValueError, "SEC", VerificationOptions(btor2_export_path="x.btor2")),
            (TypeError, "binary_relation_round", VerificationOptions(
                mode=sec, binary_relation_round="false")),
            (TypeError, "signal_correspondence", VerificationOptions(
                mode=sec, signal_correspondence="false")),
            (TypeError, "latch_abstraction", VerificationOptions(
                mode=sec, latch_abstraction=1)),
            (TypeError, "data_latch_model", VerificationOptions(
                mode=sec, data_latch_model=None)),
            (TypeError, "sec_reset_cycles", VerificationOptions(
                mode=sec, sec_reset_cycles="2", sec_reset_ports=[("a", True)])),
            (ValueError, "positive", VerificationOptions(
                mode=sec, sec_reset_cycles=0, sec_reset_ports=[("a", True)])),
            (ValueError, "together", VerificationOptions(
                mode=sec, sec_reset_cycles=2)),
            (ValueError, "together", VerificationOptions(
                mode=sec, sec_reset_ports=[("a", True)])),
            (TypeError, "sec_reset_ports", VerificationOptions(
                mode=sec, sec_reset_cycles=2, sec_reset_ports="a=1")),
            (ValueError, "exactly", VerificationOptions(
                mode=sec, sec_reset_cycles=2, sec_reset_ports=[("a",)])),
            (TypeError, r"sec_reset_ports\[0\]\[1\]", VerificationOptions(
                mode=sec, sec_reset_cycles=2, sec_reset_ports=[("a", 1)])),
            (ValueError, "must not be empty", VerificationOptions(
                mode=sec, sec_reset_cycles=2, sec_reset_ports=[("", True)])),
            (ValueError, "duplicate", VerificationOptions(
                mode=sec, sec_reset_cycles=2,
                sec_reset_ports=[("a", True), ("a", False)])),
            (ValueError, "SEC", VerificationOptions(sec_reset_clocks=["b"])),
            (ValueError, "requires sec_reset_ports", VerificationOptions(
                mode=sec, sec_reset_clocks=["b"])),
            (TypeError, "sec_reset_clocks", VerificationOptions(
                mode=sec, sec_reset_cycles=2, sec_reset_ports=[("a", True)],
                sec_reset_clocks="b")),
            (ValueError, "duplicate reset clock", VerificationOptions(
                mode=sec, sec_reset_cycles=2, sec_reset_ports=[("a", True)],
                sec_reset_clocks=["b", "b"])),
            (ValueError, "requires sec_reset_ports", VerificationOptions(
                mode=sec, sec_reset_search_query_limit=5)),
            (ValueError, "sec_reset_search_query_limit", VerificationOptions(
                mode=sec, sec_reset_cycles=2, sec_reset_ports=[("a", True)],
                sec_reset_search_query_limit=-1)),
            (TypeError, "sec_reset_search_query_limit", VerificationOptions(
                mode=sec, sec_reset_cycles=2, sec_reset_ports=[("a", True)],
                sec_reset_search_query_limit=True)),
            (ValueError, "sec_memory_bit_limit", VerificationOptions(
                mode=sec, sec_memory_bit_limit=-1)),
            (TypeError, "sec_memory_bit_limit", VerificationOptions(
                mode=sec, sec_memory_bit_limit=True)),
            (ValueError, "only supported for SEC", VerificationOptions(
                sec_memory_bit_limit=0)),
            (ValueError, "sec_compare_at_rising_edge", VerificationOptions(
                mode=sec, sec_compare_at_rising_edge="")),
            (TypeError, "sec_compare_at_rising_edge", VerificationOptions(
                mode=sec, sec_compare_at_rising_edge=True)),
            (ValueError, "only supported for SEC", VerificationOptions(
                sec_compare_at_rising_edge="clk")),
            (ValueError, "btor2_export_path", VerificationOptions(
                mode=sec, btor2_dump_only=True)),
            (ValueError, "btor2_export_path", VerificationOptions(
                mode=sec, btor2_export_path="")),
            (TypeError, "btor2_dump_only", VerificationOptions(
                mode=sec, btor2_export_path="x.btor2", btor2_dump_only="yes")),
        )
        for error_type, message, options in invalid_options:
            with self.subTest(options=options):
                with self.assertRaisesRegex(error_type, message):
                    verify_designs(self.reference, self.equivalent, options=options)

    def test_validation(self):
        invalid_options = (
            (ValueError, "SEC", VerificationOptions(max_k=2)),
            (TypeError, "max_k", VerificationOptions(
                mode=VerificationMode.SEC, max_k=True)),
            (ValueError, "non-negative", VerificationOptions(
                mode=VerificationMode.SEC, max_k=-1)),
            (ValueError, "solver", VerificationOptions(solver="unknown")),
            (TypeError, "allow_boundary_mismatch", VerificationOptions(
                allow_boundary_mismatch="false")),
            (TypeError, "set_as_boundary", VerificationOptions(
                set_as_boundary="opaque")),
            (TypeError, r"set_as_boundary\[0\]", VerificationOptions(
                set_as_boundary=["opaque"])),
            (ValueError, "exactly two", VerificationOptions(
                set_as_boundary=[("opaque",)])),
            (TypeError, r"set_as_boundary\[0\]\[1\]", VerificationOptions(
                set_as_boundary=[("opaque", 1)])),
            (ValueError, "must not be empty", VerificationOptions(
                set_as_boundary=[("", "opaque")])),
            (ValueError, "NUL", VerificationOptions(
                set_as_boundary=[("opaque\0child", "opaque")])),
            (ValueError, "log_file", VerificationOptions(log_file="")),
        )
        for error_type, message, options in invalid_options:
            with self.subTest(options=options):
                with self.assertRaisesRegex(error_type, message):
                    verify_designs(self.reference, self.equivalent, options=options)
        with self.assertRaisesRegex(TypeError, "NativeDesign.*SNLDesign"):
            verify_designs("reference.v", self.equivalent)

    def test_verification_options_preserves_positional_compatibility(self):
        options = VerificationOptions(
            VerificationMode.LEC,
            "kissat",
            None,
            None,
            None,
            True,
            True,
            "verification.log",
            "debug",
        )
        self.assertTrue(options.allow_boundary_mismatch)
        self.assertTrue(options.report_skipped_outputs)
        self.assertEqual("verification.log", options.log_file)
        self.assertEqual("debug", options.log_level)
        self.assertEqual((), options.set_as_boundary)


if __name__ == "__main__":
    unittest.main()
