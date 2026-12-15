# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from kepler_formal import najaeda
from kepler_formal.najaeda import netlist

from kepler_formal import (
    OutputMismatch,
    VerificationMode,
    VerificationOptions,
    VerificationStatus,
    _native,
    verify_designs,
)

SEC = VerificationMode.SEC


class RunFilesTest(unittest.TestCase):
    """The counterexample of a difference and the files written about a run."""

    def setUp(self):
        netlist.reset()
        self.temporary = tempfile.TemporaryDirectory(
            prefix="kepler_formal_python_files_"
        )
        self.root = Path(self.temporary.name).resolve()
        self.universe = najaeda.naja.NLUniverse.create()
        self.sources = {}
        self.reference = self._load("reference", "assign y = a;")
        self.equivalent = self._load(
            "equivalent", "wire n; assign n = a; assign y = n;"
        )
        self.different = self._load("different", "assign y = 1'b0;")
        self.previous_directory = os.getcwd()
        os.chdir(self.root)

    def tearDown(self):
        os.chdir(self.previous_directory)
        netlist.reset()
        self.temporary.cleanup()

    def _load(self, name, body, ports="input a, output y"):
        source = self.root / f"{name}.v"
        source.write_text(
            f"module top({ports}); {body} endmodule\n", encoding="utf-8"
        )
        database = najaeda.naja.NLDB.create(self.universe)
        database.loadGateLevelVerilog([str(source)])
        self.sources[name] = source
        return database.getTopDesign()

    def _sec(self, name, **settings):
        return VerificationOptions(
            mode=SEC, max_k=2, log_file=self.root / f"{name}.log", **settings
        )

    def _lec(self, name, **settings):
        return VerificationOptions(log_file=self.root / f"{name}.log", **settings)

    def test_a_sec_difference_carries_its_counterexample(self):
        result = verify_designs(
            self.reference, self.different, options=self._sec("different")
        )
        self.assertEqual(VerificationStatus.DIFFERENT, result.status)
        self.assertEqual(
            (OutputMismatch(output="y[0]", design1=True, design2=False),),
            result.mismatches,
        )
        self.assertTrue(
            result.waveform.startswith("$version kepler-formal $end")
        )
        self.assertIn("module", result.testbench)
        self.assertIsNone(result.output_dir)
        # Nothing but the log is written unless a file is asked for.
        self.assertEqual(
            ["different.log", "different.v", "equivalent.v", "reference.v"],
            sorted(path.name for path in self.root.iterdir()),
        )

        proved = verify_designs(
            self.reference, self.equivalent, options=self._sec("equivalent")
        )
        self.assertEqual(VerificationStatus.EQUIVALENT, proved.status)
        self.assertEqual((), proved.mismatches)
        self.assertIsNone(proved.waveform)
        self.assertIsNone(proved.testbench)

    def test_the_sec_run_folder_matches_the_returned_result(self):
        folder = self.root / "new" / "run"
        result = verify_designs(
            self.reference, self.different,
            options=self._sec(
                "different",
                output_dir=folder,
                design1_sources=[self.sources["reference"]],
                design2_sources=[self.sources["different"]],
            ),
        )
        self.assertEqual(str(folder), result.output_dir)
        report = json.loads((folder / "results.json").read_text(encoding="utf-8"))
        self.assertEqual("kepler-formal-results", report["format"])
        self.assertEqual("sec", report["verification"])
        self.assertEqual("different", report["status"])
        self.assertEqual(result.exit_code, report["exit_code"])
        self.assertEqual(result.bound, report["cycle"])
        self.assertEqual("cex", report["directory"])
        self.assertEqual(
            [{"output": "y[0]", "design1": 1, "design2": 0}],
            report["mismatches"],
        )
        self.assertEqual(
            result.waveform,
            (folder / "cex" / "trace.vcd").read_text(encoding="utf-8"),
        )
        self.assertEqual(
            result.testbench,
            (folder / "cex" / "replay.sv").read_text(encoding="utf-8"),
        )
        script = (folder / "cex" / "debug.sh").read_text(encoding="utf-8")
        self.assertIn(str(self.sources["reference"]), script)
        self.assertIn(str(self.sources["different"]), script)
        self.assertTrue(os.access(folder / "cex" / "debug.sh", os.X_OK))

        # Without the sources of both designs the trace cannot be replayed.
        bare = self.root / "bare"
        verify_designs(
            self.reference, self.different,
            options=self._sec(
                "bare", output_dir=bare,
                design1_sources=[self.sources["reference"]],
            ),
        )
        self.assertEqual(
            ["debug.sh", "trace.vcd"],
            sorted(path.name for path in (bare / "cex").iterdir()),
        )

        proved = self.root / "proved"
        result = verify_designs(
            self.reference, self.equivalent,
            options=self._sec("proved", output_dir=proved),
        )
        self.assertEqual(["results.json"],
                         [path.name for path in proved.iterdir()])
        report = json.loads((proved / "results.json").read_text(encoding="utf-8"))
        self.assertEqual("equivalent", report["status"])
        self.assertEqual(result.bound, report["k"])

    def test_sec_counterexample_report_and_schematic_trace(self):
        folder = self.root / "run"
        report_path = self.root / "reports" / "cex.json"
        result = verify_designs(
            self.reference, self.different,
            options=self._sec(
                "different",
                output_dir=folder,
                cex_report=report_path,
                export_schematic_trace=True,
                design1_sources=[self.sources["reference"]],
                design2_sources=[self.sources["different"]],
                sec_engine="k_induction",
            ),
        )
        self.assertEqual(VerificationStatus.DIFFERENT, result.status)
        report = json.loads(report_path.read_text(encoding="utf-8"))
        self.assertEqual("kepler-formal-cex", report["format"])
        self.assertEqual("different", report["verdict"])
        self.assertEqual("k_induction", report["engine"])
        self.assertEqual(result.bound, report["first_bad_cycle"])
        self.assertEqual(
            ["reference", "candidate"],
            [design["role"] for design in report["designs"]],
        )
        self.assertEqual(
            [("y", 0)],
            [(item["port"], item["bit"]) for item in report["mismatches"]],
        )
        self.assertNotIn("items", report)
        trace = json.loads(
            (folder / "cex" / "schematic_trace.json").read_text(encoding="utf-8")
        )
        self.assertTrue(trace["items"])
        self.assertTrue(trace["reference_items"])

        # A proved pair leaves neither file.
        quiet = self.root / "quiet"
        verify_designs(
            self.reference, self.equivalent,
            options=self._sec(
                "proved", output_dir=quiet,
                cex_report=self.root / "none.json",
                export_schematic_trace=True,
            ),
        )
        self.assertFalse((self.root / "none.json").exists())
        self.assertFalse((quiet / "cex").exists())

    def test_lec_counterexample_files_and_cnf_export(self):
        report_path = self.root / "lec-cex.json"
        cnf = self.root / "new" / "miter.cnf"
        per_output = self.root / "outputs"
        result = verify_designs(
            self.reference, self.different,
            options=self._lec(
                "different",
                cex_report=report_path,
                export_schematic_trace=True,
                cnf_export_path=cnf,
                po_cnf_export_path=per_output,
            ),
        )
        self.assertEqual(VerificationStatus.DIFFERENT, result.status)
        self.assertEqual(
            (OutputMismatch(output="y[0]", design1=True, design2=False),),
            result.mismatches,
        )
        self.assertIsNone(result.waveform)
        report = json.loads(report_path.read_text(encoding="utf-8"))
        self.assertEqual("lec", report["engine"])
        self.assertEqual("different", report["verdict"])
        # LEC has no run folder: the schematic trace goes to the current one.
        trace = json.loads(
            (self.root / "schematic_trace.json").read_text(encoding="utf-8")
        )
        self.assertTrue(trace["items"])
        self.assertTrue(cnf.is_file())
        self.assertTrue(any(per_output.iterdir()))

        # Without a counterexample file LEC does not collect the outputs.
        plain = verify_designs(
            self.reference, self.different, options=self._lec("plain")
        )
        self.assertEqual(VerificationStatus.DIFFERENT, plain.status)
        self.assertEqual((), plain.mismatches)

    def test_unconnected_ports_are_left_out_on_request(self):
        power = self._load(
            "power", "input a; output y; input VDD; inout VSS; assign y = a;",
            ports="a, y, VDD, VSS",
        )
        for mode in (VerificationMode.LEC, SEC):
            with self.subTest(mode=mode):
                settings = {"mode": mode, "log_file": self.root / "ports.log"}
                strict = verify_designs(
                    self.reference, power,
                    options=VerificationOptions(**settings),
                )
                self.assertEqual(VerificationStatus.ERROR, strict.status)
                relaxed = verify_designs(
                    self.reference, power,
                    options=VerificationOptions(
                        ignore_unconnected_ports=True, **settings
                    ),
                )
                self.assertEqual(VerificationStatus.EQUIVALENT, relaxed.status)
        # The setting ends with the call that asked for it.
        again = verify_designs(
            self.reference, power, options=self._lec("again")
        )
        self.assertEqual(VerificationStatus.ERROR, again.status)

    def test_a_cnf_export_that_cannot_be_written_is_an_error(self):
        blocked = self.root / "blocked"
        blocked.write_text("", encoding="utf-8")
        for name in ("cnf_export_path", "po_cnf_export_path"):
            with self.subTest(option=name):
                result = verify_designs(
                    self.reference, self.equivalent,
                    options=self._lec(name, **{name: blocked / "inside"}),
                )
                self.assertEqual(VerificationStatus.ERROR, result.status)
                self.assertTrue(result.reason)

    def test_the_signal_correspondence_step_is_a_sec_setting(self):
        with mock.patch.object(
            _native, "verify_designs", wraps=_native.verify_designs
        ) as call:
            result = verify_designs(
                self.reference, self.equivalent,
                options=self._sec("step", signal_correspondence_step=2),
            )
        self.assertEqual(VerificationStatus.EQUIVALENT, result.status)
        self.assertEqual(2, call.call_args.args[2]["signal_correspondence_step"])

    def test_validation(self):
        invalid = (
            (ValueError, "signal_correspondence_step",
             self._sec("x", signal_correspondence_step=0)),
            (TypeError, "signal_correspondence_step",
             self._sec("x", signal_correspondence_step=True)),
            (ValueError, "only supported for SEC",
             self._lec("x", signal_correspondence_step=2)),
            (ValueError, "output_dir is only supported for SEC",
             self._lec("x", output_dir=self.root / "run")),
            (ValueError, "CNF export is only supported for LEC",
             self._sec("x", cnf_export_path=self.root / "miter.cnf")),
            (ValueError, "CNF export is only supported for LEC",
             self._sec("x", po_cnf_export_path=self.root / "outputs")),
            (ValueError, "export_schematic_trace requires output_dir",
             self._sec("x", export_schematic_trace=True)),
            (TypeError, "export_schematic_trace",
             self._sec("x", export_schematic_trace="true")),
            (TypeError, "ignore_unconnected_ports",
             self._lec("x", ignore_unconnected_ports=1)),
            (ValueError, "cex_report", self._lec("x", cex_report="")),
            (TypeError, "design1_sources",
             self._sec("x", design1_sources="reference.v")),
            (ValueError, r"design2_sources\[0\]",
             self._sec("x", design2_sources=[""])),
        )
        for error_type, message, options in invalid:
            with self.subTest(message=message):
                with self.assertRaisesRegex(error_type, message):
                    verify_designs(
                        self.reference, self.equivalent, options=options
                    )


if __name__ == "__main__":
    unittest.main()
