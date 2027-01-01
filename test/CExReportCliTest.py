#!/usr/bin/env python3
# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0
"""Exercise report serialization and witness semantics through the public CLI."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

BINARY = str(Path(sys.argv.pop(1)).resolve())


class CExReportCliTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="kepler-cex-")
        self.addCleanup(self.temp.cleanup)
        self.folder = Path(self.temp.name)
        self.reference = self.folder / "reference.v"
        self.candidate = self.folder / "candidate.v"
        self.report = self.folder / "report.json"
        self.run_folder = self.folder / "kepler_formal_results"

    def run_cli(self, *args, expected=3):
        run = subprocess.run([BINARY, *map(str, args)], cwd=self.folder,
                             text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, timeout=90)
        self.assertEqual(run.returncode, expected, run.stdout[-8000:])
        return run

    def write_pair(self, reference, candidate):
        self.reference.write_text(reference)
        self.candidate.write_text(candidate)

    def read_report(self, schematic=None):
        """Checks a report, or the schematic trace: the report with the items."""
        report = json.loads((schematic or self.report).read_text())
        self.assertEqual(report["format"], "kepler-formal-cex")
        self.assertEqual(report["version"], 1)
        self.assertEqual(report["verdict"], "different")
        self.assertEqual([d["role"] for d in report["designs"]],
                         ["reference", "candidate"])
        for key in ("items", "reference_items"):
            if not schematic:
                self.assertNotIn(key, report)
                continue
            self.assertTrue(report[key])
            for item in report[key]:
                self.assertEqual(len(item["id_path"]), len(item["path"]))
                self.assertTrue(all(isinstance(i, int) for i in item["id_path"]))
                self.assertIsInstance(item["term_id"], int)
                self.assertIsInstance(item["bit"], int)
                self.assertIn("terminal", item)
        return report

    def test_sec_orders_engines_and_encodings(self):
        for engine in ("k_induction", "pdr", "imc"):
            for encoding in ("binary", "dual_rail_steady"):
                for swap in (False, True):
                    with self.subTest(engine=engine, encoding=encoding, swap=swap):
                        self.write_pair(
                            "module top(input clk, input [3:0] a, output [3:0] y); assign y=4'b0000; endmodule\n",
                            "module top(input clk, input [3:0] a, output [3:0] y); assign y=4'b1111; endmodule\n")
                        left, right = ((self.candidate, self.reference) if swap else
                                       (self.reference, self.candidate))
                        self.run_cli("--cex-report", self.report, "-sv", "-v", "sec",
                                     "--sec-engine", engine, "--sec-encoding", encoding,
                                     "--design1", left, "--design2", right)
                        report = self.read_report()
                        self.assertEqual(report["engine"], engine)
                        self.assertEqual(report["first_bad_cycle"], 0)
                        self.assertEqual(report["inputs"][0]["values"]["a"], "0000")
                        self.assertEqual(len(report["mismatches"]), 4)
                        for mismatch in report["mismatches"]:
                            self.assertEqual(mismatch["values"], {
                                "reference": str(int(swap)), "candidate": str(int(not swap))})

    def test_replay_combinational_trace(self):
        self.write_pair(
            "module top(input [3:0] a, output [3:0] y); assign y=a; endmodule\n",
            "module top(input [3:0] a, output [3:0] y); assign y=~a; endmodule\n")
        self.run_cli("-sv", "-v", "sec", "--design1", self.reference,
                     "--design2", self.candidate, "--cex-report", self.report)
        report = self.read_report()
        value = int(report["inputs"][0]["values"]["a"], 2)
        for mismatch in report["mismatches"]:
            bit = mismatch["bit"]
            self.assertEqual(int(mismatch["values"]["reference"]), (value >> bit) & 1)
            self.assertEqual(int(mismatch["values"]["candidate"]), ((~value) >> bit) & 1)

    def test_lec(self):
        self.write_pair("module top(input a, output y); assign y=1'b1; endmodule\n",
                        "module top(input a, output y); assign y=1'b0; endmodule\n")
        self.run_cli("-verilog", "--design1", self.reference, "--design2", self.candidate,
                     "--cex-report", self.report)
        report = self.read_report()
        self.assertEqual(report["engine"], "lec")
        self.assertEqual(report["mismatches"][0]["values"], {"reference": "1", "candidate": "0"})

    def test_lec_trace_replays_one_assignment(self):
        self.write_pair(
            "module top(input [3:0] a, output [3:0] y); assign y=a; endmodule\n",
            "module top(input [3:0] a, output [3:0] y); assign y={a[2:0],a[3]}; endmodule\n")
        self.run_cli("-verilog", "--design1", self.reference, "--design2", self.candidate,
                     "--cex-report", self.report)
        report = self.read_report()
        value = int(report["inputs"][0]["values"]["a"], 2)
        rotated = ((value << 1) & 15) | (value >> 3)
        self.assertTrue(report["mismatches"])
        for mismatch in report["mismatches"]:
            bit = mismatch["bit"]
            self.assertEqual(int(mismatch["values"]["reference"]), (value >> bit) & 1)
            self.assertEqual(int(mismatch["values"]["candidate"]), (rotated >> bit) & 1)

    def test_report_creates_parent_directory_and_records_paths(self):
        self.write_pair("module top(output y); assign y=0; endmodule\n",
                        "module top(output y); assign y=1; endmodule\n")
        self.report = self.folder / "nested folder" / "report.json"
        self.run_cli("-sv", "-v", "sec", "--design1", self.reference,
                     "--design2", self.candidate, "--cex-report", self.report)
        report = json.loads(self.report.read_text())
        self.assertEqual((self.report.parent / report["working_directory"]).resolve(),
                         self.folder.resolve())
        for design, source in zip(report["designs"], (self.reference, self.candidate)):
            recorded = self.report.parent / design["files"][0]["path"]
            self.assertEqual(recorded.resolve(), source.resolve())
        self.assertEqual(report["arguments"][0], BINARY)
        self.assertEqual(report["arguments"][-1], str(self.report))

    def test_report_write_failure_is_execution_error(self):
        self.write_pair("module top(output y); assign y=0; endmodule\n",
                        "module top(output y); assign y=1; endmodule\n")
        self.report.mkdir()
        run = self.run_cli("-sv", "-v", "sec", "--design1", self.reference,
                           "--design2", self.candidate, "--cex-report", self.report,
                           expected=4)
        self.assertIn("Cannot write counterexample report", run.stdout)

    def test_boundary_points_at_real_pin(self):
        prefix = "module ram(input [1:0] DIN, output [1:0] DOUT); endmodule\n"
        self.write_pair(
            prefix + "module top(input [1:0] a, output [1:0] y); ram u_ram(.DIN(a),.DOUT(y)); endmodule\n",
            prefix + "module top(input [1:0] a, output [1:0] y); ram u_ram(.DIN(~a),.DOUT(y)); endmodule\n")
        self.run_cli("-sv", "-v", "sec", "--design1", self.reference,
                     "--design2", self.candidate, "--set-as-boundary", "u_ram", "u_ram",
                     "--export-schematic-trace", "true")
        report = self.read_report(self.run_folder / "cex" / "schematic_trace.json")
        errors = [i for i in report["items"] if i["severity"] == "error"]
        self.assertTrue(errors)
        for item in errors:
            self.assertEqual(item["path"], ["u_ram"])
            self.assertEqual(item["terminal"], "DIN")
            self.assertIn(item["bit"], (0, 1))

    def test_schematic_trace_only_with_its_switch(self):
        self.write_pair("module top(input a, output y); assign y=a; endmodule\n",
                        "module top(input a, output y); assign y=~a; endmodule\n")
        sec = ("-sv", "-v", "sec", "--design1", self.reference, "--design2", self.candidate)
        schematic = self.run_folder / "cex" / "schematic_trace.json"
        self.run_cli(*sec, "--cex-report", self.report)
        self.read_report()
        self.assertFalse(schematic.exists())
        # SEC: next to the waveform of the counterexample, with or without a report.
        self.run_cli(*sec, "--cex-report", self.report, "--export-schematic-trace", "true")
        self.read_report()
        self.read_report(schematic)
        results = json.loads((self.run_folder / "results.json").read_text())
        self.assertEqual((results["verification"], results["status"], results["directory"]),
                         ("sec", "different", "cex"))
        schematic.unlink()
        config = self.folder / "run.yaml"
        config.write_text(f"format: systemverilog\nverification: sec\noutput_dir: out\n"
                          f"export_schematic_trace: true\n"
                          f"input_paths: [{self.reference}, {self.candidate}]\n")
        self.run_cli("--config", config)
        self.read_report(self.folder / "out" / "cex" / "schematic_trace.json")
        self.assertTrue((self.folder / "out" / "cex" / "trace.vcd").is_file())
        # LEC has no run folder: the file goes to the current folder.
        self.write_pair("module top(input a, output y); assign y=1'b1; endmodule\n",
                        "module top(input a, output y); assign y=1'b0; endmodule\n")
        lec = ("-verilog", "--design1", self.reference, "--design2", self.candidate)
        self.run_cli(*lec, "--export-schematic-trace", "true")
        self.assertEqual(self.read_report(self.folder / "schematic_trace.json")["engine"], "lec")
        # An equivalent run writes none, and a run on scopes cannot write one.
        (self.folder / "schematic_trace.json").unlink()
        self.candidate.write_text(self.reference.read_text())
        self.run_cli(*lec, "--export-schematic-trace", "true", expected=0)
        self.assertFalse((self.folder / "schematic_trace.json").exists())
        for key, option in (("export_schematic_trace: true", "--export-schematic-trace"),
                            (f"cex_report: {self.report}", "--cex-report")):
            config.write_text(f"format: verilog\nuse_scopes: true\n{key}\n"
                              f"input_paths: [{self.reference}, {self.candidate}]\n")
            run = self.run_cli("--config", config, expected=4)
            self.assertIn(option + " requires whole-design verification", run.stdout)
        config.write_text("verification: sec\noutput_dir: []\n")
        self.assertIn("output_dir must be a non-empty directory path",
                      self.run_cli("--config", config, expected=4).stdout)

    def test_yaml_compact_and_no_file_on_equivalence(self):
        self.write_pair("module top(output y); assign y=1'b1; endmodule\n",
                        "module top(output y); assign y=1'b0; endmodule\n")
        config = self.folder / "run.yaml"
        config.write_text(f"format: systemverilog\nverification: sec\ncompact_mode: true\n"
                          f"input_paths: [{self.reference}, {self.candidate}]\ncex_report: {self.report}\n")
        self.run_cli("--config", config)
        self.read_report()
        self.report.unlink()
        self.candidate.write_text(self.reference.read_text())
        self.run_cli("--config", config, expected=0)
        self.assertFalse(self.report.exists())
        # An equivalent run must also leave an existing report untouched.
        self.report.write_text("existing report")
        self.run_cli("--config", config, expected=0)
        self.assertEqual(self.report.read_text(), "existing report")

    def test_reset_trace_replays_delayed_difference(self):
        template = ("module top(input clk, rst, a, output reg y); "
                    "always @(posedge clk) if(rst) y<=0; else y<=%s; endmodule\n")
        self.write_pair(template % "a", template % "~a")
        for engine in ("k_induction", "pdr", "imc"):
            for encoding in ("binary", "dual_rail_steady"):
                with self.subTest(engine=engine, encoding=encoding):
                    self.run_cli("-sv", "-v", "sec", "-k", "3",
                                 "--sec-engine", engine, "--sec-encoding", encoding,
                                 "--sec-reset-cycles", "3", "--sec-reset-port", "rst=1",
                                 "--design1", self.reference, "--design2", self.candidate,
                                 "--cex-report", self.report)
                    report = self.read_report()
                    self.assertEqual(report["first_bad_cycle"], 1)
                    # The step before the first edge, and two for each cycle.
                    self.assertEqual(len(report["reset"]["inputs"]), 7)
                    self.assertTrue(all(f["values"]["rst"] == "1"
                                        for f in report["reset"]["inputs"]))
                    a = report["inputs"][0]["values"]["a"]
                    self.assertEqual(report["mismatches"][0]["values"],
                                     {"reference": a, "candidate": str(1 - int(a))})

    def test_flist_manifest_defines_and_headers(self):
        header = self.folder / "defs.svh"
        header.write_text("`define UNUSED 0\n")
        self.reference.write_text('`include "defs.svh"\nmodule top(output y); assign y=`VALUE; endmodule\n')
        flists = []
        for value in (0, 1):
            flist = self.folder / f"design{value}.f"
            flist.write_text(f"+define+VALUE={value}\n-UUNUSED_OPTION\n--single-unit\n"
                             f"+incdir+{self.folder}\n{self.reference}\n")
            flists.append(flist)
        self.run_cli("-sv", "-v", "sec", "--sv_design1_flist", flists[0],
                     "--sv_design2_flist", flists[1], "--cex-report", self.report)
        report = self.read_report()
        for side, design in enumerate(report["designs"]):
            self.assertEqual(design["defines"]["VALUE"], str(side))
            self.assertIn("UNUSED_OPTION", design["undefines"])
            self.assertTrue(design["single_unit"])
            self.assertEqual(len(design["files"]), 1)
            dependencies = {Path(f["path"]).name: f for f in design["dependencies"]}
            self.assertIn("defs.svh", dependencies)

    def test_no_report_on_inconclusive(self):
        self.write_pair("module top(input clk, rst, output y); assign y=0; endmodule\n",
                        "module top(input clk, rst, output y); reg [2:0] q; "
                        "always @(posedge clk) if(rst) q<=0; else q<=q+1; "
                        "assign y=q==7; endmodule\n")
        self.run_cli("-sv", "-v", "sec", "-k", "1", "--sec-engine", "k_induction",
                     "--design1", self.reference, "--design2", self.candidate,
                     "--cex-report", self.report, expected=2)
        self.assertFalse(self.report.exists())

    def test_missing_path(self):
        run = self.run_cli("--cex-report", expected=4)
        self.assertIn("Missing file path", run.stdout)


if __name__ == "__main__":
    unittest.main()
