# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

import os
import sys
import tempfile
import unittest
from pathlib import Path

from kepler_formal import najaeda
from kepler_formal.najaeda import netlist

from kepler_formal import (
    DesignFormat,
    PropertyCheckOptions,
    PropertyStatus,
    VerificationMode,
    VerificationOptions,
    VerificationStatus,
    check_properties,
    load_design,
    verify_designs,
)

EQUIVALENT = VerificationStatus.EQUIVALENT
DIFFERENT = VerificationStatus.DIFFERENT

WIRE = "module top(input a, output y); assign y = a; endmodule\n"
LEAF = "module leaf(input a, output y); assign y = a; endmodule\n"
HIERARCHY = "module top(input a, output y); leaf u(.a(a), .y(y)); endmodule\n"
TWO_ROOTS = (
    "module first(input a, output y); assign y = a; endmodule\n"
    "module second(input a, output y); assign y = a; endmodule\n"
)
AND_RTL = (
    "module first(input wire a, input wire b, output wire y);\n"
    "  and2 u(.a(a), .b(b), .y(y));\nendmodule\n"
    "module second(input wire a, input wire b, output wire y);\n"
    "  assign y = a ^ b;\nendmodule\n"
)
AND_LEAF = (
    "module and2(input wire a, input wire b, output wire y);\n"
    "`ifdef SWAP\n  assign y = a | b;\n`else\n  assign y = a & b;\n`endif\n"
    "endmodule\n"
)
AND_OTHER = (
    "module first(input a, input b, output y);\n"
    "  assign y = ~(~a | ~b);\nendmodule\n"
)


def liberty_cell(name, function):
    return (
        f"library ({name.lower()}_cells) {{\n  cell ({name}) {{\n"
        "    pin (A) { direction : input; }\n"
        f'    pin (Y) {{ direction : output; function : "{function}"; }}\n'
        "  }\n}\n"
    )


class LoadDesignTest(unittest.TestCase):
    """Designs loaded from their files, each into a database of its own."""

    def setUp(self):
        netlist.reset()
        self.temporary = tempfile.TemporaryDirectory(
            prefix="kepler_formal_python_load_"
        )
        self.root = Path(self.temporary.name).resolve()
        # The RTL loaders write their diagnostics report in the current folder.
        self.previous_directory = os.getcwd()
        os.chdir(self.root)

    def tearDown(self):
        os.chdir(self.previous_directory)
        netlist.reset()
        self.temporary.cleanup()

    def _file(self, name, text):
        path = self.root / name
        path.write_text(text, encoding="utf-8")
        return path

    def _status(self, first, second):
        return verify_designs(
            first,
            second,
            options=VerificationOptions(log_file=self.root / "run.log"),
        ).status

    def _databases(self):
        return sum(1 for _ in najaeda.naja.NLUniverse.get().getUserDBs())

    def test_a_netlist_in_several_files(self):
        flat = load_design(self._file("wire.v", WIRE))
        leaf = self._file("leaf.v", LEAF)
        hierarchy = self._file("hierarchy.v", HIERARCHY)
        for files in ([hierarchy, leaf], (str(leaf), str(hierarchy))):
            design = load_design(files)
            self.assertEqual("top", design.najaeda_design.getName())
            self.assertEqual(EQUIVALENT, self._status(design, flat))
        # Three designs named alike, one database each.
        self.assertEqual(3, self._databases())

    def test_liberty_cells(self):
        inverter = self._file("inverter.lib", liberty_cell("INV", "!A"))
        buffer = self._file("buffer.lib", liberty_cell("BUF", "A"))
        flat = load_design(self._file("wire.v", WIRE))
        mapped = load_design(
            self._file(
                "mapped.v",
                "module top(input a, output y); wire n, m;\n"
                "  INV u1(.A(a), .Y(n)); INV u2(.A(n), .Y(m));\n"
                "  BUF u3(.A(m), .Y(y));\nendmodule\n",
            ),
            liberty=[inverter, buffer],
        )
        inverted = load_design(
            self._file(
                "inverted.v",
                "module top(input a, output y);\n"
                "  INV u1(.A(a), .Y(y));\nendmodule\n",
            ),
            liberty=inverter,
        )
        self.assertEqual(EQUIVALENT, self._status(mapped, flat))
        self.assertEqual(DIFFERENT, self._status(inverted, flat))

    def test_built_in_primitives(self):
        flat = load_design(self._file("wire.v", WIRE))
        mapped = load_design(
            self._file(
                "mapped.v",
                "module top(input a, output y); wire n;\n"
                "  \\$_NOT_ u1(.A(a), .Y(n)); \\$_NOT_ u2(.A(n), .Y(y));\n"
                "endmodule\n",
            ),
            primitives="yosys",
        )
        self.assertEqual(EQUIVALENT, self._status(mapped, flat))
        with self.assertRaises(ValueError):
            load_design(self.root / "mapped.v", primitives="unknown_set")

    def test_a_primitive_file(self):
        cells = self._file(
            "cells.py",
            "from kepler_formal.najaeda import naja\n\n\n"
            "def load(db):\n"
            "    library = naja.NLLibrary.createPrimitives(db, 'cells')\n"
            "    cell = naja.SNLDesign.createPrimitive(library, 'CELL')\n"
            "    naja.SNLScalarTerm.create(\n"
            "        cell, naja.SNLTerm.Direction.Input, 'A')\n"
            "    naja.SNLScalarTerm.create(\n"
            "        cell, naja.SNLTerm.Direction.Output, 'Y')\n"
            "    cell.setTruthTable(0b10)\n",
        )
        flat = load_design(self._file("wire.v", WIRE))
        mapped = load_design(
            self._file(
                "mapped.v",
                "module top(input a, output y);\n"
                "  CELL u1(.A(a), .Y(y));\nendmodule\n",
            ),
            primitives=[cells],
        )
        self.assertEqual(EQUIVALENT, self._status(mapped, flat))

    def test_a_primitive_file_of_a_yaml_run(self):
        # One file for both: it imports naja and a file next to it.
        self._file("cell_tables.py", "INVERTER = 0b01\n")
        cells = self._file(
            "cells.py",
            "import naja\nfrom cell_tables import INVERTER\n\n\n"
            "def constructPrimitives(lib):\n"
            "    cell = naja.SNLDesign.createPrimitive(lib, 'NOT')\n"
            "    naja.SNLScalarTerm.create(\n"
            "        cell, naja.SNLTerm.Direction.Input, 'A')\n"
            "    naja.SNLScalarTerm.create(\n"
            "        cell, naja.SNLTerm.Direction.Output, 'Y')\n"
            "    cell.setTruthTable(INVERTER)\n",
        )
        liberty = self._file("buf.lib", liberty_cell("BUF", "A"))
        netlist_text = (
            "module top(input a, output y); wire n, m;\n"
            "  BUF u0(.A(a), .Y(n)); NOT u1(.A(n), .Y(m));\n"
            "  {last} u2(.A(m), .Y(y));\nendmodule\n"
        )
        search_path = list(sys.path)
        flat = load_design(self._file("wire.v", WIRE))
        # The file is read again for each design, also in one process.
        for last, status in (("NOT", EQUIVALENT), ("BUF", DIFFERENT)):
            mapped = load_design(
                self._file(f"{last}.v", netlist_text.format(last=last)),
                liberty=liberty,
                primitives=cells,
            )
            self.assertEqual(status, self._status(mapped, flat))
        self.assertNotIn("naja", sys.modules)
        self.assertEqual(search_path, sys.path)

    def test_a_primitive_file_that_cannot_be_used(self):
        design = self._file("wire.v", WIRE)
        with self.assertRaisesRegex(FileNotFoundError, "missing.py"):
            load_design(design, primitives=self.root / "missing.py")
        no_cells = self._file("no_cells.py", "import naja\n")
        other = object()
        sys.modules["naja"] = other
        try:
            with self.assertRaisesRegex(RuntimeError, "constructPrimitives"):
                load_design(design, primitives=no_cells)
            self.assertIs(other, sys.modules["naja"])
        finally:
            del sys.modules["naja"]

    def test_rtl_sources(self):
        leaf = self._file("and2.sv", AND_LEAF)
        tops = self._file("tops.sv", AND_RTL)
        other = load_design(
            self._file("other.v", AND_OTHER), format="systemverilog"
        )
        first = load_design([leaf, tops], top="first")
        second = load_design(
            [leaf, tops], top="second", format=DesignFormat.SYSTEMVERILOG
        )
        swapped = load_design([leaf, tops], top="first", defines=["SWAP"])
        # A backslash is an escape character in a file list.
        listed = load_design(
            flist=self._file(
                "files.f", f"{leaf.as_posix()}\n{tops.as_posix()}\n"
            ),
            top="first",
        )
        self.assertEqual("first", first.najaeda_design.getName())
        self.assertEqual("second", second.najaeda_design.getName())
        self.assertEqual(EQUIVALENT, self._status(first, other))
        self.assertEqual(DIFFERENT, self._status(second, other))
        self.assertEqual(DIFFERENT, self._status(swapped, other))
        self.assertEqual(EQUIVALENT, self._status(listed, other))

    def test_an_output_without_a_known_start_is_not_proved(self):
        # The designs differ in `r`, which has no reset and no start value, so
        # `y` is always X. The register behind `w` starts at 0.
        def load(name, value):
            source = self._file(
                name,
                "module top(input clk, input d, output y, output w);\n"
                "  reg r;\n"
                "  reg loaded = 0;\n"
                "  always @(posedge clk) begin\n"
                f"    r <= r ^ {value};\n"
                "    loaded <= d;\n"
                "  end\n"
                "  assign y = r;\n"
                "  assign w = loaded;\n"
                "endmodule\n",
            )
            return load_design(source, format="systemverilog")

        result = verify_designs(
            load("one.sv", "d"),
            load("two.sv", "~d"),
            options=VerificationOptions(
                mode=VerificationMode.SEC, max_k=2, log_file=self.root / "sec.log"
            ),
        )

        self.assertEqual(VerificationStatus.PARTIALLY_PROVED, result.status)
        self.assertEqual(("y[0]",), result.unproven_outputs)
        self.assertIn("1 of 2 outputs not proved", result.reason)
        log = (self.root / "sec.log").read_text(encoding="utf-8")
        self.assertIn("SEC: 1 of 2 outputs not proved", log)

    def test_the_search_after_the_reset_takes_a_query_limit(self):
        # Nothing resets `data`, so `q` is not proved. The designs differ
        # fifteen cycles after the reset.
        def load(name, shown):
            source = self._file(
                name,
                "module top(input clk, input rst, input d, output q);\n"
                "  reg data;\n"
                "  reg [3:0] count;\n"
                "  always @(posedge clk) begin\n"
                "    data <= d;\n"
                "    count <= rst ? 4'd0 : count + 4'd1;\n"
                "  end\n"
                f"  assign q = {shown};\n"
                "endmodule\n",
            )
            return load_design(source, format="systemverilog")

        plain = load("plain.sv", "data")
        late = load("late.sv", "data ^ (&count)")
        for limit, status in (
            (None, VerificationStatus.DIFFERENT),
            (0, VerificationStatus.DIFFERENT),
            (1, VerificationStatus.INCONCLUSIVE),
        ):
            with self.subTest(limit=limit):
                result = verify_designs(
                    plain,
                    late,
                    options=VerificationOptions(
                        mode=VerificationMode.SEC,
                        max_k=64,
                        sec_reset_cycles=1,
                        sec_reset_ports=[("rst", True)],
                        sec_reset_search_query_limit=limit,
                        log_file=self.root / "limit.log",
                    ),
                )
                self.assertEqual(status, result.status)

    def test_the_memory_bit_limit_is_an_option(self):
        designs = [
            load_design(
                self._file(
                    name,
                    "module top(input wire clk, input wire rst, input wire we,\n"
                    "           input wire [1:0] a, input wire [1:0] d,\n"
                    "           output wire [1:0] q);\n"
                    "  logic [1:0] m [0:3];\n"
                    "  always_ff @(posedge clk)\n"
                    "    if (rst) for (int i = 0; i < 4; i++) m[i] <= 2'd0;\n"
                    f"    else if (we) m[a] <= {data};\n"
                    "  assign q = m[a];\n"
                    "endmodule\n",
                ),
                format="systemverilog",
            )
            for name, data in (("plain.sv", "d"), ("twice.sv", "~(~d)"))
        ]
        for limit, status, skipped in (
            (None, VerificationStatus.EQUIVALENT, 0),
            (0, VerificationStatus.EQUIVALENT, 0),
            (8, VerificationStatus.EQUIVALENT, 0),
            (7, VerificationStatus.UNSUPPORTED, 2),
        ):
            with self.subTest(limit=limit):
                result = verify_designs(
                    *designs,
                    options=VerificationOptions(
                        mode=VerificationMode.SEC,
                        sec_reset_cycles=1,
                        sec_reset_ports=[("rst", True)],
                        sec_memory_bit_limit=limit,
                        log_file=self.root / "memory.log",
                    ),
                )
                self.assertEqual(status, result.status)
                self.assertEqual(skipped, len(result.skipped_observed_outputs))
                for output in result.skipped_observed_outputs:
                    self.assertIn("8 bits is over the limit of 7 bits", output)

    def test_the_outputs_can_be_compared_at_the_rising_edge_alone(self):
        ports = "module top(input wire clk, input wire d, output wire y);\n"
        register = "  logic p = 1'b0;\n  always_ff @(posedge clk) p <= d;\n"
        plain = load_design(
            self._file("plain.sv", ports + register + "  assign y = p;\nendmodule\n"),
            format="systemverilog",
        )
        half = load_design(
            self._file(
                "half.sv",
                ports + register + "  logic q = 1'b0;\n"
                "  always_ff @(negedge clk) q <= p;\n  assign y = q;\nendmodule\n",
            ),
            format="systemverilog",
        )
        for clock, status in (
            (None, VerificationStatus.DIFFERENT),
            ("clk", VerificationStatus.EQUIVALENT),
            ("d", VerificationStatus.UNSUPPORTED),
        ):
            with self.subTest(clock=clock):
                result = verify_designs(
                    plain,
                    half,
                    options=VerificationOptions(
                        mode=VerificationMode.SEC,
                        sec_compare_at_rising_edge=clock,
                        log_file=self.root / "edge.log",
                    ),
                )
                self.assertEqual(status, result.status)

    def test_other_keywords_reach_the_loader(self):
        report = self.root / "named_report.log"
        load_design(
            self._file("other.sv", AND_OTHER), diagnostics_report_path=report
        )
        self.assertTrue(report.is_file())
        with self.assertRaises(TypeError):
            load_design(self._file("wire.v", WIRE), not_an_option=True)

    def test_a_named_reset_clock_has_to_be_a_clock(self):
        ports = (
            "module top(input wire clk, input wire test, input wire rst,\n"
            "           output logic y);\n"
        )
        sources = [
            self._file(
                "gated.sv",
                ports + "  logic r;\n"
                "  always_ff @(posedge clk) if (test & rst) r <= 1'b0;\n"
                "  assign y = r;\nendmodule\n",
            ),
            self._file("zero.sv", ports + "  assign y = 1'b0;\nendmodule\n"),
        ]
        for clocks in (["clk"], ["clk", "test"]):
            with self.subTest(clocks=clocks):
                result = verify_designs(
                    load_design(sources[0]),
                    load_design(sources[1]),
                    options=VerificationOptions(
                        mode=VerificationMode.SEC,
                        max_k=2,
                        sec_reset_cycles=1,
                        sec_reset_ports=[("rst", True)],
                        sec_reset_clocks=clocks,
                        log_file=self.root / "clocks.log",
                    ),
                )
                is_rejected = result.status == VerificationStatus.UNSUPPORTED
                self.assertEqual("test" in clocks, is_rejected)
                if is_rejected:
                    self.assertIn(
                        "reset clock `test` is not a clock of either design. "
                        "Clocks found: clk[0].",
                        result.reason,
                    )

    def test_properties_are_kept_on_request(self):
        source = self._file(
            "checked.sv",
            "module top(input wire clk, input wire rst, output logic q);\n"
            "  always_ff @(posedge clk) q <= q & ~rst;\n"
            "  a_low: assert property (\n"
            "      @(posedge clk) disable iff (rst) !q);\n"
            "endmodule\n",
        )
        result = check_properties(
            load_design(source, properties=True),
            options=PropertyCheckOptions(
                sec_reset_cycles=1, sec_reset_ports=[("rst", True)]
            ),
        )
        self.assertEqual(
            [("a_low", PropertyStatus.PROVED)],
            [(item.name, item.status) for item in result.properties],
        )
        plain = check_properties(load_design(source))
        self.assertEqual(VerificationStatus.UNSUPPORTED, plain.status)
        self.assertEqual("no properties found", plain.reason)

    def test_properties_need_rtl(self):
        with self.assertRaises(ValueError):
            load_design(self._file("wire.v", WIRE), properties=True)

    def test_vhdl_sources(self):
        gate = self._file(
            "gate.vhd",
            "entity gate is\n  port (a, b : in bit; y : out bit);\n"
            "end entity;\n\narchitecture rtl of gate is\nbegin\n"
            "  y <= a and b;\nend architecture;\n",
        )
        first = self._file(
            "first.vhd",
            "entity first is\n  port (a, b : in bit; y : out bit);\n"
            "end entity;\n\narchitecture rtl of first is\nbegin\n"
            "  u : entity work.gate port map (a => a, b => b, y => y);\n"
            "end architecture;\n",
        )
        other = load_design(
            self._file("other.v", AND_OTHER), format="systemverilog"
        )
        design = load_design([first, gate])
        named = load_design([gate, first], top="first")
        self.assertEqual("first", design.najaeda_design.getName())
        self.assertEqual(EQUIVALENT, self._status(design, named))
        self.assertEqual(EQUIVALENT, self._status(design, other))

    def test_a_snapshot_folder(self):
        inverter = self._file("inverter.lib", liberty_cell("INV", "!A"))
        mapped = self._file(
            "mapped.v",
            "module top(input a, output y); wire n;\n"
            "  INV u1(.A(a), .Y(n)); INV u2(.A(n), .Y(y));\nendmodule\n",
        )
        folder = self.root / "snapshot"
        load_design(mapped, liberty=inverter)
        netlist.dump_naja_if(str(folder))
        netlist.reset()

        design = load_design(folder, liberty=inverter)
        flat = load_design(self._file("wire.v", WIRE))
        self.assertEqual("top", design.najaeda_design.getName())
        self.assertEqual(EQUIVALENT, self._status(design, flat))
        with self.assertRaises(ValueError):
            load_design([folder, folder])

    def test_the_top_of_a_netlist_is_chosen_by_name(self):
        roots = self._file("roots.v", TWO_ROOTS)
        self.assertEqual(
            "second", load_design(roots, top="second").najaeda_design.getName()
        )
        inner = load_design(
            [self._file("hierarchy.v", HIERARCHY), self._file("leaf.v", LEAF)],
            top="leaf",
        )
        self.assertEqual("leaf", inner.najaeda_design.getName())
        with self.assertRaises(RuntimeError):
            load_design(roots)
        with self.assertRaises(ValueError):
            load_design(roots, top="third")
        self.assertEqual(2, self._databases())

    def test_the_format_must_be_known(self):
        wire = self._file("wire.v", WIRE)
        for arguments in (
            {"files": self._file("notes.txt", "")},
            {"files": [wire, self._file("other.sv", AND_OTHER)]},
            {"files": wire, "format": "edif"},
            {},
        ):
            with self.subTest(arguments=arguments):
                with self.assertRaises(ValueError):
                    load_design(**arguments)
        with self.assertRaises(TypeError):
            load_design(42)

    def test_a_failed_load_leaves_no_design(self):
        kept = load_design(self._file("wire.v", WIRE))
        with self.assertRaises(FileNotFoundError):
            load_design(self.root / "absent.v")
        with self.assertRaises(ValueError):
            load_design(self._file("roots.v", TWO_ROOTS), top="third")
        self.assertEqual(1, self._databases())
        again = load_design(self.root / "wire.v")
        self.assertEqual(EQUIVALENT, self._status(kept, again))

    def test_a_failed_first_load_can_be_followed_by_another(self):
        with self.assertRaises(FileNotFoundError):
            load_design(self.root / "absent.v")
        design = load_design(self._file("wire.v", WIRE))
        self.assertEqual("top", design.najaeda_design.getName())


if __name__ == "__main__":
    unittest.main()
