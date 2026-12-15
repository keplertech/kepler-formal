# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

from __future__ import annotations

import importlib
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import kepler_formal
from kepler_formal import najaeda
from kepler_formal.najaeda import netlist

from kepler_formal import (
    VerificationOptions, VerificationStatus, from_najaeda, verify_designs,
)


def _run_isolated_python(source: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-c", source],
        cwd=Path.cwd(),
        env=os.environ.copy(),
        capture_output=True,
        text=True,
        check=False,
        timeout=30,
    )


class OwnNajaedaTest(unittest.TestCase):
    def test_the_package_carries_its_najaeda(self):
        package = Path(kepler_formal.__file__).resolve().parent
        for name in ("", ".naja", ".netlist", ".primitives.yosys"):
            module = importlib.import_module("kepler_formal.najaeda" + name)
            self.assertTrue(
                Path(module.__file__).resolve().is_relative_to(package),
                module.__file__,
            )
        self.assertIs(netlist.naja, najaeda.naja)

    def test_no_installed_najaeda_is_imported(self):
        completed = _run_isolated_python(
            """
import importlib
import importlib.resources
import sys
import kepler_formal
from kepler_formal.najaeda import instance_visitor, naja, netlist
from kepler_formal.najaeda.primitives import xilinx, yosys

assert netlist.naja is naja
assert yosys.__spec__.name == 'kepler_formal.najaeda.primitives.yosys'
source = importlib.resources.files('kepler_formal.najaeda.primitives')
assert 'def ' in source.joinpath('yosys.py').read_text(encoding='utf-8')
assert importlib.reload(yosys) is yosys
outside = sorted(name for name in sys.modules
                 if name == 'najaeda' or name.startswith('najaeda.'))
assert not outside, outside
"""
        )
        self.assertEqual(
            0,
            completed.returncode,
            f"stdout:\n{completed.stdout}\nstderr:\n{completed.stderr}",
        )


class SharedNajaedaRuntimeTest(unittest.TestCase):
    def setUp(self):
        netlist.reset()
        self.temporary = tempfile.TemporaryDirectory(
            prefix="kepler_formal_shared_najaeda_test_"
        )
        self.root = Path(self.temporary.name)
        self.reference = self.root / "reference.v"
        self.reference.write_text(
            "module top(input a, output y); assign y = a; endmodule\n",
            encoding="utf-8",
        )

    def tearDown(self):
        netlist.reset()
        self.temporary.cleanup()

    def test_najaeda_loads_and_retains_the_editor_netlist(self):
        editor_top = netlist.load_verilog(str(self.reference))
        reference = from_najaeda(editor_top)
        candidate = reference.najaeda_design.clone("candidate")
        universe = najaeda.naja.NLUniverse.get()
        universe.setTopDesign(candidate)

        result = verify_designs(
            reference,
            candidate,
            options=VerificationOptions(log_file=self.root / "editor.log"),
        )

        self.assertEqual(VerificationStatus.EQUIVALENT, result.status)
        self.assertIs(najaeda.naja.NLUniverse.get(), universe)
        self.assertIs(universe.getTopDesign(), candidate)
        self.assertEqual("top", reference.najaeda_design.getName())
        self.assertEqual("candidate", candidate.getName())


if __name__ == "__main__":
    unittest.main()
