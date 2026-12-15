# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

from __future__ import annotations

import importlib.util
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch


SPEC = importlib.util.spec_from_file_location(
    "shared_naja_wheels", Path(__file__).resolve().parents[2] / "ci/shared_naja_wheels.py")
helper = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(helper)


class SharedWheelPackagingTests(unittest.TestCase):
    def test_windows_provider_build_exports_the_parser(self):
        project = Path(__file__).resolve().parents[2]
        with tempfile.TemporaryDirectory() as temporary, \
             patch.object(helper.sys, "platform", "win32"), \
             patch.object(helper.platform, "system", return_value="Windows"), \
             patch.dict(os.environ, {"USERPROFILE": temporary}), \
             patch.object(helper, "run") as run:
            # Nothing runs: the build stops where it looks for its wheel.
            with self.assertRaisesRegex(RuntimeError, "Expected one provider wheel"):
                helper.build_provider(project)
        arguments = run.call_args.kwargs["env"]["CMAKE_ARGS"]
        option = '-DCMAKE_PROJECT_naja_INCLUDE="'
        self.assertIn(option, arguments)
        export = arguments.split(option, 1)[1].split('"', 1)[0]
        self.assertTrue(Path(export).is_file(), export)

    def test_linux_copies_the_provider_closure_including_allocator(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            dependencies = {"libnaja_nl-123.so": root / "najaeda/libnaja_nl-123.so",
                            "libtbb-456.so.12": root / "najaeda.libs/libtbb-456.so.12"}
            with patch.object(helper.platform, "system", return_value="Linux"), \
                 patch.object(helper.platform, "machine", return_value="aarch64"), \
                 patch.object(helper, "run") as run:
                helper.repair_external(root / "input.whl", root / "out", dependencies)
            command = run.call_args.args
            self.assertIn("manylinux_2_28_aarch64", command)
            self.assertNotIn("--exclude", command)
            search = run.call_args.kwargs["env"]["LD_LIBRARY_PATH"].split(os.pathsep)
            for path in dependencies.values():
                self.assertIn(str(path.parent), search)

    def test_macos_copies_the_provider_without_ignoring_missing_libraries(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            with patch.object(helper.platform, "system", return_value="Darwin"), \
                 patch.object(helper, "run") as run:
                helper.repair_external(root / "input.whl", root / "out",
                                       {"libnaja_nl.dylib": root / "najaeda/libnaja_nl.dylib"})
            command = run.call_args.args
            self.assertNotIn("--exclude", command)
            self.assertNotIn("--ignore-missing-dependencies", command)
            self.assertEqual(str(root / "najaeda"),
                             run.call_args.kwargs["env"]["DYLD_LIBRARY_PATH"])

    def test_windows_keeps_provider_import_library_names(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            with patch.object(helper.platform, "system", return_value="Windows"), \
                 patch.dict(os.environ, {"USERPROFILE": str(root)}), \
                 patch.object(helper, "run") as run:
                helper.repair_external(root / "provider.whl", root / "out", {})
            self.assertIn("--no-mangle", run.call_args.args)
            self.assertIn("naja_*.dll;libnaja_*.dll", run.call_args.args)

    def test_windows_consumer_copies_the_provider_under_its_own_names(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            with patch.object(helper.platform, "system", return_value="Windows"), \
                 patch.dict(os.environ, {"USERPROFILE": str(root)}), \
                 patch.object(helper, "run") as run:
                helper.repair_external(root / "consumer.whl", root / "out",
                                       {"naja_nl.dll": root / "najaeda/naja_nl.dll"})
            command = run.call_args.args
            self.assertNotIn("--exclude", command)
            self.assertNotIn("--no-mangle", command)
            self.assertIn(str(root / "najaeda"),
                          command[command.index("--add-path") + 1].split(os.pathsep))


if __name__ == "__main__":
    unittest.main()
