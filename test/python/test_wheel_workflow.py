# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

"""Release dependency and artifact guards without building or publishing wheels."""

from copy import deepcopy
import importlib.util
from pathlib import Path
import unittest


SPEC = importlib.util.spec_from_file_location(
    "check_wheel_matrix", Path(__file__).resolve().parents[2] / "ci/check_wheel_matrix.py"
)
checker = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(checker)


def workflows():
    gate = "github.event_name == 'workflow_dispatch' && inputs.publish"
    rows = [
        {"os": "ubuntu-24.04", "platform": "manylinux_2_28", "arch": "x86_64"},
        {"os": "windows-latest", "platform": "Windows", "arch": "AMD64"},
    ]
    outer = {
        "on": {
            "pull_request": {}, "push": {"branches": ["main"]},
            "workflow_dispatch": {"inputs": {"publish": {"type": "boolean", "default": False}}},
        },
        "jobs": {
            "wheels": {
                "uses": "./.github/workflows/python-wheel-build.yml",
                "needs": "generate-parser",
                "with": {"publish": "${{ " + gate + " }}", "version": "${{ inputs.version }}"},
            },
            "publish": {
                "needs": "wheels",
                "if": gate + " && github.repository == 'keplertech/kepler-formal' && github.ref == 'refs/heads/main'",
                "steps": [
                    {"uses": "actions/download-artifact@v8", "with": {
                        "name": f"kepler-formal-{row['platform']}-{row['arch']}"
                    }} for row in rows
                ],
            },
        },
    }
    reusable = {
        "on": {"workflow_call": {"inputs": {"publish": {"type": "boolean", "default": False}}}},
        "jobs": {"build": {
            "strategy": {"matrix": {"os": [row["os"] for row in rows], "include": rows}},
            "steps": [{"uses": "actions/upload-artifact@v4", "with": {
                "name": "kepler-formal-${{ matrix.platform }}-${{ matrix.arch }}"
            }}],
        }},
    }
    return outer, reusable


class WheelWorkflowTest(unittest.TestCase):
    def setUp(self):
        self.outer, self.reusable = workflows()

    def check(self):
        return checker.check_release_jobs(self.outer, self.reusable)

    def test_release_gate_accepts_both_yaml_event_key_forms(self):
        expected = {
            "kepler-formal-manylinux_2_28-x86_64",
            "kepler-formal-Windows-AMD64",
        }
        self.assertEqual(expected, self.check())
        for workflow in (self.outer, self.reusable):
            workflow[True] = workflow.pop("on")
        self.assertEqual(expected, self.check())

    def test_publication_awaits_the_wheel_tests(self):
        for needs in ("generate-parser", [], ["generate-parser", "wheels"]):
            with self.subTest(needs=needs):
                outer = deepcopy(self.outer)
                outer["jobs"]["publish"]["needs"] = needs
                with self.assertRaisesRegex(RuntimeError, "await the wheel tests"):
                    checker.check_release_jobs(outer, self.reusable)

    def test_default_regression_requires_pull_requests_main_and_unconditional_job(self):
        for missing in ("pull_request", "main", "unconditional"):
            with self.subTest(missing=missing):
                outer = deepcopy(self.outer)
                if missing == "pull_request":
                    del outer["on"]["pull_request"]
                elif missing == "main":
                    outer["on"]["push"] = {"tags": ["v*"]}
                else:
                    outer["jobs"]["wheels"]["if"] = "inputs.publish"
                with self.assertRaisesRegex(RuntimeError, "Wheel regression"):
                    checker.check_release_jobs(outer, self.reusable)

    def test_release_validation_requires_explicit_release_dispatch(self):
        for gate in ("", "inputs.publish", "github.event_name == 'workflow_dispatch'", "always()", True):
            with self.subTest(gate=gate):
                self.outer["jobs"]["wheels"]["with"]["publish"] = gate
                with self.assertRaisesRegex(RuntimeError, "Only publish=true"):
                    self.check()

    def test_failures_of_wheel_tests_cannot_be_ignored(self):
        self.outer["jobs"]["publish"]["if"] = "always() && " + self.outer["jobs"]["publish"]["if"]
        with self.assertRaisesRegex(RuntimeError, "successful release dispatch"):
            self.check()
        self.outer, self.reusable = workflows()
        self.reusable["jobs"]["build"]["continue-on-error"] = True
        with self.assertRaisesRegex(RuntimeError, "matrix must succeed"):
            self.check()

    def test_only_complete_artifacts_are_uploaded(self):
        downloads = self.outer["jobs"]["publish"]["steps"]
        downloads[0]["with"]["name"] = downloads[0]["with"]["name"].replace("kepler-formal", "other")
        with self.assertRaisesRegex(RuntimeError, "download every wheel"):
            self.check()
        self.outer, self.reusable = workflows()
        self.outer["jobs"]["publish"]["steps"].pop()
        with self.assertRaisesRegex(RuntimeError, "download every wheel"):
            self.check()
        self.outer, self.reusable = workflows()
        self.reusable["jobs"]["build"]["steps"][0]["with"]["name"] = "kepler-formal-${{ matrix.platform }}"
        with self.assertRaisesRegex(RuntimeError, "distinguish platforms"):
            self.check()


if __name__ == "__main__":
    unittest.main()
