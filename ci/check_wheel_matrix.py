#!/usr/bin/env python3
# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

"""Check configured wheel IDs against vendored NajaEDA, without building wheels.

CI-only dependencies: cibuildwheel (the workflow's version) and PyYAML.
"""

from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys


def _conditions(expression: str) -> set[str]:
    """Accept only the simple conjunctions used by this release workflow."""
    expression = expression.strip()
    if expression.startswith("${{") and expression.endswith("}}"):
        expression = expression[3:-2].strip()
    return {part.strip() for part in expression.split("&&")}


def check_release_jobs(workflow: dict, build_workflow: dict) -> set[str]:
    """A release publishes the wheels that every run builds and tests."""
    events = workflow.get("on", workflow.get(True, {}))  # PyYAML's YAML 1.1 'on'.
    inputs = events["workflow_dispatch"]["inputs"]
    if (inputs["publish"].get("type") != "boolean"
            or inputs["publish"].get("default", False) is not False):
        raise RuntimeError("The boolean publish input must control publication")
    if "pull_request" not in events or "main" not in events.get("push", {}).get("branches", []):
        raise RuntimeError("Wheel regression must run on pull requests and main pushes")
    jobs = workflow["jobs"]
    caller = jobs["wheels"]
    if (caller.get("uses") != "./.github/workflows/python-wheel-build.yml"
            or "strategy" in caller or caller.get("if")
            or caller.get("needs") not in ("generate-parser", ["generate-parser"])):
        raise RuntimeError("Wheel regression must run by default through the shared wheel build")
    release_gate = {"github.event_name == 'workflow_dispatch'", "inputs.publish"}
    if (_conditions(str(caller.get("with", {}).get("publish", ""))) != release_gate
            or caller["with"].get("version") != "${{ inputs.version }}"):
        raise RuntimeError("Only publish=true dispatches may validate a release request")
    reusable_events = build_workflow.get("on", build_workflow.get(True, {}))
    publish_input = reusable_events["workflow_call"]["inputs"]["publish"]
    if publish_input.get("type") != "boolean" or publish_input.get("default", False) is not False:
        raise RuntimeError("The shared build must validate a release only on request")
    build = build_workflow["jobs"]["build"]
    matrix = build["strategy"]["matrix"]
    rows = matrix["include"]
    if (set(matrix) != {"os", "include"}
            or sorted(matrix["os"]) != sorted(row["os"] for row in rows)
            or len(set(matrix["os"])) != len(rows)):
        raise RuntimeError("Each OS must have exactly one platform row")
    if build.get("continue-on-error", False) or build.get("if"):
        raise RuntimeError("The complete wheel matrix must succeed before publication")
    uploaded = [
        step["with"]["name"] for step in build["steps"]
        if step.get("uses", "").startswith("actions/upload-artifact@")
    ]
    if uploaded != ["kepler-formal-${{ matrix.platform }}-${{ matrix.arch }}"]:
        raise RuntimeError("Wheel artifacts must distinguish platforms")
    artifacts = {f"kepler-formal-{row['platform']}-{row['arch']}" for row in rows}
    publisher = workflow["jobs"]["publish"]
    downloaded = [
        step["with"]["name"] for step in publisher["steps"]
        if step.get("uses", "").startswith("actions/download-artifact@")
    ]
    if (set(downloaded) != artifacts or len(downloaded) != len(rows)
            or publisher["needs"] not in ("wheels", ["wheels"])):
        raise RuntimeError("Publisher must await the wheel tests and download every wheel")
    # No status override may bypass a failure of the wheel tests.
    if _conditions(publisher["if"]) != release_gate | {
        "github.repository == 'keplertech/kepler-formal'", "github.ref == 'refs/heads/main'",
    }:
        raise RuntimeError("Publication requires a successful release dispatch on upstream main")
    return artifacts


def main() -> None:
    import yaml

    root = Path(__file__).resolve().parents[1]
    workflow = yaml.safe_load(
        (root / ".github/workflows/python-wheels.yml").read_text(encoding="utf-8")
    )
    build_workflow = yaml.safe_load(
        (root / ".github/workflows/python-wheel-build.yml").read_text(encoding="utf-8")
    )
    naja_workflow = yaml.safe_load(
        (root / "thirdparty/naja/.github/workflows/wheels.yml").read_text(
            encoding="utf-8"
        )
    )
    expected = {
        f"cp{row['python']}-{row['platform_id']}"
        for row in naja_workflow["jobs"]["build_wheels"]["strategy"]["matrix"]["include"]
    }
    platforms = {"manylinux_2_28": "linux", "macOS": "macos", "Windows": "windows"}
    # Compare the checked-in configuration, not a caller's local CIBW overrides.
    environment = {key: value for key, value in os.environ.items()
                   if not key.startswith("CIBW_")}
    actual: set[str] = set()
    artifacts = check_release_jobs(workflow, build_workflow)
    for row in build_workflow["jobs"]["build"]["strategy"]["matrix"]["include"]:
        completed = subprocess.run(
            [sys.executable, "-m", "cibuildwheel", "--print-build-identifiers",
             "--platform", platforms[row["platform"]], "--archs", row["arch"]],
            cwd=root, env=environment, check=True, capture_output=True, text=True,
        )
        identifiers = set(completed.stdout.split())
        if not identifiers or actual.intersection(identifiers):
            raise RuntimeError(f"Empty or duplicate wheel selection: {row}")
        actual.update(identifiers)
    if actual != expected:
        raise RuntimeError(
            f"Wheel matrix differs from NajaEDA. Missing: {sorted(expected - actual)}; "
            f"extra: {sorted(actual - expected)}"
        )
    print(f"Wheel matrix matches NajaEDA: {len(actual)} identifiers, {len(artifacts)} platforms.")
    for identifier in sorted(actual):
        print(f"  {identifier}")


if __name__ == "__main__":
    main()
