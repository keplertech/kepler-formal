#!/usr/bin/env python3
# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0
"""Property-checking regression on open-source designs.

A project is a public repository at a pinned commit, described in
``regress/fpv/<project>.json``. A target is one module of it, checked alone
with the assertions it contains. Its inputs are free, so an assertion that
relies on the rest of the design is expected to fail: the recorded verdicts
describe the checker, not the design.

The verdict of every property is compared with ``regress/fpv/<project>.expected``.
``--update`` rewrites that file from the run.
"""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent / "fpv"
# The recorded files carry the two header lines of this script.
HEADER = "".join(Path(__file__).read_text().splitlines(keepends=True)[1:3])


def git(checkout, *arguments):
    subprocess.run(["git", "-C", str(checkout), *arguments], check=True)


def fetch(project, checkout):
    """Check out the pinned commit, only the listed folders when there are some."""
    head = subprocess.run(
        ["git", "-C", str(checkout), "rev-parse", "HEAD"],
        capture_output=True, text=True, check=False,
    )
    if head.returncode == 0 and head.stdout.strip() == project["commit"]:
        return
    if not (checkout / ".git").exists():
        checkout.mkdir(parents=True, exist_ok=True)
        git(checkout, "init", "-q")
        git(checkout, "remote", "add", "origin", project["repository"])
    if project.get("sparse"):
        git(checkout, "sparse-checkout", "set", *project["sparse"])
    git(checkout, "fetch", "-q", "--depth", "1", "--filter=blob:none",
        "origin", project["commit"])
    git(checkout, "checkout", "-q", "FETCH_HEAD")


def file_list(entries, checkout):
    """Return the lines of a file list, with the paths of this checkout.

    A path may be a pattern: it stands for its files in order of name, without
    those already listed and those of the entries that start with "!".
    """
    root = checkout.resolve()
    left_out = {path for entry in entries if entry.startswith("!")
                for path in root.glob(entry[1:])}
    lines = []
    for entry in entries:
        if entry.startswith("+incdir+"):
            lines.append("+incdir+" + (root / entry[len("+incdir+"):]).as_posix())
        elif entry.startswith(("+", "-")):
            lines.append(entry)
        elif not entry.startswith("!"):
            paths = sorted(root.glob(entry))
            if not paths:
                sys.exit(f"no file for {entry} in {root}")
            for path in paths:
                if path not in left_out and path.as_posix() not in lines:
                    lines.append(path.as_posix())
    return lines


def targets_of(project):
    """Return the top, the bind top if any, the options and the file-list lines
    of its own of every target. A target is its top unless it names another
    one: one top can be checked with two settings."""
    targets = {}
    for entry in project["targets"]:
        if isinstance(entry, str):
            entry = {"name": entry}
        targets[entry["name"]] = (entry.get("top", entry["name"]),
                                  entry.get("bind_top"),
                                  entry.get("options", project.get("options", [])),
                                  entry.get("files", []))
    return targets


def check(binary, target, bind_top, options, lines, folder, timeout):
    """Run one target. Return its verdicts, or the reason there are none."""
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "tmp").mkdir(exist_ok=True)
    results = folder / "out" / "results.json"
    results.unlink(missing_ok=True)
    if bind_top:
        lines = [f"--top {target}", f"--top {bind_top}", *lines]
    (folder / "files.f").write_text("\n".join(lines) + "\n")
    command = [str(binary), "-sv", "-v", "fpv", "--top", target,
               "-f", str(folder / "files.f"), "--output-dir", str(folder / "out"),
               *options]
    with open(folder / "regress.log", "w") as log:
        try:
            status = subprocess.run(
                command, cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                env=dict(os.environ, TMPDIR=str(folder / "tmp")),
                timeout=timeout, check=False,
            ).returncode
        except subprocess.TimeoutExpired:
            return None, f"no result after {timeout} seconds"
    if not results.exists():
        return None, f"no result file, exit code {status}"
    verdicts = {}
    for entry in json.loads(results.read_text())["properties"]:
        if entry["name"] in verdicts:
            return None, f"two properties are named {entry['name']}"
        vacuously = " vacuously" if entry.get("vacuous") else ""
        verdicts[entry["name"]] = (entry["kind"], entry["status"] + vacuously)
    return verdicts, None


def read_expected(path):
    expected = {}
    if path.exists():
        for line in path.read_text().splitlines():
            if line and not line.startswith("#"):
                target, name, kind, status = line.split("\t")
                expected.setdefault(target, {})[name] = (kind, status)
    return expected


def write_expected(path, found):
    lines = [HEADER.rstrip("\n"), "# target\tproperty\tkind\tverdict"]
    for target in sorted(found):
        for name in sorted(found[target]):
            lines.append("\t".join((target, name, *found[target][name])))
    path.write_text("\n".join(lines) + "\n")


def differences(target, expected, verdicts):
    lines = []
    for name in sorted(set(expected) | set(verdicts)):
        before, after = expected.get(name), verdicts.get(name)
        if before != after:
            lines.append("{}: {}: {} -> {}".format(
                target, name,
                " ".join(before) if before else "absent",
                " ".join(after) if after else "absent"))
    return lines


def run_project(name, arguments):
    project = json.loads((HERE / f"{name}.json").read_text())
    work = arguments.work_dir.resolve() / name
    checkout = arguments.source or work / "source"
    if not arguments.source:
        fetch(project, checkout)
    lines, targets = file_list(project["file_list"], checkout), targets_of(project)

    expected_path = HERE / f"{name}.expected"
    expected = read_expected(expected_path)
    found, failures, problems, summary = {}, [], [], []
    for target, (top, bind_top, options, files) in targets.items():
        verdicts, reason = check(arguments.kepler_formal.resolve(), top,
                                 bind_top, options,
                                 lines + file_list(files, checkout),
                                 work / target, arguments.timeout)
        if verdicts is None:
            failures.append(f"{target}: {reason}")
            summary.append(f"| {name} | {target} | | {reason} |")
            continue
        found[target] = verdicts
        changed = differences(target, expected.get(target, {}), verdicts)
        problems.extend(changed)
        counts = {}
        for _, status in verdicts.values():
            counts[status] = counts.get(status, 0) + 1
        text = ", ".join(f"{counts[status]} {status}" for status in sorted(counts))
        print(f"{name}/{target}: {text}")
        summary.append(f"| {name} | {target} | {text} | {len(changed)} |")
    for target in sorted(set(expected) - set(targets)):
        problems.append(f"{target}: recorded but not in the target list")

    if arguments.update:
        write_expected(expected_path, found)
        print(f"{name}: verdicts recorded in {expected_path}")
        return failures, summary
    return failures + problems, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("projects", nargs="+", help="names of files in regress/fpv")
    parser.add_argument("--kepler-formal", type=Path, required=True,
                        help="the kepler-formal program")
    parser.add_argument("--work-dir", type=Path, default=Path("build/fpv-regress"))
    parser.add_argument("--source", type=Path,
                        help="an existing checkout, for one project")
    parser.add_argument("--timeout", type=int, default=900,
                        help="seconds allowed for one target")
    parser.add_argument("--update", action="store_true",
                        help="rewrite the recorded verdicts from this run")
    arguments = parser.parse_args()
    if arguments.source and len(arguments.projects) != 1:
        parser.error("--source goes with one project")
    if not arguments.kepler_formal.is_file():
        parser.error(f"no program at {arguments.kepler_formal}")

    problems, summary = [], []
    for name in arguments.projects:
        found, lines = run_project(name, arguments)
        problems.extend(f"{name}: {problem}" for problem in found)
        summary.extend(lines)

    report = os.environ.get("GITHUB_STEP_SUMMARY")
    if report:
        with open(report, "a") as out:
            out.write("| Project | Target | Verdicts | Changed |\n| --- | --- | --- | --- |\n")
            out.write("\n".join(summary) + "\n")
    for problem in problems:
        print("CHANGED " + problem)
    if problems:
        print(f"{len(problems)} differences with the recorded verdicts")
        return 1
    if not arguments.update:
        print("all verdicts match the recorded ones")
    return 0


if __name__ == "__main__":
    sys.exit(main())
