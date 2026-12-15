#!/usr/bin/env python3
# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

"""Validate a release request.

No build, upload, or version bump is performed. Uses only the standard
library, including on Python 3.10.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import re


VERSION_PATTERN = r'KEPLER_VERSION\s*\{\s*"(?P<value>[0-9]+\.[0-9]+\.[0-9]+)"'


def read_version(project: Path) -> str:
    """Read the same source and regex used by pyproject's version provider."""
    source = project / "src/bin/KeplerVersion.h.in"
    matches = list(re.finditer(VERSION_PATTERN, source.read_text(encoding="utf-8")))
    if len(matches) != 1:
        raise ValueError(f"Expected one package version in {source}")
    return matches[0].group("value")


def _section(text: str, name: str) -> re.Match[str]:
    # Match only the checked-in TOML sections we edit. Other metadata,
    # comments, and multiline platform commands are preserved verbatim.
    pattern = rf"(?ms)^\[{re.escape(name)}\][ \t]*\n(?P<body>.*?)(?=^\[|\Z)"
    matches = list(re.finditer(pattern, text))
    if len(matches) != 1:
        raise ValueError(f"Expected one [{name}] section in pyproject.toml")
    return matches[0]


def validate_release(project: Path, *, repository: str, ref: str,
                     confirmed_version: str) -> str:
    if repository != "keplertech/kepler-formal" or ref != "refs/heads/main":
        raise ValueError("PyPI publishing is only allowed from keplertech/kepler-formal main")
    metadata = (project / "pyproject.toml").read_text(encoding="utf-8")
    for section in ("build-system", "project"):
        if re.search(r'["\']najaeda\b', _section(metadata, section).group("body")):
            raise ValueError("The package carries its own NajaEDA and must not require one")
    version = read_version(project)
    if confirmed_version != version:
        raise ValueError(f"To publish, confirm version {version} in the workflow's version input")
    return version


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--version", default=os.environ.get("RELEASE_VERSION", ""))
    args = parser.parse_args()
    try:
        version = validate_release(
            args.project, repository=os.environ.get("GITHUB_REPOSITORY", ""),
            ref=os.environ.get("GITHUB_REF", ""), confirmed_version=args.version,
        )
    except (ValueError, OSError) as error:
        parser.exit(1, f"{error}\n")
    summary = f"Release request: kepler-formal {version} from {os.environ.get('GITHUB_SHA', 'unknown')}\n"
    print(summary, end="")
    if path := os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(path, "a", encoding="utf-8") as output:
            output.write(summary)


if __name__ == "__main__":
    main()
