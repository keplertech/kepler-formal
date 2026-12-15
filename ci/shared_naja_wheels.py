#!/usr/bin/env python3
# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

"""Build the NajaEDA provider for CI, and repair wheels.

The provider is the NajaEDA wheel built from thirdparty/naja and installed in
the build interpreter only. Repairing a Kepler Formal wheel copies the Naja
libraries of that provider into it: the finished wheel needs no installed
NajaEDA. This helper never publishes either package.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile


def run(*arguments: str, env: dict[str, str] | None = None) -> None:
    subprocess.run(arguments, check=True, env=env)


def provider_files() -> dict[str, Path]:
    distribution = importlib.metadata.distribution("najaeda")
    files: dict[str, Path] = {}
    for item in distribution.files or ():
        path = Path(distribution.locate_file(item)).resolve()
        if path.suffix.lower() in (".dll", ".dylib", ".so") or ".so." in path.name:
            if path.name in files and files[path.name] != path:
                raise RuntimeError(f"Ambiguous provider library: {path.name}")
            files[path.name] = path
    if not files:
        raise RuntimeError("NajaEDA provider contains no native libraries")
    return files


def repair(wheel: Path, destination: Path, *, provider: bool = False) -> None:
    repair_external(wheel, destination, {} if provider else provider_files())


def repair_external(wheel: Path, destination: Path, dependencies: dict[str, Path]) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    system = platform.system()
    # `dependencies` are the provider's libraries, to copy into a Kepler Formal
    # wheel: each tool is told where they are. It gives the copies names of
    # their own where another loaded NajaEDA could otherwise be taken for them.
    directories = sorted({str(path.parent) for path in dependencies.values()})
    environment = os.environ.copy()
    if system == "Linux":
        if directories:
            environment["LD_LIBRARY_PATH"] = os.pathsep.join(
                [*directories, *filter(None, [environment.get("LD_LIBRARY_PATH")])])
        run(sys.executable, "-m", "auditwheel", "repair", "--plat",
            "manylinux_2_28_" + platform.machine(), "-w", str(destination),
            str(wheel), env=environment)
    elif system == "Darwin":
        environment["DYLD_LIBRARY_PATH"] = os.pathsep.join(directories)
        run(sys.executable, "-m", "delocate.cmd.delocate_wheel",
            "--require-archs", "arm64", "-w", str(destination), str(wheel),
            env=environment)
    elif system == "Windows":
        command = [sys.executable, "-m", "delvewheel", "repair",
                   "--ignore-existing", "--analyze-existing", "--include-imports",
                   "-w", str(destination)]
        extra = Path(os.environ["USERPROFILE"]) / "vcpkg/installed/x64-windows/bin"
        command += ["--add-path", os.pathsep.join([str(extra), *directories])]
        if not dependencies:
            # Keep the DLL names matching the provider's shipped import libraries.
            command += ["--no-mangle", "naja_*.dll;libnaja_*.dll"]
        run(*command, str(wheel))
    else:
        raise RuntimeError(f"Unsupported wheel platform: {system}")


def build_provider(project: Path) -> None:
    run(sys.executable, "-m", "pip", "install", "scikit-build-core>=0.11.3,<0.12",
        "build", "wheel")
    repair_package = {"Linux": "auditwheel", "Darwin": "delocate",
                      "Windows": "delvewheel"}[platform.system()]
    run(sys.executable, "-m", "pip", "install", repair_package)
    destination = project / ".kepler-provider-wheels"
    with tempfile.TemporaryDirectory(prefix="kepler-naja-wheel-") as temporary:
        environment = os.environ.copy()
        if sys.platform == "win32":
            toolchain = Path(os.environ["USERPROFILE"]) / "vcpkg/scripts/buildsystems/vcpkg.cmake"
            # fmt adds a C++ module target for any recent Clang, and the CMake
            # 3.31 of the windows-2022 image cannot scan modules with clang-cl.
            # Nothing uses that target.
            # NajaEDA's Windows build does not export its SystemVerilog parser,
            # which property checking reads: this file adds it.
            parser_export = project.resolve() / "src/python/KeplerNajaParserExport.cmake"
            environment["CMAKE_ARGS"] = (
                f'-DCMAKE_TOOLCHAIN_FILE="{toolchain.as_posix()}" '
                f'-DCMAKE_PROJECT_naja_INCLUDE="{parser_export.as_posix()}" '
                '-DPREGENERATED_PARSER_SOURCES=ON -DFMT_MODULE=OFF')
        else:
            environment["CMAKE_ARGS"] = (
                environment.get("CMAKE_ARGS", "") + " -DPREGENERATED_PARSER_SOURCES=OFF")
        run(sys.executable, "-m", "pip", "wheel", "--no-build-isolation", "--no-deps",
            "--wheel-dir", temporary, str(project / "thirdparty/naja"), env=environment)
        wheels = list(Path(temporary).glob("najaeda-*.whl"))
        if len(wheels) != 1:
            raise RuntimeError(f"Expected one provider wheel, found {wheels}")
        repair(wheels[0], destination, provider=True)
    install_provider(project)


def install_provider(project: Path) -> None:
    run(sys.executable, "-m", "pip", "install", "--no-index", "--force-reinstall",
        "--find-links", str(project / ".kepler-provider-wheels"), "najaeda")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("build-provider", "repair"))
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--wheel", type=Path)
    parser.add_argument("--dest", type=Path)
    args = parser.parse_args()
    if args.action == "build-provider":
        build_provider(args.project)
    else:
        if args.wheel is None or args.dest is None:
            parser.error("repair requires --wheel and --dest")
        repair(args.wheel, args.dest)


if __name__ == "__main__":
    main()
