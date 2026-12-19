# kepler-formal

[![codecov](https://codecov.io/gh/keplertech/kepler-formal/branch/main/graph/badge.svg?token=59ZKZ74HFP)](https://codecov.io/gh/keplertech/kepler-formal)

Kepler-Formal is a formal verification tool for digital designs, with three
modes:

| Mode | Proves | Inputs |
| --- | --- | --- |
| [LEC](#lec) (default) | Two netlists with the same registers compute the same logic | Verilog netlists with Liberty libraries, Naja IF |
| [SEC](#sec) | Two designs give the same outputs over time | RTL or netlists: Verilog, SystemVerilog, VHDL, Naja IF, Python |
| [FPV](#fpv-under-development), under development | The `assert`, `assume` and `cover` statements of one design | SystemVerilog |

The [Naja interchange format](https://github.com/najaeda/naja-if) is meant for
designs edited with [najaeda](https://pypi.org/project/najaeda/): its stable
indices let a run check only the edited scopes.

### Acknowledgement

[<img src="https://nlnet.nl/logo/banner.png" width=100>](https://nlnet.nl/project/Naja)
[<img src="https://nlnet.nl/image/logos/NGI0Entrust_tag.svg" width=100>](https://nlnet.nl/project/Naja)

This project is supported and funded by NLNet through the [NGI0 Entrust](https://nlnet.nl/entrust) Fund.

## Install

Command line, with [Nix](https://nixos.org/download/) 2.35+ (`nix-command`
and `flakes` enabled) and the `keplertech` binary cache. On NixOS, run
`sudo nixos-rebuild switch` between the two commands.

```bash
nix run nixpkgs#cachix -- use keplertech
nix profile install 'git+https://github.com/keplertech/kepler-formal?ref=main&submodules=1#kepler-formal'
```

Python package, for Python 3.10 to 3.15 on Linux x86_64/aarch64, macOS arm64
and Windows AMD64. It does not install the command; see [Python](#python).

```bash
python -m pip install kepler-formal
```

From source with CMake:

```bash
# Dependencies on Ubuntu
sudo apt-get install g++ libboost-dev python3.9-dev capnproto libcapnp-dev libtbb-dev pkg-config bison flex doxygen libspdlog-dev libfmt-dev libboost-iostreams-dev zlib1g-dev
# Dependencies on macOS, with Homebrew's flex and bison first on PATH
brew install cmake doxygen capnp tbb bison flex boost spdlog zlib
export PATH="/opt/homebrew/opt/flex/bin:/opt/homebrew/opt/bison/bin:$PATH"

git clone --recurse-submodules https://github.com/keplertech/kepler-formal.git
mkdir kepler-formal/build && cd kepler-formal/build
cmake .. -DCMAKE_BUILD_TYPE=Release
make
```

Or with Bazel, which needs no host packages on Linux:
`bazelisk build //src/bin:kepler-formal`, and
`bazelisk run -c opt //:install -- <prefix>` to install. See
[docs/bcr-roadmap.md](docs/bcr-roadmap.md).

## LEC

Compares the logic between the registers of two netlists. The registers,
hierarchical instances and top ports must keep their names; a mismatch stops
the run unless `--allow-boundary-mismatch` is given.

```bash
kepler-formal -verilog design1.v design2.v cells.lib
```

## SEC

Compares the outputs of two designs over time, RTL or netlist in any
combination. Internal names may differ; top port names must match.

```bash
kepler-formal -sv -v sec design1.sv design2.sv
kepler-formal -v sec --design1_format sv --design2_format verilog \
  --design1 rtl.sv --design2 netlist.v --liberty cells.lib
```

Exit code: `0` proved, `1` partially proved, `2` inconclusive, `3`
counterexample. A counterexample is written to `kepler_formal_results/cex/`
as a waveform of both designs, with a testbench that replays it. Engines,
encodings, reset options and result files are in
[docs/sec-flags-spec.md](docs/sec-flags-spec.md); see also
[VHDL](docs/vhdl/README.md) (experimental),
[designs built in Python](docs/python-design-input.md),
[latches](docs/sec-latch-support.md) and
[word-level primitives](docs/sec-primitive-expansion.md).

## FPV (under development)

Proves the `assert`, `assume` and `cover` statements of one SystemVerilog
design:

```bash
kepler-formal -sv -v fpv --sec-reset-cycles 1 --sec-reset-port rst=1 counter.sv
```

Each property ends `proved`, `failed` with a trace, `covered`, `unreachable`,
`assumed`, `inconclusive` or `unsupported`; a property outside the supported
subset is never counted as proved. Exit code: `0` all proved or covered, `3`
a failed assertion or an unreachable cover, `1` or `2` results left open.
Each failed assertion gets a waveform, a testbench and a `debug.sh` that
replays it in [Verilator](https://verilator.org), in `kepler_formal_results/`.

Not supported yet: more than one clock, unknown (`x`) values, local
variables, some liveness forms, YAML configuration. Details are in
[docs/property-checking.md](docs/property-checking.md) and
[docs/property-forms.md](docs/property-forms.md).

## Python

The package runs the same checks on designs loaded in Python:

```python
from kepler_formal import load_design, verify_designs

reference = load_design("design1.v", liberty=["cells.lib"])
implementation = load_design("design2.v", liberty=["cells.lib"])
result = verify_designs(reference, implementation)
print(result.status, result.reason)
```

`check_properties()` runs FPV. See [docs/python-api.md](docs/python-api.md).

## YAML configuration

For LEC and SEC, a YAML file can replace the command line:

```bash
kepler-formal --config run.yaml
```

```yaml
format: verilog
verification: lec           # Optional: lec by default, or sec
input_paths:
  - [design0_part1.v, design0_part2.v] # design 0
  - [design1_part1.v, design1_part2.v] # design 1
liberty_files:
  - library_file0.lib
  - library_file1.lib
py_tech_files:
  - primitives.py             # Optional: Python tech loaders are YAML-only
verilog_preprocessing: true   # Optional: enables Verilog preprocessor
```

## Options

Every flag and YAML key is listed in [docs/flags-spec.md](docs/flags-spec.md).
Custom cells can be described in Python:
[docs/python-primitives.md](docs/python-primitives.md) and the
[Xilinx example](examples/xilinx). More [examples](examples).

## License

Except where otherwise noted, Kepler Formal is licensed under the
[Apache License, Version 2.0](LICENSE.rst). Third-party components and example
inputs retain their respective licenses and notices.

## Contact

contact@keplertech.io
