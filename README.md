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

For technology library, the tool supports the Liberty format while custom cells can be described in Python:
[docs/python-primitives.md](docs/python-primitives.md) and the
[Xilinx example](examples/xilinx). 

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
and Windows AMD64. It does not install the command; each mode below has a
Python example, and [docs/python-api.md](docs/python-api.md) has the rest.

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

For best runtime performance:

```bash
cmake .. \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_STANDARD=20 \
  -DCMAKE_CXX_FLAGS="-O3 -march=native -ffast-math -flto -DNDEBUG" \
  -DCMAKE_CXX_FLAGS_RELEASE="-Ofast -march=native -ffast-math -flto -DNDEBUG" \
  -DCMAKE_EXE_LINKER_FLAGS="-flto"
```

Or with Bazel, which needs no host packages on Linux:
`bazelisk build //src/bin:kepler-formal`, and
`bazelisk run -c opt //:install -- <prefix>` to install. See
[docs/bcr-roadmap.md](docs/bcr-roadmap.md).

## LEC

Compares the logic between the registers of two netlists. The registers,
hierarchical instances and top ports must keep their names; a mismatch stops
the run unless `allow-boundary-mismatch: true` is set.

```yaml
# lec.yaml, run with: kepler-formal --config lec.yaml
design0:
  format: verilog
  files: [design0_part1.v, design0_part2.v]
  liberty: [cells.lib]
design1:
  format: verilog
  files: [design1_part1.v, design1_part2.v]
  liberty: [cells.lib]
py_tech_files: [primitives.py]   # optional, YAML only: cells described in Python
verilog_preprocessing: true      # optional
```

```python
from kepler_formal import load_design, verify_designs

design0 = load_design(["design0_part1.v", "design0_part2.v"], liberty=["cells.lib"])
design1 = load_design(["design1_part1.v", "design1_part2.v"], liberty=["cells.lib"])
result = verify_designs(design0, design1)
print(result.status, result.reason)
```

Command line: `kepler-formal -verilog design0.v design1.v cells.lib`.

Flags and YAML keys (shared with SEC): [docs/flags-spec.md](docs/flags-spec.md).

## SEC

Compares the outputs of two designs over time, RTL or netlist in any
combination. Internal names may differ; top port names must match.

```yaml
# sec.yaml, run with: kepler-formal --config sec.yaml
verification: sec
design0:          # RTL
  format: systemverilog
  files: [rtl.sv]
design1:          # gate level
  format: verilog
  files: [netlist.v]
  liberty: [cells.lib]
```

```python
from kepler_formal import VerificationOptions, load_design, verify_designs

design0 = load_design("rtl.sv")                             # RTL
design1 = load_design("netlist.v", liberty=["cells.lib"])   # gate level
result = verify_designs(design0, design1, options=VerificationOptions(mode="sec"))
print(result.status, result.reason)
```

Command line: `kepler-formal -sv -v sec design0.sv design1.sv` for two
SystemVerilog designs.

Flags and YAML keys (shared with LEC): [docs/flags-spec.md](docs/flags-spec.md).

Exit code: `0` proved, `1` partially proved, `2` inconclusive, `3`
counterexample. A counterexample is written to `kepler_formal_results/cex/`
(from Python, to the folder `output_dir` names) as a waveform of both
designs, with a testbench that replays it. Engines, encodings, reset options
and result files are in [docs/sec-flags-spec.md](docs/sec-flags-spec.md); see
also [VHDL](docs/vhdl/README.md) (experimental),
[designs built in Python](docs/python-design-input.md),
[latches](docs/sec-latch-support.md) and
[word-level primitives](docs/sec-primitive-expansion.md).

## FPV (under development)

Proves the `assert`, `assume` and `cover` statements of one SystemVerilog
design.

```yaml
# fpv.yaml, run with: kepler-formal --config fpv.yaml
verification: fpv
design:
  format: systemverilog
  files: [counter.sv]
sec_reset:
  cycles: 1
  ports:
    - name: rst
      active_value: 1
```

```python
from kepler_formal import PropertyCheckOptions, check_properties, load_design

design = load_design("counter.sv", properties=True)
options = PropertyCheckOptions(sec_reset_cycles=1, sec_reset_ports=[("rst", True)])
result = check_properties(design, options=options)
print(result.status, result.reason)
```

Command line:
`kepler-formal -sv -v fpv --sec-reset-cycles 1 --sec-reset-port rst=1 counter.sv`.

Flags and YAML keys: [docs/property-checking.md](docs/property-checking.md#cli).

Each property ends `proved`, `failed` with a trace, `covered`, `unreachable`,
`assumed`, `inconclusive` or `unsupported`; a property outside the supported
subset is never counted as proved. Exit code: `0` all proved or covered, `3`
a failed assertion or an unreachable cover, `1` or `2` results left open.
Each failed assertion gets a waveform, a testbench and a `debug.sh` that
replays it in [Verilator](https://verilator.org), in `kepler_formal_results/`
(from Python, in the folder `output_dir` names).

Not supported yet: more than one clock, unknown (`x`) values, local
variables, some liveness forms. Details are in
[docs/property-checking.md](docs/property-checking.md) and
[docs/property-forms.md](docs/property-forms.md).

## Examples

For collection of quick bring up tests, please see [examples](examples).

## License

Except where otherwise noted, Kepler Formal is licensed under the
[Apache License, Version 2.0](LICENSE.rst). Third-party components and example
inputs retain their respective licenses and notices.

## Contact

contact@keplertech.io
