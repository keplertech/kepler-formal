# kepler-formal

[![codecov](https://codecov.io/gh/keplertech/kepler-formal/branch/main/graph/badge.svg?token=59ZKZ74HFP)](https://codecov.io/gh/keplertech/kepler-formal)

Kepler-Formal is a formal verification tool for digital designs, with three
modes:

| Mode | Proves | Inputs |
| --- | --- | --- |
| [LEC](#lec) (default) | Two netlists with the same registers compute the same logic | Netlists: Verilog, Naja IF, Python |
| [SEC](#sec) | Two designs give the same outputs over time | RTL or netlists: Verilog, SystemVerilog, VHDL, Naja IF, Python |
| [FPV](#fpv-under-development), under development | The `assert`, `assume` and `cover` statements of one design | SystemVerilog |

### Acknowledgement

[<img src="https://nlnet.nl/logo/banner.png" width=100>](https://nlnet.nl/project/Naja)
[<img src="https://nlnet.nl/image/logos/NGI0Entrust_tag.svg" width=100>](https://nlnet.nl/project/Naja)

This project is supported and funded by NLNet through the [NGI0 Entrust](https://nlnet.nl/entrust) Fund.

## Supported formats

| Format | Designs | Modes |
| --- | --- | --- |
| Verilog | Gate-level netlists | LEC, SEC |
| SystemVerilog | RTL in Verilog or SystemVerilog, or netlists of the library cells | SEC, FPV |
| [VHDL](docs/vhdl/README.md), under development | RTL | SEC |
| [Naja IF](https://github.com/najaeda/naja-if) | Designs edited with [najaeda](https://pypi.org/project/najaeda/); their stable indices let a run check only the edited scopes | LEC, SEC |
| [Python](docs/python-design-input.md) | Designs built by a Python script with the Naja API | LEC, SEC |

The two designs of a run may have different formats, for example SystemVerilog
RTL against a Verilog netlist.

### Technology libraries

In LEC and SEC, the cells a netlist instantiates come from technology
libraries, in one of two forms or both together:

| Library | Use it for | YAML | `load_design()` |
| --- | --- | --- | --- |
| Liberty (`.lib`, also gzipped) | Standard cells and memories | `liberty` under `design0` and `design1` | `liberty=["cells.lib"]` |
| [Python primitives](docs/python-primitives.md) (`.py`) | Cells without a Liberty model, such as FPGA primitives or cells with a parameterized truth table | `py_tech_files` | `primitives=["cells.py"]` |

A Python primitive file gives the ports and the logic of each cell with the
Naja API. For a YAML run:

```python
# cells.py
import naja

def constructPrimitives(lib):
    inv = naja.SNLDesign.createPrimitive(lib, "INV")
    naja.SNLScalarTerm.create(inv, naja.SNLTerm.Direction.Input, "I")
    naja.SNLScalarTerm.create(inv, naja.SNLTerm.Direction.Output, "O")
    inv.setTruthTable(0b01)
```

For `load_design()`, import `naja` from the package instead and add a `load`
function:

```python
from kepler_formal.najaeda import naja

def load(db):
    constructPrimitives(naja.NLLibrary.createPrimitives(db, "cells"))
```

`primitives` also takes the built-in sets `"xilinx"` and `"yosys"`. A complete
library is in the [Xilinx example](examples/xilinx); more runs are in
[examples](examples).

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

| Result | Exit code | Meaning |
| --- | --- | --- |
| Equivalent | `0` | The logic between the registers is the same in both netlists. |
| Partially proved | `1` | The outputs compared are the same, but some could not be compared, for example because no cell drives them. A warning names them. |
| Different | `3` | A top output or a register input differs; the log names the file with the details. |
| Error | `4` | The run stopped before a result, for example on a name mismatch. |
| Unsupported | `5` | No output could be compared. |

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

| Result | Exit code | Meaning |
| --- | --- | --- |
| Proved | `0` | Every compared output is proved equal. |
| Partially proved | `1` | Some outputs are proved, the others are inconclusive. |
| Inconclusive | `2` | Neither a proof nor a counterexample within the bound. |
| Counterexample | `3` | An output differs; `kepler_formal_results/cex/` gets a waveform of both designs and a testbench that replays it. |
| Error | `4` | The run stopped before a result, for example on a wrong option. |
| Unsupported | `5` | The designs could not be modelled for SEC. |

From Python, the counterexample goes to the folder `output_dir` names.
Engines, encodings, reset options and result files are in
[docs/sec-flags-spec.md](docs/sec-flags-spec.md); see also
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

| Result | Exit code | Meaning |
| --- | --- | --- |
| Proved | `0` | Every assertion is proved and every cover is reached. |
| Partially proved | `1` | Some properties are proved or covered, the others are inconclusive or unsupported. |
| Inconclusive | `2` | Nothing is proved or covered, and at least one property is inconclusive. |
| Failed | `3` | An assertion fails or a cover is unreachable. |
| Error | `4` | The run stopped before a result, for example on a wrong option. |
| Unsupported | `5` | Nothing could be checked, for example because every property is unsupported. |

The log also gives each property its own result: `proved`, `covered`, `assumed`,
`inconclusive`, `unsupported`, `failed` or `unreachable`.

Each failed assertion gets a waveform, a testbench and a `debug.sh` that
replays it in [Verilator](https://verilator.org), in `kepler_formal_results/`
(from Python, in the folder `output_dir` names).

Not supported yet: more than one clock, unknown (`x`) values, local
variables, some liveness forms. Details are in
[docs/property-checking.md](docs/property-checking.md) and
[docs/property-forms.md](docs/property-forms.md).

## License

Except where otherwise noted, Kepler Formal is licensed under the
[Apache License, Version 2.0](LICENSE.rst). Third-party components and example
inputs retain their respective licenses and notices.

## Contact

contact@keplertech.io
