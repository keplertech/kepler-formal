# SEC Reset Bootstrap

SEC compares two designs from a start that the designs themselves give: the
declared start values of their registers, or a reset that the user declares.
This page describes both.

## YAML

```yaml
verification: sec
sec_reset:
  cycles: 100
  ports:
    - name: reset
      active_value: 1
```

For multiple reset ports, list each port, and with several clocks name those
that run during the reset ([Semantics](#semantics)):

```yaml
sec_reset:
  cycles: 100
  ports:
    - name: reset
      active_value: 1
    - name: scan_reset_n
      active_value: 0
  clocks: [clk_core, clk_bus]
```

## CLI

```sh
kepler-formal -verilog -v sec \
  --sec-reset-cycles 100 \
  --sec-reset-port reset=1 \
  design0.v design1.v
```

Repeat `--sec-reset-port` for multiple ports:

```sh
kepler-formal -verilog -v sec \
  --sec-reset-cycles 100 \
  --sec-reset-port reset=1 \
  --sec-reset-port scan_reset_n=0 \
  design0.v design1.v
```

## Semantics

`cycles` must be greater than zero. Each listed port is held at its
`active_value` for one step before the first clock edge and for `cycles` clock
cycles, two steps each.

The reset is the input sequence that you declare, and SEC adds nothing to it
([KKB09], sections IV and V.C: a given sequence is simulated from the unknown
state, and its inputs can be unknown too):

- **One clock.** A design with one clock takes one clock cycle for each cycle of
  the reset. A clock is an input that is the clock of a register, itself or
  inverted, with the declared values put in.
- **Several clocks.** Name the ones that run, in `clocks` or with one
  `--sec-reset-clock` each. They rise and fall together, and the other ones are
  unknown. A name is also needed when no input is itself the clock of a register,
  for example when every register is behind a clock gate with a latch.
- **Every other input is unknown**, also one that gates a clock. In
  `assign g = clk | test;` a `test` that stays at 1 stops the clock, and the
  registers on `g` keep what they held. The outputs behind them are therefore not
  proved, unless the reset declares `test` at 0.

The reset is not a condition on the comparison. After it every input is free,
the reset ports included: a reset that comes again, for a moment or between two
clock edges, is compared like everything else.

Port names are resolved after SEC aligns top-level inputs between the two
designs. A scalar top input can be named as `reset` even if the aligned bit name
is reported as `reset[0]`. For a bus reset, name each reset bit explicitly, such
as `reset_bus[0]`.

An input that has to rest at a value during the reset, such as a test enable, is
listed in `ports` in the same way.

## Where the comparison starts

Two designs of one register each, with no reset, show why the start matters:

```verilog
always @(posedge clk) r <= r ^ d;    // design 0
always @(posedge clk) r <= r ^ ~d;   // design 1
```

`r` starts unknown and every new value depends on the old one, so it stays
unknown (X). No known 0 ever meets a known 1, although the designs differ.

The start is therefore a state in which the registers have known values
([BMPKJ06], section II). There are two ways to have one:

- **Declared start values.** Without a declared reset the comparison starts at
  time 0. A register with `logic r = 1'b0;` starts at 0, and a register without
  a start value is unknown. The clocks can be at either level.
- **A declared reset.** Every register starts unknown, also one with a start
  value. The reset is simulated on three values, 0, 1 and X, with every other
  input at X. The comparison starts in the state that the reset ends in.

An output is compared when every register behind it has a known value at the
start, in both designs. No input can then make the output unknown, which is what
a reset has to guarantee before two designs can be compared after it ([KKB09],
definition 4.2, lemma 4.3 and section V.C). The article asks a model checker
whether an output can become unknown; SEC leaves an output out as soon as such a
register is behind it, which can leave out more. The registers behind an output
are those it reads, those that these read, and so on. **Every other output is not
proved**: nothing is claimed about it. From the start on all inputs are free,
clocks and resets included, and the output is proved equal in every step, or a
difference is found. All values are known from there on, so every difference is
a real one.

No register is taken to power up alike in the two designs. SEC does not look for
an input sequence of its own either. A sequence that happens to give the
registers known values says nothing about the steps before it: a register that
starts at 0 and can only be set is at 1 after it, and a difference that shows
while it is 0 would be missed.

Each output is a circuit of its own ([KH03], section 2), so one output that is
not compared does not hold up the others.

**What each start covers.** With declared start values the proof holds for a
power-up at these values. An FPGA loads them; most chips do not, and a netlist
usually declares none. With a declared reset the proof holds from the end of the
reset. Nothing before that is compared.

The comparison leaves every input free, clocks and resets included. The proof
therefore also holds after any other reset that brings both designs from every
power-up state to known outputs ([KKB09], theorem 3.1; [MBP07], section 4). A
reset that does not do that, for example because a clock is off, leaves the
outputs to the power-up values, and nothing is claimed after it.

## The first step

The first step of the comparison is checked like every other one: the two
designs are not taken to agree there. An engine that builds on its first states
has to check them ([B11], section 4; [EMB11], section III; [MCBJ08], section
3.2). Example: `q` resets to 0 in one design and to 1 in the other, and the
output is `q & en`. The outputs are equal right after the reset while `en` is 0,
and different as soon as it is 1.

## What the log says

With a declared reset a run states what it covers:

```text
SEC compares the outputs from the end of the declared reset of 2 cycle(s). Nothing before that is compared.
SEC clock of the declared reset: clk[0]
```

It warns when no clock ran, because there are several and none is named, or
because no input is itself the clock of a register:

```text
SEC ran no clock in the declared reset. The registers have several: clk_a[0], clk_b[0]. Name the clocks that run in it (sec_reset.clocks, --sec-reset-clock).
```

The result is `partially proved` when some outputs are not compared, or
`inconclusive` when no output is left:

```text
SEC: 1 of 1 outputs not proved: a register behind them has no known value where the comparison starts, so a difference may hide behind X: y[0].
SEC: Declare a reset that reaches their registers to compare them. An x literal or a net without a driver never gets a known value.
```

Another line counts the state bits without a known value at the start:

```text
SEC reset is incomplete: after the reset window of 3 cycle(s), 128 of 134 state bits of design 1 and 132 of 139 state bits of design 2 can still be unknown (X). Design 1: ..., and 120 more. Design 2: ..., and 124 more.
```

## What stays open although the designs are equal

- **A register that the reset does not reach.** A data register without a reset
  is the usual case: it loads an input, and that input is unknown during the
  reset. Every output behind it is not proved.
- **The `x` of a design.** An `x` literal, a net without a driver, or a part
  select that reads past its vector
  ([sec-sequential-models.md](sec-sequential-models.md)) is X in every step. No
  output behind it is proved. A difference between known values is not looked
  for there either.
- **A register that no input can write.** Entry 0 of a RISC-V register file is
  an example, when the synthesis keeps its registers: every output behind the
  register file is then not proved, also when a design is compared with itself.
  A reset that reaches those registers closes it.
- **Unknown values are cautious.** `r ^ r` is X while `r` is X, so the reset can
  give a register a value that the simulation does not see.

Reset bootstrap is SEC-only. It does not discover internal reset nets, infer
reset polarity, or relax top-level input matching; every listed reset port must
exist as an aligned top-level input in both designs.

## References

- [B11] A. R. Bradley, "SAT-Based Model Checking without Unrolling", VMCAI 2011.
- [BMPKJ06] J. Baumgartner, H. Mony, V. Paruthi, R. Kanzelman, G. Janssen,
  "Scalable Sequential Equivalence Checking across Arbitrary Design
  Transformations", ICCD 2006.
- [EMB11] N. Een, A. Mishchenko, R. Brayton, "Efficient Implementation of
  Property Directed Reachability", FMCAD 2011.
- [KH03] Z. Khasidashvili, Z. Hanna, "SAT-based methods for sequential
  hardware equivalence verification without synchronization", Electronic
  Notes in Theoretical Computer Science 89(4), 2003.
- [KKB09] Z. Khasidashvili, D. Kaiss, D. Bustan, "A Compositional Theory for
  Post-Reboot Observational Equivalence Checking of Hardware", FMCAD 2009.
- [MBP07] I.-H. Moon, P. Bjesse, C. Pixley, "A Compositional Approach to the
  Combination of Combinational and Sequential Equivalence Checking of Circuits
  Without Known Reset States", DATE 2007.
- [MCBJ08] A. Mishchenko, M. Case, R. Brayton, S. Jang, "Scalable and
  Scalably-Verifiable Sequential Synthesis", ICCAD 2008.
