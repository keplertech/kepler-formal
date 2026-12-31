# SEC Reset Bootstrap

SEC compares two designs only after an input sequence has given their registers
known values. This page describes how that sequence is found and how a declared
reset helps to find it.

## YAML

```yaml
verification: sec
sec_reset:
  cycles: 100
  ports:
    - name: reset
      active_value: 1
```

For multiple reset ports, list each port:

```yaml
sec_reset:
  cycles: 100
  ports:
    - name: reset
      active_value: 1
    - name: scan_reset_n
      active_value: 0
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

`cycles` must be greater than zero. The declared reset is the first thing SEC
tries as a start-up: each listed port is held at its `active_value` for one step
before the first clock edge and for `cycles` clock cycles, two steps each.

The reset is not a condition on the comparison. After the start-up every input
is free, the reset ports included: a reset that comes again, for a moment or
between two clock edges, is compared like everything else.

Port names are resolved after SEC aligns top-level inputs between the two
designs. A scalar top input can be named as `reset` even if the aligned bit name
is reported as `reset[0]`. For a bus reset, name each reset bit explicitly, such
as `reset_bus[0]`.

## The two stages

Two designs of one register each, with no reset, show why a start-up is needed:

```verilog
always @(posedge clk) r <= r ^ d;    // design 0
always @(posedge clk) r <= r ^ ~d;   // design 1
```

`r` starts unknown and every new value depends on the old one, so it stays
unknown (X). No known 0 ever meets a known 1, although the designs differ. An
output that is known at times is no better off: `y = en ? d : r` is known, and
equal, whenever `en` is set, and hides the same difference in the other steps.

SEC therefore compares in two stages ([KGHK06], section III):

1. **Start-up.** A register starts at its declared start value, and unknown
   without one. SEC looks for one input sequence that gives every register behind an output a known value,
   in both designs. The registers behind an output are those it reads, those
   that these read, and so on. An output without such a sequence does not go to
   the second stage and is not proved.
2. **Comparison.** From the state where the sequence ends all inputs are free,
   clocks and resets included. The output is proved equal in every step, or a
   difference is found. All values are known from there on, so every difference
   is a real one.

No register is taken to power up alike in the two designs. Each output is a
circuit of its own ([KGHK06], section II; [KH03], section 2), so one output
without a start-up does not hold up the others.

**Declared start values.** A register with `logic r = 1'b0;` starts at 0:
registers have initial values that define what they do at time 0, and the
designs are compared with respect to these ([BMPKJ06], section II). When the
start values make every register behind an output known, the output needs no
start-up and is compared from time 0, with the clocks at either level. With a
declared reset the reset runs first, and the comparison starts after it.

The proof then holds for a power-up at these values. An FPGA loads them; most
chips do not, and a netlist usually declares none, so its registers start
unknown.

**How the sequence is searched for** is ours. It decides only whether one is
found, never whether two outputs are equal:

- The declared reset comes first, with random values on the other inputs.
- Then up to 2048 steps follow with the reset at rest. 64 runs go side by side,
  each with its own probability for every input, so that in some of them a
  reset input that nobody declared is active first and then stays at rest.
- In most of the runs the clocks move in every step.

A sequence can exist and not be found. The output is then not proved although
the designs may be equal.

## The first step

The first step of the comparison is checked like every other one: the two
designs are not taken to agree there. An engine that builds on its first states
has to check them ([B11], section 4; [EMB11], section III; [MCBJ08], section
3.2). Example: `q` resets to 0 in one design and to 1 in the other, and the
output is `q & en`. The outputs are equal right after the reset while `en` is 0,
and different as soon as it is 1.

## What the log says

A run states how long the start-up was, unless all outputs are compared from
time 0:

```text
SEC compares the outputs from the end of an input sequence that gives every register behind them a known value, 5 steps at most. Nothing before that is compared.
```

The result is `partially proved` when some outputs have no start-up, or
`inconclusive` when no output is left:

```text
SEC: 1 of 1 outputs not proved: no input sequence was found that gives them and every register behind them a known value in both designs, so a difference may hide behind X: y[0].
SEC: Declare a reset that reaches their registers to compare them. An x literal or a net without a driver never gets a known value.
```

A proved output can still show X before its start-up. SEC names it when the
declared start values and the declared reset alone do not give its registers
known values:

```text
SEC: 1 of the 1 proved outputs can be X, from a register without a known value at the start. They are equal once an input sequence has given the registers known values. X values were not compared: y[0].
```

A third line counts the state bits that the declared start values and the
declared reset leave unknown, with every other input unknown. Without a declared
reset it counts the state without a start value:

```text
SEC reset is incomplete: after the reset window of 3 cycle(s), 128 of 134 state bits of design 1 and 132 of 139 state bits of design 2 can still be unknown (X). Design 1: ..., and 120 more. Design 2: ..., and 124 more.
```

## What stays open although the designs are equal

- **The `x` of a design.** An `x` literal, a net without a driver, or a part
  select that reads past its vector
  ([sec-sequential-models.md](sec-sequential-models.md)) is X in every step. No
  output behind it is proved. A difference between known values is not looked
  for there either.
- **A register that no input can write.** Entry 0 of a RISC-V register file is
  the usual case, when the synthesis keeps its registers: every output behind
  the register file is then not proved, also when a design is compared with
  itself. A reset that reaches those registers closes it.
- **Unknown values are cautious.** `r ^ r` is X while `r` is X, so a design can
  have a start-up that is not seen.

With `KEPLER_SEC_DIAG=1` or `KEPLER_SEC_SUMMARY_STATS=1` the counts of the
search are printed before the proof starts, as `SEC summary: start_state ...`.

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
- [KGHK06] D. Kaiss, S. Goldenberg, Z. Hanna, Z. Khasidashvili, "Seqver: A
  Sequential Equivalence Verifier for Hardware Designs", ICCD 2006.
- [KH03] Z. Khasidashvili, Z. Hanna, "SAT-based methods for sequential
  hardware equivalence verification without synchronization", Electronic
  Notes in Theoretical Computer Science 89(4), 2003.
- [MCBJ08] A. Mishchenko, M. Case, R. Brayton, S. Jang, "Scalable and
  Scalably-Verifiable Sequential Synthesis", ICCAD 2008.
