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
  for example when every register is behind a clock gate with a latch. A named
  input that registers read, but that is the clock of none in either design, stops
  the run: toggling it could clear registers that the real reset leaves alone. An
  input that shares a clock pin with the clock, such as `test` in `clk & test` or
  `clk | test`, is not told apart from a clock.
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

An output is compared when no input sequence can make it unknown from the start
on, in either design. This is what a reset has to guarantee before two designs
can be compared after it ([KKB09], definition 4.2, lemma 4.3 and section V.C). It
holds when every register behind the output has a known value: those it reads,
those that these read, and so on. For the other outputs a model checker is asked,
as in the article. The question has a work limit, and an output without an answer
counts as one that can be unknown. **Every output that can be unknown is not
proved**: nothing is claimed about it, unless the
[comparison between matching registers](#before-the-start-matching-registers) has
proved it. From the start on all inputs are free, clocks and resets included, and
the output is proved equal in every step, or a difference is found.

After a declared reset SEC also searches the outputs that it does not prove, for
a step in which one design gives 0 and the other 1. The registers without a known
value stay unknown in this search, so a difference that it finds is there
whatever they held: the reset and the trace are one input sequence from the
unknown state that tells every pair of start states apart ([KH03], definition 6.1
and section 6.2). The search has a work limit for each output, 20000 solver
queries. `--sec-reset-search-query-limit <n>`, or `search_query_limit: <n>` under
`sec_reset`, gives another one, and `0` sets none. A difference that needs more
queries is missed. Finding none, or reaching the limit, proves nothing, and the
output stays not proved.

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

## Before the start: matching registers

Most outputs need no start at all. Before the steps above SEC tries to prove each
output the way LEC does ([MBP07], section 4), and only the outputs that are left
go on to the comparison from the start state (section 6 of the article).

1. **Match the registers** of the two designs, one to one, for the whole design.
   The match is a guess: by the register name, the name of the net it drives, the
   same logic in front of it, and its values in a simulation. A register can also
   match one that stores the inverted value. The two outputs Q and QN of a
   flip-flop are one register ([R11], section 2.3).
2. **Compare the logic.** With equal inputs and equal values in matching
   registers, the next value of every pair and every output has to be equal.
3. **An output is proved** when its own logic is equal and every register behind
   it, in both designs, is in an equal pair. The rest of the design does not
   matter for it ([KKB09], lemma 3.2).

Example: both designs have `if (load) data <= d; assign q = data;` and nothing
resets `data`. No reset gives it a known value, so the comparison from a start
state can say nothing about `q`. The logic is the same, so `q` is proved here.

**What the proof says.** Whatever one design can do after power-up, the other one
can do too, in both directions ([PSAB94], definition 8). It does not say that two
chips power up alike. One can show `q = 0` and the other `q = 1` until `data` is
loaded, as two chips of the same design can.

**What gets no partner:**

- A register that one design has once and the other one twice. The two copies can
  power up with different values, and no state of the single register shows that
  ([PSAB94], section 3.3). Copies that both designs have are matched as usual.
- A register with a declared start value, against one without or with another
  value ([AL88], condition R2).
- An `x` literal, a net without a driver or a part select past its vector, against
  anything but the same kind in the other design.

A comparison that fails is no difference. The output goes on to the comparison
from the start state, which starts afresh and uses nothing of the match. The same
holds when the work limit is reached. An exported BTOR2 problem holds all outputs,
so this step is left out of a run that writes one.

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

It stops without a verdict, with exit code 5, when a named clock is no clock:

```text
SEC cannot run on this design pair: reset clock `test` is not a clock of either design. Clocks found: clk[0]. To hold an input at a fixed value during the reset, list it under the reset ports.
```

It lists the outputs that the matching registers proved, and what that means:

```text
SEC: 2 of 2 outputs proved by comparing the logic between matching registers: q[0], busy[0].
SEC: Whatever one design can do after power-up, the other can do too. Two chips can still show different values until their registers are loaded.
```

The result is `partially proved` when some outputs are not proved, or
`inconclusive` when no output is left:

```text
SEC: 1 of 1 outputs not proved: a register behind them has no known value where the comparison starts, so a difference may hide behind X: y[0].
SEC: Declare a reset that reaches their registers to compare them. An x literal or a net without a driver never gets a known value.
```

When the search for a difference on these outputs used up its solver queries, a
line says on how many. A higher limit can still find a difference there:

```text
SEC: The search for a difference after the reset stopped at its limit of 20000 solver queries on 16 of them. Raise the limit to search further (sec_reset.search_query_limit, --sec-reset-search-query-limit).
```

Another line counts the state bits without a known value at the start:

```text
SEC reset is incomplete: after the reset window of 3 cycle(s), 128 of 134 state bits of design 1 and 132 of 139 state bits of design 2 can still be unknown (X). Design 1: ..., and 120 more. Design 2: ..., and 124 more.
```

## What stays open although the designs are equal

These outputs stay open when the registers behind them have no partner, for
example because one design has a copy, or keeps its state in another form:

- **A register that the reset does not reach.** A data register without a reset
  is the usual case: it loads an input, and that input is unknown during the
  reset.
- **The `x` of a design.** An `x` literal, a net without a driver, or a part
  select that reads past its vector
  ([sec-sequential-models.md](sec-sequential-models.md)) is X in every step.
- **A register that no input can write.** Entry 0 of a RISC-V register file is
  an example, when the synthesis keeps its registers. A reset that reaches those
  registers closes it.
- **Unknown values are cautious.** `r ^ r` is X while `r` is X, so the reset can
  give a register a value that the simulation does not see.

Reset bootstrap is SEC-only. It does not discover internal reset nets, infer
reset polarity, or relax top-level input matching; every listed reset port must
exist as an aligned top-level input in both designs.

## References

- [AL88] M. Abadi, L. Lamport, "The existence of refinement mappings", LICS
  1988.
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
- [PSAB94] C. Pixley, V. Singhal, A. Aziz, R. Brayton, "Multi-level Synthesis
  for Safe Replaceability", ICCAD 1994.
- [R11] M. Raffelsieper, "Cell Libraries and Verification", PhD thesis, TU
  Eindhoven, 2011.
