# SEC Sequential Models

This document describes which Naja sequential models Kepler Formal can use
when extracting a transition system for Sequential Equivalence Checking (SEC).

## Naja Model Contents

A Naja sequential model records:

- whether the element is a flip-flop or latch
- the clock or enable expression in `clockedOn`
- each state's next-state, clear, and preset expressions
- the relationship between physical output pins and modeled state

Models can come from Naja DB0 primitives, supported frontend lowering,
explicit Python primitive descriptions, or Liberty construction. A cell can
still lack a usable model when its sequential behavior is absent, incomplete,
or not representable by the current constructor.

Combinational primitives, including the word-level arithmetic and read-only
memories the SystemVerilog frontend produces, are expanded by the cone builder
as described in [sec-primitive-expansion.md](sec-primitive-expansion.md).

## Flip-Flops

SEC consumes flip-flop models when their state expressions and physical output
mapping are valid. When two designs are compared, every pin of a register is
read as it is, clock and clear included; the rules are in
[sec-clock-handling.md](sec-clock-handling.md). Property checking classifies the
clock expression as described at the end of that document.

Invalid or incomplete state fragments are opaque at output-terminal
granularity. Other independently modeled outputs of the same instance remain
eligible unless their own dependency cones reach an opaque terminal.

## Latches

The full description of latch handling, with the decision rules, reporting
and limits, is [sec-latch-support.md](sec-latch-support.md). This section is
the short form.

A latch is level-sensitive. For an active-high latch, its behavior is:

```text
next_q = enable ? data : q
```

This is different from a flip-flop's edge-triggered update. Naja represents
that distinction with `SequentialModel::Kind::Latch`, and its built-in
`naja_dlatch` has such a model.

When two designs are compared, this equation is the model: a step is a moment
in time, and the latch shows its data while its enable is on (Khasidashvili and
Hanna, "SAT-based methods for sequential hardware equivalence verification
without synchronization", ENTCS 89(4), 2003, example 2.1). A latch with a clear
or preset pin is left out, also when the pin is tied off.

In property checking a step is a clock cycle, and the rest of this section
applies. Latches take a form by phase abstraction (Hasteer, Mathur, Banerjee,
"Efficient equivalence checking of multi-phase designs using phase abstraction
and retiming", ACM TODAES 1998) when their enable resolves to one phase of a
clock through the clock carrier:

- Enable active while the clock is high: the latch closes at the falling edge
  and is kept as negative-phase state with `next = data_in`. A gated enable,
  `clk & g`, becomes the usual clock-enable form `next = g ? data_in : q`.
- Enable active while the clock is low: the latch is open when the
  positive-edge state samples, so it is a wire. Its state variable is replaced
  by its `data_in` formula everywhere and removed from the state. This is the
  integrated clock-gate case: the gated clock's enable becomes the latch data
  input. A gated enable, `!clk & g`, as in a latch-based memory with a
  registered write enable, keeps the latch closed while `g` is zero: it is
  kept as positive-phase state with `next = g ? data_in : q`, and its
  positive-edge readers see that value, the data-enabled latch form below. A
  latch open while the clock is low that falling-edge state reads takes the
  same form: that state reads the value held through the high phase.
  Negative-phase readers see the value it held through the high phase, which
  is its next value.

The published method assumes alternating phases, so SEC does not reduce a latch
whose data input reads another latch; such latches and latches with a clear or
preset that can fire stay opaque and are reported. A latch whose enable is not
a clock phase takes the data-enabled latch model below. A clear or preset whose
cone folds to constant false, for example a pin tied to its inactive level,
never fires and does not disqualify the latch. SEC does not infer latch
behavior from cell or pin names. The abstraction is on by default and
`--latch-abstraction false`
(`latch_abstraction: false`) restores the previous behavior where every latch
output is opaque.

### Data-enabled latches

A latch whose enable is data logic rather than a clock phase, typically
inferred from an incomplete assignment in RTL, is modeled as state on the
global step with next value `enable ? data_in : q`, and its readers see that
value, so the latch is transparent within the step. This is the synchronous
latch model, the same lowering open-source formal flows apply to latches
before a proof. A latch reading another data-enabled latch takes that latch's
current-step value, so cascades ripple through within the step. Such a latch
stays opaque when its output reaches a clock, when a clear or preset can fire,
or when it sits in a loop of latches that can be open together. The model is on
by default and `--data-latch-model false` (`data_latch_model: false`) leaves these
latches opaque.

## Read-Only Memories

A memory primitive with read ports but no write port holds no state. SEC keeps
it out of the structured-memory model and expands each read-data bit as a
constant table lookup over the address bits, as described in
[sec-primitive-expansion.md](sec-primitive-expansion.md).

## Memories With Write Ports

When two designs are compared, every bit of a memory is a flip-flop. A memory is
a grid of registers (Baumgartner, Case and Mony, "Coping with Moore's Law (and
More): Supporting Arrays in State-of-the-Art Model Checkers", FMCAD 2010,
definition 2), and the normal model of one has a next value for each bit (Velev,
Bryant and Jain, "Efficient Modeling of Memory Arrays in Symbolic Simulation",
CAV 1997, section 1). Take a memory of four words of one bit:

```verilog
always_ff @(posedge clk) if (we) m[wa] <= d;
assign y = m[ra];
```

It is compared like four flip-flops. The one for word 2 takes `d` at a rising
edge of `clk` when `we` is 1 and `wa` is 2, and keeps its value otherwise. The
output selects one of the four by `ra`. From there on the rules of
[sec-clock-handling.md](sec-clock-handling.md) hold, for flip-flops, resets and
start values, and for what they leave out.

| Case | Value | Source |
| --- | --- | --- |
| Two writes of one always block to one word | the later one | FMCAD 2010, after definition 2: the ports have an order |
| Two always blocks that can write one bit | left out | ours: no published rule orders them |
| A write mask | each column of the mask is a memory of its own | our reading |
| A read without a clock | the word that the address selects | FMCAD 2010, figure 1 |
| A read with a clock | a flip-flop that takes the word from before the edge, else it keeps its value | CAV 1997, section 4 |
| A clocked read that passes new data on | the written data, if the write is to the same address and its clock rises in the same step | FMCAD 2010, after definition 2 |
| A clocked read that keeps its value during a write | a flip-flop with an enable | the flip-flop rules |
| A read past the last word | unknown, another unknown value in each design | FMCAD 2010, after definition 2: the data is random |
| A write past the last word | no word changes | follows from the selection by address |
| A reset of the memory or of a read port | loads the declared word, before the enable | the flip-flop rules |
| A pin without a driver, or tied to `x` or `z` | unknown | the flip-flop rules |
| The words at the start | unknown, or the declared start values | the flip-flop rules |

**Size.** A memory of 32 words of 32 bits makes 1024 flip-flops. A memory with
more bits than `--sec-memory-bit-limit <n>` (`sec_memory_bit_limit`, 1024 when
not given, 0 for no limit) is left out, and the log names its size, the limit
and the option. Two equal memories are proved quickly above the limit as well:
8192 bits took 4 seconds. To find a difference takes much longer with each
doubling: 11 seconds for 512 bits and 34 seconds for 1024 bits, and at 2048 bits
the search had not ended after 100 seconds.

**Proofs.** Data read from a memory, with or without a clock, is in none of the
groups of signals that the proof steps assume to be equal, and neither is logic
over it or a register that loads such logic. The bits of the memory themselves
take part like any register. Before those steps, where matching registers are
compared, the register of a clocked read is matched by its name only.

A memory that nothing resets and that has no start values is unknown until it is
written. An output that can show such a word is proved only by matching registers;
see [sec-reset-bootstrap.md](sec-reset-bootstrap.md#before-the-start-matching-registers).

**Reads past the last word.** A memory of 13 words has a 4-bit address, and the
addresses 13 to 15 give an unknown value that differs between the two designs:

```verilog
assign y0 = m[ra];                        // not proved
assign y1 = ra > 12 ? 1'b0 : m[ra];       // proved
```

Before matching registers are compared, SEC checks in each design alone whether an
output, or the next value of a register, depends on such values at all. A
function that is the same with an input at 0 and at 1 does not depend on it
(Bryant, "Graph-Based Algorithms for Boolean Function Manipulation", IEEE
Transactions on Computers, 1986, section 1.1). The values are then taken out of
this one formula, which stays equal (FMCAD 2010, definition 3). `y1` does not
depend on them and `y0` does.

The check looks at one step. A clocked read that loads the unknown value, and is
masked one clock cycle later, is not proved.

A small memory that the frontend turns into registers is compared like any
register. Property checking models memories as the next two sections describe.

## Registered Memory Reads

A register that takes the read data of a memory is state like any other
register, also when the frontend has made it part of the memory. At an edge of
its clock it takes the value its reset gives, else, under its enable, the
addressed word, and else it keeps its value. The word is the one before the
writes of that edge. When the design writes the address it reads on that edge,
the register takes the written data if the design passes it on, and keeps its
value if the design reads only when it does not write. Registers and memories
are both state with a next value (Niemetz, Preiner, Wolf, Biere, "Btor2, BtorMC
and Boolector 3.0", CAV 2018, section 2). A table of constants read into a
register is not modelled.

## Gated Memory Write Clocks

A memory cell takes a write on the step when the write enable is set and the
address selects it. When the write clock is gated, such as
`!clk & rst_n & chip_enable`, no edge comes while the gate is low, so the cell
holds: the gate is read from the clock as a register's clock enable is, and a
clock that is no recognized clock event stays ungated. Without it a write that
the design blocks, during reset for example, would still change the modeled
memory. This applies to memory primitives with an asynchronous read, no memory
reset and one clock for all write ports; other memories keep writing on every
step. Ports with a clock pin each are on one clock when the pins carry the same
signal, and a port whose enable is always 0 does not count.

A memory on the falling edge takes its writes from the registers as the rising
edge leaves them, and a register on the falling edge reads the word that the
rising edge has written (IEEE 1800-2017, 4.9.4). A memory with write ports on
both edges of one clock, or behind different clock gates, is left out: one step
does not show which port has written last. An output that reads it is reported
as not compared.

## X Constant Literals

An RTL `x` literal, typically a `case` default such as `default: y = 'x;`, is
kept by the frontends as an X-constant net. SEC models each such net as a
state bit with no initial value whose next state is itself: under the
dual-rail encoding it is X forever, so a binary value on the other side is not
a binary-defined difference. This is the usual don't-care reading of such
literals. Without a difference the outputs behind the bit are not proved
either, as nothing gives it a known value, unless the other design has the same
logic with an `x` at the same place
([sec-reset-bootstrap.md](sec-reset-bootstrap.md)). This holds for both
encodings.

A high-impedance value is unknown to the logic that reads it (IEEE Std
1800-2017, 11.4.2, 11.4.4 and 11.4.5), and a net that nothing drives holds
high impedance (6.7.1). A gate that reads an unknown value gives an unknown
one where its output depends on it (Nopper and Scholl, "Symbolic model
checking for incomplete designs with flexible modeling of unknowns", IEEE
Transactions on Computers 62(6), 2013, section 4, "Symbolic Z-simulation").
So in SEC a `z` literal and an undriven net get the
same state when a gate or a register reads them, displayed as `1'bz#<iso>` and
`undriven#<iso>`. A register whose data pin sits on such a net loads that
state, like a register behind a gate that reads it. An assignment passes the
value on unchanged, so an output that is such a net, directly or through
assignments only, is still skipped: it has no value to compare.

In property checking a memory reads such a value on its pins, on the net itself
or behind a gate. Its cells are state bits behind address comparators and
multiplexers, so the unknown value travels through them as through any gate
(Bryant, "Formal verification of memory circuits by switch-level simulation",
IEEE TCAD 10(1), 1991, sections 3.2 and 3.3): a read with an unknown address
bit is unknown where the cells it may select differ, and a write with an
unknown address bit, unknown data or an unknown enable leaves the cells it may
touch unknown where old and new value differ (Velev and Bryant, "Efficient
modeling of memory arrays in symbolic ternary simulation", TACAS 1998, sections
1, 4 and 5.2). An unknown reset does the same between the reset value and the
next value. Two rules stay as they were: the clock is not read as a value, and
a write enable that is itself an undriven net or an `x` or `z` literal, with no
gate in between, is a write that never happens.

A primitive output that reads X somewhere gets the same state: a
`VECTOR_SELECT` whose offset can leave its vector
(`docs/sec-primitive-expansion.md`, section "Dynamic part selects") reads an
unknown-read state, displayed as `x-read#<iso>`, for the window bits outside
the vector.

## Bidirectional Ports

When two designs are compared, the port itself is compared as described here,
and logic inside that reads a port the design may drive is left out: what it
reads while the outside drives against the driver is not defined.

A bidirectional port of the top design that one three-state driver drives is
read as a pad. SEC splits the port in two: the value the outside drives, a
free input that the two designs share, and the value on the net, which is
compared as an output and which the logic inside reads (Jolly, Parashkevov
and McDougall, "Automated Equivalence Checking of Switch Level Circuits", DAC
2002, sections 2 and 3.1). The net has the data of the driver while the driver
is enabled, and the outside value while it is not: a three-state driver gives
its data when enabled and high impedance otherwise, and a driven value wins
over high impedance (IEEE Std 1800-2017, 11.4.11, 28.6 and Table 6-2), so the
driver is read as a multiplexer between its data and the pad (Actel
application note AC119, "Implementing Three-State and Bidirectional Buses with
Multiplexers in Actel FPGAs", 1997, p. 5-87).

```verilog
assign pad = enable ? data : 1'bz;  // the driver
assign from_pad = pad;              // logic inside reads the pad
```

Here `pad` has `data` in a cycle where `enable` is 1 and the outside value in
the other cycles, and `from_pad` reads the same value. The port is compared
between the designs like any output, for every outside value.

The driver is recognized as a conditional with the high-impedance constant on
one side, in either order, reached from the port's net directly or through
assignments. A driver that is never released, such as an output pad on a
bidirectional port, is the same with the enable at 1: the port has its data in
every cycle. A port is left out as before, and listed among the skipped
outputs, when its net has a second cell, when a library cell drives the net
directly (only the function of a library pin is read, not its three-state
condition), or when a driver without a high-impedance side reads a net that
is released itself.

Not covered: where the outside drives against an enabled driver the standard
gives an unknown value, and this model keeps the data of the driver. Logic
that reads its own pad back to detect such a conflict therefore looks
constant, and two designs that differ only there are reported equal. A pad
that neither side drives has the value of the free input.

## Opaque Outputs

Opacity is strict and local to an output terminal. During backward cone
construction, reaching an opaque internal output stops construction of that
requested top-level output. SEC does not create a free, shared, or substitute
symbol for the opaque value and does not compare the affected output.

Unaffected top-level outputs remain eligible. The main result reports partial
checked-output coverage, and `--report-skipped-pos` writes details to
`skipped_opaque_cells_pos.txt`, including the top-level output, opaque cell and
pin, and reason.

The complete SEC reporting and flag behavior is documented in
[sec-flags-spec.md](sec-flags-spec.md).
