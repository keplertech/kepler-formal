# SEC Clock Handling

This document describes the SEC clock modeling behavior used during
gate-level and RTL-level sequential equivalence checking.

## Scope

This page covers how Sequential Equivalence Checking (SEC) interprets clocks
while extracting the transition system. Combinational LEC/CNF generation does
not use this clock model.

The SEC clock model is enabled by default for all SEC engines:

- `k_induction`
- `imc`
- `pdr`

There is currently no user flag to opt in or opt out. The model is part of the
normal SEC extraction path.

## Clock Concepts

SEC uses three related concepts during extraction:

| Concept | Meaning |
| --- | --- |
| Clock domain | The abstract source clock event, usually a top-level clock input such as `clk`, `clk_i`, or `wb_clk_i`. |
| Clock phase | Whether the state samples on the positive or negative edge of that domain. |
| Clock enable | Non-carrier gating logic that controls whether a state update happens on that event. |

Pure routed clock signals are treated as carriers of an abstract event. A
carrier can preserve phase or invert phase, but it is still part of the same
clock domain when it is structurally derived from the same source clock.

## Carrier Classification

SEC seeds clock domains from top-level clock carrier inputs and then classifies
clock expressions seen on sequential clock pins.

A top-level input is a clock carrier when its fanout, through combinational
cells, reaches only sequential clock pins. Loads without a function, such as
antenna diodes or clock-load cells with unconnected outputs, are ignored, and
so are the properties that name the clock. The port name does not matter; the
names `CLK`, `CLOCK`, `CK` and `*_CLK` remain a fallback for inputs whose
fanout cannot be classified. Routed clock-tree names (`clkbuf*`, `clknet*`)
only extend a clock domain that was found this way; they never create one on
their own. An input that only opens latches is no carrier, whatever its name,
unless the other design or a property reads an edge of it (see
[SEC Latch Support](sec-latch-support.md#3-classification)).

The classifier handles:

- Direct clock use, such as `clk`.
- Phase inversion, such as `!clk` or an inverter in the clock tree.
- Simple routed clock-tree buffers.
- Gated clock expressions, such as `clk & en` or equivalent Boolean forms.

A clock that the source writes as an expression, as in `always_ff @(posedge
v[2])` or `always_ff @(posedge (clk & en))`, is classified like a wire that is
assigned the expression (IEEE 1800-2017, 9.4.2 and 10.3.2). The run stops when
the frontend cannot build the expression.

For each recognized clock-pin expression, SEC extracts a `ClockEvent`:

```text
domain = source clock carrier
phase  = posedge or negedge
enable = optional non-clock gate
```

If an expression is a pure ungated carrier, it can become part of the carrier
set used by downstream state/input matching. If an expression is gated, the
carrier part remains the event and the non-clock part becomes enable logic.

Expressions with dynamic or ambiguous polarity are not treated as pure carriers.
For example, a clock expression whose edge can behave as both rising and falling
depending on data logic is not collapsed into one abstract carrier event.

## Positive And Negative Edge State

SEC no longer assumes every clock carrier represents the same positive-edge
tick.

For every modeled state bit, extraction records the clock event associated with
its clock pin:

- positive-edge primitive flops become positive-phase state
- negative-edge primitive flops become negative-phase state
- inverted clock-tree carriers flip the phase
- inverted clock pins such as `CKN` or `CLKN` flip the phase

A clock with a register on its falling edge gets a step for each of its
edges: SEC reads the level of that clock in every step, as described under
[Multiple Clock Domains](#multiple-clock-domains), also when the design has
one clock. One step for a whole clock period would compare the outputs once
per period and give each input one value per period, so a difference that
shows only between the two edges would stay unseen.

Example: `p` loads `d` on the rising edge of `clk` and `n` loads `p` on the
falling edge. The output `p & !n` is 1 from a rising edge that sets `p` to the
falling edge after it, and 0 at every other time. With a step for each edge
SEC tells it from a constant 0. In the same way a register that loads `d` on
the rising edge differs from one that loads `d` on the falling edge as soon as
`d` changes between the two edges. With a declared reset the outputs are
compared at the rising edge only, as that section describes.

Where a step for each edge is not available (the cases are listed in that
section), every step is an edge of all clocks. A register on a falling edge
and the outputs that read it are then left out of the comparison, with the
`clock-edge` origin. This also holds when only one of the two designs has
such a register: a register on the rising edge is not compared with one on
the falling edge.

A pair in which a design has latches is the exception. The latch abstraction
of [sec-latch-support.md](sec-latch-support.md) needs both edges of a clock
in one step, so SEC keeps that form there and samples the step just before
the positive edge:

1. Positive-edge state updates first.
2. Negative-edge state in the same domain then sees the positive-edge next-state
   value.

This is the phase abstraction of Hasteer, Mathur and Banerjee ("Efficient
equivalence checking of multi-phase designs using phase abstraction and
retiming", ACM TODAES 1998, section 3.1) without two of its conditions: the
article gives each phase its own inputs and compares the outputs of every
phase. For such a pair, a difference that shows only between the two edges of
a clock is therefore not found.

SEC does not compose state updates across different clock domains. Different
domains are treated as separate abstract events, and crossings are not assumed
to be synchronous.

## Registers That Read A Clock

A register can read a clock as data, as in `always_ff @(posedge clk) q <= d ^
clk;`. It loads the value that its input has just after the edge has
happened: its own clock is then 1 for a rising edge and 0 for a falling one,
and a latch reads the level that opens it (IEEE 1800-2017, 9.4.2). An
inverted or gated form of the clock takes the matching value.

Another clock has no such value. With `always_ff @(posedge a_clk) s <=
b_clk;`, `b_clk` can be 0 or 1 at an edge of `a_clk`, and the register is
compared for both.

An asynchronous clear or preset that reads the clock acts at either level of
it, so it is applied for both.

## Gated Clocks

SEC tries to avoid modeling a gated clock as an unrelated clock domain.

When the clock expression can be classified as:

```text
clock_event & enable
```

the state transition becomes:

```text
next_state = enable ? data_next : current_state
```

This means clock gating is modeled as state enable behavior rather than as a
new independent clock when the gate is combinational and fully modelable.
A clock-gate latch in the gating cone is reduced by the latch abstraction in
[sec-latch-support.md](sec-latch-support.md): open while the clock is
low, it is a wire when the state samples, so the gate's enable becomes the latch
data input. A latch open while the clock is high in front of falling-edge
state, as in an OR-gated falling-edge clock, is a wire for the same reason.
Latches the abstraction does not cover stay opaque.

The clock-enable form of a gated clock is the published equivalent model for
a clock-gated flip-flop (Savoj, Berthelot, Mishchenko, Brayton, "Sequential
equivalence checking for clock-gated circuits", IWLS 2012, section 3; Dai,
Khoo, Brayton, "Sequential equivalence checking of clock-gated circuits", DAC
2015, section 2.2). With `F` the clock pin formula and `F(0)`, `F(1)` its
values for the clock low and high, the pin rises with the clock when
`!F(0) & F(1)` and rises as the clock falls when `F(0) & !F(1)`. These are
the directed Boolean derivatives of `F` by the clock (Tucker, "A Transition
Calculus for Boolean Functions", Virginia Tech, 1974, definitions 2-2.1 and
2-2.2; applied to a gated flip-flop clock in Tapia, "Development of Boolean
calculus and its applications", NASA Contractor Report 163802, 1980). A formula for which both or neither can hold is not classified.

## Complex Clock Trees

Routed clock trees can contain many internal clock nets and buffer cells. SEC
tries to classify those as carriers of the same abstract clock event instead of
publishing every clock-tree leaf as a separate input.

The current handling is structural first:

- Top-level clock inputs seed carrier events.
- Internal clock-tree expressions are classified by Boolean relation to known
  carriers.
- Inverters flip phase.
- Buffers preserve phase.
- Gated expressions keep the same domain/phase and expose an enable.

Name-based clock-tree hints are intentionally limited and design-local. They are
used only to recover local routed clock branches inside the same extracted
design, not to relate internal names across the two compared designs.

## Multiple Clock Domains

SEC can extract state from multiple clock domains in one design. However, this
is not full clock-domain-crossing verification.

State on both edges of one clock is handled as described above. For different
domains, SEC does not invent an ordering or timing relation.

During extraction, SEC records a domain for each modeled state bit when the
clock event is known. It then checks whether:

- a state next-state cone depends on state from another clock domain
- an observed output cone depends on state from more than one clock domain

A latch open while its clock is low counts as state of that clock, also where
SEC reads through it. A register or memory word on a clock without a domain
that reads such a latch is skipped.

When a cone reads more than one domain, or a clock has a register on its
falling edge, SEC models the clocks as independent
(Clarke, Kroening and Yorav, "Specifying and Verifying Systems with Multiple
Clocks", ICCD 2003):

- In every step each clock may have an edge or not, as its clock input says
  (section 2.2 of the article). The inputs are free, so every order of the
  edges is a run of the model, simultaneous edges included, whatever the
  frequencies and phases. A step may also have no edge: the data inputs,
  clears and presets may change between edges.
- Both designs read the same clock inputs, so they see the same edges.
- A flip-flop takes its next value in a step where its clock has an edge and
  otherwise keeps its value, through a multiplexer on its next value (Ganai
  and Gupta, "Efficient BMC for Multi-Clock Systems with Clocked
  Specifications", ASP-DAC 2007, section III.A). As the cell defines them, an
  asynchronous clear or preset acts in every step, with or without an edge,
  and a synchronous reset or set only in a step with an edge. As in the
  single-clock model, a clear or preset shows in the step after the one where
  it is active.
- A memory word is written only in a step where its write clock has an edge
  (Velev, Bryant and Jain, "Efficient modeling of memory arrays in symbolic
  simulation", CAV 1997, section 4).
- Outputs are compared in every step.

Example: a register `a` on clock `clk_a` feeds a register `b` on clock
`clk_b`. In a step where only `clk_b` has an edge, `b` takes the value of `a`
and `a` keeps its value; in a step where both have an edge, `b` takes the old
value of `a`.

A clock with a register on its falling edge is modeled with its level
(section III.A and figure 4 of the same article by Ganai and Gupta):

- The clock input gives the level of the clock in the step, and one added
  register holds the level of the step before: the clock delayed by one step
  (Cheng, "Gate-level test generation for sequential circuits", ACM TODAES
  1(4), 1996, section 2.1 and figure 12). A step where the level stays has no
  edge.
- A step where the level goes from low to high is the rising edge, and a step
  where it goes from high to low is the falling edge. Each register takes its
  next value at its own edge and otherwise keeps its value.
- The level before the first step is fixed in a proof. As the article takes
  one case of the initial phases at a time, SEC runs the proof once with the
  clock low before the first step and once with it high; several such clocks
  give every combination. The designs are equivalent where every case proves
  it, and a difference in one case is a difference.

Example: `tck` has register `a` on its rising edge and register `b`, which
samples `a`, on its falling edge. With `tck` low before the first step and
then high, high and low in three steps, `a` loads in the first step, nothing
loads in the second and `b` takes the value of `a` in the third.

Each register keeps its own unknown power-up value, so no power-up relation
between the designs is assumed. Like the single-clock model, this model has no
setup and hold times and no metastability: it proves the designs equal under
any interleaving of edges, not that a crossing is safe. Clocks that the
system drives together, or at a fixed ratio, are still independent here:
designs that agree only for such clocks are reported different.

Once the model applies, it covers every register of the two designs, also
those behind outputs on one clock. An asynchronous clear then
acts between the edges of its own clock, so a register with an asynchronous
clear and one cleared at its next edge are told apart, which the previous
rule does not do.

The model applies when every flip-flop and every memory samples an edge of a
clock input; a state that keeps its value in every step needs no clock. A
gate on the clock of a register is modeled as the clock is, which the clock
model of the same article also does for a gated clock: one added register
holds the level of the gated clock pin in the step before, and the register
behind the gate loads in a step where that pin goes from low to high. A gate
can also open between two edges of its clock, for example when its enable
rises while the clock is high, and no step of the model shows that edge. So
the gate has to keep the pin low at one level of the clock and, at the other
level, read only registers without a gate that load on the edge leaving that
level. Example: a memory clocked by `!clk & en`, where `en` comes from
registers on the rising edge, loads at each falling edge of `clk` where `en`
is 1. The previous rule stays for a design with latches, a gate that does not
keep to this, a clock that is not an input, a clock input
that an output or state on another clock reads as data, or a memory with a
reset, several write clocks or a read through a register. A register that
reads its own clock reads the value its edge leaves, 1 after a rising edge and
0 after a falling one, so the model applies to it. Under that rule an output whose cone spans more
than one domain is skipped with the `multi-clock-domain` origin, and in a
pair without latches a register on a falling edge is left out with the
`clock-edge` origin. A memory with
one write clock, no reset and a direct read belongs to the domain of its write
clock. Another memory, and a register whose clock is not recognized, belong to
no domain, so a cone that crosses clocks through them is compared as if every
step were an edge of all clocks.

Both designs are compared with the previous rule when they do not have the
same clocks with edges of their own or the same clocks with falling-edge
registers.

When a reset is declared, the clocks are not free: the reset cycles load a
register only at an edge of its clock, and with free clocks a register set
only by a synchronous reset could stay unknown after them. A pair with one
clock that has falling-edge registers then gets that clock on a schedule
(the clock schedules of the same article): a rising edge and a falling edge
in turn, each a step. A clock cycle is two steps, in the reset cycles and
wherever else cycles are counted. With the schedule:

- No step lies between two edges. An input that a register reads without an
  edge of its clock, through an asynchronous control or the gate of its
  clock, has to be a declared reset port, which keeps its value after the
  reset cycles.
- The outputs are compared at the rising edge, where the logic around the
  design reads them: the comparison is a property clocked on that edge (the
  clocked specifications of the same article). Two designs whose outputs
  differ only between the two edges of a period are equivalent. The verdict
  then means equal at every rising edge (Melham, "Formalizing abstraction
  mechanisms for hardware verification in higher order logic", Technical
  Report UCAM-CL-TR-201, University of Cambridge, 1990, sections 6.1 and 6.2).
- The proof runs once with the clock low before the first step and once with
  it high, as above.

Example: one design reads a value from a memory on the falling edge and
drives it to an output; the other keeps a copy of that value in a register
on the rising edge and drives the copy. The second design shows a new value
half a period earlier, and at every rising edge the two outputs are the same:
the designs are equivalent. A register that loads `d` on the falling edge is
still told from one that loads `d` on the rising edge, because the two hold
different values of `d` at a rising edge.

Another pair with a declared reset is compared with the previous rule.

In a counterexample, the value of a clock input in a step says whether that
clock has an edge in it. The waveform and the replay testbench raise the
clock in the middle of those steps only, and lower it where the next step
begins. For a clock with falling-edge registers the value is the level of the
clock in the step: the waveform and the replay move that clock in the middle
of the steps where its level changes, from the start level of the case that
found the difference.

## CDC Boundary

SEC clock handling is not CDC analysis.

The current model does not prove synchronizer correctness, metastability
containment, handshakes, asynchronous FIFO protocols, or clock-ratio
relationships. If a design has CDC logic, SEC may prove outputs whose cones
span domains with the independent edges above: the designs then agree for
every order of edges, which says nothing about metastability or timing. An
output it skips should be read as "outside this SEC timing model", not as a
CDC pass or fail.

## Reports And Coverage

When SEC skips observed outputs due to clock-domain mixing, the main log reports
partial coverage:

```text
SEC checked-output coverage: <percent> (<covered>/<existing> covered/existing outputs)
```

The skipped reason is summarized as `multi-clock-domain`, or as `clock-edge`
for an output that reads a register on a falling edge where that edge has no
step of its own.

When `--report-skipped-pos` or `report_skipped_pos: true` is enabled, SEC may
also write:

```text
skipped_multi_clock_domain_pos.txt
```

This file lists observed outputs skipped because their cones span more than one
extracted clock domain. The report is emitted only when there are entries.

Other skip reasons can hide a multi-clock-domain concern. For example, if an
output is already skipped because it depends on reset-unanchored state, that
reset-unanchored reason may be the reported coverage blocker.

## Practical Reading Of Results

Use this interpretation when reviewing SEC output:

| Observation | Interpretation |
| --- | --- |
| Full coverage on a single-clock design | SEC modeled the clocked state under one abstract event. |
| Full coverage on a multi-clock design | Covered observed outputs did not require an unsupported cross-domain timing assumption under the extracted model. |
| Partial coverage with `multi-clock-domain` skips | Some observed outputs crossed extracted clock domains and were intentionally skipped. |
| Partial coverage with `clock-edge` skips | Some observed outputs read a register on a falling clock edge in a comparison that has no step for that edge. |
| Partial coverage with reset/unconnected/loop skips | Those issues blocked coverage first; the run does not prove whether skipped outputs are also CDC-sensitive. |
