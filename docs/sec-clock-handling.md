# SEC Clock Handling

This document describes how clocks, registers, latches and clock gates are
modelled when two designs are compared, and how a step differs from a clock
cycle. Combinational LEC does not use this model. Property checking uses
another one, described [at the end](#property-checking).

There is no switch: every pair of designs, every engine (`k_induction`, `imc`,
`pdr`) and every encoding uses the model below.

## A Step Is A Moment, Not A Clock Cycle

A clock is an input like any other ([C96], section 2.1). A step is a moment in
which any input of the top design may change, clocks and resets included, or
stay as it is. One clock cycle is therefore at least two steps: the clock
rises in one and falls in another.

```text
step      0   1   2   3   4
clk       0   1   1   0   1
d         0   0   1   1   1
q         ?   0   0   0   1      q loads d where clk rises
```

A design is a collection of functions, one for each register and output, that
give its next value from the values of inputs and registers before and after
the step ([KH03], section 2; [KGHK06], section II). The two designs read the
same inputs. What follows from this:

- **No clock is special.** Two clocks may move together, apart, or not at all,
  in every order. No frequency or phase is assumed, and none can be declared.
- **Both edges count.** A register on the falling edge differs from one on the
  rising edge as soon as `d` changes between the two.
- **Outputs are compared in every step**, not only at a rising edge. Two
  designs whose outputs differ only while the clock is high are different. An
  option compares them [at a rising edge only](#comparing-at-a-rising-edge-only).
- **Resets are free as well.** A reset input may rise again at any time, also
  between two clock edges.

## The Parts

| Part | Value after a step | Source |
| --- | --- | --- |
| Flip-flop | the data from before the step if its clock pin was 0 and is now 1, else its old value | [M90], section 3.1.3 |
| Flip-flop on the falling edge | the same behind an inverter on the clock pin | [C96], section 2.1 |
| Asynchronous clear | 0 while the clear is active | [M90], figure 6.7 |
| Asynchronous preset | 1 while the preset is active | [S06], section 3 |
| Latch | its data while it is open, else its old value | [KH03], example 2.1; [KGHK06], section II |
| Gate on a clock | a gate like any other | |
| Memory | each bit is a flip-flop, see [Memories](sec-sequential-models.md#memories-with-write-ports) | [BCM10], definition 2; [VBJ97], section 1 |
| Parts wired together | all of the above hold together | [M90], section 3.2.1 |

A clock gate has no rule of its own. The clock pin behind `clk & en` rises
when `clk` rises while `en` is 1, and also when `en` rises while `clk` is 1.
A gate with a latch in front, or with an enable from a register on the falling
edge, has only the first kind of edge and is equal to a register with an
enable. A gate that lost its latch is told apart from one.

An asynchronous clear shows in the step in which it rises, so a register with
an asynchronous clear is told apart from one with a synchronous reset.

Values are 0, 1 or unknown. Inputs are never unknown; "and", "or", "not" and
the step in time each have a rule for unknown values ([KH03], section 4).

**Loops.** The latch of a clock gate may read a register that the gate clocks:
within one step the register then reaches itself. The new values of a step are
a circuit of gates that reads the inputs and the values from before the step
([KH03], section 2), and this circuit has a cycle. Fixing some inputs to 0 or 1
opens it: a low clock closes the gate, a high one closes the latch. The piece
that is left computes what the circuit does for these inputs, and the pieces
together make an equivalent circuit without a cycle ([E03], section 3; [NES08],
sections IV and VII). The two values of a clock are joined by the Shannon
expansion ([B86], section 1.1). If a piece still has a cycle, the loop is a true
one, and what reads it is not compared.

## What Is Not Modelled

An output behind one of these is left out. Nothing is said about it, the log
lists it, and the result is at best `partially proved`:

| Left out | Why |
| --- | --- |
| A memory with more bits than `--sec-memory-bit-limit` | a limit on the work, see [Memories](sec-sequential-models.md#memories-with-write-ports) |
| A memory bit that two always blocks can write | no published rule orders the two writes |
| A memory of a library cell | the cell does not show the clock of its reads |
| A preset, unless the design has one asynchronous set or reset signal in all | the condition of [S06], section 3 |
| A register with a clear and a preset | the same |
| A latch with a clear or preset pin, also one that is tied off | no published rule was found |
| A register whose clock reads a net without a driver | the edge is unknown |
| A bidirectional port that the design reads back while it may drive it | the value on a conflict is not defined |
| A true loop | it has no value |
| A register whose clear or preset is made by a register | see below |
| A register or latch whose clock or enable is moved by a register in the same step | see below |
| A register that reads its own clock as data | see below |

The last three are ours. In each the flip-flop rule above gives another value
than the language does, because the rule reads everything from before the step:

```verilog
always_ff @(posedge clk) begin p <= d; half <= ~half; end
always_ff @(posedge half) q <= p;    // Verilog: the new p. The rule: the old p.
```

`half` rises after `p` has changed, so in Verilog `q` takes the new value. The
check is exact: a solver decides whether a register can move the clock pin at
all, so a clock gate with a latch is not affected.

## The Proof

The comparison starts at the declared start values of the registers or at the
end of a declared reset, during which the one clock or the named clocks run; see
[sec-reset-bootstrap.md](sec-reset-bootstrap.md). From there the outputs are
proved equal in every step, for all inputs. An output that can be unknown there is
proved only when its logic is equal between matching registers.

Bounds that the user gives, `max_k` and the reset cycles, count clock cycles.
Everything that a run reports counts steps: the bound of a proof, the step of
a counterexample, the frames of its trace.

In a counterexample the value of a clock input is its level in that step. The
waveform and the testbench move the clocks where the trace moves them.

## Comparing At A Rising Edge Only

`--sec-compare-at-rising-edge <clock>` (`sec_compare_at_rising_edge`) compares the
outputs only where the named clock rises. Off when not given. Example:

```verilog
always_ff @(posedge clk) p <= d;
assign y = p;                         // design0

always_ff @(posedge clk) p <= d;
always_ff @(negedge clk) q <= p;
assign y = q;                         // design1: half a clock later
```

The two are different in every step, because `y` of design1 still shows the old
value while the clock is high. At the next rising edge both show the new one, so
with `--sec-compare-at-rising-edge clk` they are equal.

This is a property on a clock: `p@clk` has to hold where `clk` ticks ([GG07],
section II.A, rule R1). Here `p` says that the two outputs are equal. The values
are the ones just before the edge, as an assertion on this clock samples them (IEEE
1800-2017, 16.5.1), and as a register on this edge loads them.

- **All the rest stays as it is.** Inputs and resets are free in every step, and
  the registers take both edges. Only the place where the outputs are compared
  changes, in every proof step and for the
  [outputs that can be unknown](sec-reset-bootstrap.md) as well.
- **Such a proof says less.** A register on the falling edge, a latch, or a pad
  outside the design can see a difference that it does not cover. The log
  repeats the clock next to the result.
- **The clock has to be named**, also when there is only one. SEC stops with exit
  code 5 when the name is no clock of the designs.
- **A reported difference** is in the last step before the edge, so the clock is
  low in it.

## Clock Crossings

SEC compares two designs. It is no analysis of clock domain crossings: it does
not check synchronizers, handshakes, metastability or clock ratios. The model
has no delays. Two designs proved equal agree for every order of the clock
edges, which says nothing about whether a crossing is safe. Two clocks that
the system drives together are independent here, so designs that agree only for
such clocks are reported different.

## Property Checking

Property checking (`-v fpv`) reads one design, and with one clock a step there
is a whole clock cycle. Designs with several clocks are described in
[property-checking.md](property-checking.md). This section describes how a
clock pin is recognized as a clock for that model.

Three concepts are used:

| Concept | Meaning |
| --- | --- |
| Clock domain | The source clock event, usually a top-level clock input such as `clk`. |
| Clock phase | Whether the state samples on the positive or negative edge of that domain. |
| Clock enable | Gating logic that controls whether a state update happens on that event. |

### Carrier Classification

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

### Both Edges Of One Clock

Where a step is a clock cycle, positive-edge state updates first, and
negative-edge state of the same domain then sees the next value of the
positive-edge state. This is the phase abstraction of Hasteer, Mathur and
Banerjee ("Efficient equivalence checking of multi-phase designs using phase
abstraction and retiming", ACM TODAES 1998, section 3.1). Latches take the
forms of [sec-latch-support.md](sec-latch-support.md).

### Gated Clocks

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

### Complex Clock Trees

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

## Reading The Result

| Observation | Meaning |
| --- | --- |
| Full coverage | Every output was compared in every step, for every order of the clock edges. |
| Outputs listed with "is not modelled" | They read one of the parts [above](#what-is-not-modelled). |
| Outputs without a known value | A register behind them has no start value and no declared reset reaches it; see [sec-reset-bootstrap.md](sec-reset-bootstrap.md). |
| A difference while the clock is high | It is real: outputs are compared in every step. |

`--report-skipped-pos` (`report_skipped_pos: true`) writes the outputs that are
left out, with the cell and the reason; see
[sec-flags-spec.md](sec-flags-spec.md#boundary-and-skipped-reports).

## References

- [B86] R. E. Bryant, "Graph-based algorithms for Boolean function
  manipulation", IEEE Transactions on Computers 35(8), 1986.
- [BCM10] J. Baumgartner, M. Case, H. Mony, "Coping with Moore's Law (and More):
  Supporting Arrays in State-of-the-Art Model Checkers", FMCAD 2010.
- [C96] K.-T. Cheng, "Gate-level test generation for sequential circuits", ACM
  Transactions on Design Automation of Electronic Systems 1(4), 1996.
- [E03] S. A. Edwards, "Making Cyclic Circuits Acyclic", DAC 2003.
- [GG07] M. K. Ganai, A. Gupta, "Efficient BMC for Multi-Clock Systems with
  Clocked Specifications", ASP-DAC 2007.
- [KGHK06] D. Kaiss, S. Goldenberg, Z. Hanna, Z. Khasidashvili, "Seqver: A
  Sequential Equivalence Verifier for Hardware Designs", ICCD 2006.
- [KH03] Z. Khasidashvili, Z. Hanna, "SAT-based methods for sequential
  hardware equivalence verification without synchronization", Electronic
  Notes in Theoretical Computer Science 89(4), 2003.
- [M90] T. F. Melham, "Formalizing abstraction mechanisms for hardware
  verification in higher order logic", Technical Report UCAM-CL-TR-201,
  University of Cambridge, 1990.
- [NES08] O. Neiroukh, S. A. Edwards, X. Song, "Transforming Cyclic Circuits
  Into Acyclic Equivalents", IEEE Transactions on Computer-Aided Design of
  Integrated Circuits and Systems 27(10), 2008.
- [S06] A. Smrcka, V. Rehak, T. Vojnar, D. Safranek, P. Matousek, Z. Rehak,
  "Verifying VHDL Designs with Multiple Clocks in SMV", FMICS 2006.
- [VBJ97] M. N. Velev, R. E. Bryant, A. Jain, "Efficient Modeling of Memory
  Arrays in Symbolic Simulation", CAV 1997.
