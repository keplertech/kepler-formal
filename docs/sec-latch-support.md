# SEC Latch Support

When two designs are compared, a latch is modelled as it is: it shows its data
while its enable is on and keeps its value otherwise, in every step, and a step
is a moment in time ([sec-clock-handling.md](sec-clock-handling.md)). Chains of
latches, latches read on both clock edges and latches that drive a clock need no
rule of their own there. Left out are a latch with a clear or preset pin and a
latch in a true loop.

The rest of this document is about property checking, where a step is a whole
clock cycle: which latches can be modelled, the form each one takes in the
transition system, what stays opaque, and how that is reported. The short
reference version lives in [sec-sequential-models.md](sec-sequential-models.md);
the clock terms used below (domain, phase, carrier, clock event) are defined in
[sec-clock-handling.md](sec-clock-handling.md#property-checking).

## 1. Summary

The model does not follow level-sensitive timing. Each latch is classified once,
during extraction, into one of four forms, or left opaque:

| Enable of the latch | Form in the transition system |
| --- | --- |
| A clock phase, open while the clock is high (`clk`, or `clk & g`) | Negative-phase state. The latch closes at the falling edge. A wire when only falling-edge state reads it. |
| A clock phase, open while the clock is low (`!clk`) | A wire. The latch is open when the positive-edge state samples. Positive-phase state, as in the next row, when falling-edge state reads it. |
| A gated low phase (`!clk & g`) | Positive-phase state that is transparent within the step. |
| Data logic, not a clock phase | Data-enabled state that is transparent within the step. |

The first three forms are the *latch abstraction*; the fourth is the
*data-enabled latch model*. Both are on by default:

| CLI | YAML | Default | Effect when off |
| --- | --- | --- | --- |
| `--latch-abstraction <bool>` | `latch_abstraction: <bool>` | `true` | Every latch output is opaque, the behavior before latch support. This also disables the data-enabled model, because latches never reach transition construction. |
| `--data-latch-model <bool>` | `data_latch_model: <bool>` | `true` | Latches whose enable is not a clock phase are opaque; the abstraction still applies to the others. |

In a comparison of two designs only `--latch-abstraction false` has an effect: it
leaves every latch out. The run log states both settings at startup
(`SEC latch abstraction: enabled` and `SEC data-enabled latch model: enabled`).

## 2. Input: the latch model

Naja records a latch as a sequential model of kind `Latch`. Its `clockedOn`
expression is the level-sensitive enable, `nextState` is the data, and the
model may carry `clear` and `preset` expressions and the mapping from the
physical output pins, true and complemented, to the state. Models come from
Liberty `latch` groups, from the built-in latch primitive the SystemVerilog
frontend infers for incomplete assignments, or from Python primitive
descriptions. SEC never infers latch behavior from cell or pin names: a cell
without a latch model is an ordinary opaque cell.

For an active-high latch the level-sensitive behavior is

```text
q_next = enable ? data : q
```

The forms below are the ways SEC approximates that behavior at the step
boundaries where it compares the two designs.

## 3. Classification

For each latch, transition construction proceeds in this order.

1. **Connectivity.** A pin with no net at all is recorded as a connectivity
   skip with the reason `its pin is not connected`; the latch state and the
   state depending on it are skipped and the rest of the design is still
   proved. A pin on a net without a driver is a no-driver skip, as for any
   cell.
2. **Enable classification.** The enable cone is built and classified by the
   clock model. When the enable is a clock carrier, its inversion, or a clock
   gated by data (`clk & g`, `!clk & g`), the result is a clock event: a
   domain, a phase, and the gate `g` when present. Otherwise there is no clock
   event and the enable is data logic. An input that only opens latches is
   data logic too: a latch follows the level of its enable, and only a
   register, a memory write or a property reads an edge (IEEE 1800-2017,
   9.2.2.2 to 9.2.2.4). It is a clock as soon as one of the two designs, or a
   property, reads an edge of it. With `always_latch if (!en) q = a;` and no
   other use of `en`, `q` keeps its value while `en` is 1.
3. **Clear and preset.** The clear and preset cones are built. A cone that
   folds to constant false, for example a pin tied to its inactive level,
   never fires and is ignored. A clear or preset that can fire makes the latch
   opaque with the reason `latch with clear or preset is not supported`.
4. **Form.** The table in section 1 decides the form. Two checks can still
   make the latch opaque:
   - On the abstraction path, a latch whose data input reads another latch is
     opaque: `latch data input reads another latch; cascaded latches are not
     reduced`. The published method assumes alternating phases and does not
     reduce such chains.
   - On the transparent paths, a latch whose output reaches a clock is opaque
     (`latch drives a clock` or `data-enabled latch drives a clock`), because
     clock events must resolve to a top-level clock.
   When the data-enabled model is off, a latch without a clock event is opaque
   with the reason `latch enable does not resolve to one phase of a clock`.

A latch with a complemented output pin gets the complement of its next-value
expression for that pin. When the latch becomes a wire, both pins are replaced.

## 4. Latch abstraction

The abstraction follows phase abstraction (Hasteer, Mathur, Banerjee,
"Efficient equivalence checking of multi-phase designs using phase abstraction
and retiming", ACM TODAES 1998) inside the two-phase composition that the clock
model already uses for negative-edge flip-flops: positive-edge state samples
first, and negative-edge state in the same domain then sees the positive-edge
next-state values.

- **Open while the clock is high.** The latch holds the value it captured
  when the clock fell, so it is negative-phase state with `next = data`. A
  gated enable `clk & g` is folded by the clock model into the usual
  clock-enable form, `next = g ? data : q`.
- **Open while the clock is high, read on the falling edge.** What a reader
  sees of a latch depends on the phase it samples in (NASA CR-4521, section
  4.1.1). A reader on the rising edge samples as the latch opens and sees the
  held value, the state above. A reader on the falling edge samples as the
  latch closes, when the latch still passes its data input, so for that
  reader the latch is a wire. Once every next-state expression is built, each
  such latch is classified by its readers:
  - no falling-edge reader: it stays negative-phase state;
  - only falling-edge readers in the latch's own clock domain: the state
    variable is replaced by the data formula and removed from the state, as
    for a latch open while the clock is low;
  - readers of both kinds: no single replacement serves both, and the latch
    is opaque with the reason `latch open while the clock is high is read on
    both clock edges`;
  - it gates the write clock of a memory word: the latch is not replaced, it
    is opaque with the reason `latch open while the clock is high gates the
    write clock of a memory`, and the memory is left out.

  Observed outputs count as rising-edge readers, since outputs are compared
  with the positive-edge state. A memory word counts with the edge that
  writes it, and an asynchronous memory read with whatever reads its data:
  a register on the falling edge that reads a word addressed through such a
  latch is a falling-edge reader of the latch. This is
  the gated falling-edge clock case: an OR gate holds the clock high while
  disabled, behind a latch open while the clock is high, and the flop's clock
  enable becomes the latch data input.
- **Open while the clock is low.** When the positive-edge state samples, the
  latch is open: its output is its data input. The state variable is replaced
  by the data formula in every next-state and output expression and removed
  from the state. This is the integrated clock-gate case: the gate's enable
  becomes the latch data input, and the gated clock resolves through it.
- **Open while the clock is low, read on the falling edge.** A latch keeps its
  value through the other level of its own clock (Paykin, Huffman, Zimmerman,
  Beerel, 2020, section III.B). State on the falling edge samples as the latch
  opens and reads the value it held through the high phase, which it took at
  the rising edge. The latch is then kept as positive-phase state, in the form
  of the next item: positive-edge readers still see its data, and
  falling-edge readers the stored value. For a register `d` on the rising
  edge, a latch `q` open while the clock is low and a register `z` on the
  falling edge, `z` gets the value `d` had before the last rising edge.
- **Read on another clock.** The edge of another clock comes while the latch
  is open or while it is held, so no form serves that reader. The latch counts
  as state of its own clock domain, also where it is a wire: a register, a
  memory word or an output that reads it and is on another clock, or on a
  clock SEC does not recognize, is skipped as a clock crossing. So is a word
  of a memory that SEC keeps as a memory, that is written on the falling
  edge and that reads a latch open while the clock is low.
- **Open while the clock is low with a gated enable** `!clk & g`, as in a
  latch-based storage array with a registered write enable. When the
  positive-edge state samples, the latch holds `g ? data : q`, the same
  step-transparent form as a data-enabled latch, so it is kept as
  positive-phase state with that next value. Positive-edge readers see the
  next value. Negative-phase readers keep the stored value: the latch was held
  through the high phase, and the phase composition already supplies its next
  value to them.

The method assumes that a latch on one phase feeds logic read on the other
phase. A latch reading a latch breaks that assumption, so such chains are not
reduced and stay opaque. A latch open while the clock is low that addresses an
asynchronous memory read is opaque when falling-edge state reads that data:
`latch open while the clock is low addresses a memory read on the falling clock
edge`.

## 5. Data-enabled latch model

A latch whose enable is data logic, typically inferred from an incomplete
assignment in RTL, is state on the global step with next value
`enable ? data : q`. Its readers see that next value rather than the stored
one, so within a step the latch is transparent when open and holds when
closed. This is the synchronous latch lowering that open-source formal flows
apply to latches before a proof.

- **Cascades.** A data-enabled latch reading another one sees that one's
  value for the step. The next-value expressions are resolved in dependency
  order, so a cascade ripples through within the step.
- **Loops.** Latches that can be open together in a loop have no order and
  stay opaque: `data-enabled latch in a loop of latches open together`.
- **Readers.** The latch variable is replaced by the next-value expression in
  every positive-phase next-state expression and in every observed output.
  Negative-phase readers are rewritten too, except for the low-phase latches
  of section 4 that are kept as state, which they read as stored. One
  substitution memo is
  shared across all readers, so logic common to many expressions is rewritten
  once. After the rewrite, complemented-state relations that named a
  data-enabled latch are dropped, since the complemented pin now carries its
  own expression.

## 6. Reset and initial state

Kept latch state, whether negative-phase, positive-phase or data-enabled, is
ordinary state: reset bootstrap and initial-state handling apply to it exactly
as to flip-flops (see [sec-reset-bootstrap.md](sec-reset-bootstrap.md)). A
latch reduced to a wire has no state and no initial value. Asynchronous clear
and preset are not modeled; a latch whose clear or preset can fire is opaque.

## 7. Reporting and diagnostics

An opaque latch is handled like any opaque cell: each of its physical outputs
is marked opaque with the reason above, top-level outputs whose cones reach it
are skipped, and `--report-skipped-pos` lists them in
`skipped_opaque_cells_pos.txt` with the output, cell, pin and reason. The run
log summarizes the skipped outputs. With `--latch-abstraction false` the reason
is `Naja latch sequential models are not supported by SEC`.

With `KEPLER_SEC_DIAG=1` two lines report the rewrites:

```text
SEC diag: latch abstraction wires=<n> stale_references=<m>
SEC diag: data-enabled latches=<n> rewritten_readers=<m>
```

`wires` and `data-enabled latches` count the latches of each kind;
`rewritten_readers` counts the expressions that changed; `stale_references`
counts remaining uses of a replaced variable and is expected to be zero.

## 8. Limits

- No generic level-sensitive semantics: a latch is modeled only in the forms
  of section 1. Behavior between step boundaries, including the order in which
  several transparent latches settle, is not modeled.
- Chains of clock-phase latches are not reduced.
- Outputs are compared once per clock cycle, just before the rising edge, with
  one value of each input per cycle. A latch open while the clock is high
  therefore matches a falling-edge register, and a pulse of an enable between
  two rising edges is not seen.
- A latch open while the clock is high that is read on both clock edges stays
  opaque.
- A latch whose output reaches a clock, a latch whose clear or preset can
  fire, and a loop of data-enabled latches stay opaque.
- Phase is relative to one clock domain; outputs whose cones span several
  domains follow the rules in [sec-clock-handling.md](sec-clock-handling.md).

## References

- IEEE Std 1800-2017, 9.2.2.2 to 9.2.2.4: combinational and latched logic
  follow every change of what they read, sequential logic an event.
- Paykin, Huffman, Zimmerman, Beerel, "Formal Verification of Flow Equivalence
  in Desynchronized Designs", arXiv 2004.10655, 2020, section III.B: a latch
  is transparent or opaque by the level of its own clock and keeps its value
  at every other event.
- Clarke, Kroening, Yorav, "Specifying and Verifying Systems with Multiple
  Clocks", ICCD 2003, section 2.2: the edges of two clocks come in any order.
- Hasteer, Mathur, Banerjee, "Efficient equivalence checking of multi-phase
  designs using phase abstraction and retiming", ACM Transactions on Design
  Automation of Electronic Systems, 1998.
- Fura, Windley, Cohen, "Towards the Formal Specification of the Requirements
  and Design of a Processor Interface Unit", NASA Contractor Report 4521,
  1993, section 4.1.1: the value a latch shows depends on the clock phase in
  which its reader samples.
- NASA Contractor Report 189698, 1992, section 3.1.1: an edge-triggered
  element as a pair of latches on opposite phases.
- Payne, "Fault tolerant computing testbed: a tool for the analysis of
  hardware and software fault handling techniques", Naval Postgraduate School
  thesis, 1998, pp. 60-61: a transparent latch passes its input while the
  enable is high and holds it from the high-to-low transition.
- Altera, "Quartus II Handbook", volume 1, chapter 6, 2004: an AND gate gates
  a rising-edge clock and an OR gate a falling-edge clock; a clock-enable
  register with a multiplexer performs the same function as a gated clock.
