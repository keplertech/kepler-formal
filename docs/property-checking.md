# Property Checking

Kepler Formal can prove the `assert`, `assume` and `cover` statements written
in a SystemVerilog design. This mode checks one design against its own
properties; it does not compare two designs.

```text
SystemVerilog + assertions → frontend keeps each assertion and the signals it reads
                           → the assertion is translated into logic
                           → one monitor per property → PDR, k-induction or IMC
                           → proved / failed with a trace / covered / ...
```

## CLI

```sh
kepler-formal -sv -v fpv \
  --sec-reset-cycles 2 --sec-reset-port rst_n=0 \
  design_pkg.sv design.sv
```

| Flag | Default | Meaning |
| --- | --- | --- |
| `-v fpv`, `--verification fpv` | | Selects property checking. Only SystemVerilog input is supported. |
| `--top <name>` | the single top module | Top module. |
| `-f <file>` | | SystemVerilog file list, passed to the frontend. |
| `-k <n>`, `--max-k <n>` | `32` | Proof and search bound of the engine. |
| `--sec-engine <engine>` | `pdr` | `pdr`, `k_induction` or `imc`. |
| `--induction-steps <n>` | `0` | With `pdr`, each check first tries induction over at most `n` steps, and no more than the bound. |
| `--sec-reset-cycles <n>` | none | Number of cycles the reset ports are held active, at most 4096. |
| `--sec-reset-port <name=0\|1>` | none | A reset input and the value that puts the design in reset: `rst_n=0` for an active-low reset, `rst=1` for an active-high one. The port has this value in the reset cycles and the other value afterwards. Repeatable. |
| `--output-dir <dir>` | `kepler_formal_results` | Folder that receives the files of the run. See [Files of a run](#files-of-a-run). |
| `--cex-vcd-dir <dir>` | none | Also writes the waveform of every failed assertion and covered cover into `<dir>`, as one flat set of files. See [Counterexample waveforms](#counterexample-waveforms). |

The reset flags are the ones of SEC, with the same syntax. Other flags are not
accepted with `-v fpv`, and the mode is not available yet from a YAML
configuration. From Python the same check is `check_properties()` on a design
loaded by NajaEDA; see [Python API](python-api.md#check-properties).

Without reset flags, `imc` finds failures but leaves every other property
`inconclusive`; use `pdr` or `k_induction` there.

## Supported properties

A property is supported when it is a safety property, or uses one of the
liveness forms listed below. Anything else is reported as
`unsupported` with the reason; it is never dropped and never counted as
proved.

Each form is explained, with the monitor it becomes, in
[Property Forms](property-forms.md). The regression on modules of two
open-source projects is described in
[Property-checking regression](fpv-regression.md).

| Part | Supported |
| --- | --- |
| Statements | `assert property`, `assume property` and `cover property` written as module items. Immediate assertions `assert (expr)`, `assume (expr)` and `cover (expr)` in an `always` block, also deferred (`#0`, `final`) and as module items. The label is the property name; without a label the name is the kind and the line, for example `assert_line42`. Action blocks are ignored. |
| Clock | `@(posedge c)`, `@(negedge c)` and `@(edge c)` of a signal or of an expression, `@(c)`, lists with `or` or a comma, a condition with `iff`, the name of a clocking block and `$global_clock`; written in the property or taken from `default clocking`, also several in one property. An immediate assertion has the clock of its block. |
| Disable | `disable iff (expr)` and `default disable iff`. |
| Expressions | Packed signals of the module, constants and parameters; logical, bitwise and reduction operators; `==`, `!=`, `==?`, `!=?`, `<`, `<=`, `>`, `>=`; `+`, `-`, `*`, `**` with a constant exponent that is not negative, and `/` and `%` by a constant that is not zero; shifts; `?:`; `inside`, also with wildcard bits; concatenation and replication; casts to a size, a sign or a packed type; a `min:typ:max` expression, which takes its middle value; bit selects, part selects with constant bounds or with a variable base, and packed structure fields; `$past(x)`, `$past(x, n)`, `$past(x, n, enable)`, `$rose`, `$fell`, `$stable`, `$changed`, also with their own clocking event, `$onehot`, `$onehot0`, `$countones`, `$isunknown`, `$sampled`, `$signed`, `$unsigned`; the functions of the global clock `$past_gclk`, `$rose_gclk`, `$fell_gclk`, `$stable_gclk`, `$changed_gclk`, `$future_gclk`, `$rising_gclk`, `$falling_gclk`, `$steady_gclk` and `$changing_gclk`; `s.triggered` and `s.matched` for a named sequence `s`. Widths and signs follow the SystemVerilog rules. |
| Sequences on the left of `\|->` or `\|=>` | Boolean, `##N`, `##[M:N]`, `##[M:$]`, `[*N]`, `[*M:N]`, `[*M:$]`, also on a sequence and with a count of zero, `[->N]`, `[->M:N]`, `[->M:$]`, `[=N]`, `[=M:N]`, `[=M:$]`, `or`, `throughout`, `intersect`, `and`, `within`, `first_match`. |
| Sequences on the right | Boolean, `##N`, `[*N]`, and one final delay window `##[M:N] expr`. Any sequence of the row above whose matches have an upper bound on their length, with windows and repetition ranges in any place. Also inside `strong(...)` or `weak(...)`. Without such a bound, in the weak form: delays, `[*M:$]`, `[->N]`, `[=N]`, `or`, `throughout`, `intersect`, `and`, `within` and `first_match` in any place, as in `expr[->1] ##1 expr`. |
| Properties | Boolean, `seq \|-> prop`, `seq \|=> prop`, `not seq`, also `not strong(seq)`, `not weak(seq)` and `not` of an `or` of them, `and`, `or` with a Boolean on one side or between sequences, `implies` with a Boolean on the left, `iff` between two Booleans, `if`/`else`, `case`, `nexttime` and `s_nexttime`, also with `[N]`, `always`, `always [M:N]`, `always [M:$]`, `s_always [M:N]`, `eventually [M:N]` and `s_eventually [M:N]` on a Boolean or on a sequence of fixed length, weak `until` and `until_with` with a Boolean on the right, `accept_on`, `reject_on`, `sync_accept_on` and `sync_reject_on`. Named `property` and `sequence` declarations with arguments. |
| Liveness | `s_eventually` and `s_eventually [M:$]` on a Boolean, on a sequence of fixed length or on `always` of a Boolean, `strong(...)` of a sequence that ends in `##[M:$] expr`, `s_until` and `s_until_with` with a Boolean on the right, alone, on the right of an implication or under `accept_on`, in an `assert`. In an `assume`, the forms `s_eventually expr` and `expr \|-> s_eventually expr`. |
| Covers | Sequences, and an implication with a left side of fixed length and a sequence on the right. |

Not supported yet: the other liveness forms (`s_eventually` on a sequence
whose matches differ in length, `s_eventually [M:N]` on `always`, a strong
sequence, a strong `until` form or `s_eventually always` in an `assume`),
a liveness form on the falling clock edge, local variables, the followed-by
operators `#-#` and `#=#`, a sequence without an upper bound on the length of
its matches in `strong(...)`; `or` of a strong and a weak sequence when the
strong one has no upper bound on the length of its matches or the ticks of
the clock may stop, or when `first_match` is inside `intersect` or `within`;
`not` of a sequence with `[->M:$]` or `[=M:$]`, or with `intersect`, `and`,
`within` or `first_match` without an upper bound, that is not written
`strong(...)`, `not weak(s)` of a sequence without an upper bound, `not` of a
sequence with `first_match` inside `intersect` or `within` and a part on
another clock, `not` of a
property that is not a sequence, `or` between two properties that are not
Booleans or sequences, `implies` between two properties that are not
Booleans,
`iff` of properties, `until` with a right side that is not a Boolean,
`reject_on` on a property with a liveness part, a cover of an implication
whose left side has matches of several lengths, and in expressions: a power
with an exponent that is a signal or is negative, a multiplication, power,
division or modulo wider than 64 bits, a division or modulo by a signal or by
zero, `triggered` on a sequence with a local variable, an index or a part
select with constant bounds outside its vector, and constants with unknown
bits outside a wildcard comparison.

With several clocks, these are not supported yet: a choice of matches before
a change of clock on the right of an implication, an operator followed by a
part on another clock right after a change of clock, and the functions on the
next tick of the global clock in a design with several clocks, on the falling
edge or in a property that is not on the global clock. Under a clock with
`iff`, a past value in the `iff` condition or in the `disable iff` condition is
not supported.

In a design with latches, a property on the falling clock edge, a property
with a clock that is not the one of the design state, and an immediate
assertion of a block without a clock are not supported yet. An
immediate assertion is supported when its block has one clock edge or none,
and when it reads no variable that the block itself assigns; every case is
listed in [Property Forms](property-forms.md#immediate-assertions).

Sizes are limited: 4096 steps for a delay, a repetition count or the depth of
`$past`, 128 steps and 16384 registers for matches that are followed by their
length, 1024 registers for a sequence on the right without an upper bound,
and 4096 bits for a value. The exact limits are in
[Property Forms](property-forms.md#limits).

The frontend stops the whole run, with the source position, on an assertion
it cannot keep at all: a concurrent assertion inside procedural code,
`restrict property` and `cover sequence`. When it keeps the assertion but not
one of its operands, it warns and goes on, and that assertion is then
`unsupported`: a whole unpacked array or structure, or a signal named by a
path that does not lead into the module or below it. An immediate assertion
never stops the run. An immediate assertion of an `initial` or `final` block,
of a function or of a task is left out.

A property reads a signal of an instance below through one added output per
level of the hierarchy, so the modules in between get one more port for it.
A [free signal](#model) gets one added input per level in the same way.

## Model

- **One step is one rising edge of the design clock.** Signals in a property
  have the value they hold just before that edge.
- **Several clocks.** When the design has registers on more than one clock,
  or a property has another clock than the design, a step is an instant where
  any clock may change, and each clock may change at any step: the clocks
  run at any rate against each other. Registers change at the edges of their
  clock. A counterexample with a loop keeps every clock of a register
  running. The reset window of `N` cycles takes `2N` steps. The model is in
  [Property Forms](property-forms.md#several-clocks).
- **Falling edge.** A property on `@(negedge clk)` is read on the falling
  edge of the same clock period, half a period later. A register that the
  rising edge updates has its new value there. Inputs and all other signals
  have the value of the step: an input changes once per clock period, after
  the falling edge.
- **Immediate assertions.** An immediate assertion of a clocked block is
  checked at each edge of the clock of the block that reaches the statement,
  on the values the edge samples. One of a block without a clock is checked
  in every step.
- **Reset.** With `--sec-reset-cycles N`, the listed ports are held active for
  the first `N` steps and inactive afterwards. Properties are checked from the
  first step after that window. During the window, properties and assumptions
  make no claim and their pending attempts are dropped.
- **Initial state.** A register with an initial value starts there. Every other
  register starts from an arbitrary value, before the reset window. Without a
  reset, properties are therefore checked from every possible state.
- **Free signals.** A signal that nothing drives and that a property reads
  is a free input: it can take any value in every step, apart from what the
  assumptions say about it, and each instance of its module has its own. The
  run lists these signals, and a counterexample shows their values.
- **Nothing is assumed about any step.** In particular, the first step after
  reset is checked like every other one.
- **Values are two-valued.** An unknown value is an arbitrary 0 or 1,
  `!==`/`===` behave as `!=`/`==`, and `$isunknown` is always 0. A property
  that reads a bit outside its vector reads such a value, a new one at each
  read. A vector of two-state bits reads 0 there.
- **Clock with `iff`.** The property advances only in the steps where the
  condition is 1. The design advances in every step.
- **History.** `$past` and the other sampled-value functions keep their
  history during reset. Before the first step the history is arbitrary. The
  match detector behind `triggered` runs during reset too; it starts with no
  match under way.
- **Assumptions** hold in every step of a trace, up to and including the step
  where an assertion fails or a cover is hit. A trace that breaks an assumption
  at any earlier step is not a counterexample.
- **`disable iff`** removes the claim in that step and drops the attempts in
  progress.
- **Liveness.** `a |-> s_eventually b` fails when some trace runs forever
  with `b` never coming after an `a`. An assumption with `s_eventually`
  removes the infinite traces that break it, so it is used for the liveness
  part of assertions only. Safety assertions and covers are checked without
  it: their proofs stay valid, and a `failed` or `covered` trace carries a
  note. Use the `pdr` engine for liveness: `k_induction` and `imc` find the
  failures but often leave a true property `inconclusive`.

## Results

Each property gets one line:

```text
Property a_range [assert] counter.sv:9: proved (k = 3)
Property a_next_bad [assert] counter.sv:17: failed at cycle 2
Input trace:
  reset cycle 0: en[0]=1, initial cnt[0]=0, initial cnt[1]=1, initial cnt[2]=1
  cycle 0: en[0]=1
  cycle 1: en[0]=1
  cycle 2: en[0]=0
Property c_limit [cover] counter.sv:19: covered at cycle 5
Property l_go_bad [assert] job.sv:35: failed at cycle 5
Input trace:
  reset cycle 0: go[0]=1, hold[0]=0, initial div[0]=1, initial div[1]=0, initial left[0]=0, initial left[1]=0, initial busy=0
  cycle 0: go[0]=0, hold[0]=0
  cycle 1: go[0]=0, hold[0]=1
  cycle 2: go[0]=0, hold[0]=0
  cycle 3: go[0]=0, hold[0]=0
  cycle 4: go[0]=0, hold[0]=1
  cycle 5: go[0]=0, hold[0]=1
Loop: cycle 5 repeats cycle 1, so cycles 1 to 4 go on forever.
Property l_vary [assert] forms.sv:8: unsupported: s_eventually is supported on a Boolean operand, a sequence of fixed length or `always` of a Boolean only
```

| Status | Meaning |
| --- | --- |
| `proved` | The assertion holds in every reachable step, and on every infinite trace for its liveness part. |
| `failed` | A trace violates the assertion. For a liveness part the trace ends in a loop, named in its last line. |
| `covered` | A trace reaches the cover. |
| `unreachable` | The cover is proved impossible. |
| `assumed` | The assumption was applied to every other property. |
| `inconclusive` | Neither a proof nor a trace within the bound. When the engine tells how far it searched, the reason names the last cycle: `No failure found up to cycle 10. Raise max_k to finish the proof.` at the bound, or, when `pdr` stopped at its work limit first, `... The search stopped at its work limit, before max_k.` |
| `unsupported` | The property is outside the supported subset. |

Cycle numbers count from the first cycle after reset. A trace lists the input
values of every cycle, the reset cycles first, and in its first line the
initial value of every register that had none. Reset ports and clocks are not
listed.

If an assumption is unsupported it is not applied. Proofs stay valid, since
they then cover more behaviours; a `failed` or `covered` trace carries a note
that it may break that assumption.

A proved implication is checked once more: can its left side match at all?
When it cannot, the result ends with `vacuously: the left side of the
implication never matches`, and for an immediate assertion with `vacuously:
the assertion is never reached`. The assertion stays `proved`: the note tells
that nothing was asked of the right side. The summary counts these proofs:
`3 proved (1 vacuously)`. When the engine cannot tell within its bound, the
result says `vacuity not decided`.

A proved assertion whose `disable iff` condition holds in every step was never
checked either: its result ends with `vacuously: the property is always
disabled, so nothing was checked`. The usual cause is the wrong active value in
`--sec-reset-port`: after the reset cycles the port rests at the other value.
A vacuous result is logged as a warning. See
[Vacuity](property-forms.md#vacuity).

An unreachable cover whose `disable iff` condition holds in every step ends
with `the cover is always disabled, so nothing was searched`. Every unreachable
cover is logged as a warning, and when every cover of the design is
unreachable, the run ends with a warning to check the active value of each
reset port.

### Files of a run

Every run writes its files into one folder: `kepler_formal_results` in the
current directory, or the folder `--output-dir <dir>` names. The folder is
created when it is missing.

```text
kepler_formal_results/
  run.log            the log of the run
  results.json       the verdict of every property
  u_core.a_next_bad/ one folder per failed assertion or covered cover
    trace.vcd        the counterexample as a waveform
    replay.sv        a testbench that replays it on the source
    debug.sh         a script that runs the testbench and opens the waveform
```

`results.json` gives, for every property, its name, kind, source line and
status, the cycle of a failure or of a cover hit, the bound of a proof, the
reason of an inconclusive or unsupported result, and the folder of a failed
assertion or a covered cover. A proved implication also has `"vacuous": true` or `false`,
unless that was not decided. For every proved assertion that is always disabled
it is `true`. The file also gives the exit code and the counts
of the summary, with the number of vacuous proofs.

The folder of a failed assertion or a covered cover is named after the property, with `.`
between the levels of a hierarchical name. The result of the property ends
with two lines that name what to open: `Waveform: <file>` and
`Debug: <file>`. A proved property and a cover that is not covered get no folder. A folder left
by an earlier run is not removed.

`debug.sh` takes no argument. It simulates the source with the testbench
and opens the waveform of the whole design, every signal of every module:

1. The testbench drives the inputs with the values of the trace, step by
   step, and gives every register the value it has at the start of the
   trace.
2. The simulator runs the source of the design itself, and records every
   signal. It checks the assertions of the source too, when it can read all
   of them, and reports the ones that fail.
3. Before the last clock edge the testbench compares every register with the
   trace, and tells whether the simulation followed it.

The simulator is [Verilator](https://verilator.org) and the viewer is the
command in the environment variable `KEPLER_FORMAL_WAVEFORM_VIEWER`, or else
`surfer` or `gtkwave`, whichever is installed. Both are separate programs
that the script starts; kepler-formal contains neither and starts neither
itself. When Verilator is not installed, cannot read the source, or does not
follow the trace, the script says so and opens `trace.vcd` instead. The
script names the source files as the run was given them, so it works as long
as they stay in place.

### Counterexample waveforms

`trace.vcd` is the counterexample of a failed assertion as a waveform, or
the trace that reaches a covered cover. With
`--cex-vcd-dir <dir>`, a copy of every waveform also goes to `<dir>`, which
is created when it is missing; the copy is named after the property, for
example `u_core.a_next_bad.vcd`, and the result names it.

The file is a value change dump (VCD), the text format of the Verilog standard
that every waveform viewer reads. The tool writes it from its own model: it
replays the trace step by step, from the initial values and with the input
values of the trace, and records the value of each signal in each step. No
simulator runs. A file is written only when the replay ends in the reported
failure or hit.

| In the file | Content |
| --- | --- |
| Clock | One period per step. It starts low and rises in the middle of the period. |
| Inputs | The values of the trace. A reset port has the values of the reset sequence. |
| Registers | Every register of the design, under the name of its signal and in the scope of its module. |
| Signals of the property | The signals the property reads, registers or not. |
| `failed` | In a scope named after the property: 1 in the step where the property fails. For a cover it is named `covered`, 1 in the step of the hit. |
| `loop` | Next to `failed`, for a liveness failure only: 1 in the steps that go on forever. |

Bits of one signal are shown as a vector. A memory is shown word by word, in
a scope named after it. Every signal changes at a rising clock edge, and an
edge samples the values shown before it. Steps are 10 ns long and the first
rising edge is at 5 ns, so with two reset cycles, cycle 4 is sampled at
65 ns. The header of the file gives the time of the failing edge.

Combinational signals the property does not read are not in the file.

For a property on the falling clock edge the file is the same, and its header
says how to read it: the property is sampled on the falling edge that ends
the clock period of the failure, half a period after the rising edge. The
testbench of such a run changes the inputs just after the falling edge, and
runs past the last one.

| Exit code | Meaning |
| --- | --- |
| `0` | Every assertion is proved and every cover is covered. |
| `1` | No failure; some properties are proved or covered, others inconclusive or unsupported. |
| `2` | Nothing was established: no properties, only inconclusive or unsupported ones, or the design could not be modelled. |
| `3` | An assertion failed or a cover is unreachable. |

## How it works

Property checking is built on top of sequential equivalence checking (SEC).
It uses the same sequential model of the design and the same proof engines.
What it adds is one monitor per property.

The steps below follow one example: a register `gnt` that takes the value of
the input `req` at every clock edge, and one assertion on it.

```systemverilog
always_ff @(posedge clk) begin
  if (rst) gnt <= 1'b0;
  else     gnt <= req;
end

a_grant: assert property (@(posedge clk) disable iff (rst) req |=> gnt);
```

1. **The frontend keeps each property as a marker.** It builds logic for the
   design only. A property becomes a box with inputs and no outputs. The
   inputs are wired to the signals the property reads, and the box records
   the source text of the property and which wire carries which signal. It
   drives nothing, so the design is unchanged.

   In the example, there is one marker with four wires: `clk`, `rst`, `req`
   and `gnt`.

2. **Kepler Formal collects the markers.** It finds every marker in the
   design hierarchy. Each one is a property to check, and its wires are
   signals that the model must give a value to. The meaning of the
   properties is not looked at yet.

3. **It builds the sequential model of the design.** This is the model of
   SEC, built in the same way: the registers of the design and, for each
   one, the logic that gives its next value. It is built once, for the whole
   design, and shared by all the properties. The only addition for property
   checking: the model also gives the value of every marker wire.

   In the example, the model has one register, `gnt`. Its next value is
   `req`, or 0 while `rst` is 1.

4. **It adds the reset and the start state.** With the reset flags, the
   reset inputs are held active for the given number of steps and inactive
   afterwards. A register with no initial value starts from an arbitrary
   value. Without reset flags there is no reset phase: a reset input is an
   input like any other, and the properties are checked from every possible
   state. The reset sequence and the arbitrary start values are added to the
   model as ordinary logic, so every register has an initial value.

   In the example, with one reset step, `rst` is 1 in the first step and 0
   afterwards. `gnt` starts at 0 or at 1, and the reset step sets it to 0.

5. **It works out what each property means.** It goes back to the property
   that the frontend kept for the marker and splits it into four parts: the
   clock, the disable condition, the Boolean conditions that the property
   tests, and the rule in time that links these conditions. The first three
   become logic over the marker wires. The rule is kept as a small
   expression.

   In the example, the clock is `clk`, the disable condition is `rst`, and
   the conditions are `req` and `gnt`. The rule is
   `(implies_next (leaf 0) (leaf 1))`: when condition 0 holds, condition 1
   must hold at the next step.

   An immediate assertion has no rule in time. Its clock is the one of its
   block, and its rule is "when the statement is reached, its condition
   holds", where *reached* is one more condition: the AND of the `if` and
   `case` conditions around the statement. For a property on the falling
   clock edge, each condition is built on the values of that edge: a
   register that the rising edge updates is replaced by the logic of its
   next value.

6. **It turns each property into a monitor.** A monitor is a small circuit
   added on top of the sequential model. It watches the conditions, keeps in
   registers of its own what it must remember, and has one output: 1 in a
   step where the assertion is violated, or where the cover is matched. A
   sequence on the left of an implication is matched with one register per
   delay step, shared by all attempts. A sequence on the right is followed
   step by step; a final delay window fails at its deadline when the operand
   was false throughout. Where an attempt has a choice of matches, all of
   them are followed, and it fails in the first step that leaves none. Each
   `$past` adds history registers.

   A sequence on the right whose matches have no upper bound on their length
   is read as a regular expression over its Booleans. It becomes an
   automaton that reads one step per edge (R. McNaughton and H. Yamada,
   "Regular Expressions and State Graphs for Automata", 1960; K. Thompson,
   "Regular Expression Search Algorithm", 1968). The automaton is made
   deterministic by following sets of states (M. Rabin and D. Scott, "Finite
   Automata and Their Decision Problems", 1959), with one monitor register
   per set, and an attempt fails in the step that leaves no state in its
   set, as in M. Boulé and Z. Zilic, "Efficient Automata-Based
   Assertion-Checker Synthesis of SEREs for Hardware Emulation" (ASP-DAC
   2007). `intersect`, `and` and `within` read both of their sequences at
   once, on pairs of states, and `first_match` reads the sets of states of
   its sequence and stops at the first set that holds its end. Each edge also
   says whether the step that makes every Boolean 1 can take it, and a weak
   sequence fails in the step after which no match is left even on such
   steps, as the standard reads it (IEEE 1800, Annex F). They differ from
   the steps of the trace only inside `first_match`, which stops at its first
   end on them. On the left of an implication, where only the end of a match
   counts, the automaton of `intersect`, `and`, `within` and `first_match`,
   and of every sequence under `reject_on`, is read as built, with one
   register per state. Under `reject_on` a register says that an attempt is
   under way only while a match can still come on steps that make every
   Boolean 1. The automaton is used as
   built: no two states are merged and it is not made smaller, apart from
   the states from which no match can be completed, which are left out.

   In the example, the monitor has one register, which remembers that `req`
   was 1 at the previous step. Its output is 1 when this register is 1 and
   `gnt` is 0.

7. **It proves each property with the engines of SEC.** For an assertion,
   the claim is "the output of the monitor is never 1". It is given to the
   selected engine as an equivalence question between two models: the design
   with its monitor, whose output is "no violation", and a model whose
   output is the constant 1. If the two outputs are always equal, the
   assertion is proved. If not, the counterexample of the engine is the
   failure trace. For a cover, a counterexample is a trace that reaches the
   cover, and a proof means that the cover is unreachable.

   Properties are proved one at a time. The design model and every monitor
   are built once, and each assertion and each cover gets its own proof and
   its own result. When asked, a proof with PDR starts with induction over
   a few steps, after M. Sheeran, S. Singh and G. Stalmarck, "Checking
   Safety Properties Using Induction and a SAT-Solver" (FMCAD 2000), and
   PDR takes what it leaves open. Some properties that PDR does not finish
   are proved this way; on a large design it costs time on every other
   property. The monitors of the assumptions are part of every proof: a
   trace must keep every assumption up to the step where it violates the
   assertion or reaches the cover. Only the logic that can influence a
   monitor matters for its proof: the rest of the design is left out of it.

   In the example, the output of the monitor can never be 1, so `a_grant` is
   proved. With `req |=> !gnt` instead, the engine returns a trace where
   `req` is 1 in one step, and the assertion fails in the next step.

   A proved implication gets a second question of the same kind: is the
   match of its left side ever reached? It is a cover, given to the same
   engine. When the answer is no, the proof is reported as vacuous: the
   antecedent check of I. Beer, S. Ben-David, C. Eisner and Y. Rodeh,
   "Efficient Detection of Vacuity in ACTL Formulas" (CAV 1997), and for a
   sequence on the left the antecedent failure of S. Ben-David, D. Fisman
   and S. Ruah, "Temporal Antecedent Failure: Refining Vacuity"
   (CONCUR 2007). In the example `req` can be 1, so the proof is not
   vacuous. A proved assertion with a disable condition is also vacuous when
   no trace has a step where the condition is off, a cover again.

8. The liveness part of an assertion is checked in two published steps, and
   then proved by the same engine:
   - The claim "the assumed obligations imply the asserted ones" is negated
     and turned into a tableau, as in E. Clarke, O. Grumberg and K. Hamaguchi,
     "Another Look at LTL Model Checking" (CAV 1994). Each `F h` in that
     formula gets one free variable per step, a rule that links the variable
     of one step to the next step, and a fairness condition. An obligation
     that is also met when a condition stays at 1 for good puts one more `F`
     in the formula: "`b` for good" is the negation of `F !b`.
   - A trace that satisfies every fairness condition forever is a loop. It
     is found as a safety property, as in A. Biere, C. Artho and V. Schuppan,
     "Liveness Checking as Safety Checking" (FMICS 2002): a free input saves
     a copy of the registers and inputs that the check depends on once, one
     bit per fairness condition records that it held since then, and the
     check fails in the step where the model is back at the copy with every
     bit set. Leaving the others out of the copy is the reduction of
     V. Schuppan, "Liveness Checking as Safety Checking to Find Shortest
     Counterexamples to Linear Time Properties" (thesis, ETH Zurich 2005),
     section 6.4.

Set `KEPLER_FPV_DIAG=1` to print the transcribed expression and the monitor
size of every property.
