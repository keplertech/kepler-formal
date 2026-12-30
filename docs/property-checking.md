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
| `-k <n>`, `--max-k <n>` | `32` | Proof and search bound of the engine, in steps from the start of the reset. See [How far the search goes](#how-far-the-search-goes). |
| `--max-cycles <n>` | none | The bound in cycles after the reset, instead of `--max-k`. |
| `--sec-engine <engine>` | `pdr` | `pdr`, `k_induction`, `imc` or `bmc`. `bmc` searches for failures and covers and proves nothing. |
| `--induction-steps <n>` | `0` | With `pdr`, each check first tries induction over at most `n` steps, and no more than the bound. |
| `--vacuity-query-limit <n>` | `100000` | With `pdr`, the count of solver queries that each search of the vacuity check of a proved assertion gets. `0` sets no limit. |
| `--sec-reset-cycles <n>` | none | Number of cycles the reset ports are held active, at most 4096. |
| `--sec-reset-port <name=0\|1>` | none | A reset input and the value that puts the design in reset: `rst_n=0` for an active-low reset, `rst=1` for an active-high one. The port has this value in the reset cycles and the other value afterwards. Repeatable. |
| `--output-dir <dir>` | `kepler_formal_results` | Folder that receives the files of the run. See [Files of a run](#files-of-a-run). |
| `--cex-vcd-dir <dir>` | none | Also writes the waveform of every failed assertion and covered cover into `<dir>`, as one flat set of files. See [Counterexample waveforms](#counterexample-waveforms). |

The reset flags are the ones of SEC, with the same syntax. Other flags are not
accepted with `-v fpv`. The same run from a YAML configuration, with
`kepler-formal --config fpv.yaml`:

```yaml
verification: fpv
design:
  format: systemverilog
  files: [design_pkg.sv, design.sv]
sec_reset:
  cycles: 2
  ports:
    - name: rst_n
      active_value: 0
```

There `max_k`, `max_cycles`, `sec_engine`, `vacuity_query_limit` and
`output_dir` stand for their flags; `--top`,
`-f` and `--cex-vcd-dir` have no key yet, and other keys are refused. From
Python the same check is `check_properties()` on a design loaded by NajaEDA;
see [Python API](python-api.md#check-properties).

Without reset flags, `imc` finds failures but leaves every other property
`inconclusive`; use `pdr` or `k_induction` there.

### How far the search goes

`--max-cycles 20` searches the first 20 cycles after the reset, cycles 0 to 19
as the results count them, whatever the length of the reset:

```bash
kepler-formal -sv -v fpv --sec-engine bmc --max-cycles 20 \
  --sec-reset-cycles 2 --sec-reset-port rst_n=0 design.sv
```

In a [model of several clocks](#model) a cycle of the results is one step, an
instant where any clock may change, so one period of a clock takes two cycles
or more, and the limit counts these.

`--max-k` counts steps from the start of the reset instead. A failure at cycle
`c` after `r` reset cycles needs `--max-k` of `r + c`, or `2r + c` in the model
of several clocks. Give one of the two limits, not both.

`bmc` (bounded model checking) looks for the shortest failure or cover, one
depth after the other, and stops at the limit. What it did not find is
`inconclusive`, with the last cycle searched: `No failure found up to cycle
19.` A property that needs no register is still decided. The other engines use
the same limit for their proof attempts as well, and `pdr` may report a failure
beyond it.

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
| Statements | `assert property`, `assume property`, `restrict property`, `cover property` and `cover sequence`, written as module items, in an `always` block with a clock, in an `initial` block, or in a checker. Immediate assertions `assert (expr)`, `assume (expr)` and `cover (expr)` in an `always` block, in a function that a block calls and in an `initial` block, also deferred (`#0`, `final`) and as module items. The label is the property name; without a label the name is the kind and the line, for example `assert_line42`. An action block, as in `else $error(...)`, is not run: the assertion is checked as if it had none. |
| Clock | `@(posedge c)`, `@(negedge c)` and `@(edge c)` of a signal or of an expression, `@(c)`, lists with `or` or a comma, a condition with `iff`, which can read `s.triggered` for a named sequence `s` that is written with a clocking event of its own, the name of a clocking block and `$global_clock`; written in the property or taken from `default clocking`, also several in one property; `$inferred_clock` as the default value of an argument. An immediate assertion has the clock of its block, and so has a concurrent assertion of a block that names no clock. |
| Disable | `disable iff (expr)` and `default disable iff`; `$inferred_disable` as the default value of an argument. The condition can read `s.triggered` for a named sequence `s` that is written with a clocking event of its own. |
| Expressions | Signals of the module, constants and parameters, packed or unpacked with a fixed size; a signal read through a clocking block, as `cb.a`; a `let` declaration with its arguments; logical, bitwise and reduction operators; `==`, `!=`, `===`, `!==`, `==?`, `!=?`, `<`, `<=`, `>`, `>=`; `+`, `-`, `*`, `/`, `%` and `**` at any width, also by a signal and to a power that is a signal or negative; constants with `x` or `z` bits, as a value and as wildcards; shifts; `?:`, also with `matches` on a constant, on a name, on the members of a structure or on a member of a packed tagged union, and with `&&&`; `inside`, also with wildcard bits; `dist`, which is read as `inside`; concatenation and replication; a streaming concatenation under a cast; assignment patterns; a `tagged` value of a packed union whose member fills it; casts to a size, a sign or a type of a fixed size; a `min:typ:max` expression, which takes its middle value; bit selects, part selects with constant bounds or with a variable base, and structure members; the array methods `sum`, `product`, `and`, `or` and `xor`, with `with` and `item.index`; the names of an enumeration and strings, compared or measured with `len`; `$past(x)`, `$past(x, n)`, `$past(x, n, enable)`, `$rose`, `$fell`, `$stable`, `$changed`, also with their own clocking event, `$onehot`, `$onehot0`, `$countones`, `$countbits`, `$isunknown`, `$clog2`, `$sampled`, `$signed`, `$unsigned`; `next` and `prev` of an enumeration; the functions of the global clock `$past_gclk`, `$rose_gclk`, `$fell_gclk`, `$stable_gclk`, `$changed_gclk`, `$future_gclk`, `$rising_gclk`, `$falling_gclk`, `$steady_gclk` and `$changing_gclk`; `s.triggered` and `s.matched` for a named sequence `s`. Widths and signs follow the SystemVerilog rules. |
| Sequences on the left of `\|->` or `\|=>` | Boolean, `##N`, `##[M:N]`, `##[M:$]`, `[*N]`, `[*M:N]`, `[*M:$]`, also on a sequence and with a count of zero, `[->N]`, `[->M:N]`, `[->M:$]`, `[=N]`, `[=M:N]`, `[=M:$]`, `or`, `throughout`, `intersect`, `and`, `within`, `first_match`. |
| Sequences on the right | Boolean, `##N`, `[*N]`, and one final delay window `##[M:N] expr`. Any sequence of the row above whose matches have an upper bound on their length, with windows and repetition ranges in any place. Also inside `strong(...)` or `weak(...)`. Without such a bound, in either form: delays, `[*M:$]`, `[->N]`, `[=N]`, `or`, `throughout`, `intersect`, `and`, `within` and `first_match` in any place, as in `expr[->1] ##1 expr`. |
| Properties | Boolean, `seq \|-> prop`, `seq \|=> prop`, `seq #-# prop`, `seq #=# prop`, `not`, `and`, `or`, `implies` and `iff` of any properties, `if`/`else`, `case`, `nexttime` and `s_nexttime`, also with `[N]`, `always`, `always [M:N]`, `always [M:$]`, `s_always [M:N]`, `eventually [M:N]` and `s_eventually [M:N]`, weak `until` and `until_with`, `weak(seq)`, `accept_on`, `reject_on`, `sync_accept_on` and `sync_reject_on`. Named `property` and `sequence` declarations with arguments, also a property that names itself, at once or through others ([recursive properties](property-forms.md#recursive-properties)). |
| Liveness | In an `assert`: `s_eventually` and `s_eventually [M:$]`, `strong(seq)`, `s_until` and `s_until_with`, on any operand, and every other property that an attempt can violate by waiting for ever: `not` of a weak form that can wait, a strong form without a bound under `reject_on`, on a side of `iff` or of an `or` of two properties, or after `#-#` or `#=#`. Such a property is also checked on a clock that may stop, with parts on other clocks, and under `accept_on` or `reject_on` in a design with several clocks. Outside the [strong forms that are read operator by operator](property-forms.md#class-5-strong-forms), it is `unsupported` in a recursive property. In an `assume`: the same forms, on any of these clocks. |
| Local variables | A variable of a named sequence or property, with or without a start value, assigned on a match of a sequence by `=`, a compound assignment, `++` or `--`, as a whole or in part, and read in the sequences and properties after it; a `local input` argument of a property or a sequence, and a `local inout` or `local output` argument of a sequence. A variable that is read at a distance from its assignment that is not fixed takes one copy of the property for each of its values, and the copies of one property are at most 4096. Also followed: an assignment in a repetition without an upper bound, `first_match` around an assignment, a variable assigned under one clock and read under another, `triggered` and `matched` on a sequence with local variables, and local variables in a recursive property. |
| Covers | Sequences, and any supported property: a hit is an attempt that holds and is not vacuous. A property that can hold by lasting for ever, such as `always p`, is covered by a trace that ends in a loop, on which one attempt begins and never fails. |

Not supported yet: the liveness kind that the table leaves out, a liveness
assumption that reads the end point of a sequence, a liveness form on the
falling edge of the design clock in a property that has another clock
which is not a clock of the model, a cover that is not vacuous only when
one more tick of a clock that may stop comes before parts on several
clocks, the
[local variables that are not followed](property-forms.md#local-variables),
the
[limits of recursive properties](property-forms.md#recursive-properties),
a subroutine call on a match of a sequence other than a system task that
only writes a message,
and in expressions:
`triggered` in a disable
condition or in the condition of a clock on a sequence without a clocking
event of its own, `triggered` as the signal of a clocking event, in an abort
condition, in an immediate assertion outside a procedure of a
[checker](property-forms.md#checkers) or on a sequence whose clock is not the
one in force where it is read, a system call that can write its arguments,
a `tagged` value whose member does not fill its union, the
[unpacked values and strings that are not followed](property-forms.md#unpacked-values),
`$clog2` of a value that can be unknown, a clocking event on such a
value, a local variable with such a value that is read at a distance from its
assignment that is not fixed, and `$time` and the other functions of
simulation time.

With several clocks, a property whose parts are on different clocks is
followed with each part at the ticks of its own clock, also when it has a
choice of matches before a change of clock, or a form that needs one monitor
for the whole property
([class 7](property-forms.md#class-7-operators-with-a-property-on-each-side)).
What the standard does not allow there is not supported: a delay other than
`##0` or `##1`, or another sequence operator, between sequences on different
clocks, and a part beside a change of clock that matches without any step
([Several clocks](property-forms.md#several-clocks)). The functions on the
next tick of the global clock are read one tick of that clock late, with one
clock or several
([Values of the next tick](property-forms.md#values-of-the-next-tick-of-the-global-clock)).
They are not supported in a property with a clock that can tick where the
global clock does not, in a disable condition, or in an assertion with an
item on the match of a sequence; and, where the global clock does not tick
in every step, in an assumption or in a property with a liveness part. Under
a clock with `iff`, a past value in the `iff` condition or in the
`disable iff` condition is not supported.

An input that only opens latches is no clock of the design state, unless a
property reads its edge: the latch keeps its value while it is closed
([SEC Latch Support](sec-latch-support.md)).

What an immediate assertion can read, and on which events its block can run, is
listed in [Property Forms](property-forms.md#immediate-assertions).

Sizes are limited: 4096 steps for a delay, a repetition count or the depth of
`$past`, 128 steps and 16384 registers for matches that are followed by their
length, 1024 registers for a sequence on the right without an upper bound,
1024 alternatives for a property that one monitor follows as a whole,
4096 bits for a packed value and 65536 for an unpacked one, and 524288
one-bit adders for one `*`, `/`, `%` or `**`. The exact limits are in
[Property Forms](property-forms.md#limits).

The frontend stops the whole run, with the source position, on what it
cannot keep at all: an `expect` statement, a checker with an output port
that an action block assigns in another way than with a
[constant](property-forms.md#checkers), a block that assigns a signal when a
sequence ends or a named event is triggered, as `always @(s) z <= a;`, and a
clocked block whose clock or condition calls a function that the frontend
cannot build, as `if ($countbits(v, c)) z <= 1;` with a signal `c`. A block on one edge with a
condition, as `always_ff @(posedge clk iff en)`, runs only at the edges where
the condition is 1 (IEEE 1800-2017, 9.4.2.3). With a reset beside it, as
`always_ff @(posedge clk iff en or posedge rst)`, the reset acts whatever `en`
is: the condition belongs to its own event. The run stops when the reset has
the condition or both edges have one, when the block assigns something else
than constants under the reset, when the reset has an initial value, which
comes without an edge, and when the reset is made from the clock itself. It also stops at an `iff` beside an argument that stands
for a whole event, as `@(c iff en)` for `event c`: the argument has no place
there (16.8.1), and the parser drops the condition. The clock may be an
expression, as in `always_ff @(posedge v[2])` or `always_ff @(posedge (a & b))`:
the block runs at the edges of its lowest bit (9.4.2).

A loop of the design may end on a signal, by its condition, a `break` or
a `continue` (12.7 and 12.8). It is unrolled turn by turn, and a turn acts
only on the values of the signals that are still in the loop. For
`for (int i = 0; i < 4; i++) if (v[i]) begin y = i; break; end`, turn 2 writes
`y` when `v[2]` is 1 and `v[0]` and `v[1]` are 0. The run stops, with the line,
at a loop that is not known to end within 4096 turns, at a `for` loop whose
body changes its own index, at a `while`, `do while` or `forever` loop in a
function, and at one of these or a `repeat` loop in a block that models latches.

A block may call a function that writes a variable of the module. For
`function void set(input logic b); y = b; endfunction`, the statement
`if (a) set(c);` writes `y` with the value of `c` when `a` is 1: the statements
of the function run in place of the call, on the values of its arguments
(13.4 and 13.5.1). The run stops, with the line, at such a call in an
expression, a condition or a port connection, and at a call of such a function
when it returns from within a loop, calls itself, keeps the value of a static
variable from one call to the next or is declared outside the module, as in a
package. It also stops at such a call in a block that models latches, when the
function has arguments or returns before its end, at `$cast` as a statement,
and at a function with both an output argument and a write to a variable of the
module. A task without a statement that waits returns in the time step of its
call (13.3), and is read as such a function. The run stops at a call of a task
that waits.

The code of the design may count bits with `$onehot`, `$onehot0`, `$countones`
and `$countbits` (20.9). A signal has no unknown bit: `$isunknown` is 0, and a
control of `$countbits` that is `x` or `z` counts nothing. The controls must be
constants.

A block on one clock edge may call `$rose`, `$fell`, `$stable`, `$changed`,
`$past` and `$sampled` (16.9.3). They take the clock of the block: in
`always_ff @(posedge clk) if ($rose(a)) n <= n + 1;`, `$rose(a)` is 1 when `a`
is 1 at this edge and was 0 at the edge before. One register on that clock
holds each earlier sample. It starts with the default sampled value (16.5.1):
the start value of the variable, else 0 for two-state bits and `x`, which a
proof reads as any value, for four-state ones. So at the first edge, for a
four-state `a` without a start value, `$rose(a)` is `a`, `$fell(a)` is `!a`,
`$stable(a)` is 0 and `$changed(a)` is 1. A call can name its own clock, as
`$rose(a, @(posedge clk2))`, and `$past` can have a gating expression, as
`$past(a, 2, en)`: the registers load at the edges where `en` is 1. Outside
a block with an event control, as in `assign w = $rose(b);` or in
`always_comb`, the clock is the default clocking. `$past_gclk`, `$rose_gclk`,
`$fell_gclk`, `$stable_gclk` and `$changed_gclk` are the same functions on the
event of the global clocking of the module (16.9.4). A part of a variable with
a start value, as `$rose(t[0])`, starts with its own bits of that value. The
run stops at such a
call in a block with a reset edge or an `iff` condition, without a clock of
its own; with a clock that is not one edge of a signal; where no clock is
found; and on an expression that is not a variable, a net or a part of one.

A block may wait for a clocking block, as `always @(cb)`, and a signal may be
read through one, as `cb.x`. The values that they see, and the uses that stop
the run, are in
[Property Forms](property-forms.md#clocking-blocks-read-by-the-design).

A memory begins with the values that `initial` assignments give its words,
as a register begins with its start value. A word that no assignment fills
begins with the default value of its type (6.8): 0 for two-state bits, and
`x`, which a proof reads as any value, for the others.

The words of a memory are counted from its lowest declared index, so `m[5]` of
`logic [3:0] m [1:5]` is its last word. An index outside the declared range
selects no word: a write with it changes nothing, and a read gives 0 for
two-state words and x for others (7.4.6). An equivalence check reads the
word at the address as it is instead.

A write to a memory takes its address, data and condition as they are when the
statement runs (10.4.1 and 10.4.2). For `i = n + 1; m[i] <= v;` in a clocked
block, the word at `n + 1` changes. A memory whose writes use a variable that
the same block changes in this way is built word by word from registers, with a
warning, so a large one makes the proof larger.

A block on two edges, as `always_ff @(posedge clk or negedge rn)`, runs at
either of them (9.4.2.1). It is a register with an asynchronous reset or set
when each bit keeps its value or takes a constant while the second signal is
active, in whatever way that is written: `if (!rn) q <= 0; else q <= d;` and
`q <= rn ? d : 0;` are the same register. Otherwise, as for `q <= d;` alone,
the run stops.

When the frontend keeps the assertion but not one of its operands, it warns and goes on, and that assertion is then
`unsupported`: an [unpacked value](property-forms.md#unpacked-values) without
a fixed size or of more than 65536 bits, a signal of another top-level module,
or a signal of a
clocking block with another input skew than `#1step`. An immediate assertion
never stops the run. An assertion of a `final` block is `unsupported`: it is
checked when a simulation ends, which no step of a proof is. An immediate
assertion of a function or a task that no statement of a block calls is left
out, with a warning. The rules for assertions in procedural code, in
functions, in `initial` blocks and in checkers are in
[Property Forms](property-forms.md#assertions-in-procedural-code).

A property reads a signal of an instance below through one added output per
level of the hierarchy, so the modules in between get one more port for it.
A [free signal](#model) gets one added input per level in the same way. A
parameter or a name of an enumeration read through such a path, as `u.LIMIT`,
is the constant of that instance (23.6, 6.20 and 6.19).

The code of a module reaches a signal of an instance below it in the same
way. With `assign w = u.e;` the module reads the `e` of instance `u`, also
when it has an `e` of its own. With `assign u.k = 1'b1;` it drives the `k`
of that instance, which goes down through one added input per level; another
instance of the same module keeps its `k` as declared. A signal that has a
driver inside its module takes no second one from above, and a path to a
signal that is not below the module is not followed: both stop the run.

An output port that is a variable drives the signal outside the instance,
and nothing comes back through it (23.3.3 and 23.3.3.2). So when two
instances have such outputs on one signal, a property inside an instance
still reads the output of its own instance, and is checked. The signal
outside has two drivers and no value: a property that reads it is not
supported, alone. An output port that is a net may be merged with the net
outside into one net (23.3.3.7), and is here: the properties inside then read
the two drivers too, and are not supported.

The signals of an interface are signals of the module that holds its
instance (25.3). The logic of the interface, the module, and the modules
that take the interface as a port all drive and read the same signals, and a
property reads one by its path, as `one.give`, or inside the interface. A
port with a modport has the directions of the modport, and one without has
every signal of the interface (25.5): the module drives a signal or reads
it. A modport that names a clocking block gives the module the signals that
the block samples (14.9). For example, with `interface link; logic ask, give; assign give = ask;
endinterface` and `link one();` in a module that has `assign one.ask = go;`,
the assertion `!(one.give ^ go)` holds.

## Model

- **One step is one rising edge of the design clock.** Signals in a property
  have the value they hold just before that edge.
- **Several clocks.** When the design has registers on more than one clock,
  or a property has another clock than the design, where a memory counts
  with the clock that writes it, a step is an instant where
  any clock may change, and each clock may change at any step: the clocks
  run at any rate against each other. Registers change at the edges of their
  clock, and a word of a memory at the edges of the clock of each port that
  writes it. A counterexample with a loop keeps every clock of the design
  running. The reset window of `N` cycles takes `2N` steps. The model is in
  [Property Forms](property-forms.md#several-clocks).
- **Falling edge.** A property on `@(negedge clk)` is read on the falling
  edge of the same clock period, half a period later. A register that the
  rising edge updates has its new value there. Inputs and all other signals
  have the value of the step: an input changes once per clock period, after
  the falling edge. A clock that only properties read is a signal of the model
  of several clocks: a property on its falling edge is read there like one on
  its rising edge.
- **Both phases of the clock.** The values of a step do not answer every
  property of a design with one clock. Such a property is checked over the
  model of several clocks, where the falling edge ends a step of its own, on
  the traces where every input keeps its value from one falling edge to the
  next. These are a property with a liveness part on the falling edge, one on
  the falling edge in a design with latches, one that reads latches in series,
  and one that reads a memory with write ports on both edges or behind
  different clock gates. A property that waits for both edges of the clock, or
  for the edge of another signal, sees inputs that may change in any step (IEEE
  1800-2017, 16.5.1), and so does every property next to an assumption that
  waits for them. So does one that reads the clock as a value, in a design
  without latches and without such a memory.
- **Immediate assertions.** An immediate assertion of a clocked block is
  checked at each edge of the clock of the block that reaches the statement,
  on the values the edge samples and on what the block has assigned by then.
  One of a block without a clock is checked in every step, and one of a block
  on a list of signals when one of them changes.
- **Reset.** With `--sec-reset-cycles N`, the listed ports are held active for
  the first `N` steps and inactive afterwards. Properties are checked from the
  first step after that window. During the window, properties and assumptions
  make no claim and their pending attempts are dropped. A statement of an
  `initial` block is the exception: the block runs once, on the start state
  (IEEE 1800-2017, 9.2.1), which is the first step of the window, so its
  assertion is checked from there on and can fail at a reset cycle.
- **Asynchronous reset.** A register with an asynchronous reset or set takes
  its reset value when the reset becomes active, not at the next clock edge
  (IEEE 1800-2017, 9.4.2). A step in which the reset is active shows that
  value already. A reset that registers make acts right after the edge that
  changes them, before anything reads the register again, and also when it is
  active for a moment only: a counter that clears itself at 6 is never seen
  at 6. Resets, or resets and clocks that the design makes, that read one
  another's registers in a circle are not followed: a property that depends on
  one is unsupported.
- **Set and reset.** A block that waits for a clock, a reset and a set, as
  `always_ff @(posedge clk or posedge rst or posedge set) if (rst) q <= 0;
  else if (set) q <= 1; else q <= a;`, runs at each of the three edges and at
  no other moment (9.4.2). So when the reset ends while the set is still
  active, no edge comes: `q` stays 0 until the next edge of the clock or of
  the set, and is 1 from then on. The two leading branches give constants to
  whole variables; with another shape the run stops. Equivalence checking does
  not read this form.
- **Clocks that the design makes.** The edge of a clock that a register or
  logic makes comes after the change that makes it, in the same time step (4.4
  and 4.5). So a register on a divided clock reads what the registers of the
  main clock have become, and a gate that opens while the clock is high gives
  its registers an edge of their own. When an input makes the edge, the
  register reads the new value of that input, and what the other inputs were
  before.
- **Latches.** A latch follows its data while it is open and keeps its value
  otherwise, in both halves of a clock period (9.2.2.3). An edge that opens or
  closes it finds the registers as they were before that edge. Latches may read
  one another in a ring when no two neighbours are ever open together. A
  property that depends on a latch that reads itself while it is open, or on a
  register whose clock gate reads a latch that is open while the gate passes the
  clock, is unsupported.
- **After the registers.** At a clock edge the registers of the design change
  first, then the signals of a clocking block and the blocks that wait for it,
  and checkers last (4.4.2, 14.13 and 17.7.3): see
  [Property Forms](property-forms.md#clocking-blocks-read-by-the-design).
- **Initial state.** A register with an initial value starts there. Every other
  register starts from an arbitrary value, before the reset window. Without a
  reset, properties are therefore checked from every possible state. In the
  first step an input can make an asynchronous reset active. A reset that
  depends on a register without an initial value does not act there, as an
  unknown value is no edge (table 9-2). From the second step on it acts by its
  value. A reset that is active from the initial values alone, as a power-up
  register that starts at 1, has no edge either (6.8): with one clock its
  register keeps its own initial value up to the first clock edge, where the
  block runs and finds the reset. With several clocks a register whose initial
  value differs from its reset value is unsupported under such a reset.
- **Free signals.** A signal that nothing drives and that a property reads,
  itself or through the logic of the design, has the value that its
  declaration gives it. A variable of four-state bits that nothing sets and a
  net without a driver hold an unknown value (IEEE 1800-2017, Table 6-7 and
  6.6). Such a signal is a free input: it can take any value in every step,
  apart from what the assumptions say about it, and each instance of its
  module has its own. So are an input port that an instance leaves open, a
  free variable of a checker (17.7) and each output of a module without a
  body. A constant variable keeps the value of its declaration (6.20) and a
  supply net its level (6.6.6). A variable that only `initial` procedures
  assign, with constants, keeps the value that they leave, as `int n;
  initial n = 3;`, and its bits of two states that they leave out are 0
  (6.8).
  A bit that nothing assigns keeps the start value of the declaration, also
  where a register or logic writes the other bits, as bit 1 in
  `logic [1:0] k = 2'b10; always_ff @(posedge clk) k[0] <= a;` (6.8, 10.5).
  A variable that only an action block writes can have any value, with a
  start value or without one, apart from a variable of a
  [checker](property-forms.md#checkers) that the action blocks of an
  assertion give constants. A variable of two-state bits that nothing
  sets is a free input when a property reads it itself; behind logic it is
  left as it is, and the property is `unsupported`. The run lists the free
  signals, and a counterexample shows their values. A property that needs
  such a signal to keep one value from step to step fails. Equivalence
  checking does not use this rule.
- **Nothing is assumed about any step.** In particular, the first step after
  reset is checked like every other one.
- **Signals are two-valued.** A bit of a signal is 0 or 1, never `x` or `z`.
  A register without an initial value and a signal that nothing drives are an
  arbitrary 0 or 1.
- **Expressions follow unknown values.** A property can make a value that the
  standard calls unknown: a constant with `x` or `z` bits, a division by zero,
  0 to a negative power, a read outside a four-state vector, a four-state
  variable of a function that is read before it is set. Such a bit stays `x`
  or `z` through every operator, function and history register, by the tables
  of the standard, and a condition that is `x` or `z` is not true (IEEE
  1800-2017, 11.4 and 16.6): see
  [Unknown values](property-forms.md#unknown-values). A read outside a vector
  of two-state bits gives 0.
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
  with `b` never coming after an `a`. An assumption with a liveness part
  removes the infinite traces that break it, so it is used for the liveness
  part of assertions, and for a cover that only a trace without an end hits.
  Safety assertions and the other covers are checked without it: their
  proofs stay valid, and a `failed` or `covered` trace carries a note. Use the `pdr` engine for liveness: `k_induction` and `imc` find the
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
Property m_end [assume] forms.sv:6: unsupported: a liveness assumption that reads the end point of a sequence is not supported
```

| Status | Meaning |
| --- | --- |
| `proved` | The assertion holds in every reachable step, and on every infinite trace for its liveness part. |
| `failed` | A trace violates the assertion. For a liveness part the trace ends in a loop, named in its last line. |
| `covered` | A trace reaches the cover. |
| `unreachable` | The cover is proved impossible. |
| `assumed` | The assumption was applied to every other property. |
| `inconclusive` | Neither a proof nor a trace within the bound. When the engine tells how far it searched, the reason names the last cycle: `No failure found up to cycle 10. Raise max_k to finish the proof.` at the bound (without the second sentence for `bmc`), or, when `pdr` stopped at its work limit first, `... The search stopped at its work limit, before max_k.` |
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
that nothing was asked of the right side. An implication or an `if` further
inside a property is checked in the same way; there the result ends with
`vacuously: no attempt meets the conditions inside the property`. The summary counts these proofs:
`3 proved (1 vacuously)`. When the engine cannot tell within its bound, the
result says `vacuity not decided`. So does it when `pdr` uses up the count
of solver queries that this extra check gets, 100000 unless
`--vacuity-query-limit` gives another: the check then ends, and the assertion
stays `proved`.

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
| `2` | Nothing is proved or covered, and at least one property is inconclusive. |
| `3` | An assertion failed or a cover is unreachable. |
| `4` | An error stopped the run before a result, for example a wrong option. |
| `5` | Nothing could be checked: no properties, only unsupported ones, or the design could not be modelled. |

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
   its sequence and stops at the first set that holds its end (A. Martin, E.
   Renault and A. Duret-Lutz, "Translation of Semi-Extended Regular
   Expressions using Derivatives", CIAA 2024). Each edge also
   says whether the step that makes every Boolean 1 can take it, and a weak
   sequence fails in the step after which no match is left even on such
   steps, as the standard reads it (IEEE 1800, Annex F; the weak view of a
   trace that ends, C. Eisner, D. Fisman, J. Havlicek, Y. Lustig, A. McIsaac
   and D. Van Campenhout, "Reasoning with Temporal Logic on Truncated
   Paths", CAV 2003). They differ from
   the steps of the trace only inside `first_match`, which stops at its first
   end on them. On the left of an implication, where only the end of a match
   counts, the automaton of `intersect`, `and`, `within` and `first_match`,
   and of every sequence under `reject_on`, is read as built, with one
   register per state. Under `reject_on` a register says that an attempt is
   under way only while a match can still come on steps that make every
   Boolean 1. The automaton is used as
   built: no two states are merged and it is not made smaller, apart from
   the states from which no match can be completed, which are left out.

   A property with `or`, `implies` or `iff` of two properties, `not` of a
   property, a followed-by operator, or a property on the right of `until`
   is read as an automaton with two kinds of choice, "one of" and
   "all of" (M. Vardi, "An Automata-Theoretic Approach to Linear Temporal
   Logic", 1996; for sequences inside it, D. Bustan, D. Fisman and
   J. Havlicek, "Automata Construction for PSL", 2005). Negation is moved to
   the Booleans and the sequences first, each operator replaced by its dual
   (J. Esparza, J. Křetínský and S. Sickert, "One Theorem to Rule Them All:
   A Unified Translation of LTL into ω-Automata", 2018; IEEE 1800, Annex F,
   for the operators of SystemVerilog).
   The automaton is followed deterministically: the state is what an attempt
   still asks, a list of alternatives that must all be met, each by one of
   its open parts, and one step rewrites that list over the values of the
   Booleans (A. Chandra, D. Kozen and L. Stockmeyer, "Alternation", 1981;
   J. Esparza and J. Křetínský, "From LTL to Deterministic Automata: A
   Safraless Compositional Approach", 2014). The alternatives are the sets
   of states of the automaton of the violation, the dual one, where "one
   of" and "all of" are exchanged (L. Doyen and J.-F. Raskin, "Antichains
   for the Automata-Based Approach to Model-Checking", 2009, section 2). One
   register per alternative is shared by all attempts, and an alternative
   with no part left is the violation. A property with no strong operator without a
   bound is a safety property, and that is all of its monitor (A. P. Sistla,
   "Safety, Liveness and Fairness in Temporal Logic", 1994; restated by
   S. Zhu, L. Tabajara, J. Li, G. Pu and M. Vardi, "A Symbolic Approach to
   Safety LTL Synthesis", 2017, theorem 2).

   A property that an attempt can also violate by waiting for ever is not
   followed this way, unless it is one of the strong forms that are read
   operator by operator. For it the automaton of the negated property is
   followed for one attempt, with free variables in place of the registers
   that all attempts share. One variable picks the step where the attempt
   begins. Others pick the part to follow where the automaton says "one
   of"; where it says "all of", every part is followed (M. Vardi, 1996, as
   above, theorem 22, for the automaton of a formula and of its negation).
   A trace violates the property when the parts can be followed for ever
   and each part that must be left is left again and again. That is told
   with a second set of parts, those that must still be left: when none
   remains in it, it takes them again from the parts that are being followed
   (S. Miyano and T. Hayashi, "Alternating Finite Automata on ω-Words",
   1984, theorem 5.1; for properties with sequences, D. Bustan, D. Fisman
   and J. Havlicek, 2005, as above, proposition 2.1 and section 3). The
   monitor gives one obligation, checked as step 8 says: its trigger is the
   beginning of the attempt, its target is a part that fails, and it is
   also met when the second set keeps a part for good. The automaton is
   used as it is built: no two parts are joined, and which parts must be
   left follows from their operators alone.

   On a clock that may stop, and with parts on several clocks, this monitor
   reads every step of the model, and each part moves only at the ticks of
   its own clock. That is how the standard gives a meaning to a clock: the
   property is rewritten into one without a clock, in which each part first
   waits for a tick (IEEE 1800-2017, Annex F.5.1). A weak part that waits
   for a tick that never comes holds, and a strong part fails.

   A cover of a property that can hold by lasting for ever, such as
   `always p`, follows one attempt of the property itself. A free variable
   picks the step where it begins, as the free input that picks one attempt
   in J. Long and A. Seawright, 2007, as above, section 4.3. From there it
   is followed like the attempts of an assertion, with no variable for the
   parts. The hit is a trace without an end on which the attempt begins and
   never fails, found as step 8 says. When the property is not a safety
   property, its negation is followed for one attempt, as for an assertion.

   A property that names itself holds when every unrolling of it holds
   (IEEE 1800-2017, Annex F.7). That is the largest solution of its own
   definition, as long as no part on the way to the name has to find one of
   its steps without a bound on when: the largest fixed point of an
   operator that keeps the limit of a falling chain of sets is the limit of
   its finite unrollings (S. Kura, H. Unno and T. Tsukada, "Supermartingales
   for Unique Fixed Points: A Unified Approach to Lower Bound Verification",
   arXiv 2504.04132, section 2.1). A step in time, `and` and `or` keep that
   limit (C. Cirstea, "Linear-time logics - a coalgebraic perspective",
   2024, section 2.7). `always` and the weak `until` are recursive
   properties of those three (IEEE 1800-2017, 16.12.17), `|->` asks for its
   right side after every match of its left one (Annex F.5.3.1), and an
   abort adds a condition to the steps under it (C. Eisner and others,
   "Reasoning with Temporal Logic on Truncated Paths", CAV 2003, section 4).
   Its body becomes one monitor for each tuple of arguments that the
   unrolling meets. A step in which an attempt reaches the name is fed
   back to the start of that monitor, the way `always` begins its operand
   again in every step. The attempts share the registers of the body.

   Where each attempt is followed apart from the others, the name is a place
   of the automaton like any other part: an attempt that reaches it is at
   the start of the body again. It may go round for ever in the property,
   and it has to leave in the negation of the property (S. Preugschat and
   T. Wilke, "Backward deterministic and weak alternating omega-automata",
   2017, section 3.2, for the automaton of a definition by a largest or a
   smallest solution).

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
   - A liveness assumption in another form than the two of the tableau is
     read in one property with the claim: "the assumptions imply the claim",
     begun once, in the first checked step. A trace violates it when the
     automaton of its negation accepts the trace (M. Vardi, 1996, as above,
     section 4.2), and that automaton is followed for one attempt as step 6
     says, with its one second set of parts. Each claim gets its own
     automaton: none is built for an assumption alone. An assumption on a
     clock begins an attempt at each tick of that clock, also a clock with a
     condition or one of several clocks (IEEE 1800-2017, Annex F.5.1).
   - A liveness part on the falling edge is checked over the model of
     several clocks, where the clock is a signal and each of its edges ends
     a step. The model of one clock gives an input one value per clock
     period. For a property that waits for that edge only the inputs are the
     same there: a register keeps the value of an input from one falling edge
     to the next, the condition that T. Melham, "Formalizing Abstraction
     Mechanisms for Hardware Verification in Higher Order Logic" (1990),
     section 6.3.5.2, puts on an input that is read at the edges of a clock.
     A clock that only properties read is already a signal of that model, with
     both of its edges (IEEE 1800-2017, 9.4.2): the inputs may change in any
     step for it.

Set `KEPLER_FPV_DIAG=1` to print the transcribed expression and the monitor
size of every property.
