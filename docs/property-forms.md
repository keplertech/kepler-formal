# Property Forms

This page takes the supported property forms one by one. For each form it
gives its meaning, which is the one of the SystemVerilog standard, and the
monitor that Kepler Formal builds for it. The forms are grouped in classes,
each one built on the classes before it. The flow around the monitors
(frontend, sequential model, reset, proof engines) is in
[Property Checking](property-checking.md).

## Classes

A class is built on the classes before it: its forms are defined from theirs,
and its monitors reuse theirs.

| Class | Forms | Built on |
| --- | --- | --- |
| [1. Atoms](#class-1-atoms) | Boolean expressions over the signals, with the values of earlier steps (`$past`, `$rose` and the like). | The signals of the design. |
| [2. First building blocks](#class-2-first-building-blocks) | `b` as a property, `nexttime`, `\|->`, `and`, `always`, `until`, `s_eventually`. | Atoms. Each block brings one piece of monitor logic. |
| [3. Properties built on the first blocks](#class-3-properties-built-on-the-first-blocks) | `\|=>`, `nexttime [N]`, `always [M:N]`, `until_with`, `or`, `implies`, `iff`, `if`, `case`. | The blocks of class 2, combined. |
| [4. Sequences](#class-4-sequences) | Delays `##N`, repetitions `[*N]`, `[->N]`, `[=N]`, also of a sequence and with a count of zero, `throughout`, `or`, `intersect`, `and`, `within`, `first_match`. Then the forms that take a sequence: an implication with a sequence on its left, `not`, `eventually [M:N]`, `triggered`. | Atoms, and the delay register of class 2. |
| [5. Strong forms](#class-5-strong-forms) | `s_nexttime`, `s_always`, `s_until`, `strong(s)`, and `s_eventually` with a range, on a sequence or on `always`. | A weak form of classes 2 to 4, and the obligation of `s_eventually`. |
| [6. Operators around a property](#class-6-operators-around-a-property) | The clock, of any form and also several in one property, `disable iff`, `accept_on`, `reject_on`, named declarations, the statements `assert`, `assume`, `cover`, also as immediate assertions, and the vacuity of a proof. | Any property of the classes before. |

## Steps, attempts and meanings

One step is one rising edge of the design clock. A property on the falling
edge is read half a clock period later, in the same step
([Clock and disable](#clock-and-disable)). A design or a property with
several clocks takes a finer step ([Several clocks](#several-clocks)).

The meanings on this page are those of the standard (IEEE 1800, clause 16 and
Annex F), in plain words. They are written for traces that never end: the
model has no last step. Three terms carry them:

- A **Boolean** is read in one step, on the values that the signals hold just
  before that clock edge.
- A **sequence** *matches* from one step to a later one, or to the same one:
  the step where it begins and the step where it ends. From one step it can
  match several times, with different ends.
- A **property** *holds from* a step. An asserted property is checked from
  every step: each step begins a new *attempt*, and that step is its `start`.
  An attempt is *decided* in the step where what has been seen settles it, as
  a success or as a failure.

A form is *weak* unless its name says strong (`s_...`, `strong`). A weak form
is not violated by something that has not come yet. A strong form also asks
that what it waits for comes.

Where a form is a short way to write a combination of earlier forms, its
meaning begins with "Same as" and gives that combination.

## Monitors

A monitor is a small circuit beside the design, with registers of its own and
one output. For an `assert` or an `assume`, the output is 1 in a step where an
attempt is found violated. For a `cover`, it is 1 in a step where an attempt
matches.

Three rules hold for every monitor:

- **Registers are shared by all attempts.** A register does not follow one
  attempt. It records that some attempt has reached a given point. Nothing is
  lost, because the output only says whether some attempt fails or matches. So
  the size of a monitor does not depend on how the attempts overlap.
- **Registers start at 0. They are cleared in a reset step and in a disabled
  step.** An attempt never crosses a reset or a disable.
- **The output is 0 in a reset step and in a disabled step.**

Two signals are used in the tables:

- `start` is 1 in a step where an attempt begins. For a whole property that is
  every step. On the right of an implication it is each step where the left
  side matched.
- The *match* of a sequence is 1 in the step where the sequence ends, for an
  attempt that began in a step where `start` was 1.

## Example design

The examples are properties of this timer. A `go` starts a run of four steps:
`t` counts 1, 2, 3, 4 and returns to 0.

```systemverilog
module timer(input clk, input rst, input go, output run, output logic [2:0] t);
  // Value of t after the next clock edge.
  wire [2:0] t_next = (t == 3'd0) ? (go ? 3'd1 : 3'd0)
                    : (t == 3'd4) ? 3'd0
                    :               t + 3'd1;
  always_ff @(posedge clk) t <= rst ? 3'd0 : t_next;
  assign run = (t != 3'd0);
  wire launch = (t == 3'd0) && go;
endmodule
```

`launch` is 1 in the step where a run begins, and `run` is 1 in the four steps
after it. Unless a row shows its own, every example has the clock
`@(posedge clk)` and the condition `disable iff (rst)`.

The results are those of the default engine, with the reset held for two
steps. Where a failure or a hit follows a launch, that launch is in cycle 0.
The *Registers* column counts the monitor registers. The history registers of
`$past` and the detector registers of `triggered` are not in it.

## Class 1: Atoms

An atom is a Boolean: an expression over the signals of the design that is
true or false in one step. Every other form on this page is built from atoms.

A Boolean becomes combinational logic over the signals that the property
reads, bit by bit. It adds no register, except for the functions that look at
earlier steps. Values are two-valued: no bit is `x` or `z`.

| Form | Meaning | Logic |
| --- | --- | --- |
| A value used as a condition | True when the value is not zero. | The OR of its bits. |
| `!`, `&&`, `\|\|`, `->`, `<->` | Not, and, or, "if then" and "if and only if" of conditions. | One gate on the conditions. |
| `~`, `&`, `\|`, `^`, `~^` and the reduction operators | The same operators bit by bit, or over all the bits of one value. | One gate per bit, or one chain of gates over the bits. |
| `==`, `!=` | The two values are equal on every bit, or not. `===` and `!==` say the same, since values are two-valued. | One comparison per bit, then the AND of all. |
| `==?`, `!=?` | Equal, or not, on the bits where the constant on the right is not `x`, `z` or `?`. | The comparison of `==`, without those bits. |
| `<`, `<=`, `>`, `>=` | The order of the two values. It is signed when both operands are signed. | A comparator, built from the low bit up. |
| `+`, `-`, unary `-` and unary `+` | Sum, difference and negation, at the width of the expression. Unary `+` is the value itself. | A ripple-carry adder. A subtraction adds the inverted operand with a carry of 1. |
| `*` | The product, at the width of the expression. | A shift-and-add multiplier: one adder for each bit of the right operand that is not a constant 0. Operands of up to 64 bits. |
| `**` with a constant exponent that is not negative | The product of as many copies of the left operand as the exponent says. The exponent 0 gives 1. The width is the one of the left operand in its context. | A chain of multipliers: one squaring for each bit of the exponent above its lowest, and one product for each bit that is 1. Up to 64 bits. |
| `/`, `%` by a constant that is not zero | The quotient, cut toward zero, and the remainder, which has the sign of the left operand. | A divider: one comparison and one subtraction per bit, from the top bit down. Signed operands are divided as magnitudes. Operands of up to 64 bits. |
| `<<`, `>>`, `<<<`, `>>>` | The bits moved left or right by the amount. The emptied positions are filled with 0; `>>>` of a signed value fills them with the sign bit. | A constant amount only moves the bits. A variable amount takes one multiplexer stage per bit of the amount. |
| `?:` | The second operand when the condition is true, the third when it is false. | One multiplexer per bit. |
| `inside` | The value is equal to one of the listed values, or lies in one of the listed ranges. A listed value with `x`, `z` or `?` bits is compared like `==?`. | One equality per value and two comparisons per range, then the OR of all. |
| Concatenation, replication, constant bit and part selects, fields of a packed structure | The chosen bits, in the order written. | A choice of bits: no logic. |
| A cast to a size, to a sign or to a packed type: `4'(x)`, `signed'(x)`, `unsigned'(x)`, `int'(x)` | The value of `x`, cut or extended to the new width and read with the new sign. An extension copies the sign bit when `x` is signed, and adds zeros when it is not. | A choice of bits: no logic. |
| A `min:typ:max` expression, `(a:b:c)` | The middle value, `b`. | The logic of `b`. |
| A select with a variable index | The element that the index names. Every value that the index can take must name an element. | A multiplexer over the elements. |
| A signal named with its path: in a generate block, in an instance below | The value of that signal. | The signal itself: no logic. |
| An element of an unpacked array, a member of an unpacked structure | The chosen element or member. An index can be a signal. | A choice of bits, or a multiplexer over the elements. |
| A call of a function | The value that the function returns for these arguments. | The logic of its statements, run in order on the arguments: one multiplexer per bit where a branch depends on a signal. No register. |
| A part select with a variable base, `x[i +: W]` or `x[i -: W]` | As many bits as the width says, from the position that the base gives, upward or downward. Each position that the base can take must keep the select inside the vector. | A multiplexer over the positions that the base can take. The positions are bounded from the bits of the base that are constant. |
| `$past(x)`, `$past(x, n)` | The value that `x` had one step earlier, or `n` steps earlier. | `n` history registers per bit of `x`. |
| `$past(x, n, e)` | The value that `x` had in the `n`-th earlier step where `e` was 1. | The same history registers: each one keeps its value in a step where `e` is 0. |
| `$rose(x)`, `$fell(x)` | Same as `x[0] && !$past(x[0])`, and as `!x[0] && $past(x[0])`: the low bit of `x` is 1 and was 0 one step earlier, or the reverse. | One history register. |
| `$stable(x)`, `$changed(x)` | Same as `x == $past(x)`, and as `x != $past(x)`. | One history register per bit. |
| `$onehot(x)`, `$onehot0(x)` | Exactly one bit of `x` is 1, or at most one. | One chain over the bits, which records that a 1 was met and that a second one was. |
| `$countones(x)` | The number of bits of `x` that are 1. | The sum of the bits, made with adders. |
| `$isunknown(x)` | A bit of `x` is `x` or `z`. That is never so, since values are two-valued. | The constant 0. |
| `$sampled(x)`, `$signed(x)`, `$unsigned(x)` | The value of `x`, read as signed or as unsigned for the last two. | The value itself. |
| `$past(x, n, e, @(c))`, `$rose(x, @(c))` and the others with a clocking event | The same, at the ticks of that event instead of the steps of the property. | History registers that move at those ticks only. |
| `$past_gclk(x)`, `$rose_gclk(x)`, `$fell_gclk(x)`, `$stable_gclk(x)`, `$changed_gclk(x)` | Same as `$past(x, 1, 1, @$global_clock)` and the others on the global clock: the clock of the `global clocking` declaration. | The history registers of that clock. |
| `$future_gclk(x)`, `$rising_gclk(x)`, `$falling_gclk(x)`, `$steady_gclk(x)`, `$changing_gclk(x)` | The value of `x` at the next tick of the global clock, and whether its low bit rises, falls, stays or changes up to that tick. | The property is read one step late ([Several clocks](#several-clocks)): the value of the next tick is then the value of the step. |

A history register is not a monitor register. It runs in every step, also
during reset and while the property is disabled, and it starts from an
arbitrary value. Inside one property, a bit that is read twice has one history
register.

A function can hold variables, assignments to a variable or to a part of it
at a fixed place, `if`, `case`, `return`, calls of other functions, and `for`
loops whose number of turns does not depend on a signal. A print or a stop of
the simulation inside it is ignored. The call is not supported when the
function has an output argument, a static variable with a start value, a
`while` loop, a `casez`, `casex` or `case inside`, a variable that is read
before it is set, a path that ends without a value, or a read of an unpacked
value of the module.

The examples use `|->` and `|=>`, from classes 2 and 3, to choose the step
where the Boolean is read.

| Assertion | Result | Registers |
| --- | --- | --- |
| `(t == 3'd4) \|-> $past(t, 3) == 3'd1` | proved | 0 |
| `$rose(run) \|-> t == 3'd1` | proved | 0 |
| `$fell(run) \|-> $past(t) == 3'd4` | proved | 0 |
| `(t == 3'd0 && !go) \|=> $stable(t)` | proved | 1 |
| `run \|=> $changed(t)` | proved | 1 |
| `(t * 2) == (t + t)` | proved | 0 |
| `(t == 3'd4) \|-> (t / 3'd2 == 3'd2 && t % 3'd3 == 3'd1)` | proved | 0 |
| `(t ==? 3'b1??) \|-> (t == 3'd4)` | proved | 0 |
| `t inside {3'b0??, 3'd4}` | proved | 0 |
| `(t == 3'd4) \|-> t[go +: 2] == {go, 1'b0}` | proved | 0 |
| `run \|-> $past(t, 1, !run) == 3'd0` | proved | 0 |
| `run \|-> $past(t) == 3'd0` | failed at cycle 2 | 0 |
| `(t ** 2) == (t * t)` | proved | 0 |

The row with `$past(t, 3)` has nine history registers: three steps back for
each of the three bits of `t`. The row with `$fell(run)` needs the two reset
steps. With the reset held for one step, it fails at cycle 0: `t` is arbitrary
before the reset, and the history registers still hold that value in the first
checked step.

The two rows that begin with `run |-> $past` differ by the gate. With `!run`
as its gate, `$past` reads `t` in the last step before the run, where it is 0.
Without a gate it reads the step before, which is inside the run from its
second step on.

## Class 2: First building blocks

Seven forms, each with one piece of monitor logic. The later classes define
their forms from these seven and build their monitors from these pieces.
Below, `b`, `b1` and `b2` are Booleans, `p`, `p1` and `p2` are properties.

| Form | Meaning | Its piece of logic | Monitor |
| --- | --- | --- | --- |
| `b` | `b` is 1 in the `start` step. | The check | No register. It fails where `start` is 1 and `b` is 0. |
| `nexttime p` | `p` holds from the step after the `start` step. | The delay | One register delays `start` by a step. |
| `b \|-> p` | If `b` is 1 in the `start` step, `p` holds from that step. If `b` is 0, nothing is asked. | The condition on `start` | No register. `p` starts where `start` is 1 and `b` is 1. |
| `p1 and p2` | `p1` and `p2` both hold from the `start` step. | Two monitors, one output | Both monitors, with the same `start`. The failure is the OR of the two. |
| `always p` | `p` holds from the `start` step and from every later step. | The register that stays | One register goes to 1 at the first `start` and stays there. `p` starts in every step from then on. |
| `b1 until b2` | `b1` is 1 in every step from the `start` step up to the first step where `b2` is 1, that step not included. `b2` need not come: `b1` is then 1 for ever. | The register that waits | One register says that an attempt is waiting. A `start` sets it; it stays while `b1` is 1 and `b2` is 0. It fails where an attempt starts or waits, and both `b1` and `b2` are 0. |
| `s_eventually b` | `b` is 1 in the `start` step or in a later step. | The obligation | No monitor output: no finite trace violates it. It gives an obligation, described [below](#the-obligation). |

| Assertion | Result | Registers |
| --- | --- | --- |
| `t <= 3'd4` | proved | 0 |
| `t != 3'd4` | failed at cycle 4 | 0 |
| `(t == 3'd4) \|-> run` | proved | 0 |
| `launch \|-> nexttime run` | proved | 1 |
| `launch \|-> nexttime (run and t == 3'd1)` | proved | 1 |
| `launch \|-> always (t <= 3'd4)` | proved | 1 |
| `(t == 3'd0) until run` | proved | 1 |

The last one is proved although a run need not come: `until` is weak.

### The obligation

`s_eventually b` gives an *obligation*: a trigger, which is the `start`
signal, and a target, which is `b`. After a step where the trigger is 1, the
target must be 1 in that step or in a later one. A reset step and a disabled
step meet the pending obligations and start none.

As a whole property, `s_eventually b` has its trigger at 1 in every step: `b`
must come again and again. On the right of `b1 |->`, the trigger is 1 in each
step where `b1` is 1: after each of them, `b` must come.

An assertion with an obligation is checked in two parts:

1. Its monitor output, if it has one, is proved never to be 1, like any other
   assertion.
2. The engine then looks for a trace that goes on for ever, keeps the
   assumptions, and leaves one obligation unmet: its trigger came and its
   target never follows. Such a trace ends in a loop. If there is one, the
   assertion is `failed` and the loop is shown. If the engine proves that
   there is none, the assertion is `proved`.

How the search for the loop is made a proof is in step 8 of
[Property Checking](property-checking.md#how-it-works).

| Assertion | Result | Registers |
| --- | --- | --- |
| `s_eventually !run` | proved | 0 |
| `launch \|-> s_eventually (t == 3'd4)` | proved | 0 |
| `s_eventually run` | failed at cycle 2 | 0 |

The last one fails with a loop where `go` stays at 0.

## Class 3: Properties built on the first blocks

Each form of this class is a short way to write a combination of the first
blocks. Its monitor is made of their pieces.

| Form | Meaning | Monitor |
| --- | --- | --- |
| `b \|=> p` | Same as `b \|-> nexttime p`: if `b` is 1 in the `start` step, `p` holds from the next step. | The condition on `start`, then the delay: one register. |
| `nexttime [N] p` | Same as `nexttime` written `N` times: `p` holds from `N` steps after the `start` step. | A chain of `N` delay registers. |
| `always [M:N] p` | Same as `nexttime [M] p and ... and nexttime [N] p`, with one `nexttime` for each count from `M` to `N`: `p` holds from each of the steps `M` to `N` after the `start` step. | A chain of `N` registers delays `start`. `p` starts in every step where one of the stages `M` to `N` is 1. |
| `always [M:$] p` | Same as `nexttime [M] always p`: `p` holds from every step that is `M` steps or more after the `start` step. | `M` registers delay `start`. One more goes to 1 with the last of them and stays there. `p` starts in every step from then on. |
| `b or p`, `p or b` | Same as `!b \|-> p`: `b` is 1 in the `start` step, or `p` holds. | `p` starts where `start` is 1 and `b` is 0. No register of its own. |
| `b implies p` | Same as `b \|-> p`. | `p` starts where `start` is 1 and `b` is 1. |
| `b1 iff b2` | Same as the Boolean `b1 <-> b2`: `b1` and `b2` have the same value in the `start` step. | The check on that Boolean: no register. |
| `if (b) p1 else p2` | Same as `(b \|-> p1) and (!b \|-> p2)`: `p1` holds when `b` is 1 in the `start` step, `p2` when it is 0. The `else` part may be left out. | `p1` starts where `start` is 1 and `b` is 1, `p2` where `start` is 1 and `b` is 0. |
| `case (e) v1: p1; v2, v3: p2; default: p3; endcase` | Same as `if (e == v1) p1 else if (e == v2 \|\| e == v3) p2 else p3`: the property of the first item with a value equal to `e` holds. When no value is equal it is the `default` one, and nothing is asked if there is none. | That chain of `if` and `else`. The values are compared as in a case statement: at the width of the widest expression, signed only when all of them are. An expression narrower than that must be a signal, a select, a concatenation, a function call or a number. |
| `b1 until_with b2` | Same as `b1 until (b1 && b2)`: `b1` is 1 in every step from the `start` step up to the first step where `b2` is 1, that step included. | The register that waits. It fails where an attempt starts or waits, and `b1` is 0. |
| `p until b`, `p until_with b`, where `p` is not a Boolean | `p` holds from every step, from the `start` step on, that comes before the first step where `b` is 1. With `until_with`, from that step too. | The register that waits, which here stays while `b` is 0. `p` starts in every step where an attempt starts or waits and `b` is 0. With `until_with` it also starts in the step where `b` is 1. |

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|=> run` | proved | 1 |
| `launch \|=> t == 3'd2` | failed at cycle 1 | 1 |
| `launch \|=> (run and t == 3'd1)` | proved | 1 |
| `launch \|-> nexttime [3] (t == 3'd3)` | proved | 3 |
| `launch \|=> always run` | failed at cycle 5 | 2 |
| `launch \|-> always [1:4] run` | proved | 4 |
| `launch \|-> always [1:5] run` | failed at cycle 5 | 5 |
| `launch \|-> always [5:$] !run` | failed at cycle 6 | 6 |
| `(t != 3'd4) or nexttime !run` | proved | 1 |
| `!go or nexttime run` | failed at cycle 5 | 1 |
| `launch implies nexttime run` | proved | 1 |
| `(t == 3'd0) iff !run` | proved | 0 |
| `if (launch) nexttime run else nexttime (t != 3'd1)` | proved | 2 |
| `case (t) 3'd0: go \|=> run; 3'd4: nexttime !run; default: nexttime run; endcase` | proved | 3 |
| `launch \|=> run until (t == 3'd4)` | proved | 2 |
| `launch \|=> (t == 3'd1) until (t == 3'd4)` | failed at cycle 2 | 2 |
| `launch \|=> run until_with (t == 3'd4)` | proved | 2 |
| `launch \|=> (t != 3'd4) until_with (t == 3'd4)` | failed at cycle 4 | 2 |
| `launch \|=> (nexttime run) until (t == 3'd4)` | proved | 3 |
| `launch \|=> (nexttime run) until_with (t == 3'd4)` | failed at cycle 5 | 3 |
| `launch \|=> s_eventually (t == 3'd4)` | proved | 1 |

`launch |=> always run` and `always [1:5] run` both fail five steps after the
launch, where the run is over. `always [5:$] !run` fails at cycle 6: a new
launch in cycle 5 starts a run. `!go or nexttime run` fails at cycle 5: a `go`
in the last step of a run starts nothing.

`(nexttime run) until (t == 3'd4)` asks for `run` in the step after each of the
steps where `t` is 1, 2 and 3. `until_with` asks for it after the step where
`t` is 4 as well, and there the run is over.

In the last row the register of `|=>` delays the trigger of the obligation by
a step.

## Class 4: Sequences

A sequence says what a run of consecutive steps looks like. It is built from
Booleans and from the delay of class 2. Below, `b` is a Boolean, `s`, `s1` and
`s2` are sequences, `M` and `N` are constants.

A sequence is used in two ways, and each has its monitor:

- **Every match counts**: on the left of an implication, under `not`, in a
  cover, behind `triggered`. The monitor is a *match detector*.
- **One match is asked**: the sequence stands where a property is expected,
  as on the right of an implication. The monitor follows each attempt and
  fails in the first step that rules a match out.

### Sequence forms and their matches

| Form | Meaning: it matches when | Match detector |
| --- | --- | --- |
| `b` | `b` is 1 in the `start` step. The match begins and ends in that step. | No register. |
| `s1 ##N s2` | `s1` matches, and `s2` matches from `N` steps after the end of `s1`. With `##0`, `s2` begins in the step where `s1` ends; with `##1`, in the next one. | A chain of `N` registers carries the match of `s1` to the `start` of `s2`. |
| `s1 ##[M:N] s2` | Same as `(s1 ##M s2) or ... or (s1 ##N s2)`, with one delay for each count from `M` to `N`. | The same chain, `N` registers long. `s2` starts from the positions `M` to `N` of the chain. |
| `s1 ##[M:$] s2` | The same, for every delay of `M` steps or more. | A chain of `M` registers, then one register that stays at 1. From there on, `s2` starts in every step. |
| `b[*N]` | Same as `b ##1 b ##1 ...`, with `b` written `N` times: `b` is 1 in `N` consecutive steps. The match ends in the last one. | `N - 1` registers. Register `k` is 1 after `k` consecutive steps where `b` was 1, the first of them a `start` step. |
| `b[*M:N]` | Same as `b[*M] or ... or b[*N]`: there is a match at each length from `M` to `N`. | The same `N - 1` registers. The match is taken from the lengths `M` to `N`. |
| `b[*M:$]` | The same, for every length of `M` steps or more: there is a match in each step from the `M`-th on, for as long as `b` stays at 1. | `M` registers: `M - 1` as above, and one that stays at 1 while `b` stays at 1. |
| `b[->N]` | The match ends in the `N`-th step where `b` is 1, counted from the `start` step. Before each of these steps, `b` may be 0 in any number of steps. | One register per occurrence waits while `b` is 0. Between two occurrences, one more passes the match on by a step, to begin the next wait. |
| `b[->M:N]` | Same as `b[->M] or ... or b[->N]`: there is a match at each of the occurrences `M` to `N`. | The same registers, for `N` occurrences. The match is taken from the occurrences `M` to `N`. |
| `b[->M:$]` | The same, for every count of `M` or more: there is a match at the `M`-th step where `b` is 1 and at every later one. | The registers of `M + 1` occurrences. The wait for the last one is never left: from the `M`-th occurrence on, every step where `b` is 1 is a match. |
| `b[=N]`, `b[=M:N]`, `b[=M:$]` | `b` is 1 in exactly `N` steps of the match; with a range, in `M` to `N` of them, or in `M` or more. These are the matches of the goto form with the same counts, each one going on for as long as `b` stays at 0 after it. | The registers of the goto form, and one more that keeps the match while `b` is 0. |
| `s[*N]`, `s[*M:N]`, `s[*M:$]`, where `s` is not a Boolean | Same as `s ##1 s ##1 ...`, with `s` written as many times as the count says: each match of `s` begins in the step after the end of the one before. | One copy of the detector of `s` for each repetition, in a chain: the match of a copy, one step later, is the `start` of the next copy. With a range, the match is taken from the copies `M` to `N`. With `$`, the last copy is also started again by its own match. |
| A count of zero: `s[*0]`, `s[*0:N]`, `s[*0:$]` | The repetition also has the *empty match*, which takes no step. What that means next to other elements is said [below](#the-empty-match). | No logic of its own. The element after the repetition is started a second time, as if the repetition were not there. |
| `b throughout s` | `s` matches, and `b` is 1 in every step of that match. | The detector of `s`, with no register added. Its `start` and every read of its registers go through an AND with `b`: an attempt is dropped in the first step where `b` is 0. |
| `s1 or s2` | `s1` matches or `s2` matches. | Both detectors, with the same `start`. The match is the OR of the two. |
| `s1 intersect s2` | `s1` and `s2` both match from the `start` step, and both end in the same step. | By the length of the match, as described [below](#matches-by-length). Without an upper bound on that length, by [places](#matches-without-an-upper-bound). |
| `s1 and s2` | `s1` and `s2` both match from the `start` step. The match ends where the later of the two ends. | By length, or by places. |
| `s1 within s2` | `s2` matches from the `start` step, and `s1` matches inside it: it begins no earlier than `s2` and ends no later. | By length, or by places. |
| `first_match(s)` | `s` matches, and no match of `s` from the same `start` step ends earlier. | By length, or by places. |

The examples put the sequence on the left of an implication: the form of
class 2 or 3, with the match of the sequence in the place of the Boolean.

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch ##2 run \|-> t == 3'd2` | proved | 2 |
| `launch ##[1:4] 1'b1 \|-> run` | proved | 4 |
| `launch ##[1:5] 1'b1 \|-> run` | failed at cycle 5 | 5 |
| `run[*4] \|=> !run` | proved | 4 |
| `run[*3] \|=> !run` | failed at cycle 4 | 3 |
| `run[*2:4] \|-> t >= 3'd2` | proved | 3 |
| `!run ##1 run[*1:$] ##1 !run \|-> $past(t) == 3'd4` | proved | 3 |
| `launch ##1 (t[0])[->2] \|-> t == 3'd3` | proved | 4 |
| `launch ##1 (t[0])[->1:2] \|-> t inside {3'd1, 3'd3}` | proved | 4 |
| `launch ##1 (t[0])[->1:$] \|-> t inside {3'd1, 3'd3}` | proved | 4 |
| `launch ##1 (t[0])[->2:$] \|-> t == 3'd3` | failed at cycle 6 | 6 |
| `(launch ##1 run) or (launch ##2 run) \|-> t <= 3'd2` | proved | 3 |
| `launch ##1 (t[0])[=2] \|-> !(t inside {3'd1, 3'd2})` | proved | 5 |
| `launch ##1 (t[0])[=2] \|-> t >= 3'd3` | failed at cycle 5 | 5 |
| `(!go throughout (run[*4] ##1 1'b1)) \|=> !run` | proved | 5 |
| `run[*4] ##1 1'b1 \|=> !run` | failed at cycle 6 | 5 |
| `(run ##1 run)[*2] \|=> !run` | proved | 4 |
| `(run ##1 run)[*1:2] \|=> !run` | failed at cycle 3 | 4 |
| `launch ##1 go[*0:1] ##1 run \|-> t <= 3'd2` | proved | 2 |
| `launch ##1 go[*0:1] ##1 run \|-> t == 3'd1` | failed at cycle 2 | 2 |

In the six rows with `|=>`, one of the registers is the one of `|=>`.

`(t[0])[->2:$]` matches at the second odd value of `t`, which is 3, and at
every later one. The third is the 1 of the next run, which a launch in cycle 5
brings in cycle 6.

The match of `(t[0])[=2]` begins where `t` is 3 and goes on while `t` is even:
through the last step of the run and the idle steps after it, where `t` is 0.
That is where `t >= 3'd3` fails. `run[*4] ##1 1'b1 |=> !run` fails because a
`go` in the idle step after a run starts a new run. In the row above it,
`throughout` keeps only the matches where `go` stays at 0.

`(run ##1 run)[*2]` is four run steps in a row: the whole run. With the range
`[*1:2]` it also matches after two of them, in the middle of the run.

`launch ##1 go[*0:1] ##1 run` has two matches. With the empty match of
`go[*0:1]`, `run` comes in the step after the launch, where `t` is 1. With one
`go` step in between it comes a step later, where `t` is 2.

### The empty match

A repetition with a count of zero can match without taking a step. An empty
match has no first step and no last step, so it only shows through what stands
next to it:

- **Next to a delay.** The delay loses one step. `s1 ##1 b[*0] ##1 s2` is
  `s1 ##1 s2`: `s2` begins in the step after the end of `s1`. `s1 ##2 b[*0]` is
  `s1 ##1 1'b1`, and `b[*0] ##2 s2` is `##1 s2`.
- **Next to `##0`.** `##0` puts the first step of its right side on the last
  step of its left side. An empty match has neither: `s1 ##0 b[*0]` and
  `b[*0] ##0 s2` have no match.
- **On the left of `|=>`.** `s |=> p` is `s ##1 1'b1 |-> p`. After an empty
  match of `s`, `p` is due in the `start` step itself.
- **Where the end of a match is used**: on the left of `|->`, under `not`, in
  a cover, behind `triggered`. An empty match ends in no step, so it does not
  count there.

Whether a sequence can match empty is read from its form, so the monitor has
no logic for the empty match itself. It only starts the next element from one
more place.

Two uses are errors of the source, which the frontend reports as the standard
asks: a sequence with an empty match where a property is expected, and a left
side of `|->` that has no other match than the empty one.

### Matches by length

For `intersect`, `and`, `within` and `first_match`, the step where a match
ends is not enough. Two matches that end in the same step may have begun in
different steps, and `first_match` must know which matches belong to one
attempt. These forms are followed by the *length* of a match when their
matches are at most 128 steps long. So is a sequence with a choice of matches
on the right of an implication ([below](#a-sequence-as-a-property)). Longer
ones, and all of them under `reject_on`, are followed through places
([below](#matches-without-an-upper-bound)).

For a sequence whose matches are at most `L` steps long, the monitor builds a
*length table*. For each length `n` that a match can have, the table has `n`
signals. Signal `c` of length `n` is 1 in a step when the last `c` steps are
the first `c` steps of a match of `n` steps, whatever the steps after them
hold. The last one, signal `n`, says that a match of `n` steps ends in this
step.

The signals are facts about the last steps of the trace. They are the same for
every attempt, so one table serves them all. A table is built from the tables
of its parts:

| Form | Its table |
| --- | --- |
| `b` | One length, 1. Its signal is `b`. |
| `s1 ##N s2`, also with a range | One length for each pair of a match of `s1` and a match of `s2`, and each delay. The first signals are those of `s1`. The others say that `s1` matched some steps ago, which registers remember, and that the steps since then begin a match of `s2`. |
| `s[*M:N]` | The table of `s ##1 s ##1 ...` for each count, put together. |
| `b[->N]`, `b[=N]` | The table of the repetitions of `!b` and `b` that the form stands for, up to `L` steps. |
| `b throughout s` | The table of `s`, with an AND with `b` on every signal. |
| `s1 or s2` | The lengths of both. Where both have a length, each signal is the OR of the two. |
| `s1 intersect s2` | The lengths that both have. Each signal is the AND of the two. |
| `s1 and s2` | The shorter match is filled with free steps up to the length of the longer one. Then as `intersect`. |
| `s1 within s2` | `s1` gets free steps in front and behind, in every way that gives a length of `s2`. Then as `intersect`. |
| `first_match(s)` | The table of `s`, where a signal is 1 only if no match of the same attempt has ended in the steps so far. One register per step remembers that one has. |

As a detector, the table is read with one chain of registers that carries
`start` from step to step: a match of `n` steps ends where the `start` of
`n - 1` steps ago meets signal `n` of length `n`.

A table has `n` signals for each length `n`, so it grows with the square of
`L`, and an operator inside another multiplies the registers that carry the
signals from step to step: `(a ##[1:100] b) and (c ##[1:100] d)` takes about
10,000 of them. These forms are therefore followed by length when their
matches have an upper bound on their length, of 128 steps at most, and one
property may use 16384 such registers ([Limits](#limits)). `intersect` has
the bound when one side has it, since a match of both sides is no longer than
a match of either. `and` has it when both sides have it, `within` when `s2`
has it, and `first_match` when its operand has it. Without a bound, the form
is followed through its places ([below](#matches-without-an-upper-bound)).

| Assertion | Result | Registers |
| --- | --- | --- |
| `(launch ##1 run[*1:$]) intersect (1'b1[*5]) \|-> t == 3'd4` | proved | 12 |
| `(launch ##[1:$] run) intersect (1'b1[*3]) \|-> t == 3'd3` | failed at cycle 2 | 4 |
| `(launch ##1 run[*2]) and (launch ##[1:3] (t == 3'd3)) \|-> t == 3'd3` | proved | 11 |
| `(launch ##1 run[*2]) and (launch ##1 run) \|-> t == 3'd1` | failed at cycle 2 | 6 |
| `(t == 3'd2) within (launch ##4 1'b1) \|-> t == 3'd4` | proved | 12 |
| `first_match(launch ##[1:5] run) \|=> run` | proved | 15 |
| `launch ##[1:5] run \|=> run` | failed at cycle 5 | 6 |

The first row keeps, of all the matches of `launch ##1 run[*1:$]`, the one of
five steps: it ends in the last step of the run. In the fourth row both sides
match from the launch, and the match of `and` ends with the longer side, in
cycle 2. `first_match` keeps the match that ends in the first run step. Without
it the left side also matches in the last run step, and the step after that is
idle.

### A sequence as a property

A sequence that stands where a property is expected holds from the `start`
step when it has a match that begins in that step. It is weak: it also holds
when no step rules a match out, however far the trace is followed. Below, an
element `e` is a Boolean `b` or a repetition `b[*N]`.

| Form | Meaning: it holds when | Monitor |
| --- | --- | --- |
| `b` | `b` is 1 in the `start` step. | The check of class 2. |
| `##N e` | `e` holds `N` steps after the element before it, or after the `start` step for the first element. | A chain of `N` registers follows the attempt. It fails in the step where `e` is due and does not hold. |
| `b[*N]` | `b` is 1 in `N` consecutive steps. | `N - 1` registers follow the attempt. It fails in the first of the `N` steps where `b` is 0. |
| `##[M:N] b`, as the last element | `b` is 1 in one of the steps `M` to `N` after the element before it. | `M` registers carry the attempt to the first step of the window. `N - M` more follow it through the window, for as long as `b` stays at 0. It fails at the deadline, the last step of the window, when `b` was 0 in every step of it. |
| `##[M:$] b`, as the last element | Always, once the elements before it hold: `b` may still come, whatever the steps seen so far. | Nothing. To require that `b` comes, write the sequence in `strong(...)` or use `s_eventually` (class 5). |
| Any other sequence whose matches have an upper bound on their length | One of its matches begins in the `start` step. | The elements in front of the first choice are followed as in the rows above. From there on the attempt is followed through the [length table](#matches-by-length) of the rest. One register per step carries it for as long as a match is possible and none has ended: after `c` steps, a match of `n` steps is possible when signal `c` of length `n` is 1. It fails in the first step where no match is possible any more. |
| A sequence whose matches have no upper bound on their length: with `[*M:$]`, `[->N]`, `[=N]`, or with `##[M:$]` in front of another element | One of its matches begins in the `start` step, or no step rules that out. | The elements in front of the first choice are followed as in the rows above. From there on the attempt is followed through the [places](#matches-without-an-upper-bound) that its matches can be at. It fails in the first step that leaves it no place. |

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|-> ##1 run ##3 run ##1 !run` | proved | 5 |
| `launch \|=> run[*4] ##1 !run` | proved | 5 |
| `launch \|=> run[*5]` | failed at cycle 5 | 5 |
| `launch \|-> ##[4:6] !run` | proved | 6 |
| `launch \|-> ##[1:4] !run` | failed at cycle 4 | 4 |
| `launch \|-> ##[1:$] !go` | proved | 0 |
| `launch \|-> ##[1:2] (t == 3'd2) ##1 (t == 3'd3)` | proved | 4 |
| `launch \|-> ##[1:2] (t == 3'd1) ##1 (t == 3'd3)` | failed at cycle 2 | 4 |
| `launch \|-> ##1 run[*2:4] ##1 !run` | proved | 9 |
| `launch \|-> ##1 run[*2:3] ##1 !run` | failed at cycle 4 | 7 |
| `launch \|=> (run ##1 run)[*2] ##1 !run` | proved | 9 |
| `launch \|=> (run[*4] ##1 !run) or (run[*2] ##1 go)` | proved | 9 |
| `launch \|=> (run[*1:$] ##1 !run) intersect (1'b1[*5])` | proved | 9 |
| `launch \|-> (t == 3'd3) within (1'b1[*4])` | proved | 6 |
| `launch \|-> (t == 3'd4) within (1'b1[*4])` | failed at cycle 3 | 6 |
| `launch \|=> first_match(run[*1:4]) ##1 !run` | failed at cycle 2 | 13 |

`##[1:4] !run` fails at its deadline, four steps after the launch.
`##[1:$] !go` is proved although `go` may stay at 1 for ever: it is weak.

The other rows have a choice of matches: a window, a repetition range or a
sequence in front of another element, `or`, and the forms that are followed by
length. One match is enough. `##[1:2] (t == 3'd1) ##1 (t == 3'd3)` has a single
candidate, the one where `t` is 1 in cycle 1, and it is lost in cycle 2.
`##1 run[*2:3] ##1 !run` loses its last candidate in cycle 4, where the run
still lasts. `first_match(run[*1:4])` is the first run step alone, and the step
after it is not idle.

A sequence of bounded length cannot wait for ever, so its strong form asks no
more. A sequence that has no match in any trace, as
`b intersect (b ##1 b)`, fails in the step where the attempt begins.

### Matches without an upper bound

An open repetition, a goto repetition or an open delay in front of another
element gives matches of any length, and no length table holds them. Such a
sequence is followed through its *places*: on the right of an implication,
and on the left for `intersect`, `and`, `within` and `first_match`. The other
forms keep their detectors on the left. These four forms and a choice of
matches on the right are followed the same way when their matches can be
longer than 128 steps, and so is every sequence under `reject_on`.

The sequence is laid out as a graph. A place is a point between two steps of a
match: it stands for what the steps so far have matched and for what may come
next. An edge between two places reads one step, and asks for the value of
some Booleans in that step.

| Form | Its edges |
| --- | --- |
| `b` | One edge, which asks that `b` is 1. |
| `s1 ##1 s2` | The edges of `s1`, then the edges of `s2`. `##N` puts `N - 1` edges that ask nothing in between, and a window `##[M:N]` or `##[M:$]` lets their number vary. With `##0`, the last edge of `s1` and the first edge of `s2` are one edge, which asks what both ask. |
| `s[*M:N]`, `s[*M:$]` | The edges of `s`, `M` times in a row, then up to `N - M` more times. With `$`, the way back to the first edge of `s` stays open. |
| `b[->N]` | `N` times: a loop that asks that `b` is 0, then an edge that asks that `b` is 1. |
| `b[=N]` | The edges of `b[->N]`, then a loop that asks that `b` is 0. |
| `s1 or s2` | The edges of both, side by side. |
| `b throughout s` | The edges of `s`. Each one also asks that `b` is 1. |
| `s1 intersect s2` | A place is a pair of places, one of `s1` and one of `s2`. An edge reads one step on both sides and asks what both of their edges ask. The pair is at the end when both sides are (M. Rabin and D. Scott, 1959). |
| `s1 and s2` | As `intersect`, where a side that has reached its end goes on with edges that ask nothing, until the other side reaches its end too. |
| `s1 within s2` | As `intersect` of `s2` with `s1`, where `s1` has edges that ask nothing in front of it and behind it. |
| `first_match(s)` | A place is a set of places of `s`, as below. A set has one edge for each combination of the values that its edges ask for, and one edge that asks all of it at once. The first set that holds the end of `s` is the end: the other places of `s` in it are dropped. |

After some steps an attempt can be at several places at once, one for each way
to read the steps so far. The monitor follows the *set* of these places. Before
the proof, the tool works out every set that can be reached from the first
place, and where each set leads for each combination of values of the Booleans
that its edges ask for. Then:

- One register per set says that an attempt is at that set. The attempts at
  one set have the same future, so they share the register.
- An attempt is dropped in the step that brings it to the end of the
  sequence: it has its match. The empty match does not count.
- An attempt fails in the step that leaves it no place.

A place from which the end cannot be reached is not kept: an attempt that is
only there has no match left. The sets are taken as they come: none is merged
with another and none is reduced. The construction is named in step 6 of
[Property Checking](property-checking.md#how-it-works).

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|=> run[*1:$] ##1 !run` | proved | 3 |
| `launch \|=> run[*5:$] ##1 !run` | failed at cycle 5 | 7 |
| `launch \|=> (t == 3'd4)[->1] ##1 !run` | proved | 3 |
| `launch \|=> (t == 3'd3)[->1] ##1 !run` | failed at cycle 4 | 3 |
| `launch \|=> run throughout (t == 3'd4)[->1]` | proved | 2 |
| `launch \|=> (t < 3'd4) throughout (t == 3'd4)[->1]` | failed at cycle 4 | 2 |
| `launch \|=> run[=3] ##1 !run` | failed at cycle 4 | 7 |
| `launch \|=> (run ##1 run ##1 run)[*1:$] ##1 !run` | failed at cycle 5 | 7 |
| `launch \|-> ##[1:$] (t == 3'd3) ##1 !run` | proved | 3 |

`run[*5:$]` asks for a fifth run step, and cycle 5 is idle.
`(t == 3'd3)[->1] ##1 !run` waits for the step where `t` is 3. Its wait ends
there, and the step after it is still a run step. In the sixth row `t < 3'd4`
is 0 in the very step that the goto waits for. `run[=3]` takes three run
steps, and cycle 4 is a fourth one. After three run steps, the eighth row can
go on with an idle step or with three more run steps: cycle 4 is a run step
and cycle 5 is not.

The operators of two sequences and `first_match` take their places from the
sequences inside them:

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|=> ((t == 3'd4)[->1] intersect run[*1:$]) ##1 !run` | proved | 5 |
| `launch \|=> ((t == 3'd3)[->1] intersect run[*1:$]) ##1 !run` | failed at cycle 4 | 5 |
| `launch \|=> (t == 3'd2) within (run[*1:$] ##1 !run)` | proved | 7 |
| `launch \|=> (t == 3'd5) within (run[*1:$] ##1 !run)` | failed at cycle 5 | 7 |
| `launch \|-> first_match(##[1:$] !run) ##0 $past(t) == 3'd4` | proved | 2 |
| `launch \|-> first_match(##[1:$] !run) ##1 run` | failed at cycle 6 | 3 |

In the second row the goto ends in cycle 3, and the step after it is the
fourth run step. In the fourth row the run ends in cycle 4 without a step
where `t` is 5. `first_match(##[1:$] !run)` ends in the first idle step after
the launch, cycle 5, and drops the later idle steps: the last row asks a new
run in cycle 6.

A wait without an upper bound is never a failure by itself. The last row is
proved although no run of the timer has such a match: after 3, `t` is 4. But
after every step a later step where `t` is 3 is still possible as far as the
sequence can tell, and a weak form is not violated by what has not come yet.
Only what the sequence rules out is a failure, as in the fourth row.

Such a sequence is taken in its weak form. It is `unsupported` in
`strong(...)`, unless its only open part is a final window `##[M:$] b`
([class 5](#class-5-strong-forms)). Its sizes are limited ([Limits](#limits)).

The weak form is read as the standard reads it: an attempt fails in the first
step after which no match is left, even if every later step made every
Boolean 1. Each edge says whether such a step can take it. With `first_match`
inside `intersect` or `within`, this reading can fail an attempt that a later
step would still match, as on such steps `first_match` ends at its first
possible end. Such a sequence on the right is always followed through places.
For example, `a |-> first_match(##[1:6] c) intersect ##3 1'b1` fails in every
step where `a` is 1: on such steps `first_match` ends one step after `a`, too
early for `##3`. Its strong form fails only when no match comes.

On the left of an implication, in a cover and in `not strong(s)`, only
whether some match ends counts, as for the detectors of this class. There the
places of `intersect`, `and`, `within` and `first_match` are followed one by
one, with no sets: one register for each place
that an edge leads to, shared by the attempts at that place. A register is
kept only for a place from which a later step can still end a match. The
step that reaches the end is a match.

| Assertion | Result | Registers |
| --- | --- | --- |
| `(launch ##[1:$] run) and (launch ##1 run) \|-> run` | proved | 3 |
| `(launch ##[1:$] run) intersect (1'b1[*3:$]) \|-> t == 3'd2` | failed at cycle 3 | 4 |
| `first_match(launch ##[1:$] !run) \|-> $past(t) == 3'd4` | proved | 2 |
| `first_match(launch ##[1:$] run) \|=> t == 3'd2` | proved | 3 |

The second row matches in every run step from the second step after the
launch on: in cycle 2, where `t` is 2, and in cycle 3, where it is 3.

### Forms that take a sequence

| Form | Meaning | Monitor |
| --- | --- | --- |
| `s \|-> p`, `s \|=> p` | For every match of `s` that begins in the `start` step, `p` holds from the last step of that match with `\|->`, and from the step after it with `\|=>`. `s \|=> p` is the same as `s ##1 1'b1 \|-> p`. | The forms of classes 2 and 3, unchanged: the match of the detector of `s` is the `start` of `p`. |
| `not s` | `s` does not hold as a property from the `start` step. For a sequence that cannot wait without a bound, that is: no match of `s` begins in the `start` step. | The match detector of `s`. A match is the failure. |
| `not strong(s)` | No match of `s` begins in the `start` step, however long it waits. | The match detector of `s`. A match is the failure. |
| `not weak(s)` | Same as `not s`. | The same. |
| `not (p1 or p2)`, for sequences `p1` and `p2` with a strength written | Same as `not p1 and not p2`. | The monitors of both. Either one fails it. |
| `eventually [M:N] b` | Same as the sequence `##[M:N] b` as a property: `b` is 1 in one of the steps `M` to `N` after the `start` step. | The monitor of that window. It fails at the deadline, when `b` was 0 in every step of the window. |
| `eventually [M:N] s`, for a sequence `s` whose matches all have one length | A match of `s` begins in one of the steps `M` to `N` after the `start` step. | One chain of registers follows the matches of `s` that are under way, whichever step they began in. A second chain follows the attempt for as long as a match begun in its range is possible. It fails in the first step, from the end of the range on, where none is left. |
| `s.triggered`, for a named sequence `s` | A Boolean: 1 in a step where a match of `s` ends, whichever step it began in. | The match detector of `s`, started in every step. A clocking event written in `s` must be the one of the property. |

`not s` is checked through the matches of `s` only. A sequence can wait
without a bound when it has an open delay `##[M:$]`, a goto or nonconsecutive
repetition, or an open repetition `[*M:$]` before another element. A match
can then stay possible for ever and never come. By the standard, `s` holds as
a weak property in that case and `not s` fails. The tool does not report that
failure: for such a sequence it reports `not s` as failed only when a match
comes. `not strong(s)` is that form: it fails only when a match comes. For
`intersect`, `and`, `within` and `first_match` without an upper bound, plain
`not` is `unsupported`: write `not strong(...)`. `not weak(s)` is
`unsupported` for a sequence without an upper bound, and so is `not s` with
`first_match` inside `intersect` or `within` and a part on another clock.
With `first_match` inside `intersect` or `within`, a match that comes after
the weak form has failed is not a failure of `not s`.

| Assertion | Result | Registers |
| --- | --- | --- |
| `not (launch ##5 run)` | proved | 5 |
| `not (launch ##2 run)` | failed at cycle 2 | 2 |
| `not ((launch ##[1:$] !run) intersect (1'b1[*5]))` | proved | 8 |
| `not strong(launch ##[1:$] (t == 3'd5))` | proved | 2 |
| `not strong(launch ##[1:$] (t == 3'd4))` | failed at cycle 4 | 2 |
| `launch \|-> eventually [1:5] !run` | proved | 5 |
| `launch \|-> eventually [1:3] (run ##1 !run)` | failed at cycle 4 | 5 |
| `whole.triggered \|-> t == 3'd4` | proved | 0 |
| `whole.triggered \|-> !go` | failed at cycle 4 | 0 |

The sequence `run ##1 !run` begins in the last step of a run, four steps after
the launch. That is one step too late for the range `[1:3]`. The last match
begun in the range begins in cycle 3 and is lost in cycle 4, where `run` is
still 1: that step is the failure. A disabled step after it comes too late to
drop the attempt.

The last two rows read the end point of this sequence, which matches in the
last step of each run:

```systemverilog
sequence whole;
  launch ##1 run[*4];
endsequence
```

The detector registers of `triggered` are not monitor registers. Like history
registers they run in every step, also during reset and while the property is
disabled, but they start at 0: no match has begun before the first step. A
match can begin in a reset step or in a disabled step.

## Class 5: Strong forms

A strong form asks what its weak form asks, and also that what it waits for
comes. Traces never end, so where the wait has a bound the strong form asks
nothing more: its monitor is the one of the weak form. Where the wait has no
bound, the strong form is the weak form with an obligation of `s_eventually`
(class 2). The last three rows are `s_eventually` itself: with an open range,
on a sequence and on `always`.

| Form | Meaning | Monitor and obligation |
| --- | --- | --- |
| `s_nexttime p`, `s_nexttime [N] p` | Same as `nexttime p` and `nexttime [N] p`. The strong form adds that the later step exists, and every step exists. | The registers of `nexttime`. |
| `s_always [M:N] p` | Same as `always [M:N] p`. The strong form adds that every step of the range exists. | The registers of `always [M:N]`. |
| `s_eventually [M:N] b`, `s_eventually [M:N] s` | Same as `eventually [M:N]` on `b` or on `s`. The two forms differ only on a trace that ends inside the range. | The monitor of `eventually [M:N]`. |
| `weak(s)`, `strong(s)` | `weak(s)` is `s` as a property. `strong(s)` adds that the match comes. That is the same as `s`, unless `s` ends in an open window `##[M:$] b`: then `b` must come. | The monitor of `s` as a property. For the open window, an obligation: its trigger is the attempt, delayed to the first step of the window, and its target is `b`. |
| `strong(s1) or strong(s2)`, `weak(s1) or weak(s2)` | Same as `strong(s1 or s2)` and `weak(s1 or s2)`, also through more than one `or`. A Boolean side has either strength. A strong side with a weak one is supported where strength makes no difference: the strong side has an upper bound on the length of its matches, and the ticks of the clock cannot stop. With `first_match` inside `intersect` or `within`, all sides with a strength written must be strong. | The monitor of `s1 or s2`, in that strength. |
| `b1 s_until b2` | Same as `(b1 until b2) and s_eventually b2`. | The monitor of `until` checks `b1`. The obligation adds that `b2` comes: its trigger is `start` and its target is `b2`. |
| `b1 s_until_with b2` | Same as `(b1 until_with b2) and s_eventually b2`. | The monitor of `until_with`, and the same obligation. |
| `p s_until b`, `p s_until_with b`, where `p` is not a Boolean | The weak form of class 3, and `b` comes. | The monitor of the weak form, and the same obligation. |
| `s_eventually [M:$] b` | Same as `nexttime [M] s_eventually b`: `b` is 1 in a step that is `M` steps or more after the `start` step. | The trigger is `start`, delayed by `M` registers. The target is `b`. |
| `s_eventually s`, `s_eventually [M:$] s`, for a sequence `s` whose matches all have one length | A match of `s` begins in the `start` step or in a later one. With a range, it begins `M` steps or more after the `start` step. | The target is the match of `s`, detected with `start` at 1 in every step. The trigger is `start`, delayed by `M` and by the length of `s`: a match counts only if it began at the `start` step or later. |
| `s_eventually always b`, `s_eventually [M:$] always b` | From some step on, `b` is 1 in every step. A range changes nothing: such a step can always be taken later. | The trigger is `start`, delayed by `M` registers. No step is a target: the obligation is met when `b` stays at 1 from some step on. In the second part of the check, unmet then means that `b` is 0 again and again. |

Where the wait has a bound, the strong form has the result and the registers
of its weak form:

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|-> s_nexttime run` | proved | 1 |
| `launch \|-> s_always [1:4] run` | proved | 4 |
| `launch \|-> s_eventually [1:4] !run` | failed at cycle 4 | 4 |
| `launch \|-> s_eventually [1:4] (run ##1 !run)` | proved | 6 |
| `launch \|-> strong(##1 run ##3 run ##1 !run)` | proved | 5 |

`s_eventually [1:4] !run` fails at its deadline, like the window
`##[1:4] !run` of class 4.

Where the wait has no bound, the obligation is checked as in class 2:

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|-> s_eventually [2:$] !run` | proved | 2 |
| `launch \|=> run s_until !run` | proved | 2 |
| `launch \|=> run s_until_with (t == 3'd4)` | proved | 2 |
| `(t == 3'd0) s_until run` | failed at cycle 2 | 1 |
| `launch \|-> s_eventually (run ##1 !run)` | proved | 2 |
| `s_eventually (launch ##1 run)` | failed at cycle 2 | 2 |
| `launch \|-> strong(##[1:$] !run)` | proved | 1 |
| `launch \|-> strong(##[1:$] !go)` | failed at cycle 6 | 1 |
| `s_eventually always (t != 3'd5)` | proved | 0 |
| `launch \|-> s_eventually always !run` | failed at cycle 6 | 0 |

`(t == 3'd0) s_until run` is the strong form of `(t == 3'd0) until run`, which
is proved in class 2. It fails with a loop where `go` stays at 0: the run
never comes. `s_eventually (launch ##1 run)` fails with the same loop.
`strong(##[1:$] !go)` is the strong form of `##[1:$] !go`, which is proved in
class 4: it fails with a loop where `go` stays at 1. The last row fails with a
loop where a new run begins again and again.

## Class 6: Operators around a property

These forms take a property of the classes before. They say in which steps
its monitor runs, when its attempts are dropped, and what its output is used
for.

### Clock and disable

| Form | Meaning | Implementation |
| --- | --- | --- |
| `@(posedge clk)`, in the property or from `default clocking` | The steps of the property are the rising edges of `clk`. | No logic: one step of the model is already one rising edge of the design clock. When `clk` is not that clock, the check takes the model of [several clocks](#several-clocks). |
| `@(negedge clk)`, also with `iff` | The steps of the property are the falling edges of `clk`. | No register. A step of the model is one clock period, read just before its rising edge. The falling edge comes half a period later. There, a register that the rising edge updates is read with the value it takes at that edge, and every other signal with its value of the step. |
| `@(posedge clk iff c)` | The steps of the property are the rising edges where `c` is 1: its *ticks*. An attempt begins at every tick, a delay of one step is the next tick, and a past value is the value at the tick before. | `c` is one more Boolean of the property. In a step where it is 0, the output is 0, and the monitor registers and the history registers of the property keep their value. |
| `disable iff (c)`, in the property or from `default disable iff` | A step where `c` is 1 makes no claim, and the attempts that are not decided yet are dropped. A failure of an earlier step stands. | `c` is one more Boolean of the property. In a step where it is 1, the output is forced to 0 and the monitor registers are cleared. |

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|-> ##2 !run` | failed at cycle 2 | 2 |
| `disable iff (t == 3'd2) launch \|-> ##2 !run` | proved | 2 |

The first one fails two steps after the launch, where `t` is 2. In the second
one that step is disabled, so it makes no claim.

| Assertion | Result | Registers |
| --- | --- | --- |
| `(t == 3'd1) \|=> (t == 3'd3)` | failed at cycle 2 | 1 |
| `@(posedge clk iff (t != 3'd2)) (t == 3'd1) \|=> (t == 3'd3)` | proved | 1 |
| `@(posedge clk iff (t != 3'd2)) (t == 3'd3) \|-> $past(t) == 3'd1` | proved | 0 |

With the step where `t` is 2 taken out of the clock, the tick after the one
where `t` is 1 is the one where `t` is 3, and that is also where `$past`
looks back to.

| Assertion | Result | Registers |
| --- | --- | --- |
| `go && !run \|=> run` | proved | 1 |
| `@(negedge clk) go && !run \|=> run` | failed at cycle 5 | 1 |
| `@(negedge clk) go && $past(!run) \|-> run` | proved | 0 |

On the rising edge, a `go` that meets an idle timer starts a run. On the
falling edge of the same clock period the timer already runs, and `go` still
has the value that started it. The third row says so: its `$past` reads the
timer on the falling edge before. The second row reads `go` next to an idle
timer on one falling edge. That is the end of a run, where the rising edge has
just cleared `t`, whatever `go` was. The next clock period has a `go` of its
own, which may be 0. The cycle of a failure on the falling edge is the clock
period that this edge ends.

A register that the falling edge updates is read with its value of the step:
it changes at that edge, after the property has read it. A property on the
falling edge is `unsupported` when it has a liveness part. It is also
`unsupported` in a design with latches: a latch changes within the clock
period, and the values of a step do not tell what it holds at the falling
edge.

A strong operator on such a clock also asks that the ticks it waits for come
(IEEE 1800, Annex F). `s_eventually b`, `s_until` and `s_until_with` wait for
their target, which must come at a tick. The other strong forms, and `not` of
a sequence, which fails when a match stays possible for ever, get an
obligation of class 2: while one of their registers carries an attempt that
waits, a tick must come. A trace where the ticks stop then fails them with a
loop. `not strong(s)` asks nothing more: where the ticks stop, no match
comes. `s_eventually always b` also fails when the ticks stop and `b` was 0 at
the last one. `accept_on` and `reject_on` see their condition also between two
ticks; `sync_accept_on` and `sync_reject_on` at the ticks only. A past value
cannot be read in the `iff` condition itself, nor in a `disable iff` condition
under such a clock: the standard gives such a value at the ticks only, and
these conditions are read in every step.

### Several clocks

When the design has registers on more than one clock, or a property has a
clock that is not the clock of the design, the check runs on a finer model.

- **A step is an instant where any clock may change.** Each clock is a value
  of its own that may rise or fall at any step, with no rate against the
  others: one may change many times while another stays. A register takes
  its new value at the edge of its clock, and an asynchronous clear acts in
  the step where it is active. A clock that clocks no register but that a
  property names, such as a strobe input, is one more clock of the model.
- **The clocks keep running.** In a counterexample with a loop, every clock
  of a register rises and falls within the loop: a run where one stops is
  not a counterexample. A clock that only properties read may stop.
- **Reset.** The reset window of `N` cycles takes `2N` steps, where every
  clock of a register rises `N` times.
- **Ticks.** A property moves at the ticks of its clocking event, read on the
  values just before the edge. The traces show the clocks in each cycle.

| Clocking event | Ticks |
| --- | --- |
| `@(posedge c)`, `@(negedge c)`, `@(edge c)` | The steps where `c` rises, falls, or either. For a vector, the edges of its low bit. |
| `@(c)` | The steps where any bit of `c` changes. |
| `@(e1 or e2)`, `@(e1, e2)` | The ticks of either event. |
| `@(posedge (a & b))`, a clock made by a register, the declared reset | The edges of that value. |
| `@(cb)` for a clocking block `cb`, `@($global_clock)` | The event of that block, or of the `global clocking` declaration. |

A property may also change clock inside itself, as in
`@(posedge a) x |=> @(posedge b) y` (IEEE 1800, 16.13). Each part moves at
the ticks of its own clock. After `|=>` or `##1` the next part begins at the
first tick of its clock strictly after the step where the part before ended,
after `|->` or `##0` at the first tick at or after it. `s.matched` reads, at a
tick of the property, the end of a match of `s` on another clock since the
tick before. Of two clocks in a row, the second one counts.

An event whose edges are not edges of a clock of the model, as an expression,
a clock made by a register or the declared reset, makes the property read
every value one step late: the values just before the edge are then those of
the step before, and the edge is seen between that step and this one. Its
verdicts come one step later; the cycle reported is the one of the edge, and
the trace goes one cycle further. The functions on the next tick of the
global clock are read the same way, with one clock only: the value of the
next tick is then the value of the step. When an assumption is read late,
every property of the run is read late too, so that the assumptions and the
other properties count the same steps.

For example, with `qa` on `clk_a` and `qb <= qa` on `clk_b`:

| Assertion | Result |
| --- | --- |
| `@(posedge clk_b) $past(!rst) \|-> qb == $past(qa)` | proved |
| `@(posedge clk_a) $past(!rst) \|-> qb == $past(qa)` | failed |
| `@(posedge clk_b) qa \|-> s_eventually qb` | proved |
| `@(posedge clk_a) qa \|-> s_eventually qb` | failed |

The second row reads `qb` at the edges of the wrong clock. The last one fails
with a loop where `qa` drops again before `clk_b` has an edge.

Not taken: a choice of matches before a change of clock on the right of an
implication, an operator that is followed by a part on another clock right
after a change of clock, the functions on the next tick of the global clock
in a design with several clocks, on the falling edge or in a property that is
not on the global clock, and a design with latches: a latch is read by clock
phase, which the model of several clocks does not give yet.

### Abort operators

| Form | Meaning | Monitor |
| --- | --- | --- |
| `accept_on (c) p`, `sync_accept_on (c) p` | `p` holds, or `c` is 1 in a step where `p` is not decided yet. The attempt is then a success, also when that is the step where it would fail. | The monitor of `p`, with no register added. Its `start`, every read of its registers and its output go through an AND with `!c`: a step where `c` is 1 drops the attempts under way and fails nothing. Each obligation of `p` is also met by a step where `c` is 1. |
| `reject_on (c) p`, `sync_reject_on (c) p` | `p` holds, and `c` is 0 in every step where `p` is not decided yet. A `c` there is a failure, also in the step where the attempt begins and in the step where it would succeed. By the standard, an attempt that begins in a step with `c` still holds when the left side of its implication, or the sequence of its `not`, has no match even if every later step made every Boolean 1. | The same AND. It also fails in a step where `c` is 1 and an attempt is under way: `start` is 1, unless such a match is ruled out, or one of the registers of `p` is 1. A register of a sequence under `reject_on` counts only while a match can still come on steps that make every Boolean 1. |

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|-> ##3 !run` | failed at cycle 3 | 3 |
| `launch \|-> accept_on (t == 3'd2) ##3 !run` | proved | 3 |
| `launch \|=> reject_on (t == 3'd0) ##3 run` | proved | 4 |
| `launch \|=> reject_on (go) ##3 run` | failed at cycle 1 | 4 |
| `launch \|-> accept_on (t == 3'd4) s_eventually always !run` | proved | 0 |

`##3 !run` fails three steps after the launch, inside the run. Under
`accept_on (t == 3'd2)` the attempt ends as a success one step before that.
`reject_on (go)` fails the attempt as soon as a `go` comes while it waits: here
in the step after the launch. Without its `accept_on`, the last row is a
property that fails in class 5: here each attempt is accepted in the last step
of its run.

The `sync_` forms see `c` at the ticks of the clock only. They differ from the
other two under a clock with `iff`, where only they are supported. When one
abort operator is inside another and both conditions are 1 in one step, the
outer one decides. Under `reject_on`, two forms of `p` are `unsupported`: a
liveness part and `eventually` on a sequence. What is under way is read from
the registers of `p`, and these forms keep none for it, or keep some that say
something else. Every sequence under `reject_on` is followed through places
([class 4](#matches-without-an-upper-bound)).

### Named properties and sequences

A named `property` or `sequence` adds no logic. The frontend puts the body of
the declaration in the place of its name, with the arguments filled in, and
the result is one of the forms above. With the declaration

```systemverilog
property runs_after(e);
  e |=> run;
endproperty
```

the assertion `runs_after(launch)` is `launch |=> run`:

| Assertion | Result | Registers |
| --- | --- | --- |
| `runs_after(launch)` | proved | 1 |

### Statements

| Statement | Meaning | Implementation |
| --- | --- | --- |
| `assert property` | The property holds from every step, on every trace that keeps the assumptions. | The monitor of the property detects a violation. The engine proves that its output is never 1: `proved`. If it is not so, the counterexample of the engine is the trace: `failed`. |
| `assume property` | Only the traces where the property holds from every step are looked at. | The same violation monitor. It is added to the model of every other property, with one register that remembers that an assumption was violated in an earlier step. A violation of an assertion, or a hit of a cover, counts only if no assumption was violated up to that step, that step included. The status is `assumed`. |
| `cover property` | Some trace that keeps the assumptions has a match of the sequence. | The monitor of the sequence detects a match. A trace where its output is 1 is the hit: `covered`. A proof that it is never 1 gives `unreachable`. |

The assumption `assume property (!(run && go))` keeps `go` at 0 during a run:

| Property | Alone | With the assumption |
| --- | --- | --- |
| `assert property (go \|=> run)` | failed at cycle 5 | proved |
| `cover property (run && go)` | covered at cycle 1 | unreachable |

An `assume` with an obligation takes the two forms `s_eventually b` and
`b1 |-> s_eventually b2`. Its obligation removes the infinite traces that
leave it unmet. It is used for the second part of the check of an obligation
only: safety assertions and covers are checked without it. The strong `until`
forms, a range `[M:$]`, a sequence under `s_eventually` and a strong sequence
are not accepted in an `assume`: their obligation comes with monitor
registers. Neither is `s_eventually always`, nor a liveness assumption that
reads `triggered`.

The assumption `assume property (s_eventually go)` makes `go` come again and
again:

| Property | Alone | With the assumption |
| --- | --- | --- |
| `assert property (s_eventually run)` | failed at cycle 2 | proved |

The safety assumption `assume property (go |=> always !go)` lets `go` come
once only. After the one run that it starts, the timer stays idle:

| Property | Alone | With the assumption |
| --- | --- | --- |
| `assert property (s_eventually always !run)` | failed at cycle 6 | proved |

A cover takes a sequence of class 4, with `start` at 1 in every step. The
output of its monitor is the match.

A cover of an implication `s1 |-> s2` or `s1 |=> s2` counts the attempts
where both sides match. An implication also holds when its left side never
matches, and that is not a hit. The monitor is the detector of `s1`, whose
match is the `start` of the detector of `s2`. It is supported when every match
of `s1` has one length and the right side is a sequence: with several matches
of `s1` for one attempt, every one of them would have to be followed.

| Cover | Result | Registers |
| --- | --- | --- |
| `launch ##1 run[*4] ##1 !run` | covered at cycle 5 | 5 |
| `launch ##5 run` | unreachable | 5 |
| `launch ##[1:$] launch` | covered at cycle 5 | 2 |
| `!go throughout (run[*4])` | covered at cycle 4 | 3 |
| `launch \|=> run[*4]` | covered at cycle 4 | 4 |
| `launch \|=> !run` | unreachable | 1 |

### Immediate assertions

An immediate assertion is a statement of an `always` block. It has no clock
and no sequence of its own: the block says when it is checked.

| Statement | Meaning | Implementation |
| --- | --- | --- |
| `assert (c)`, `assume (c)`, `cover (c)`, also deferred: `assert #0 (c)`, `assert final (c)` | Each time the block runs and reaches the statement, `c` is 1. For a cover: some run of the block reaches the statement with `c` at 1. | The property `reached \|-> c` on the clock of the block. `reached` is the AND of the conditions that lead to the statement: those of the `if` and `case` statements around it. No register. |

- In a clocked block, as `always_ff @(posedge clk)`, the clock is the edge of
  the block, rising or falling, and the values are those that the edge
  samples. A second edge in the event control is an asynchronous reset: the
  clock is the signal that the block does not test. Only the clock edges are
  checked, not the run of the block at the reset edge itself. A condition
  `iff` of the event control is one more condition to reach the statement.
- In a block without a clock, as `always_comb` or `always @*`, the statement
  is checked in every step, on the values of the step. What the signals do
  between two steps is not looked at. A deferred assertion written as a
  module item is such a block.
- A reset step makes no claim, as for every property. No `disable iff`
  applies, not even a default one.
- The name is the label of the statement. Without a label, and for the second
  of two statements that have one label in two blocks, it is the kind and the
  line.

```systemverilog
always_comb begin
  i_range: assert (t <= 3'd4);
  if (run) i_run: assert (t != 3'd0);
  if (t == 3'd6) i_dead: assert (go);
  i_last: cover (t == 3'd4);
end
always_ff @(posedge clk) begin
  if (!rst && go) i_idle_bad: assert (!run);
end
```

| Statement | Result |
| --- | --- |
| `i_range` | proved |
| `i_run` | proved |
| `i_dead` | proved, vacuously: the assertion is never reached |
| `i_last` | covered at cycle 4 |
| `i_idle_bad` | failed at cycle 1 |

`i_idle_bad` is reached at a clock edge where `go` is 1 and the reset is off.
In cycle 1 the timer runs, and a `go` there breaks it.

An immediate assertion is `unsupported`, with the reason, when its values or
its clock cannot be told from the block:

- It reads a variable that its own block assigns: with a blocking assignment
  in a clocked block, with a nonblocking one in a block without a clock, or
  after the statement.
- It is inside a loop, a `fork`, a `casez`, a `casex` or a `case inside`,
  under a condition with a pattern, or in the action block of another
  assertion.
- Its condition, or a condition that leads to it, calls a function, uses `++`
  or `--`, reads a sampled value function such as `$past`, or reads something
  else than a packed signal of the module.
- Its block has no single clock edge: a list of signals without an edge, both
  edges of one signal, two edges that are both tested or both not tested, a
  delay, or no event control.
- Its block has no clock, and the design has latches, registers on both clock
  edges or more than one clock: a step then does not show every value that
  the block sees.

An immediate assertion of an `initial` or `final` block is not a check of the
design, and one inside a function or a task has no block of its own: both are
left out.

### Vacuity

An implication holds when its left side never matches, and so does an
immediate assertion that is never reached. Such a proof says nothing about the
right side. So for every proved `assert` that is an implication `|->` or
`|=>`, or an immediate assertion under a condition, a second check asks
whether the left side can match at all, on a trace that keeps the assumptions:

| Answer | Result |
| --- | --- |
| It can. | `proved (k = n)` |
| It cannot. | `proved (k = n), vacuously: the left side of the implication never matches`. For an immediate assertion: `... the assertion is never reached`. |
| Not decided within the bound of the engine. | `proved (k = n): vacuity not decided`, with the reason. |

The second check is a cover of the left side, read by the match detector that
the implication already has. The verdict is `proved` in the three cases, and
the exit code is the same. The left side is the one of the outer implication:
`a |-> (b |-> c)` is checked for `a`. An assumption is not checked, and
neither is an implication under another operator, as `always` or `accept_on`.

A proved `assert` with a `disable iff` condition, an implication or not, holds
for no better reason when that condition is true in every step. A check of the
same kind asks whether the property is ever enabled. When it is not, the result
is `proved (k = n), vacuously: the property is always disabled, so nothing was
checked`. Assertions that share a disable condition share this check.

| Assertion | Result | Registers |
| --- | --- | --- |
| `(t == 3'd4) \|=> !run` | proved | 1 |
| `(t == 3'd5) \|=> !run` | proved, vacuously: the left side of the implication never matches | 1 |

## Limits

Beyond these sizes a property is `unsupported`, with the reason. Each limit is
for one operator: `a |-> ##4096 b ##4096 c` is accepted.

| What | Limit |
| --- | --- |
| A delay `##N`, the count of `nexttime [N]`, the depth `n` of `$past(x, n)` | 4096 steps. |
| A repetition count, and each bound of a repetition range | 4096. |
| A window `##[M:N]` on the left of an implication, a range `[M:N]` of `always` or `s_always` | `M` is at most 4096, and so is `N - M`. |
| A window `##[M:N]` on the right of an implication, a range `[M:N]` of `eventually` or `s_eventually` | `N` is at most 4096. On a sequence, so is `N` plus the length of the sequence. |
| An open window or range, `[M:$]` | `M` is at most 4096. For `s_eventually [M:$]` on a sequence, so is `M` plus the length of the sequence. |
| A match of a sequence that is followed by length: `intersect`, `and`, `within`, `first_match`, and a choice of matches on the right of an implication, when their matches have an upper bound on their length | 128 steps from the first step of a match to its last, both counted: `first_match(a ##[1:127] b)` is followed by length. On the right of an implication, the steps in front of the first choice are not counted. Longer matches are followed through places. The registers that carry the signals of these matches from step to step: 16384 for one property. |
| A sequence that is followed through places | 4096 places and 16384 edges. 10 Booleans in the edges that leave one set of places. On the right of an implication, 1024 sets of places, each with one register. In `first_match`, 1024 sets of places. |
| A value | 4096 bits. The operands of `*`, `**`, `/` and `%`: 64 bits. |

The length of a sequence is the number of steps from its first step to its
last: 1 for `a ##1 b`.

The reset window is at most 4096 steps too. A longer one stops the run.

## Other forms

A form that is not on this page is reported as `unsupported`, with the reason.
The list is in [Property Checking](property-checking.md#supported-properties).
