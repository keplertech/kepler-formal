# Property Forms

This page takes the supported property forms one by one. For each form it
gives the meaning and the monitor that Kepler Formal builds for it. The flow
around the monitors (frontend, sequential model, reset, proof engines) is in
[Property Checking](property-checking.md).

## Monitors

One step is one rising edge of the design clock. A property is checked from
every step: each step begins a new *attempt*.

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

## Statements

| Statement | Meaning | Implementation |
| --- | --- | --- |
| `assert property` | The property holds for every attempt, on every trace that keeps the assumptions. | The monitor of the property detects a violation. The engine proves that its output is never 1: `proved`. If it is not so, the counterexample of the engine is the trace: `failed`. |
| `assume property` | Only the traces where the property holds are looked at. | The same violation monitor. It is added to the model of every other property, with one register that remembers that an assumption was violated in an earlier step. A violation of an assertion, or a hit of a cover, counts only if no assumption was violated up to that step, that step included. The status is `assumed`. |
| `cover property` | Some trace has a match of the sequence. | The monitor of the sequence detects a match. A trace where its output is 1 is the hit: `covered`. A proof that it is never 1 gives `unreachable`. |

The assumption `assume property (!(run && go))` keeps `go` at 0 during a run:

| Property | Alone | With the assumption |
| --- | --- | --- |
| `assert property (go \|=> run)` | failed at cycle 5 | proved |
| `cover property (run && go)` | covered at cycle 1 | unreachable |

## Clock and disable

| Form | Meaning | Implementation |
| --- | --- | --- |
| `@(posedge clk)`, in the property or from `default clocking` | The property advances on the rising edge of `clk`. | No logic: one step of the model is already one rising edge of the design clock. The tool only checks that `clk` is that clock. If it is not, the property is `unsupported`. |
| `@(posedge clk iff c)` | The property advances only in the steps where `c` is 1: its *ticks*. An attempt begins at every tick, a delay of one step is the next tick, and a past value is the value at the tick before. | `c` is one more Boolean of the property. In a step where it is 0, the output is 0, and the monitor registers and the history registers of the property keep their value. |
| `disable iff (c)`, in the property or from `default disable iff` | A step where `c` is 1 makes no claim, and the attempts in progress are dropped. | `c` is one more Boolean of the property. In a step where it is 1, the output is forced to 0 and the monitor registers are cleared. |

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

A strong operator on such a clock also asks that the ticks it waits for come.
The tool takes the strong forms where that is the target itself:
`s_eventually b`, `s_until` and `s_until_with`, whose target must then come at
a tick. The others are `unsupported` under a clock with `iff`: `s_nexttime`,
`s_always`, `s_eventually` with a range, on a sequence or on `always`,
`strong(...)` of a sequence, and `not` of a sequence, which fails when a match
stays possible for ever. So are `accept_on` and `reject_on`, whose
condition is also seen between two ticks; `sync_accept_on` and
`sync_reject_on` are taken. A past value cannot be read in the `iff` condition
itself, nor in a `disable iff` condition under such a clock.

## Boolean expressions

A Boolean of a property becomes combinational logic over the signals that the
property reads, bit by bit. It adds no register, except for the functions that
look at earlier steps.

| Form | Logic |
| --- | --- |
| A value used as a condition | True when it is not zero: the OR of its bits. |
| `!`, `&&`, `\|\|`, `->`, `<->` | One gate on the conditions. |
| `~`, `&`, `\|`, `^`, `~^` and the reduction operators | One gate per bit, or one chain of gates over the bits. |
| `==`, `!=` | One comparison per bit, then the AND of all. `===` and `!==` are the same, since values are two-valued. |
| `==?`, `!=?` | The comparison of `==`, without the bits where the constant on the right is `x`, `z` or `?`. |
| `<`, `<=`, `>`, `>=` | A comparator, built from the low bit up. It is signed when both operands are signed. |
| `+`, `-`, unary `-` | A ripple-carry adder. A subtraction adds the inverted operand with a carry of 1. |
| `*` | A shift-and-add multiplier: one adder for each bit of the right operand that is not a constant 0. Operands of up to 64 bits. |
| `**` with a constant exponent that is not negative | A chain of multipliers: one squaring for each bit of the exponent above its lowest, and one product for each bit that is 1. The width is the one of the left operand in its context, up to 64 bits. |
| `/`, `%` by a constant that is not zero | A divider: one comparison and one subtraction per bit, from the top bit down. Signed operands are divided as magnitudes: the quotient is cut toward zero and the remainder has the sign of the left operand. Operands of up to 64 bits. |
| `<<`, `>>`, `<<<`, `>>>` | A constant amount only moves the bits. A variable amount takes one multiplexer stage per bit of the amount. `>>>` of a signed value fills with the sign bit. |
| `?:` | One multiplexer per bit. |
| `inside` | One equality per value and two comparisons per range, then the OR of all. A value with `x`, `z` or `?` bits is compared like `==?`. |
| Concatenation, replication, constant bit and part selects, fields of a packed structure | A choice of bits: no logic. |
| A select with a variable index | A multiplexer over the elements. Every value that the index can take must name an element. |
| A part select with a variable base, `x[i +: W]` or `x[i -: W]` | A multiplexer over the positions that the base can take. Each of them must keep the select inside the vector. The positions are bounded from the bits of the base that are constant. |
| `$past(x)`, `$past(x, n)` | The value of `x` one step earlier, or `n` steps earlier: `n` history registers per bit of `x`. |
| `$past(x, n, e)` | The value of `x` in the `n`-th earlier step where `e` was 1. The same history registers: each one keeps its value in a step where `e` is 0. |
| `$rose(x)`, `$fell(x)` | The low bit of `x` is 1 and was 0 one step earlier, or the reverse. One history register. |
| `$stable(x)`, `$changed(x)` | Every bit of `x` has the value it had one step earlier, or not. One history register per bit. |
| `$onehot(x)`, `$onehot0(x)` | Exactly one bit of `x` is 1, or at most one. |
| `$countones(x)` | The sum of the bits of `x`, made with adders. |
| `$isunknown(x)` | The constant 0, since values are two-valued. |
| `$sampled(x)`, `$signed(x)`, `$unsigned(x)` | The value itself. |
| `s.triggered`, for a named sequence `s` | 1 in a step where a match of `s` ends, whenever it began. It is the match detector of `s` (see the next section), started in every step. A clocking event written in `s` must be the one of the property. |

A history register is not a monitor register. It runs in every step, also
during reset and while the property is disabled, and it starts from an
arbitrary value. Inside one property, a bit that is read twice has one history
register. The detector registers of `triggered` run in the same way, but start
at 0: no match has begun before the first step. A match can begin in a reset
step or in a disabled step.

| Assertion | Result | Registers |
| --- | --- | --- |
| `t <= 3'd4` | proved | 0 |
| `t != 3'd4` | failed at cycle 4 | 0 |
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
| `whole.triggered \|-> t == 3'd4` | proved | 0 |
| `whole.triggered \|-> !go` | failed at cycle 4 | 0 |

The third example has nine history registers: three steps back for each of the
three bits of `t`. The fifth one needs the two reset steps. With the reset
held for one step, it fails at cycle 0: `t` is arbitrary before the reset, and
the history registers still hold that value in the first checked step.

The two `$past(t)` rows before the power differ by the gate. With `!run` as
its gate, `$past` reads `t` in the last step before the run, where it is 0.
Without a gate it reads the step before, which is inside the run from its
second step on.

The last two rows read the end point of this sequence, which matches in the
last step of each run:

```systemverilog
sequence whole;
  launch ##1 run[*4];
endsequence
```

## Sequences on the left of an implication

A sequence on the left of `|->` or `|=>` becomes a match detector. The same
detector serves `not` and the covers. Below, `b` is a Boolean, `s1` and `s2`
are sequences, `M` and `N` are constants.

| Form | Matches | Monitor |
| --- | --- | --- |
| `b` | In the `start` step, when `b` is 1. | No register. |
| `s1 ##N s2` | `s1` matches, and `s2` matches from `N` steps later. `##0` is the step where `s1` ends, `##1` the next one. | A chain of `N` registers carries the match of `s1` to the `start` of `s2`. |
| `s1 ##[M:N] s2` | The same, with `s2` taken from `M` to `N` steps later. | The same chain, `N` registers long. `s2` starts from the positions `M` to `N` of the chain. |
| `s1 ##[M:$] s2` | The same, with `s2` taken from `M` steps later or more. | A chain of `M` registers, then one register that stays at 1. From there on, `s2` starts in every step. |
| `b[*N]` | `b` is 1 in `N` consecutive steps. The match is in the last one. | `N - 1` registers. Register `k` is 1 after `k` consecutive steps where `b` was 1, the first of them a `start` step. |
| `b[*M:N]` | `b` is 1 in `M` to `N` consecutive steps. There is a match at each of these lengths. | The same `N - 1` registers. The match is taken from the lengths `M` to `N`. |
| `b[*M:$]` | `b` is 1 in `M` consecutive steps or more. There is a match in each step from the `M`-th on. | `M` registers: `M - 1` as above, and one that stays at 1 while `b` stays at 1. |
| `b[->N]` | The `N`-th step where `b` is 1. Before each of them, `b` may be 0 in any number of steps. | One register per occurrence waits while `b` is 0. Between two occurrences, one more passes the match on by a step, to begin the next wait. |
| `b[->M:N]` | The same, for each of the occurrences `M` to `N`. | The same registers, for `N` occurrences. The match is taken from the occurrences `M` to `N`. |
| `b[->M:$]` | The `M`-th step where `b` is 1, and every later one. | The registers of `M + 1` occurrences. The wait for the last one is never left: from the `M`-th occurrence on, every step where `b` is 1 is a match. |
| `b[=N]`, `b[=M:N]`, `b[=M:$]` | The match of the goto form with the same counts, and each step after it for as long as `b` stays at 0. With `$`, that is every step from the `M`-th occurrence on. | The registers of the goto form, and one more that keeps the match while `b` is 0. |
| `b throughout s` | `s` matches, and `b` is 1 in every step of that match. | The detector of `s`, with no register added. Its `start` and every read of its registers go through an AND with `b`: an attempt is dropped in the first step where `b` is 0. |
| `s1 or s2` | `s1` matches or `s2` matches. | Both detectors, with the same `start`. The match is the OR of the two. |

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

In the fourth and fifth rows and in the last two, one of the registers is the
one of `|=>`.

`(t[0])[->2:$]` matches at the second odd value of `t`, which is 3, and at
every later one. The third is the 1 of the next run, which a launch in cycle 5
brings in cycle 6.

The match of `(t[0])[=2]` begins where `t` is 3 and goes on while `t` is even:
through the last step of the run and the idle steps after it, where `t` is 0.
That is where `t >= 3'd3` fails. The last row fails because a `go` in the idle
step after a run starts a new run. In the row above it, `throughout` keeps
only the matches where `go` stays at 0.

## Sequences on the right of an implication

On the right of `|->` or `|=>`, a sequence must match for every attempt. The
monitor follows each attempt step by step. It fails in the first step that
rules a match out. Below, an element `e` is a Boolean `b` or a repetition
`b[*N]`.

| Form | Fails | Monitor |
| --- | --- | --- |
| `b` | In the `start` step, when `b` is 0. | No register. |
| `##N e` | `N` steps after the element before it, or after `start` for the first element, when `e` does not hold. | A chain of `N` registers follows the attempt. |
| `b[*N]` | In the first of the `N` steps where `b` is 0. | `N - 1` registers follow the attempt. |
| `##[M:N] b`, as the last element | At the deadline, `N` steps after the element before it, when `b` was 0 in every step of the window. | `M` registers carry the attempt to the first step of the window. `N - M` more follow it through the window, for as long as `b` stays at 0. |
| `##[M:$] b`, as the last element | Never. A sequence on the right is weak, and no finite trace shows that `b` will not come. | Nothing. To require that `b` comes, write the sequence in `strong(...)` or use `s_eventually`. |
| `strong(s)`, `weak(s)` | Like `s`. A trace of the model never ends, so the strong form asks more only when `s` ends in `##[M:$] b`: then `b` must come. | The monitor of `s`. For that open window, the strong form adds an obligation (see [Liveness](#liveness)). |

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|-> ##1 run ##3 run ##1 !run` | proved | 5 |
| `launch \|=> run[*4] ##1 !run` | proved | 5 |
| `launch \|=> run[*5]` | failed at cycle 5 | 5 |
| `launch \|-> ##[4:6] !run` | proved | 6 |
| `launch \|-> ##[1:4] !run` | failed at cycle 4 | 4 |
| `launch \|-> ##[1:$] !go` | proved | 0 |
| `launch \|-> strong(##1 run ##3 run ##1 !run)` | proved | 5 |

The fifth one fails at its deadline, four steps after the launch. The sixth
one is proved although `go` may stay at 1 for ever: it is weak. The last one
has the monitor of the first: every step of a bounded sequence exists.

## Property operators

Below, `p`, `p1` and `p2` are properties, `s` is a sequence, `b`, `b1` and
`b2` are Booleans.

| Form | Meaning | Monitor |
| --- | --- | --- |
| `b` | `b` is 1 in the `start` step. | No register. It fails where `start` is 1 and `b` is 0. |
| `s \|-> p` | Each time `s` matches, `p` holds from the step of the match. | No register of its own. The match of `s` is the `start` of `p`. |
| `s \|=> p` | Each time `s` matches, `p` holds from the next step. | One register delays the match of `s` by a step. |
| `not s` | No attempt of the sequence `s` matches. | The match detector of `s`. A match is the failure. |
| `p1 and p2` | Both hold. | Both monitors, with the same `start`. The failure is the OR of the two. |
| `b or p`, `p or b` | `b` is 1 in the `start` step, or `p` holds. | `p` starts where `start` is 1 and `b` is 0. No register of its own. |
| `b implies p` | `p` holds when `b` is 1 in the `start` step. | `p` starts where `start` is 1 and `b` is 1. |
| `if (b) p1 else p2` | `p1` holds when `b` is 1 in the `start` step, `p2` when it is 0. The `else` part may be left out. | `p1` starts where `start` is 1 and `b` is 1, `p2` where `start` is 1 and `b` is 0. |
| `case (e) v1: p1; v2, v3: p2; default: p3; endcase` | The property of the first item with a value equal to `e` holds. When no value is equal it is the `default` one, and nothing is asked if there is none. | A chain of `if` and `else`, in the order of the items. The values are compared as in a case statement: at the width of the widest expression, signed only when all of them are. An expression narrower than that must be a signal, a select, a concatenation, a function call or a number. |
| `nexttime p` | `p` holds from the next step. | One register delays `start` by a step. |
| `nexttime [N] p` | `p` holds from `N` steps later. | A chain of `N` registers. |
| `s_nexttime p`, `s_nexttime [N] p` | The same as `nexttime`. The strong form adds that the later step exists, and a trace of the model never ends. | The registers of `nexttime`. |
| `always p` | `p` holds from the `start` step and from every later step. | One register that goes to 1 at the first `start` and stays there. `p` starts in every step from then on. |
| `always [M:N] p` | `p` holds from each of the steps `M` to `N` after the `start` step. | A chain of `N` registers delays `start`. `p` starts in every step where one of the stages `M` to `N` is 1. |
| `always [M:$] p` | `p` holds from every step that is `M` steps or more after the `start` step. | `M` registers delay `start`. One more goes to 1 with the last of them and stays there. `p` starts in every step from then on. |
| `s_always [M:N] p` | The same as `always [M:N] p`. The strong form adds that every step of the range exists. | The same registers. |
| `b1 until b2` | `b1` is 1 in every step before the first step where `b2` is 1. `b2` need not come. | One register says that an attempt is waiting. A `start` sets it; it stays while `b1` is 1 and `b2` is 0. It fails where an attempt starts or waits, and both `b1` and `b2` are 0. |
| `b1 until_with b2` | `b1` is 1 in every step up to the first step where `b2` is 1, that step included. | The same register. It fails where an attempt starts or waits, and `b1` is 0. |
| `p until b`, `p until_with b`, for a property or a sequence `p` | `p` holds from every step before the first step where `b` is 1. With `until_with`, from that step too. | The same register, which here stays while `b` is 0. `p` starts in every step where an attempt starts or waits and `b` is 0. With `until_with` it also starts in the step where `b` is 1. |
| `accept_on (c) p`, `sync_accept_on (c) p` | `p` holds, or `c` is 1 in a step where `p` is not decided yet. The attempt is then a success, also when that is the step where it would fail. | The monitor of `p`, with no register added. Its `start`, every read of its registers and its output go through an AND with `!c`: a step where `c` is 1 drops the attempts under way and fails nothing. |
| `reject_on (c) p`, `sync_reject_on (c) p` | `p` holds, and `c` is 0 in every step where `p` is not decided yet. A `c` there is a failure, also in the step where the attempt begins and in the step where it would succeed. | The same AND. It also fails in a step where `c` is 1 and an attempt is under way: `start` is 1, or one of the registers of `p` is 1. |
| `eventually [M:N] b`, `s_eventually [M:N] b` | `b` is 1 in one of the steps `M` to `N` after the `start` step. The two forms differ only on a trace that ends inside the range, and no trace ends. | The monitor of the delay window `##[M:N] b` on the right of an implication. It fails at the deadline, when `b` was 0 in every step of the window. |
| `eventually [M:N] s`, `s_eventually [M:N] s`, for a sequence `s` whose matches all have one length | A match of `s` begins in one of the steps `M` to `N` after the `start` step. | One chain of registers follows the matches of `s` that are under way, whichever step they began in. A second chain follows the attempt for as long as a match begun in its range is possible. It fails in the first step, from the end of the range on, where none is left. |

| Assertion | Result | Registers |
| --- | --- | --- |
| `(t == 3'd4) \|-> run` | proved | 0 |
| `launch \|=> run` | proved | 1 |
| `launch \|=> t == 3'd2` | failed at cycle 1 | 1 |
| `not (launch ##5 run)` | proved | 5 |
| `not (launch ##2 run)` | failed at cycle 2 | 2 |
| `launch \|=> (run and t == 3'd1)` | proved | 1 |
| `if (launch) nexttime run else nexttime (t != 3'd1)` | proved | 2 |
| `launch \|-> nexttime run` | proved | 1 |
| `launch \|-> nexttime [3] (t == 3'd3)` | proved | 3 |
| `launch \|-> s_nexttime run` | proved | 1 |
| `launch \|-> always (t <= 3'd4)` | proved | 1 |
| `launch \|=> always run` | failed at cycle 5 | 2 |
| `launch \|-> always [1:4] run` | proved | 4 |
| `launch \|-> always [1:5] run` | failed at cycle 5 | 5 |
| `launch \|-> s_always [1:4] run` | proved | 4 |
| `launch \|-> always [5:$] !run` | failed at cycle 6 | 6 |
| `launch \|=> run until (t == 3'd4)` | proved | 2 |
| `launch \|=> (t == 3'd1) until (t == 3'd4)` | failed at cycle 2 | 2 |
| `launch \|=> run until_with (t == 3'd4)` | proved | 2 |
| `launch \|=> (t != 3'd4) until_with (t == 3'd4)` | failed at cycle 4 | 2 |
| `launch \|-> eventually [1:5] !run` | proved | 5 |
| `launch \|-> s_eventually [1:4] !run` | failed at cycle 4 | 4 |
| `(t != 3'd4) or nexttime !run` | proved | 1 |
| `!go or nexttime run` | failed at cycle 5 | 1 |
| `launch implies nexttime run` | proved | 1 |
| `case (t) 3'd0: go \|=> run; 3'd4: nexttime !run; default: nexttime run; endcase` | proved | 3 |
| `launch \|-> s_eventually [1:4] (run ##1 !run)` | proved | 6 |
| `launch \|-> eventually [1:3] (run ##1 !run)` | failed at cycle 4 | 5 |
| `launch \|=> (nexttime run) until (t == 3'd4)` | proved | 3 |
| `launch \|=> (nexttime run) until_with (t == 3'd4)` | failed at cycle 5 | 3 |
| `launch \|-> ##3 !run` | failed at cycle 3 | 3 |
| `launch \|-> accept_on (t == 3'd2) ##3 !run` | proved | 3 |
| `launch \|=> reject_on (t == 3'd0) ##3 run` | proved | 4 |
| `launch \|=> reject_on (go) ##3 run` | failed at cycle 1 | 4 |

`always [1:5] run` fails five steps after the launch, where the run is over.
`always [5:$] !run` fails at cycle 6: a new launch in cycle 5 starts a run.
`s_eventually [1:4] !run` fails at its deadline, like the window `##[1:4] !run`.
`!go or nexttime run` fails at cycle 5: a `go` in the last step of a run
starts nothing. The sequence `run ##1 !run` begins in the last step of a run,
four steps after the launch. That is one step too late for the range `[1:3]`.
The last match begun in the range begins in cycle 3 and is lost in cycle 4,
where `run` is still 1: that step is the failure. A disabled step after it
comes too late to drop the attempt.

`(nexttime run) until (t == 3'd4)` asks for `run` in the step after each of the
steps where `t` is 1, 2 and 3. `until_with` asks for it after the step where
`t` is 4 as well, and there the run is over.

`##3 !run` fails three steps after the launch, inside the run. Under
`accept_on (t == 3'd2)` the attempt ends as a success one step before that.
`reject_on (go)` fails the attempt as soon as a `go` comes while it waits: here
in the step after the launch.

The `sync_` forms see `c` at the ticks of the clock only. They differ from the
other two under a clock with `iff`, where only they are supported. When one
abort operator is inside another and both conditions are 1 in one step, the
outer one decides. Under `reject_on`, three forms of `p` are `unsupported`: a
liveness part, a sequence that ends in an open window `##[M:$] b`, and
`eventually` on a sequence. What is under way is read from the registers of
`p`, and these forms keep none for it, or keep some that say something else.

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

## Liveness

`s_eventually b` says that `b` is 1 in the `start` step or in a later one. No
finite trace violates it, so it gives no monitor output. It gives an
*obligation*: a trigger, which is the `start` signal, and a target, which is
`b`. After a step where the trigger is 1, the target must be 1 in that step or
in a later one. A reset step and a disabled step meet the pending obligations
and start none.

| Form | Obligation |
| --- | --- |
| `s_eventually b` | The trigger is 1 in every step: `b` must come again and again. |
| `s \|-> s_eventually b` | The trigger is the match of `s`: after each match, `b` must come. |
| `s \|=> s_eventually b` | The same, with one register that delays the match by a step. |
| `s_eventually [M:$] b` | The trigger is `start`, delayed by `M` registers: `b` must come `M` steps after the `start` step, or later. |
| `b1 s_until b2`, `b1 s_until_with b2` | The monitor of the weak form checks `b1`. The obligation adds that `b2` comes: its trigger is `start` and its target is `b2`. |
| `s_eventually s`, `s_eventually [M:$] s`, for a sequence `s` whose matches all have one length | The target is the match of `s`, detected with `start` at 1 in every step. The trigger is `start`, delayed by `M` and by the length of `s`: a match counts only if it began at the `start` step or later. |
| `strong(s)`, when `s` ends in `##[M:$] b` | The monitor of the weak sequence checks the elements before the window. The obligation adds that `b` comes: its trigger is the attempt, delayed to the first step of the window, and its target is `b`. |
| `s_eventually always b`, `s_eventually [M:$] always b` | From some step on, `b` is 1 for good. The trigger is `start`, delayed by `M` registers. No step is a target: the obligation is met when `b` stays at 1 from some step on. |
| `p until b` in its strong forms, for a property or a sequence `p` | The monitor of the weak form checks `p`. The obligation is the one of the Boolean form: `b` must come. |
| `accept_on (c) p`, `sync_accept_on (c) p` | The obligations of `p`, each one also met by a step where `c` is 1. |

An assertion with an obligation is checked in two parts:

1. Its monitor output, if it has one, is proved never to be 1, like any other
   assertion.
2. The engine then looks for a trace that goes on for ever, keeps the
   assumptions, and leaves one obligation unmet: its trigger came and its
   target never follows. For `s_eventually always b`, unmet means that `b`
   is 0 again and again. Such a trace ends in a loop. If there is one, the
   assertion is `failed` and the loop is shown. If the engine proves that
   there is none, the assertion is `proved`.

How the search for the loop is made a proof is in step 8 of
[Property Checking](property-checking.md#how-it-works).

| Assertion | Result | Registers |
| --- | --- | --- |
| `s_eventually !run` | proved | 0 |
| `launch \|-> s_eventually (t == 3'd4)` | proved | 0 |
| `launch \|=> s_eventually (t == 3'd4)` | proved | 1 |
| `s_eventually run` | failed at cycle 2 | 0 |

The last one fails with a loop where `go` stays at 0.

The strong `until` forms and an unbounded range are checked the same way:

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|-> s_eventually [2:$] !run` | proved | 2 |
| `launch \|=> run s_until !run` | proved | 2 |
| `launch \|=> run s_until_with (t == 3'd4)` | proved | 2 |
| `(t == 3'd0) until run` | proved | 1 |
| `(t == 3'd0) s_until run` | failed at cycle 2 | 1 |

The last two differ only in strength. The weak form is proved. The strong form
fails with a loop where `go` stays at 0: the run never comes.

So are a sequence under `s_eventually` and a strong sequence that ends in an
open window:

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|-> s_eventually (run ##1 !run)` | proved | 2 |
| `s_eventually (launch ##1 run)` | failed at cycle 2 | 2 |
| `launch \|-> strong(##[1:$] !run)` | proved | 1 |
| `launch \|-> strong(##[1:$] !go)` | failed at cycle 6 | 1 |

The second one fails with a loop where `go` stays at 0. The last one is the
strong form of `launch |-> ##[1:$] !go`, which is proved as a weak sequence:
it fails with a loop where `go` stays at 1.

`s_eventually always` asks that something stays:

| Assertion | Result | Registers |
| --- | --- | --- |
| `s_eventually always (t != 3'd5)` | proved | 0 |
| `launch \|-> s_eventually always !run` | failed at cycle 7 | 0 |
| `launch \|-> accept_on (t == 3'd4) s_eventually always !run` | proved | 0 |

The second one fails with a loop where a new run begins again and again. In
the third one each attempt is accepted in the last step of its run.

An `assume` takes the two forms `s_eventually b` and
`b1 |-> s_eventually b2`. Its obligation removes the infinite traces that
leave it unmet. It is used for the second part above only: safety assertions
and covers are checked without it. The strong `until` forms, a range `[M:$]`,
a sequence under `s_eventually` and a strong sequence are not accepted in an
`assume`: their obligation comes with monitor registers. Neither is
`s_eventually always`, nor a liveness assumption that reads `triggered`.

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

## Covers

A cover takes a sequence in the forms of the left side of an implication, with
`start` at 1 in every step. The output of its monitor is the match.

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

## Other forms

A form that is not on this page is reported as `unsupported`, with the reason.
The list is in [Property Checking](property-checking.md#supported-properties).
