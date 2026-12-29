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
| [7. Operators with a property on each side](#class-7-operators-with-a-property-on-each-side) | `or`, `implies` and `iff` of two properties, `not` of a property, `#-#` and `#=#`, `until` with a property on its right, `eventually [M:N]` on a property. Where an attempt can be violated by waiting for ever, one attempt is followed with an obligation. | Any property of the classes before. One monitor follows the whole property. |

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
earlier steps. A bit of a signal is 0 or 1. A bit that the expression makes
`x` or `z` is followed as such ([Unknown values](#unknown-values)).

| Form | Meaning | Logic |
| --- | --- | --- |
| A value used as a condition | True when the value is not zero. | The OR of its bits. |
| `!`, `&&`, `\|\|`, `->`, `<->` | Not, and, or, "if then" and "if and only if" of conditions. | One gate on the conditions. |
| `~`, `&`, `\|`, `^`, `~^` and the reduction operators | The same operators bit by bit, or over all the bits of one value. | One gate per bit, or one chain of gates over the bits. |
| `==`, `!=` | The two values are equal on every bit, or not. Unknown when an `x` or `z` bit decides. | One comparison per bit, then the AND of all. |
| `===`, `!==` | Every bit is the same one of 0, 1, `x` and `z`, or not. The result is always 0 or 1. | The comparison of `==`, and one more for each bit that can be unknown. |
| A constant with `x` or `z` bits, as in `4'b1x00` | An unknown value in those bits. On the right of `==?`, in a set of `inside` and in an item of `casez` or `casex` they are wildcards. | No logic. For a wildcard, a comparison without that bit. |
| `==?`, `!=?` | Equal, or not, on the bits where the value on the right is not `x`, `z` or `?`. | The comparison of `==`, without those bits. |
| `<`, `<=`, `>`, `>=` | The order of the two values. It is signed when both operands are signed. | A comparator, built from the low bit up. |
| `+`, `-`, unary `-` and unary `+` | Sum, difference and negation, at the width of the expression. Unary `+` is the value itself. | A ripple-carry adder. A subtraction adds the inverted operand with a carry of 1. |
| `*` | The product, at the width of the expression. | A shift-and-add multiplier: one adder for each bit of the right operand that is not a constant 0. |
| `**` | The product of as many copies of the left operand as the exponent says. The exponent 0 gives 1. The width is the one of the left operand in its context. The exponent can be a signal. A negative exponent gives 1 for the base 1, 1 or -1 for the base -1 by the low bit of the exponent, 0 for a base above 1 or below -1, and an unknown value for the base 0 (IEEE 1800-2017, 11.4.3). | A chain of multipliers: one squaring for each bit of the exponent above its lowest, and one product for each bit that is 1 or that is a signal, which then chooses between the value before and after that product. For a signed exponent, a choice by its sign bit between that chain and the values of the negative case. |
| `/`, `%` | The quotient, cut toward zero, and the remainder, which has the sign of the left operand. By zero both are unknown (IEEE 1800-2017, 11.4.3). | One test for a divisor of zero, and a divider: one comparison and one subtraction per bit, from the top bit down. Signed operands are divided as magnitudes. |
| `<<`, `>>`, `<<<`, `>>>` | The bits moved left or right by the amount. The emptied positions are filled with 0; `>>>` of a signed value fills them with the sign bit. | A constant amount only moves the bits. A variable amount takes one multiplexer stage per bit of the amount. |
| `?:` | The second operand when the condition is true, the third when it is false. When it is unknown, each bit that both operands agree on, and `x` for the others (IEEE 1800-2017, 11.4.11). | One multiplexer per bit. |
| `x matches pattern` as the condition of `?:`, also with `&&& condition` | `x` has the value of the pattern: a constant, `.*` for any value, `.v` for any value, which the name `v` then stands for, `'{member: pattern, ...}` with a pattern for each member of a structure, or `tagged Member pattern` for a packed tagged union that holds that member. `&&&` adds a condition that must hold as well, and that is evaluated only when what comes before it holds (IEEE 1800-2017, 12.6.2). | One equality per constant and one for the tag, then the AND of all. |
| `inside` | The value is equal to one of the listed values, or lies in one of the listed ranges. A listed value with `x`, `z` or `?` bits is compared like `==?`. Each listed value is compared apart, with the size and the sign of that pair (IEEE 1800-2017, 11.4.13). An operator, as in `a + b`, is read where its own pair has the size and the sign of the whole set, as in `(a + b) inside {4'd3, 4'd9}` with `a` and `b` of 4 bits. Two forms where the two could differ are not supported: an operator whose pair is narrower than the set, or signed in a set that is not, as in `(a + b) inside {4'd3, 8'd20}`; and a signed value with a list of signed and unsigned values. `$` as a bound of a range is the lowest or the highest value of the type of the value: `a inside {[3:$]}` is `a >= 3`. An unpacked array in the list stands for the values in it, and so does a queue or a dynamic array that is a constant. | One equality per value and two comparisons per range, then the OR of all. |
| `x dist {a := 2, [b:c] :/ 1}` | Same as `x inside {a, [b:c]}`: a weight says how often a simulator draws a value, which has no meaning in a proof. | The logic of `inside`. |
| Concatenation, replication, constant bit and part selects, fields of a packed structure | The chosen bits, in the order written. The bits outside the vector are 0 for a vector of two-state bits and `x` for a four-state one (IEEE 1800-2017, 11.5.1). | A choice of bits: no logic. |
| A streaming concatenation under a cast, `T'({<<n{a, b}})`, or assigned to a variable of a function | `>>` keeps the order of the bits. `<<` cuts them into blocks of `n` bits from the right and reverses the order of the blocks (IEEE 1800-2017, 11.4.14). In a variable that is wider the stream is on the left, with zeros after it. | A choice of bits: no logic. |
| `tagged Member value` | The tag of the member in the top bits of the packed union and the value in the low bits (IEEE 1800-2017, 7.3.2). The bits between them have no defined value: a member that leaves some, as a `void` one does, is not supported. | A choice of bits: no logic. |
| `e.next(n)`, `e.prev(n)` | The member of the enumeration `n` places after or before the value of `e`, from the last back to the first. The default value of the type when `e` is none of the members (IEEE 1800-2017, 6.19.5). | One equality per member. |
| `$bits(x)`, `$size(x)`, `$left(x)`, `$right(x)`, `$low(x)`, `$high(x)`, `$increment(x)`, `$dimensions(x)`, `$unpacked_dimensions(x)` | What the type of `x` says (IEEE 1800-2017, 20.6.2 and 20.7), also for a name inside another instance, as `$size(u.x)`. A second argument picks the dimension and can be a signal: a dimension that the type does not have gives x. A type whose size is not fixed is not supported. | A constant, or one choice per dimension. |
| `$typename(x)` | The name of the type of `x`, a string (IEEE 1800-2017, 20.6.1). No value changes it: a name inside another instance, as `$typename(u.x)`, gives the text that a signal of that type gives. | A constant. |
| `$clog2(x)` | The base 2 logarithm of `x`, rounded up, and 0 for 0 (IEEE 1800-2017, 20.8.1). A value that can be unknown is not supported. | A subtraction, and one choice per bit from the top one down. |
| An assignment pattern of a packed type: `t'{a, b}`, `t'{hi: a, lo: b}`, `t'{default: a}`, `t'{2{a}}` | The members in the order of the type, the first one in the highest bits. | A choice of bits: no logic. |
| A cast to a size, to a sign or to a packed type: `4'(x)`, `signed'(x)`, `unsigned'(x)`, `int'(x)` | The value of `x`, cut or extended to the new width and read with the new sign. An extension copies the sign bit when `x` is signed, and adds zeros when it is not. | A choice of bits: no logic. |
| A `min:typ:max` expression, `(a:b:c)` | The middle value, `b`. | The logic of `b`. |
| A select with a variable index | The element that the index names. An index outside the vector reads as said above for a constant one. | A multiplexer over the elements. |
| A signal named with its path: in a generate block, in an instance below | The value of that signal. | The signal itself: no logic. |
| A constant of a package or of the compilation unit, `const logic [3:0] limit = 4'd9;` read as `pk::limit` | The value of its declaration, where alone it is set (IEEE 1800-2017, 6.20.6). A variable of a package that is not a constant is not supported. | No logic. |
| An unpacked array of a fixed size, an unpacked structure, and an element, a slice or a member of one | The value, or the chosen part of it. An index can be any expression ([Unpacked values](#unpacked-values)). | A choice of bits, or a multiplexer over the elements. |
| `a.sum()`, `a.product()`, `a.and()`, `a.or()`, `a.xor()` on an unpacked array, also with `with (expression)` | The operator over all the elements, or over the value of the expression for each of them, in the type of an element or of the expression. `item` is the element and `item.index` its index (IEEE 1800-2017, 7.12.3 and 7.12.4). | The operator, once for each element. |
| `e.name()`, `s.len()`, comparison of strings | The name of the member that an enumeration value is, empty for none (6.19.5.6); the number of characters (6.16.1); the lexicographic order (6.16). | One equality per member, or a comparison of the characters. |
| A call of a function | The value that the function returns for these arguments. | The logic of its statements, run in order on the arguments: one multiplexer per bit where a branch depends on a signal. No register. |
| A part select with a variable base, `x[i +: W]` or `x[i -: W]` | As many bits as the width says, from the position that the base gives, upward or downward. Each position that the base can take must keep the select inside the vector. | A multiplexer over the positions that the base can take. The positions are bounded from the bits of the base that are constant. |
| `$past(x)`, `$past(x, n)` | The value that `x` had one step earlier, or `n` steps earlier. | `n` history registers per bit of `x`. |
| `$past(x, n, e)` | The value that `x` had in the `n`-th earlier step where `e` was 1. | The same history registers: each one keeps its value in a step where `e` is 0. |
| `$rose(x)`, `$fell(x)` | Same as `x[0] && !$past(x[0])`, and as `!x[0] && $past(x[0])`: the low bit of `x` is 1 and was 0 one step earlier, or the reverse. | One history register. |
| `$stable(x)`, `$changed(x)` | Same as `x == $past(x)`, and as `x != $past(x)`. | One history register per bit. |
| `$onehot(x)`, `$onehot0(x)` | Exactly one bit of `x` is 1, or at most one. | One chain over the bits, which records that a 1 was met and that a second one was. |
| `$countones(x)` | The number of bits of `x` that are 1. | The sum of the bits, made with adders. |
| `$countbits(x, c1, c2, ...)` | The number of bits of `x` that are equal to the low bit of one of the controls. A control that is `x` or `z` counts the bits with that value. | One equality per bit and control, then the sum, made with adders. |
| `$isunknown(x)` | A bit of `x` is `x` or `z`. That is never so for a signal. | The OR of the unknown marks of the bits, a constant 0 for a signal. |
| `$sampled(x)`, `$signed(x)`, `$unsigned(x)` | The value of `x`, read as signed or as unsigned for the last two. | The value itself. |
| `$past(x, n, e, @(c))`, `$rose(x, @(c))` and the others with a clocking event | The same, at the ticks of that event instead of the steps of the property. | History registers that move at those ticks only. |
| `$past_gclk(x)`, `$rose_gclk(x)`, `$fell_gclk(x)`, `$stable_gclk(x)`, `$changed_gclk(x)` | Same as `$past(x, 1, 1, @$global_clock)` and the others on the global clock: the clock of the `global clocking` declaration. | The history registers of that clock. |
| `$future_gclk(x)`, `$rising_gclk(x)`, `$falling_gclk(x)`, `$steady_gclk(x)`, `$changing_gclk(x)` | The value of `x` at the next tick of the global clock, and whether its low bit rises, falls, stays or changes up to that tick. | The property is read one tick of the global clock late ([Values of the next tick](#values-of-the-next-tick-of-the-global-clock)): the value of the next tick is then the value of the step. |

A history register is not a monitor register. It runs in every step, also
during reset and while the property is disabled, and it starts from an
arbitrary value. Inside one property, a bit that is read twice has one history
register.

A function can hold variables, assignments to a variable or to a part of it,
`if`, also with a pattern, `case`, `casez`, `casex`, `case inside` and
`case ... matches`, `return`, a `disable` of a named block around it, calls of other functions, also as statements, immediate assertions,
which only choose the action that runs, and the loops `for`, `while`,
`do while`, `repeat`, `foreach` and `forever` with `break` and `continue`. A
print or a stop of the simulation inside it is ignored. An argument is an
input or a `const ref`. Variables, arguments and the returned value can be
[unpacked values](#unpacked-values).

- A loop runs turn by turn. When its end depends on a signal, the values of
  the signal that leave after a turn keep the values of that turn, and the
  loop goes on for the others, until none is left. A loop that is not over
  for every value after 4096 turns is not supported.
- A write to an element or a part that a signal chooses changes the place
  that the signal names. A write outside the vector or the array changes
  nothing.
- The target of an assignment can be a concatenation, `{c, t} = a + b`, an
  assignment pattern, `'{m, n} = v`, or a stream, `{<<4{r}} = v`: each
  variable takes its part of the value (IEEE 1800-2017, 10.9, 11.4.12 and
  11.4.14.3).
- An assignment in parentheses and `++` or `--` can be read as a value, as in
  `return (x = k) + 1;` or `while (k-- > 0)`: the variable is written, and
  the value is the one written, or for `i++` and `i--` the one from before
  (IEEE 1800-2017, 11.3.6 and 11.4.2). The same holds in an immediate
  assertion of a block, as `assert (i++ == 0)`. The standard leaves open
  when the write happens among the other operations of the expression, so an
  expression that names the variable a second time, as `c++ + c`, or that
  calls a function beside the write, is `unsupported`. A write in an operand
  that its operator does not evaluate does not happen: the right side of
  `&&`, `||` and `->`, a side of `?:` (11.3.5).
- An `output` or `inout` argument is a variable of the function. When the
  function returns, its value goes to the variable of the call; an `inout`
  one begins with the value of that variable (IEEE 1800-2017, 13.5). So
  `split(x, h, l);` in a function, or `assert (f(a, t) == a[3]);` in a
  block, write `h`, `l` and `t`. Such a call is legal in a procedural
  statement only (13.4). The variable of the call is one variable or a
  constant part of it, given to one argument only, and the expression around
  the call does not name it a second time.
- An immediate assertion that no call of its function gets to, as one under
  `if (1'b0)` or after a `return`, is proved vacuously: it is never run. So
  is one whose function is called only where a constant leaves the call out,
  as in `q <= 1'b0 && f(a);` or `ON ? f(a) : 1'b0` with a parameter `ON` at
  0 (IEEE 1800-2017, 11.3.5, 11.4.7 and 11.4.11).
- `$cast(e, x)` on a variable of an enumerated type is legal when `x` is the
  value of one of the names of the type. The variable is written then and
  keeps its value otherwise, and the call gives 1 or 0, also in
  `if (!$cast(e, x)) return 0;` (IEEE 1800-2017, 6.24.2). On a variable of
  another type it is `unsupported`.
- A variable of an automatic function starts each call from the default of
  its type: 0 for a two-state type and `x` for a four-state one. So does the
  value of a function that ends without one.
- An `if` with an unknown condition takes the `else` branch (IEEE 1800-2017,
  12.4). A `repeat` with an unknown count makes no turn (12.7.2). A write at
  an unknown index changes nothing (11.5.1).
- In `casez` a `z` or `?` bit of an item is a wildcard, in `casex` an `x` bit
  as well, and so is such a bit of the value that is compared. Any other item
  is selected when every bit is the same one of 0, 1, `x` and `z`.

The call is not supported when the function has a `ref` argument that is not
`const`, a static variable with a start value, a static variable that is
read before it is set or a static function that can end without a value (it
would return what an earlier call left; one whose `case` or `if` has a
branch for every value of what it tests cannot, which is tried for tests
that read up to 12 signal bits), a write to a signal of the module,
a system call that can write its arguments (`$sscanf`, `std::randomize`), a `disable` of anything but a named block of the function
around it, or calls nested more than 16 deep, as in a function that calls
itself.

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

### Unpacked values

An unpacked array of a fixed size, or an unpacked structure, is read as one
vector: its elements or members one after the other, the first one in the
highest bits. That is the order of a cast to a stream of bits (IEEE 1800-2017,
6.24.3). With `logic [3:0] m [0:2]`:

| Form | Same as |
| --- | --- |
| `m == n` | `m[0] == n[0] && m[1] == n[1] && m[2] == n[2]` |
| `m == '{a, b, c}`, with the type of `m` in front of the pattern | `m[0] == a && m[1] == b && m[2] == c` |
| `m[1:2]` | the array of `m[1]` and `m[2]` |
| `m[i]` | `m[0]`, `m[1]` or `m[2]`, as `i` says, and `x` for `i == 3` |
| `$stable(m)`, `$past(m)` | the same function of every element |
| `$countones(m)` | `$countones({m[0], m[1], m[2]})` |
| `m.sum() with (8'(item))` | `8'(m[0]) + 8'(m[1]) + 8'(m[2])` |

An unpacked value can be compared, chosen with `?:`, listed in a set of
`inside`, cast, sampled in the past, given to a function, a sequence or a
property, and kept in a [local variable](#local-variables). A memory of the
design is such an array. All its bits are read, so a property over a whole
memory costs as much as the same property written for each word.

A read with an index outside the array, or with an unknown one, gives the
value of an element that does not exist (IEEE 1800-2017, 7.4.6 and Table
7-1): `x` for a four-state element, 0 for a two-state one, the declared
initial values for a structure. So `m[i] == m[i]` fails for an `i` that can be
3. Write `i < 3 |-> ...` where the other values are not meant.

A string is followed up to 128 characters.

Not supported: a dynamic array, a queue, an associative array and the methods
that return a queue (`find`, `min`, `max`, `unique` and those like them); the
methods `sort`, `rsort` and `shuffle`; an unpacked union; arithmetic on real
numbers with a signal in it; `item.index(2)`, as an array method goes over
the first dimension only; and the operations on a string that make another
one or read a part of it, as `{s, t}`, `s.substr(0, 1)`, `s[0]` and a cast
of a string to bits.

### Unknown values

A bit that can be `x` or `z` is two bits of logic: its value, and a mark that
it is unknown. This is the two-bit code of the programming interface of the
standard (IEEE 1800-2017, 38.15). A bit of a signal has no mark, and an
expression over signals that makes no unknown value has none either.

These make an unknown value:

- a bit written `x`, `z` or `?` in a constant that is used as a value;
- `/` and `%` by zero, and 0 to a negative power;
- a read outside a four-state vector or an [unpacked
  array](#unpacked-values), or at an unknown index;
- a four-state variable of an automatic function that is not set, and the
  value of a function that ends without one.

Each operator then follows its table in the standard:

| Operator | With an unknown bit |
| --- | --- |
| A value used as a condition | True only when some bit is 1: `x` and `z` are not true (16.6). |
| `!`, `&&`, `\|\|`, `->`, `<->`, `~`, `&`, `\|`, `^`, reductions | Unknown, unless the other operand decides: `0 && x` is 0 and `1 \|\| x` is 1 (11.4.7 to 11.4.9). |
| `+`, `-`, `*`, `/`, `%`, `**`, `<`, `<=`, `>`, `>=` | The whole result is `x` (11.4.3, 11.4.4). |
| `==`, `!=`, `==?`, `!=?` | Known when two known bits differ, `x` otherwise (11.4.5, 11.4.6). |
| `inside` | 1 when an item matches, `x` when none does and one comparison is unknown (11.4.13). |
| `===`, `!==`, `$isunknown`, `$countbits`, `$stable`, `$changed`, `case` | Compare `x` and `z` as values. Never unknown. |
| `$countones`, `$onehot`, `$onehot0` | Count the bits that are 1 (20.9). |
| Shifts | An unknown amount gives `x` in every bit (11.4.10). |
| `?:` | See the table above. Of two unpacked arrays, an element that is not equal in both is the one of an index outside the array, and so is a structure that is not equal in both (11.4.11). |
| A cast or an assignment to a two-state type, a read of a two-state member of a structure | `x` and `z` become 0 (6.11.2, 7.2.1). |
| `$past` and the other functions of earlier steps, a local variable | Keep `x` and `z`: one more history register for the mark. |

So a failure can come from the unknown value alone, as in a simulation. A
condition and its opposite can both be not true:

| Assertion | Result | Why |
| --- | --- | --- |
| `go \|-> t / go == t` | proved | The divisor is 1. |
| `t / go == t` | failed at cycle 0 | `go` is 0: the quotient is `x`. |
| `$isunknown(t / go) == !go` | proved | |
| `(t ^ 3'bx01) != 3'd0` | failed at cycle 1 | `t` is 1: only the unknown bit could differ. |
| `!((t ^ 3'bx01) == 3'd0)` | failed at cycle 1 | The same: `!x` is `x`. |
| `t[t] === 1'bx \|-> t >= 3'd3` | proved | `t` has the bits 0 to 2. |

An unknown value is not supported in a clocking event, in `$clog2`, and in a
[local variable](#local-variables) for which the property is written once for
each value.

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
| `case (e) v1: p1; v2, v3: p2; default: p3; endcase` | Same as `if (e == v1) p1 else if (e == v2 \|\| e == v3) p2 else p3`: the property of the first item with a value equal to `e` holds. When no value is equal it is the `default` one, and nothing is asked if there is none. | That chain of `if` and `else`. The values are compared as in a case statement: at the width of the widest expression, signed only when all of them are. A narrower expression is evaluated at that width, so `case (a + b) 2'd2: ...` with two signals of one bit sees the sum 2. When one expression is unsigned, a narrower signed one is extended with zeros. |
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
| `case (t + 3'd4) 4'd8: t == 3'd4; default: t != 3'd4; endcase` | proved | 0 |
| `case (t + 3'd4) 4'd8: 1'b0; default: 1'b1; endcase` | failed at cycle 4 | 0 |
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

Such a sequence is taken in its weak form, unless `strong(...)` is written.
The strong form also asks that a match comes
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
| `not s` | `s` does not hold as a property from the `start` step. For a sequence that cannot wait without a bound, that is: no match of `s` begins in the `start` step. For one that can, it also asks that from some step on no match is possible any more. | The match detector of `s`. A match is the failure. For a sequence that can wait without a bound, one attempt is followed with an obligation ([an attempt that waits for ever](#an-attempt-that-waits-for-ever)). |
| `not strong(s)` | No match of `s` begins in the `start` step, however long it waits. | The match detector of `s`. A match is the failure. |
| `not weak(s)` | Same as `not s`. | The same. |
| `not (p1 or p2)`, for sequences `p1` and `p2` with a strength written | Same as `not p1 and not p2`. | The monitors of both. Either one fails it. |
| `eventually [M:N] b` | Same as the sequence `##[M:N] b` as a property: `b` is 1 in one of the steps `M` to `N` after the `start` step. | The monitor of that window. It fails at the deadline, when `b` was 0 in every step of the window. |
| `eventually [M:N] s`, for a sequence `s` whose matches all have one length | A match of `s` begins in one of the steps `M` to `N` after the `start` step. | One chain of registers follows the matches of `s` that are under way, whichever step they began in. A second chain follows the attempt for as long as a match begun in its range is possible. It fails in the first step, from the end of the range on, where none is left. |
| `s.triggered`, for a named sequence `s` | A Boolean: 1 in a step where a match of `s` ends, whichever step it began in. | The match detector of `s`, started in every step. A clocking event written in `s` must be the one in force where `triggered` is read (IEEE 1800, 16.13.5); with another one the property is `unsupported`, and `s.matched` is the form that reads an end point from another clock. A sequence with [local variables](#local-variables) has one detector for each way they tell its matches apart. |
| `(s, f(x))`, `(s, $display(...))`: a subroutine call on a match of `s` | The sequence `s`. The call runs when `s` matches and gives nothing back to the property (IEEE 1800, 16.11). | A system task that only writes a message (`$display`, `$write`, `$strobe`, their file forms such as `$fdisplay`, `$info`, `$warning`, `$error`, with arguments that change nothing) is passed over, as an action block is: the run names it in a warning. So is a task that only steers what a simulation prints or dumps, as `$monitor` (21.2.3) or `$dumpoff` (21.7.1). So is a method of a covergroup that gives no value back, as `cg.sample(a, x)` (19.8.1): a covergroup counts what a simulation samples and is not part of the model. So is `$fflush` (21.3.6). So is a task that ends or halts a simulation, `$finish`, `$stop` or `$fatal` (20.2 and 20.10): a proof has no end of run, and the checks go on after the match. So is a function or a task of the design that does nothing but call such tasks. An argument of such a task can call a function of the design that only computes a value: one with inputs only, which assigns its own variables only and calls nothing but such functions and such tasks. With any other call the property is `unsupported`. An assignment to a local variable in that place is followed: see [Local variables](#local-variables). |

A sequence can wait without a bound when it has an open delay `##[M:$]`, a
goto or nonconsecutive repetition, or an open repetition `[*M:$]` before
another element. A match can then stay possible for ever and never come. By
the standard, `s` holds as a weak property in that case, so `not s` fails: on
a match, and where a match stays possible for ever. The second way shows in
no step: it is found as a loop
([an attempt that waits for ever](#an-attempt-that-waits-for-ever)). `not strong(s)`
fails only when a match comes: it is the form to write for "no match ever
comes". With `first_match` inside `intersect` or `within`, a match that comes
after the weak form has failed is not a failure of `not s`.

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
| `(launch, $display("launch")) \|=> run` | proved | 1 |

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
| `weak(s)`, `strong(s)` | `weak(s)` is `s` as a property. `strong(s)` adds that the match comes. That is the same as `s`, unless `s` can wait without a bound. | The monitor of `s` as a property. For a sequence that ends in an open window `##[M:$] b`, an obligation: its trigger is the attempt, delayed to the first step of the window, and its target is `b`. For another sequence that can wait without a bound, one attempt of `strong(s)` is followed with an obligation ([an attempt that waits for ever](#an-attempt-that-waits-for-ever)). |
| `strong(s1) or strong(s2)`, `weak(s1) or weak(s2)`, a strong side with a weak one | The `or` of two properties: one of the two holds. Written without a strength, `s1 or s2` is the sequence `or`. | The monitor of [class 7](#class-7-operators-with-a-property-on-each-side), which follows one attempt with an obligation when a strong side can wait without a bound ([an attempt that waits for ever](#an-attempt-that-waits-for-ever)). With a Boolean on one side, the other side is checked where the Boolean is 0. |
| `b1 s_until b2` | Same as `(b1 until b2) and s_eventually b2`. | The monitor of `until` checks `b1`. The obligation adds that `b2` comes: its trigger is `start` and its target is `b2`. |
| `b1 s_until_with b2` | Same as `(b1 until_with b2) and s_eventually b2`. | The monitor of `until_with`, and the same obligation. |
| `p s_until b`, `p s_until_with b`, where `p` is not a Boolean | The weak form of class 3, and `b` comes. | The monitor of the weak form, and the same obligation. |
| `s_eventually [M:$] b` | Same as `s_nexttime [M] s_eventually b`: `b` is 1 in a step that is `M` steps or more after the `start` step. | The trigger is `start`, delayed by `M` registers. The target is `b`. |
| `s_eventually s`, `s_eventually [M:$] s`, for a sequence `s` whose matches all have one length | A match of `s` begins in the `start` step or in a later one. With a range, it begins `M` steps or more after the `start` step. | The target is the match of `s`, detected with `start` at 1 in every step. The trigger is `start`, delayed by `M` and by the length of `s`: a match counts only if it began at the `start` step or later. With a sequence that has a choice of matches, one attempt is followed ([an attempt that waits for ever](#an-attempt-that-waits-for-ever)). |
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
| `@(posedge clk iff s.triggered)`, also inside a larger condition | The ticks are the rising edges where a match of `s` ends. The condition does not take the clock of the property, so `s` must be written with a clocking event of its own (IEEE 1800, 16.13.6 and 16.9.3). | The match detector of `s` on that clock, started in every step. Its output is the condition `c` of the row above. Without a clocking event in `s` the property is `unsupported`. |
| `disable iff (s.triggered)`, also inside a larger condition | The same, with `c` at 1 in a step where a match of `s` ends. The condition does not take the clock of the property, so `s` must be written with a clocking event of its own, as in `sequence s; @(posedge clk) a ##1 b; endsequence`. | The match detector of `s` on that clock, started in every step. Without a clocking event in `s` the property is `unsupported`. |

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|-> ##2 !run` | failed at cycle 2 | 2 |
| `disable iff (t == 3'd2) launch \|-> ##2 !run` | proved | 2 |

The first one fails two steps after the launch, where `t` is 2. In the second
one that step is disabled, so it makes no claim.

A disable condition can read the end point of a sequence that has a clocking
event of its own. This one ends in the last step of each run, where `t` is 4:

```systemverilog
sequence whole_clocked;
  @(posedge clk) launch ##1 run[*4];
endsequence
```

| Assertion | Result | Registers |
| --- | --- | --- |
| `disable iff (rst \|\| whole_clocked.triggered) t != 3'd4` | proved | 0 |
| `disable iff (rst \|\| whole_clocked.triggered) t != 3'd3` | failed at cycle 3 | 0 |

The same end point in the condition of a clock leaves one tick for each run,
in its last step:

| Assertion | Result | Registers |
| --- | --- | --- |
| `@(posedge clk iff whole_clocked.triggered) t == 3'd4` | proved | 0 |
| `@(posedge clk iff whole_clocked.triggered) go` | failed at cycle 4 | 0 |
| `@(posedge clk iff whole_clocked.triggered) 1'b1 \|=> $past(t) == 3'd4` | proved | 1 |

The third row waits from the end of one run to the end of the next one, and
its past value is the one at the tick before. A proof reads the condition as
the formal semantics of the standard do: a Boolean of the same step as the
edge (IEEE 1800, Annex F.3.1), which the end point is (F.6.1). A simulator
reads the condition as the edge happens, before the end points of that time
step are set, so it can see no tick where the proof sees one.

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
falling edge with a liveness part is checked over the model of
[several clocks](#several-clocks), where the falling edge ends a step of its
own. An input keeps its value there from one falling edge to the next, as it
does in a clock period here. So is every property on the falling edge in a
design with latches: a latch changes within the clock period. A property on both
edges is checked there too, and reads an input at each edge with a value of its
own: `@(posedge clk) a |-> (@(negedge clk) a)` fails for an input `a`.

A strong operator on such a clock also asks that the ticks it waits for come
(IEEE 1800, Annex F). `s_eventually b`, `s_until` and `s_until_with` wait for
their target, which must come at a tick. The other strong forms, and `not` of
a sequence, which fails when a match stays possible for ever, get an
obligation of class 2: while one of their registers carries an attempt that
waits, a tick must come. A trace where the ticks stop then fails them with a
loop. `not strong(s)` asks nothing more: where the ticks stop, no match
comes. `s_eventually always b` also fails when the ticks stop and `b` was 0 at
the last one. `accept_on` and `reject_on` see their condition also between two
ticks; `sync_accept_on` and `sync_reject_on` at the ticks only. None of the
four conditions can read `triggered` or `matched`: the standard does not allow
it (IEEE 1800, 16.12.14), and the property is `unsupported`. A past value in
the `iff` condition itself, or in a `disable iff` condition under such a clock,
needs a clocking event of its own, as in
`@(posedge clk iff $past(en, 1, , @(posedge clk)))`: it is then the value from
the last tick of that event, and every step shows it (IEEE 1800-2017, 16.9.3
and 16.12). Without one it is the value of the last tick of the property,
which these conditions cannot count, and the property is `unsupported`.

A property needs a clock (IEEE 1800, 16.16): the one written in it, the one
of the `always` block that holds it, or the `default clocking`. A named
property without any of them takes the clock of the sequence that leads it,
as `property p; s |=> r; endproperty` with
`sequence s; @(posedge clk) a ##1 b; endsequence` (16.16, rule f, and
16.16.1). A property that is not named takes the clock that every part that
begins it is written with in the statement, as
`(@(posedge clk) a |=> b) and (@(posedge clk) c |=> d)` (16.16, rule e). A
named sequence in front of it does not give it a clock, as in `s |-> r`:
the standard shows that form as illegal (16.16, last example). A
property or a sequence that a clocking block declares has
the clocking event of the block, as `cb.p` for `clocking cb @(posedge clk);
property p; a |=> b; endproperty endclocking` (16.16, rule b); under another
clock it is `unsupported`. The end point of such a sequence, `cb.s.triggered`,
is followed on the event of the block as well, in a disable condition too. With none of
them it is `unsupported`: `the property has no clocking event: none is
written, and there is no default clocking`.

A clocking event that is the name of a sequence, as in `@(s) a |=> b`, is
`unsupported`: `a clocking event that is a sequence or a named event, not the
edge of a signal`. For a statement of a procedure the standard gives such an
event a meaning: the statement waits for the end of a match (IEEE 1800,
9.4.2.4). For the clock of a property it defines the ticks of a signal or of
an expression only. The same holds for `@(s.triggered)` and for an edge of
it: the end point is set inside its time step, and the standard reads an edge
from the values of two steps. The `iff` condition of a clocking event is
where an end point can gate a clock.

A block of a module gives `triggered` no step of a proof either. An immediate
assertion reads it as its block runs, and the end points of a time step are
set after its blocks have run (IEEE 1800, 16.13.6). A procedure of a
[checker](#checkers) runs after them and can read it. A block that waits for a sequence,
as in `always @(s)`, is a process of a simulation (IEEE 1800, 9.4.2.4). Both
are `unsupported`, with that reason. When such a block assigns a signal of the
design, as `always @(s) z <= a;`, the run stops: no step of the model is the
one where the block runs.

### A property that reads its clock

A property samples every signal just before the edge it is on (IEEE
1800-2017, 16.5.1). Its clock is a signal like the others: it reads 0 on the
rising edge and 1 on the falling one, whatever the name of the clock, also
through an inverter or a gate.

| Assertion | Result |
| --- | --- |
| `@(posedge clk) !clk` | proved |
| `@(posedge clk) clk \|-> 0` | proved, never tried |
| `@(negedge clk) clk` | proved |
| `@(posedge clk) disable iff (clk) 1 \|-> ##1 0` | proved: `clk` is 1 between two edges |

A `disable iff` condition, and that of `accept_on` or `reject_on`, is also seen
between two edges, where the clock has both values. When it reads the clock,
the property is checked over the model of [several clocks](#several-clocks),
where the clock is a value of its own.

A `const'` cast in a block has the value from when the block runs, after the
edge: `const'(clk)` in a block on `posedge clk` is 1 (16.14.6.1).

An `iff` condition that reads the signal of its own event, as in
`@(posedge clk iff clk)`, is `unsupported`: 9.4.2.3 reads it after the change
of the signal, and Annex F.3.1 before.

### Signals of a clocking block

A clocking block samples its inputs at its event. With the default skew,
`#1step`, the sampled value is the one the signal has just before the edge
(IEEE 1800, 14.13), and that is how a property on that event reads every
signal (16.5.1). So in a property on the clock of the block, a signal read
through the block is the signal itself at the tick. It adds no logic.

```systemverilog
clocking cb @(posedge clk);
  input go, run;
endclocking
```

| Assertion | Result |
| --- | --- |
| `@(cb) cb.go && !cb.run \|=> cb.run` | proved |
| `@(cb) cb.go \|=> cb.run` | failed at cycle 5 |

These are `go && !run |=> run` and `go |=> run` of the tables above. In a
property on another clock, a signal read through the block is the value from
the last event of the block, the one of the same step included (14.13): one
register for each bit, loaded at that event. Before the first event it has
any value, and there an assertion and the design may see two different ones.

The block can be one of another module, read by its path as `u.cb.go` (14.7
and 23.6), or one of an interface, read through a port of that interface as
`b.cb.go` (14.9). What a block samples can be a path into an instance below,
as `input x = u.q` or `input x = u.q[0]` (14.5). The same two rules give the
value.

A `disable iff` condition is not sampled: it has its current values from the
evaluation of the property at a tick on (16.12). The block has taken the
sample of that tick by then and keeps it up to its next event (14.13). So in
a property on the clock of the block, `disable iff (cb.go)` disables an
attempt when `go` is 1 at one of its ticks, the first and the last included.

A signal of a clocking block is `unsupported`, with the reason:

- with another input skew, as `input #2 go` or `input negedge go`, which the
  standard does not allow in an assertion (16.5.1);
- in the `iff` condition of a clocking event, in a `const'` cast and in an
  immediate assertion: what runs at the event itself finds the old or the new
  sample, and no order is given (14.13). In an immediate assertion on the
  event of the block `$sampled(cb.x)` can stand for it; in the other places
  the signal itself can, as `@(posedge clk iff x)`;
- in a `disable iff` condition of a property that is not on the clock of the
  block, or whose clock has an `iff` condition.

#### Clocking blocks read by the design

The design may read a clocking block too, in a property check and in an
equivalence check. Two rules of IEEE 1800-2017, 14.13, give the values:

- `cb.x` is what `x` was just before the last event of `cb`: one register for
  each bit, with any value before the first event, as above.
- `always @(cb)` runs after that event, once the registers of the event have
  their new values. So the block reads a register after the edge, where
  `always @(posedge clk)` reads it before. (14.10 names the two as one event;
  14.13 gives their order.)

```systemverilog
clocking cb @(posedge clk);
  input x;
endclocking
always_ff @(posedge clk) q <= x;
always @(cb) after <= q;
always_ff @(posedge clk) plain <= q;
```

At the edge where `q` takes `x`, `after` takes the same `x`, and `plain` takes
what `q` was before:

| Assertion, on `@(posedge clk)` | Result |
| --- | --- |
| `##1 held == $past(x)`, with `assign held = cb.x;` in the design | proved |
| `##1 after == $past(x)` | proved |
| `##1 after == $past(q)` | failed at cycle 1 |
| `##1 plain == $past(q)` | proved |

Two blocks that both wait for `cb` read what the other assigns with `<=` before
it changes, as two blocks on one edge do. What a [checker](#checkers) computes
also changes later (17.7.3): a block of the module that waits for `cb` reads it
before its change. A block of a checker that waits for `cb` reads sampled values,
the ones before the edge (17.5).

The block can be one of an instance below, as `assign held = u.cb.x;` and
`always @(u.cb)` (14.7 and 23.6), or one of an interface behind a port (14.9),
and what it samples can be a path into an instance below (14.5).

Logic can make the clock of the block, as the gated clock `clk & en`. The
block then has its event where that signal rises. With `en` a register of
`clk`, that is each rising edge of `clk` where `en` is 1 before or after it:
the gate follows the clock, and then the register (4.4.2.2 and 4.4.2.4).

In some uses the standard leaves the value open, and in others the model has no
such moment. These stop the run, with the reason:

- `cb.x` in a block on the edge itself, as `always_ff @(posedge clk) r <= cb.x;`:
  the standard calls this a race (14.13). So is a block on a clock that can
  change in the same time step (4.7). The design can read `cb.x` in a block that
  waits for `cb`, in logic, and in a register on the other edge of the clock.
  With a clock that logic makes, both edges can come in one time step: a
  register on either edge stops the run.
  Everything else stops the run, also when `cb.x` gets there through ports: a
  register on another clock, a latch, a memory, a register of a checker, a clock,
  as `@(posedge cb.x)`, the condition of a clocking event, and an assertion that
  reads the current value and not the sampled one, on the same edge;
- `cb.x` where `x` and the clock of `cb` follow the same signal, as `clk & x`;
- a block on `cb` that reads a signal behind a delay, logic that follows `cb.x`,
  what a checker of another module computes, or what another such block assigns
  with `=`. In an equivalence check also one that reads an input of the module,
  also as the asynchronous reset of a register that it reads, a register of
  another clock, a latch, a memory, an output of an instance below, or a signal
  of a clocking block on another event. A property check gives it the value that
  they have once the registers of the event have changed;
- a block on `cb` with a `disable` statement, with a static variable that has an
  initial value, or with a path to a signal of another module;
- a clock or a latch enable that a block on `cb` or a checker makes: it changes
  after the registers of the edge;
- a clock, an asynchronous reset, or an immediate assertion without a clock that
  reads both what changes with the registers of an edge and what changes later
  at that edge: it can have a third value in between (4.5). `assert final` reads
  the last one and can be used;
- the name of a clocking block beside another event, as `@(cb or posedge rst)`,
  and, in a checker, the name with an `iff` condition;
- a clocking block that is not on one edge of a signal, or that has the name of
  another one as its event;
- a clocking block of a module above, read or waited for by the design. A
  property can read it;
- a signal driven through a clocking block, as `cb.y <= x;` (14.16), and one with
  another input skew than `#1step`.

### Several clocks

When the design has registers on more than one clock, or a property has a
clock that is not the clock of the design, the check runs on a finer model.

- **A step is an instant where any clock may change.** Each clock is a value
  of its own that may rise or fall at any step, with no rate against the
  others: one may change many times while another stays. A register takes
  its new value at the edge of its clock, and an asynchronous clear acts in
  the time step in which it becomes active. The edge of a clock that a
  register or logic makes comes in the time step of the change that makes it,
  after that change. A clock that clocks no register but that a
  property names, such as a strobe input, is one more clock of the model.
- **The clocks keep running.** In a counterexample with a loop, every clock
  of the design rises and falls within the loop: a run where one stops is
  not a counterexample. A clock of the design is an input that clocks a
  register or a memory, alone or through a gate. So is an input that a
  property names as its clock when the logic of another clock or the enable
  of a latch reads it.
- **Clocks that may stop.** A clock that only properties read may stop. Its
  falling edge ends a step as its rising edge does, and a property on it
  reads the value before the edge: for a strobe input `s`,
  `@(negedge s) s_eventually s` is proved and `@(negedge s) s_eventually !s`
  fails. In a gate without a clock of the design, each input may be the
  clock: it can change at the same time as the other clocks, and it may stop.
  An input that the design also reads as data counts here when it reaches
  registers through gates only. An enable beside a clock of the design is an
  ordinary input, which changes after the clocks.
- **Reset.** The reset window of `N` cycles takes `2N` steps, where every
  clock of the design rises `N` times. A clock that may stop may change in
  any step of the window.
- **Memories.** A memory is state on the clocks that write it, so a memory
  on another clock than the registers, or than the property, brings this
  model. Each write port acts at the edges of its own clock. When two ports
  write one word at one time, the value of the port that comes later in the
  source stays. The standard leaves the order open (IEEE 1800-2017, 4.7).
- **Latches.** A latch is open wherever its enable is 1, whatever clock or
  logic makes the enable. A design with latches and registers on more than one
  clock is checked here.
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
tick of the property, the end of a match of `s` on another clock before that
tick and not before the tick before it (IEEE 1800-2017, Annex F.6.1): an end
in the step of a tick is seen at the next one. Of two clocks in a row, the
second one counts.

An attempt begins at each tick of the one clock that the first parts of the
property are on, its leading clock (IEEE 1800-2017, 16.16.1). That need not be
the clock written in front: `@(posedge a) not (@(posedge b) x)` begins at each
tick of `b`, also when `a` never ticks. In an `initial` block it begins at the
first tick of `b`. In a block on a clock, each tick of that clock that reaches
the assertion begins one attempt, at the first tick of `b` at or after it
(16.14.6). A property whose first parts are on two clocks is not legal. A part
under a clock that itself begins on a clock of its own, as in
`@(posedge b) weak(@(posedge c) x)`, waits for its own clock only.

After `|=>` with a clock on either side, the right side begins one step
after the match and waits for its own tick by its own strength:
`x |=> @(posedge b) strong(y)` fails when `b` never ticks again, and with a
weak `y` it holds (IEEE 1800-2017, Annex F, derived forms). With both sides
on one clock the right side begins at the next tick of that clock, and
nothing is asked when no such tick comes.

An event whose edges are not edges of a clock of the model, as an expression,
a clock made by a register or the declared reset, makes the property read
every value one step late: the values just before the edge are then those of
the step before, and the edge is seen between that step and this one. Its
verdicts come one step later; the cycle reported is the one of the edge, and
the trace goes one cycle further. When an assumption is read late,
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

**A property followed as a whole.** Some properties with a change of clock
are not read part by part: a choice of matches before a change of clock, as
in `go |-> @(posedge c1) (a ##[1:2] b) ##1 @(posedge c2) t`; an operator that
is reached between two clocks, as in `go |=> (a or @(posedge c2) b)`; and the
forms of [class 7](#class-7-operators-with-a-property-on-each-side) with a
part on another clock. Such a property is followed as a whole, one step of
the model at a time, the way class 7 follows a property. Each part waits for
the ticks of its own clock, as the standard defines a clock (IEEE 1800,
Annex F, the rewrite rules for clocks):

- A Boolean `b` under clock `c` waits for the first tick of `c` at or after
  the step where it is reached, and is read there. `##N` and the repetitions
  under `c` count ticks of `c`.
- `always p` under `c` begins `p` at every tick of `c`, and `s_eventually p`
  at some tick. `p until q` reads both sides at the ticks of `c`. `nexttime p`
  goes from the first tick of `c` to the one after it, and the ranges count
  ticks the same way.
- `and`, `or`, `not`, `implies`, `iff`, `|->` and `#-#` hand the step on as it
  is, and each side waits for its own clock. `|=>` and `#=#` with a clock on
  either side first take one step of the model, whatever the clocks. With
  both sides on one clock they take the next tick of that clock. `if` reads
  its condition at the first tick of its clock.
- `accept_on` and `reject_on` are seen in every step. `sync_accept_on` and
  `sync_reject_on` are seen at the ticks of the clock they are written under.

A wait is weak or strong as its operator is. A weak part that waits for a
clock that never ticks again holds. A strong part fails then, and so does a
part under `not`. The clock of a register never stops, so a wait for it asks
nothing more: in the model of a system that runs without end, a clock is a
sequence of ticks without end (Y. Zhang, F. Mallet, M. Zhang and Z. Liu,
"Specification and Verification of Multi-Clock Systems Using a Temporal
Logic with Clock Constraints", Formal Aspects of Computing, 2024,
definition 2.1). On a clock that may stop, a strong part is violated by a wait
that never ends, which no step shows: one attempt is followed
([An attempt that waits for ever](#an-attempt-that-waits-for-ever)), and the
failure is a loop. The first tick counts too:
`a |-> @(posedge c iff en) strong(b)` fails on a trace where `c` never ticks
with `en` again, and with a weak `b` that trace is not a failure.

The registers of such a monitor move in every step, and a failure is reported
in the step that shows it, which need not be a tick of the property clock.

For example, with `a` set by `go` on `c1` and kept, and with `b <= a` and
`t <= b` on `c2`, all on `@(posedge c1) disable iff (rst)`:

| Assertion | Result |
| --- | --- |
| `a \|-> (@(posedge c2) ##[1:2] b) ##1 @(posedge c1) a` | proved |
| `a \|-> (@(posedge c2) ##[0:1] t) ##1 @(posedge c1) a` | failed |
| `go \|=> (a or @(posedge c2) b)` | proved |
| `a \|-> (!t s_until @(posedge c2) b)` | proved |
| `a \|-> (!b s_until @(posedge c2) t)` | failed |
| `go \|-> (a[->1] #-# @(posedge c2) ##2 t)` | proved |
| `a \|-> not (@(posedge c2) b ##1 !b)` | proved |
| `a \|-> ((@(posedge c2) b ##1 t) iff (@(posedge c2) b))` | proved |

In the second row `t` is still 0 at the first two ticks of `c2`. The fourth,
fifth and sixth rows can be violated by waiting for ever: a strong `until`,
and `#-#` after a sequence that can wait without a bound. One attempt is
followed for them
([An attempt that waits for ever](#an-attempt-that-waits-for-ever)). In the
fifth row `b` is set one tick of `c2` before `t` is.

**What the standard does not allow** stays `unsupported`, and the reason says
so (IEEE 1800, 16.13.1):

- A delay other than `##0` or `##1` between two parts on different clocks,
  as in `@(posedge c1) a ##2 @(posedge c2) b`.
- `intersect`, `within` and `throughout`, and `and` or `or` inside a
  sequence, with sides on different clocks. `and` and `or` of two properties
  on different clocks are allowed: each side is then a property of its own,
  in an assertion and in a cover.
- A part that can match empty next to a change of clock, as in
  `@(posedge c1) a[*0:1] ##1 @(posedge c2) b`.
- A repetition or a `first_match` of a sequence that changes clock, as in
  `(@(posedge c1) a ##1 @(posedge c2) b)[*2]`.
- A property whose first parts are on two clocks, as in
  `@(posedge c1) a and (@(posedge c2) b)` (IEEE 1800, 16.16).

Two clocking events are one clock when they are written with the same edge,
the same signal and the same condition, as `@(posedge clk iff en)` in a
property and again in a sequence that it uses: the parts under them are on
one clock, and any delay or sequence operator may join them. The same signal
under another condition is another clock, and so is another signal that has
the same value (IEEE 1800-2017, 16.13.1 and the example of 16.16.1).

When that one clock is not the clock of the part around them, the result
depends on the operator:

| Written | Read as |
| --- | --- |
| `(@(posedge c2) r1) or (@(posedge c2) r2)`, and the same with `intersect` | `@(posedge c2) (r1 or r2)`: the clock goes into each side of these operators (IEEE 1800-2017, Annex F.5.1.1) |
| `first_match(@(posedge c2) r)` | `@(posedge c2) first_match(r)` |
| `(@(posedge c2) r1) ##1 (@(posedge c2) r2)`, and the same with `##0` | `@(posedge c2) (r1 ##1 r2)` |
| `(@(posedge c2) r1) and (@(posedge c2) r2)` as a sequence, and the same with `within` | `unsupported`. The standard defines these two with steps that are counted on the clock around them (Annex F.3.4.2.4), so they are not `@(posedge c2) (r1 and r2)`. |
| `(@(posedge c2) r1) ##2 (@(posedge c2) r2)`, or a range of delays | `unsupported`, for the same reason. |

A property whose first part is such a sequence begins on its clock:
`@(posedge c1) (@(posedge c2) x) intersect (@(posedge c2) y)` begins at each
tick of `c2`.

### Values of the next tick of the global clock

`$future_gclk(x)` and the four functions made of it read the value `x` has
at the next tick of the global clock. The standard gives the outcome of such
a property at that tick (IEEE 1800-2017, 16.9.4), so the property is read
one tick of the global clock late: the value asked for is then the value of
the step.

- When every step of the model ends with a tick of the global clock, that
  is one step late. This is the case with one clock and a global clock on
  one edge of it. The clock of the property may have a condition more, and
  on the falling edge the values are those of the falling edge before.
- Otherwise the property is read at the ticks of the global clock, the
  points of time of the formal semantics (Annex F.3.1): each register of the
  property moves at those ticks only and holds the values of the tick before
  (Annex F.6.3). This is the case with several clocks, with a global clock
  on both edges or on several events, and with a condition on the global
  clock. The verdict for a tick comes at the next one, and the cycle
  reported is the cycle of that next tick.

An assumption of the run holds also in the step where the value of the next
tick is read (16.14.2). A past value or the end point of a sequence inside
the function is the one of the next tick: `$future_gclk($past(d)) == d`
holds.

For example, with `q <= d` on `clk`, a second clock `clk2`, and
`global clocking @(posedge clk)`:

| Property | Result |
| --- | --- |
| `assert property (@(posedge clk) $future_gclk(q) == d)` | proved |
| `assert property (@(posedge clk) $rising_gclk(q) \|-> d && !q)` | proved |
| `assert property (@(posedge clk iff d) $future_gclk(q))` | proved |
| `cover property (@(posedge clk) $rising_gclk(q) && !d)` | unreachable |
| `assert property (@(posedge clk2) $future_gclk(q) == d)` | unsupported: `clk2` can tick where the global clock does not |

An assumption of this kind also has its verdict at the next tick, so what
another property shows in a step is taken up at the first tick of the global
clock after it, where it is known that the assumption holds up to that step.
The cycle reported is the one of that tick. With
`assume property (@(posedge clk) $steady_gclk(d))`,
`@(posedge clk) ##1 1 |-> q == d` is proved.

For a property with a liveness part, the steps that count are the ticks of
the global clock: what is awaited must come at one of them, and what must
stay is read at each of them. `@(posedge clk) d |-> s_eventually
$future_gclk(q)` is proved.

With `global clocking @(clk or clk2)`, the global clock ticks at every edge
of the two clocks, and
`assert property (@($global_clock) $changing_gclk(q) |-> $rising_gclk(clk))`
is proved: `q` changes only where `clk` rises.

A block of the design or of a checker can run on the global clock, as
`always_ff @$global_clock n <= n + 1;` or `always @($global_clock iff en)`:
it is a block on the event of the global clocking declaration of its module
(14.14). The run stops where that event is not one edge of a signal, and
where the declaration is in a module above.

Limits:

- Every clock of the property ticks only where the global clock ticks, as
  the formal semantics has it (Annex F.3.1). The tool takes it from the form
  of the two events: the same event, the same event with a condition more,
  or one event of the list of the global clock. Any other clock is not
  supported, as the other edge of the global clock, a part of the property
  on another clock, or a sequence on another clock whose end point is read.
- The model keeps its clocks unrelated: it does not assume that the other
  clocks of the design change only at ticks of the global clock. With a
  global clock faster than the clock of a register, a failure or a cover may
  show a trace where that slower clock has edges between two ticks of the
  global clock. A proof holds also when the clocks are tied.
- A value between two ticks of the global clock is not seen: a pulse of the
  disable condition that begins and ends between two ticks disables nothing.
  A simulator sees it.
- Where the global clock does not tick in every step, a liveness assumption
  is not supported, and neither is a property of a run where every property
  is read one step late. An assumption, and a property with a liveness part,
  need a global clock that never stops: not one with an `iff` condition, nor
  one that clocks no register. Two assumptions on the ticks of two different
  global clocks are not supported together.
- The standard allows these functions in a sequence or a property only, and
  not in an assertion that has an item on the match of a sequence (16.9.4):
  the disable condition and such an assertion are not supported.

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
other two under a clock with `iff`, where `accept_on` and `reject_on` also see
`c` between two ticks. When one
abort operator is inside another and both conditions are 1 in one step, the
outer one decides. Under `reject_on`, what is under way is read from the
registers of `p`. A liveness part and `eventually` on a sequence keep none
for it, or keep some that say something else: with them the whole property
is followed as in [class 7](#class-7-operators-with-a-property-on-each-side).
Every sequence under `reject_on` is followed through places
([class 4](#matches-without-an-upper-bound)).

An abort operator around a sequence with `first_match` inside `intersect` or
`within` is `unsupported`. An abort decides by what was seen so far, followed
by steps that make every Boolean 1 (IEEE 1800-2017, F.5.3.1). The monitors
take such steps as the best case for a match, and with such a `first_match`
they are not: it then ends at its first possible end.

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

A `let` declaration is handled in the same way (IEEE 1800, 11.12): its body
takes the place of its name, with the arguments filled in and the defaults
for those that are left out. It can be used in a property, in an immediate
assertion and in another `let`, and it can come from a package. With
`let starts(e) = e && !run;`:

| Assertion | Result |
| --- | --- |
| `starts(go) \|=> run` | proved |
| `starts(go) \|=> starts(go)` | failed at cycle 1 |

An argument keeps its own width. A reference to a formal argument stands for
the actual argument cast to its own type, or to the type of the formal
argument when one is written (IEEE 1800, Annex F.4.1). So the operator around
a reference does not widen the operators inside the argument, and a wider
type of the formal argument does. With `x` and `y` of two bits each:

```systemverilog
property small(v);
  (v + 4'd0) < 4'd4;
endproperty

property small4(logic [3:0] v);
  v < 4'd4;
endproperty
```

| Assertion | Result | Why |
| --- | --- | --- |
| `small(x + y)` | proved | The sum has two bits: its carry is dropped. |
| `small4(x + y)` | failed at cycle 0 | The sum is computed in four bits: its carry is kept. |

The arguments of a checker are read in the same way (Annex F.4.2), and so is
a typed argument of a `let` (11.12). An untyped argument of a `let` is put in
as it is written, so the operator around the reference reaches into it. An
unsized single-bit literal such as `'1` that is given to an untyped argument
of a property, a sequence or a checker has one bit.

This holds inside assertions. In the code of the design the logic is built by
the frontend, which gives an expression such as `x + y` another width when it
is passed to a typed argument of a `let`. A design that does so is not
checked: each of its properties is reported as unsupported, with the place of
the `let` call. A plain signal as the argument is accepted, and so is an
expression that already has the width of the formal argument and of its
receiver.

### Local variables

A local variable of a named sequence or property keeps a value from one step
of an attempt for a later one (IEEE 1800, 16.10). It is assigned on a match
of a sequence, as in `(a, x = e)`, and each attempt has its own copy. The
monitor keeps no copy for each attempt. The property is written without the
variable, in one of two ways, chosen for each place where the variable is
read.

**Read a fixed number of steps after the assignment.** The read is the
assigned expression that many steps earlier, on the history registers of
`$past`, which all attempts share (J. Long and A. Seawright, "Synthesizing
SVA Local Variables for Formal Verification", DAC 2007, section 4.1.1). With

```systemverilog
property two_later;
  logic [2:0] x;
  (run && t < 3'd3, x = t) |-> ##2 (t == x + 3'd2);
endproperty
```

the assertion `two_later` is checked as
`run && t < 3'd3 |-> ##2 (t == $past(t, 2) + 3'd2)`.

A window `##[M:N]`, a repetition `[*M:N]` or a range of `always` or
`eventually` between the assignment and the read is written once for each of
its lengths first (IEEE 1800, 16.9.2), so that each copy has one distance:
`(a, x = e) ##[1:2] b |-> p(x)` is `(a, x = e) ##1 b |-> p(x)` and
`(a, x = e) ##2 b |-> p(x)`. The two sides of an `or` that leave different
values are written apart in the same way.

**Read at any other distance.** After an open window `##[M:$]`, after a goto
or nonconsecutive repetition, and under `always`, `until`, `s_eventually`,
`throughout` or `within`, no number of steps tells where the value was
assigned. The property is then written once for each value of the variable.
In the copy for the value `k`, the assignment is the test that the
expression equals `k`, and each read is `k` (D. Bustan and J. Havlicek, "Some
Complexity Results for SystemVerilog Assertions", CAV 2006, section 3; the
value passes the operators above unchanged, as in R. Armoni, D. Fisman and
N. Jin, "SVA and PSL Local Variables - A Practical Approach", CAV 2013,
definition 4). With

```systemverilog
property back;
  logic [2:0] x;
  (launch, x = t) |=> (!run)[->1] ##0 (t == x);
endproperty
```

the assertion `back` is the eight properties
`launch && t == k |=> (!run)[->1] ##0 (t == k)`, for `k` from 0 to 7. An
assertion holds when all of them hold, and a cover is hit when one of them
is.

| Assertion | Result |
| --- | --- |
| `(run && t < 3'd3, x = t) \|-> ##2 (t == x + 3'd2)` | proved |
| `(run, x = t) \|-> ##2 (t == x + 3'd2)` | failed at cycle 5 |
| `(run && t < 3'd3, x = t) ##[1:2] 1'b1 \|-> (t > x)` | proved |
| `(launch, x = t) \|=> (!run)[->1] ##0 (t == x)` | proved |
| `(run, x = t) \|=> (!run)[->1] ##0 (t == x)` | failed at cycle 5 |
| `(launch, x = t) \|=> s_eventually (t == x)` | proved |
| `(run, x = t) \|=> s_eventually (t == x)` | failed at cycle 7 |
| `cover property ((run, x = t) ##1 (!run)[->1] ##0 (x == 3'd4))` | covered at cycle 5 |

In the second row the run ends before `t` can be 5, in the fifth one `t` is 0
when the run ends, and in the seventh one no other run has to come.

**Assigned in a repetition without an upper bound.** After
`(v, x = d)[*1:$]` the variable has the value of the last round. Where it is
read a fixed number of steps after that round, the read is the expression
that many steps earlier, as above: no copy is made, whatever the width.
Otherwise the last round is written apart from the rounds before it, with
one copy for each of its values.

In `(a, x++)[*0:$]` a round begins with the value that the round before left
(IEEE 1800-2017, Annex F.5.5). The rounds are then written one value after
the other, from the value at the start, until a value comes back: from
there the rounds go around. A match that ends after some rounds is the copy
with the value of its last round (D. Bustan and J. Havlicek, CAV 2006,
section 3). With

```systemverilog
property counted;
  logic [2:0] x;
  ($rose(a), x = 3'd1) ##1 (a, x++)[*0:$] ##1 !a |-> (cnt == x);
endproperty
```

the assertion `counted` is eight properties, one for each value that `x` can
have when `a` falls. The rounds that are written count as copies: a counter
of 5 bits that starts from a constant fits in the 4096 copies, and one that
is loaded from the design fits with 3 bits.

**`first_match` around an assignment.** The first match is the shortest one,
whatever the values (IEEE 1800-2017, Annex F.5.5). Each way to match, with
its value, is kept where it is as long as the first match of all the ways:
with a 2-bit `x`, `first_match((take, x = tag) ##[1:$] done)` is four
sequences, `(take && tag == k) ##[1:$] done` for each `k`, each one
`intersect` the first match of `take ##[1:$] done`.

**Assigned under one clock, read under another.** A variable is assigned
where it is written, whatever the clock there (IEEE 1800-2017, Annex F.5.1).
Under the other clock no number of ticks tells where that was, so the read
is by value, with one copy for each value:
`@(posedge clk) (go, x = d) |=> @(posedge clk2) (held == x)`.

The assignment and the read can also be in one sequence that is a property
by itself: alone, on the right of an implication, under `strong` or `not`,
or in a cover, as
`got |=> @(posedge clk2) (1'b1, y = q) ##1 @(posedge clk) (q == y)`. The
copies are then the ways one sequence can match. A sequence under clocks
stands for one without clocks, where each step waits for the tick of its
clock (IEEE 1800-2017, Annex F.5.1.1), and there the `or` of the ways is a
sequence, whatever their clocks (Annex F.5.2 and F.5.5): all the ways are
followed together, as one sequence. `and` and `or` of two such sequences
join two properties (16.13.2). A variable of 8 bits is followed so; with 10
bits a cover still is, and an assertion is beyond the
[limits](#limits) of a sequence.

**The end point of a sequence.** `s.triggered` and `s.matched` on a sequence
that has local variables follow each way they tell its matches apart. A
variable that the property gives to the sequence, as in
`s(v).triggered ##1 (q == v)`, leaves the end point with the value of the
match that ends there, when `triggered` or `matched` is a whole Boolean of
its sequence and not under a negation or inside a larger expression (IEEE
1800-2017, 16.10, 16.13.5 and Annex F.6.1). There is then one detector for
each way the sequence can match, and what follows goes on with the value of
that way. Matches that end together with different values go on apart, as
the sides of an `or` do.

**In a recursive property.** See
[Recursive properties](#recursive-properties).

What is followed:

- a variable with a start value, which it takes when the attempt of its
  sequence or property begins, also when a named sequence reads it after an
  open distance such as `##[1:$]`;
- an assignment with `=`, a compound assignment such as `x += e`, and `x++`
  or `x--`, to the whole variable or to a part of it;
- several variables, and a variable assigned from another one;
- an assignment inside a repetition with bounds, which is written once for
  each number of turns;
- the sides of `or`, `and` and `intersect`: after `or` a variable is in reach
  when both sides assign it, and after `and` or `intersect` when one side
  does (IEEE 1800, 16.10);
- a property with a variable that is read at a distance that is not fixed,
  under the property operators: after `#-#` or `#=#`, under `not`, and as a
  side of `or`, `iff` or `until`, as in
  `((go, x = d) #=# (busy[*1:$] ##1 q == x)) or idle` (IEEE 1800-2017,
  16.12.3, 16.12.4, 16.12.8, 16.12.9 and 16.12.12). Each copy for a value is
  a property of its own;
- a `local input` argument of a property or sequence, a `local inout` or
  `local output` argument of a sequence, and a variable given to an argument
  that is not local;
- a system task that only writes a message, next to an assignment: it is
  passed over;
- `assert`, `assume` and `cover`.

What is not, each `unsupported` with its reason:

- a variable read at a distance that is not fixed when its values are more
  than 4096: a variable of 13 bits or more;
- a repetition without an upper bound whose rounds, written one value after
  the other, are more than the 4096 copies: an `int` counter;
- a round of such a repetition that can end with several values for the
  values it began with, as `(v, x = x + d)[*1:$]`, where the new value
  reads the old one and the design, or `((a, x++) or (v, x--))[*1:$]`;
- an `or` inside a sequence, with a part on another clock and a local
  variable that tells its matches apart: `or` joins sequences of one clock
  only (IEEE 1800-2017, 16.13.1), and with the matches told apart that is
  not checked.

The test that a value is the one of a copy is written over the bits of the
value (IEEE 1800-2017, 11.4.5). A cover, or `first_match`, then decides on
as many conditions as the variable has bits, not on one for each value: a
cover of an implication with a variable of 6 bits is found in about a minute.

The copies are checked together, so the work grows with their number. An
assertion without a liveness form is proved in seconds with 256 copies. With
a liveness form the work grows much faster: 8 copies are proved in seconds,
16 may not finish.

### Recursive properties

A property can name itself in its body, at once or through other properties
(IEEE 1800-2017, 16.12.17). It holds when every unrolling of it holds, however
deep. So

```systemverilog
property stays(x);
  x and (1'b1 |=> stays(x));
endproperty
property holds_until(x, y);
  y or (x and (1'b1 |=> holds_until(x, y)));
endproperty
```

mean `always x` and `x until y`: what ends `holds_until` need not come.

The body cannot be put in the place of the name for ever. Instead the
property is made of *instances*, one for each tuple of arguments that the
unrolling meets: `stays(run)` is one instance, and two properties that name
each other with the same arguments are one instance that holds both bodies.
The monitor of an instance is the monitor of its body, built once. It begins
in the `start` step, and again in every step where an attempt reaches the
name: that step is fed back to the `start` of the body. An attempt that
begins in a step asks the same whichever attempt began it, so all of them
share the registers of the body. For `stays(run)` the result is the monitor
of `always run`, with its one register.

The standard asks that a property names itself only after a step in time,
that `not` and the strong operators are not applied to it, that its
declaration has no `disable iff`, and that an argument passed on is a formal
argument as it is or an expression without any of them. The frontend reports
a property that breaks one of these rules as an error.

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|=> stays(t <= 3'd4)` | proved | 2 |
| `launch \|=> stays(run)` | failed at cycle 5 | 2 |
| `launch \|=> holds_until(run, t == 3'd4)` | proved | 2 |
| `launch \|=> holds_until(run, t == 3'd6)` | failed at cycle 5 | 2 |

An instance can pass its arguments on in another order:

```systemverilog
property in_turn(x, y, z, stop);
  stop or (x and (1'b1 |=> in_turn(y, z, x, stop)));
endproperty
```

asks for `x`, then `y`, then `z`, then `x` again, until `stop`. An instance
stands for the declaration with each formal argument replaced by its actual
argument (IEEE 1800-2017, Annex F.4.1.1), at every depth of the unrolling
(Annex F.7). So there is one instance for each order of the arguments that
the unrolling meets, written inside one another until an order comes back:
three for `in_turn`. An argument that is passed on is a formal argument as it
is or names none of them, so the orders are finitely many.

The arguments that change places are values of one type, and an argument
that keeps its place can be anything. A typed formal argument keeps the cast
to its type around each use.

| Assertion | Result |
| --- | --- |
| `launch \|=> in_turn(t == 3'd1, t == 3'd2, t == 3'd3, t == 3'd4)` | proved |
| `launch \|=> in_turn(t == 3'd1, t == 3'd3, t == 3'd2, t == 3'd4)` | failed at cycle 2 |

Some uses need each attempt to be followed apart from the others: a
recursive property next to another property under `or`, on the right side of
`implies` or of `until`, after `#-#` or `#=#`, under `reject_on` or
`sync_reject_on`, with an abort operator in its body, or with a part on
another clock. There the monitor follows the open parts of the property, as
[class 7](#class-7-operators-with-a-property-on-each-side) does, and the
instance is one more place where an attempt can be: an attempt that reaches
the name is at the start of the body again. For example, in
`launch |=> (stays(run) or (1'b1 ##4 !run))` an attempt is in `stays` and in
the sequence at once: `stays(run)` fails in the step where the run ends, and
the sequence matches in that step.

An attempt may go round an instance for ever: that is how `stays(!run)`
holds when no `go` comes. In the negation of the property it is the other
way round, the attempt has to leave the instance. So a recursive property
next to a strong operator, as in `stays(!run) or s_eventually launch`, is
followed for one attempt like every property that a step cannot show to be
violated
([One attempt in an assumption and in a cover](#one-attempt-in-an-assumption-and-in-a-cover)
tells how). The same holds for an assumption, and for a `cover`: a hit is an
attempt that holds, so `cover property (stays(!run))` is hit by a loop
without a `go`, and `cover property (stays(run))` is unreachable, as every
run ends.

An abort operator in the body comes again in every round:

```systemverilog
property kept(x, stop);
  x and (1'b1 |=> accept_on (stop) kept(x, stop));
endproperty
```

Of two abort operators one inside the other, the outer one is read first
(IEEE 1800-2017, 16.12.14). So the one that comes again never ends anything
that the first one has not ended, and after the first round the name is the
same instance: `kept(x, stop)` means `x`, and from the next step on
`accept_on (stop) always x`.

A name is read by the clock in force where it is written, as its body put in
its place would be. A property that changes its clock in every round is made
of one instance for each clock. The step of `|=>` and of `#=#` before a name
is a tick of the clock in force when the body has no clock of its own, and
follows the rule for a part on another clock when it has one.

| Assertion | Result | Registers |
| --- | --- | --- |
| `launch \|=> (stays(run) or (1'b1 ##4 !run))` | proved | 10 |
| `launch \|=> (stays(run) or (1'b1 ##3 !run))` | failed at cycle 5 | 8 |
| `!run \|-> (stays(!run) or s_eventually launch)` | proved | 4 |
| `launch \|=> kept(run, t == 3'd0)` | proved | 3 |
| `launch \|=> kept(run, t == 3'd7)` | failed at cycle 5 | 3 |

These are `unsupported`, with the reason:

- a recursive property on the left side of `implies` or on a side of `iff`:
  it is under a negation there, which the standard does not allow for a
  recursive property, and "every unrolling holds" does not say what the
  negation means;
- a recursive property after `#-#` or `#=#` of a sequence whose matches have
  no upper bound on their length, around the instance or in its body: the
  property then has to find one of its steps without a bound on when, and
  what every unrolling says is no longer the largest solution;
- where each attempt is followed apart from the others, a recursive property
  that has `#-#` or `#=#` in its body before its name, on a clock that may
  stop: every round would have to find a tick of that clock;
- a `cover` of a recursive property, when what makes an attempt not vacuous
  is read through the name itself, as in
  `property p(x); x |=> p(x); endproperty`: the standard gives no rule for
  it. A proof of such an assertion is reported without its vacuity;
- a property whose arguments change places, when one of them is a constant,
  a sequence, a property or an event, when they are not of one type, when
  one is used in a clock or given on to another named sequence or property
  or to a `let`, when an operator is given to a wider formal argument, or
  when the operator around one widens it: the body is read once, and these
  uses are fixed by the arguments it was read with;
- a property whose arguments do not come back to an order they had within
  128 instances inside one another;
- two properties without local variables that name each other with
  arguments that change places, and one whose innermost name leaves out an
  argument that has a default value, when the arguments change from one
  round to the next;
- a `local input` argument whose value is computed from another argument
  that does not stand for the same in every instance, as in
  `p(y, x, n + x)`: the value is read once, with the arguments of one
  instance;
- a recursive property whose local variables do not come back to values
  they had within 128 instances inside one another, as an 8-bit count that
  never ends.

A recursive property can have [local variables](#local-variables). One that
it declares is new in each instance. The others tell the instances apart:
the values that its `local input` arguments begin with, and the values of
the variables of the property around it that its other arguments name. So
there is one instance for each tuple of those values (IEEE 1800-2017, Annex
F.7; D. Bustan and J. Havlicek, CAV 2006, section 3), written inside one
another until a tuple comes back or the property ends. A condition that the
values decide is decided where the instance is written (IEEE 1800-2017,
16.12.6 and 16.12.7), which ends a property that counts:

```systemverilog
property stays_for(local input int n);
  (n > 0) |-> (busy and nexttime stays_for(n - 1));
endproperty
```

`take |=> stays_for(3)` is `busy` in the three steps after `take`. An
argument that is no constant, as a count taken from a signal, takes one copy
for each of its values, as above: its `local input` argument has to be
narrow.

A property can name itself more than once in its body, each time with a
value of its own, as the recursive example of the standard does (IEEE
1800-2017, 16.12.17):

```systemverilog
property halves(local input logic [1:0] n);
  (n != 2'd0) |-> (ok and (1'b1 |=> (halves(n - 2'd1) and halves(n >> 1))));
endproperty
```

Each of the two begins the body again with its value, and both have to
hold. The arguments of such a name can be given by name, in any order
(16.8), and the name can stand in parentheses.

Local variables go together with arguments that change places:

```systemverilog
property in_turn(x, y, local input logic [1:0] n);
  (n != 2'd0) |-> (x and (1'b1 |=> in_turn(y, x, n - 2'd1)));
endproperty
```

`in_turn(a, b, 2'd3)` is `a`, then `b` one step later, then `a` again. A
`local input` argument begins with the value of its actual argument where
the instance stands (IEEE 1800-2017, 16.8.2), and a variable that the body
declares is new in each instance (16.10), whatever the order of the other
arguments is.

### Statements

| Statement | Meaning | Implementation |
| --- | --- | --- |
| `assert property` | The property holds from every step, on every trace that keeps the assumptions. | The monitor of the property detects a violation. The engine proves that its output is never 1: `proved`. If it is not so, the counterexample of the engine is the trace: `failed`. |
| `assume property` | Only the traces where the property holds from every step are looked at. | The same violation monitor. It is added to the model of every other property, with one register that remembers that an assumption was violated in an earlier step. A violation of an assertion, or a hit of a cover, counts only if no assumption was violated up to that step, that step included. The status is `assumed`. |
| `cover property` | Some trace that keeps the assumptions has a match of the sequence. For a property that is not a sequence: some attempt holds, and not vacuously. | The monitor of the sequence detects a match. A trace where its output is 1 is the hit: `covered`. A proof that it is never 1 gives `unreachable`. |
| `restrict property` | For a proof, the same as `assume property`: only the traces where the property holds are looked at (IEEE 1800, 16.14.4). A simulator does not check it. | Read as `assume property` is, with the same monitor. The status is `assumed`, and the result line shows the statement as an `assume`. |
| `cover sequence` | Some trace that keeps the assumptions has a match of the sequence (IEEE 1800, 16.14.3). A simulator counts every match; for a proof one match is the hit. | The same match monitor as `cover property` of a sequence. |

An action block is not run. `assert property (a |-> b) else $error("...");`,
a statement to run on success, and `$fatal` in either place are read as
`assert property (a |-> b);`. The assertion keeps its name and gets its result in
every case, and so do `assume`, `cover` and the immediate forms. A variable
that an action block writes, as `seen` in `assert property (a |-> b) else seen = 1;`,
keeps the value that the rest of the design gives it, also for the other
properties that read it. The run names each such variable in a warning.

The assumption `assume property (!(run && go))` keeps `go` at 0 during a run:

| Property | Alone | With the assumption |
| --- | --- | --- |
| `assert property (go \|=> run)` | failed at cycle 5 | proved |
| `cover property (run && go)` | covered at cycle 1 | unreachable |

`restrict property (!(run && go))` gives the results of the second column
too.
`cover sequence (launch ##1 run[*4] ##1 !run)` is covered at cycle 5, like
the first cover of the table below.

An `assume` with an obligation removes the infinite traces that leave it
unmet. It is used for the second part of the check of an obligation only:
safety assertions, and covers that a step shows, are checked without it. In
the two forms `s_eventually b` and `b1 |-> s_eventually b2` the obligation
goes into that check as it is. In every other form (the strong `until`
forms, a range `[M:$]`, a sequence under `s_eventually`, a strong sequence,
`s_eventually always`) the assumption is read in one property with each
checked obligation, as [one attempt](#one-attempt-in-an-assumption-and-in-a-cover)
says, at the ticks of the clock of the assumption. A
liveness assumption that reads `triggered` is `unsupported`.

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
matches, and that is not a hit. When every match of `s1` has one length and
the right side is a sequence, the monitor is the detector of `s1`, whose match
is the `start` of the detector of `s2`.

A cover of any other property counts the attempts that hold and are not
vacuous (IEEE 1800, 16.14.8). An attempt is not vacuous when the conditions
inside the property are met:

| Property | An attempt is not vacuous when |
| --- | --- |
| a sequence, `strong(s)`, `weak(s)` | always |
| `s \|-> p`, `s #-# p` | some match of `s` is followed, from its last step, by an attempt of `p` that is not vacuous |
| `s \|=> p`, `s #=# p` | the same, from the step after the match. A match of no step counts: `p` is then read from the first step. |
| `not p` | the attempt of `p` is not vacuous |
| `p1 and p2`, `p1 or p2`, `p1 iff p2` | the attempt of either side is not vacuous |
| `p1 implies p2` | `p1` holds, and the attempts of both sides are not vacuous |
| `if (c) p1 else p2`, `case` | the attempt of the branch that is taken is not vacuous. With no branch taken: never. |
| `nexttime p`, `s_nexttime p`, also with a count | the tick that is read comes, and the attempt of `p` is not vacuous there |
| `always p`, `s_always [M:N] p`, also with a range | the attempt of `p` is not vacuous in one of the steps that are read, and `p` holds from every step read before that one |
| `s_eventually p`, `eventually [M:N] p`, also with a range | the attempt of `p` is not vacuous in one of the steps that are read, and `p` does not hold from any step read before that one |
| `p1 until p2`, `p1 s_until p2` | the attempt of `p1` or of `p2` is not vacuous in some step, and from every step before it `p1` holds and `p2` does not |
| `p1 until_with p2`, `p1 s_until_with p2` | the same, for the attempt of `p1` only |
| `accept_on (c) p`, `reject_on (c) p`, and the `sync_` forms | the attempt of `p` is not vacuous on the trace as it goes on, and `c` does not come before `p` is decided, one way or the other (IEEE 1800-2017, F.5.3.3) |

A rule that reads a later tick, as for `nexttime`, a range that begins
after the first step, and `|=>`, also asks that this tick comes (IEEE
1800-2017, 16.14.8). On a clock that never stops it always does. On a clock
that may stop the tick is asked for with the strong form of the operator, so
an attempt that holds only because the clock has stopped is vacuous.

A part with a clock of its own is read at the ticks of that clock (IEEE
1800-2017, 16.13.2), and the rules count those ticks. After `|=>` the tick
that has to come is one of the clock that the right side begins on (16.16.1),
wherever that clock is written: `s |=> not (@(posedge c2) q)` asks for the
same tick as `s |=> @(posedge c2) (not q)`. A part that is not a
sequence, on a clock that may stop, also needs a first tick of that clock,
at or after the step where it is reached.

With the assumption `assume property (run |-> always !go)` the timer runs
once, so a clock with `iff run` has four ticks and then stops:

| Cover | Alone | With the assumption |
| --- | --- | --- |
| `@(posedge clk iff run) nexttime (t == 3'd4)` | covered at cycle 4 | covered at cycle 4 |
| `@(posedge clk iff run) nexttime (t == 3'd1)` | covered at cycle 6 | unreachable |
| `launch \|=> @(posedge clk iff run) always !go` | covered, with a loop | covered, with a loop |
| `(t == 3'd4) \|=> @(posedge clk iff run) always !go` | covered, with a loop | unreachable |

In the second row the attempt at the last tick of the run holds, as a weak
`nexttime` does when no tick comes, and it is vacuous. In the last row no
tick of the clock of the right side comes after the run.

When the right side begins on two clocks, as in
`s |=> (@(posedge c1) p) or (@(posedge c2) q)`, and one of them may stop, the
standard does not say which tick has to come: the cover, or the report of a
vacuous proof, is then `unsupported`. With clocks that never stop every such
tick comes, and nothing more is asked.

"The attempt holds and is not vacuous" is itself a property, built from the
cover by these rules. In a cover, a sequence written without `weak` or
`strong` is strong (IEEE 1800, 16.12.2), also inside a property under a
clock of its own. `and` and `or` of two parts that begin on different clocks
join two properties (16.13.2): each side is strong on its own, and a clock
written in front of the two goes on each side (Annex F.5.1.2). So
`a |-> ((@(posedge c1) p) or (@(posedge c2) q))` is covered by `p` at a tick
of `c1`, or by `q` at a tick of `c2`. The negation of that property is
checked like an assertion of
[class 7](#class-7-operators-with-a-property-on-each-side): a failure of the
negation is a hit of the cover.

- The step where the violation monitor reports is the step from which the
  attempt holds whatever comes next. With several matches of `s1` in
  `s1 |-> s2`, that is the step where the last possible match of `s1` has
  been followed.
- A property such as `always p`, a weak `until` or `weak(s)` of a sequence
  that can wait without a bound can hold by lasting for ever, which no step
  shows. Its cover is hit by a trace that ends in a loop
  ([one attempt in a cover](#one-attempt-in-an-assumption-and-in-a-cover)).

| Cover | Result | Registers |
| --- | --- | --- |
| `launch ##1 run[*4] ##1 !run` | covered at cycle 5 | 5 |
| `launch ##5 run` | unreachable | 5 |
| `launch ##[1:$] launch` | covered at cycle 5 | 2 |
| `!go throughout (run[*4])` | covered at cycle 4 | 3 |
| `launch \|=> run[*4]` | covered at cycle 4 | 4 |
| `launch \|=> !run` | unreachable | 1 |
| `(launch ##[1:2] run) \|-> (t <= 3'd2)` | covered at cycle 2 | 3 |
| `(launch ##[1:2] run) \|-> (t == 3'd2)` | unreachable: the match that ends after one step has `t` at 1 | 3 |
| `launch \|-> nexttime [4] (t == 3'd4)` | covered at cycle 4 | 4 |
| `launch \|-> always [1:4] run` | covered at cycle 4 | 4 |
| `not (launch \|=> run)` | unreachable: the implication holds on every attempt | 1 |
| `if (go) (nexttime run) else (nexttime !run)` | covered at cycle 1 | 2 |
| `run until !run` | unsupported | |
| `(launch \|=> run) until_with (t == 3'd4)` | unsupported | |
| `(launch \|=> run) implies (nexttime [4] (t == 3'd4))` | covered at cycle 4 | 5 |
| `accept_on (t == 3'd3) (launch \|=> run[*4])` | unreachable: the abort comes before the fourth step of the run | 8 |
| `always (launch \|=> run)` | unsupported | |
| `always (launch \|=> !run)` | unsupported | |
| `weak(launch ##[1:$] (t == 3'd5))` | unsupported | |
| `launch ##[1:$] (t == 3'd5)` | unreachable: without `weak`, the match has to be seen | 2 |

### Assertions in procedural code

A concurrent assertion can be a statement of an `always` block (IEEE 1800,
16.14.6). The block gives what the statement leaves out:

| Part | Rule |
| --- | --- |
| Clock | The one written in the assertion. Without one, the clock of the block: the edge in its event control, also `@(edge clk)`, whose signal no statement of the block reads. In a block that waits for a clocking block, as `always @(cb)`, the event of `cb`, whatever the block reads. It comes before `default clocking`. |
| Condition | The conditions of the `if` and `case` statements around the assertion. The assertion of `p` under the condition `c` is checked as `c \|-> p`, with `c` read as the block reads it when it runs: on the values of the tick, and on what the block has assigned before with a blocking assignment. A cover under `c` is hit by an attempt that begins at a tick where `c` is 1, and an assumption under `c` limits those attempts only. |
| Loop | A loop gives one attempt for each turn, with the value that the loop variable has in that turn. When the header of a `for` or `foreach` loop gives the turns by constants, each turn is an assertion of its own, and its name ends with that value: `a_next_3` and `a_next_4` below, `p_1_2` under two loops. The variable of a `for` loop can also be declared before the loop, in an unnamed block, as in `begin int i; for (i = 0; i < 4; i++) ... end`: no other process reaches such a variable (IEEE 1800-2017, 12.7.1 and 6.21). When the turns depend on a signal, and in a `while`, `do while`, `repeat` or `forever` loop, the statement is one assertion: at each tick it has one attempt for each turn that the loop reaches at that tick, and all of them must hold. A cover is hit by one of them. A loop without a turn gives no assertion. |
| Kept value | A `const'` cast, and a variable that the block declares as `automatic`, have for the whole attempt the value that they have when the block reaches the statement. Anything else is read as each tick of the attempt samples it. |

```systemverilog
default disable iff (rst);
always_ff @(posedge clk) begin
  if (launch) a_start: assert property (##1 run);
  if (go) a_go_bad: assert property (##1 run);
  case (t)
    3'd4: a_end: assert property (##1 !run);
    default: ;
  endcase
  for (int i = 3; i < 5; i++)
    if (t == i) a_next: assert property (##1 t == i + 1);
  if (run) c_in: cover property (go ##1 !run);
end
```

| Statement | Checked as | Result |
| --- | --- | --- |
| `a_start` | `launch \|-> ##1 run` | proved |
| `a_go_bad` | `go \|-> ##1 run` | failed at cycle 5 |
| `a_end` | `t == 3'd4 \|-> ##1 !run` | proved |
| `a_next_3` | `t == 3 \|-> ##1 t == 4` | proved |
| `a_next_4` | `t == 4 \|-> ##1 t == 5` | failed at cycle 5 |
| `c_in` | a match of `go ##1 !run` from a tick where `run` is 1 | covered at cycle 5 |

Written as module items on the same clock, `launch |-> ##1 run` and
`go |-> ##1 run` give the same two results as `a_start` and `a_go_bad`.

The standard reads the conditions when the block runs and the property from
the tick on (IEEE 1800-2017, 16.14.6). Both are the values just before the
clock edge, as long as the block itself has not changed what a condition
reads. Each run of the block that reaches the statement starts an attempt,
also a run at the edge of an asynchronous reset: that attempt begins at the
next tick of the clock. Often only the clock edges start one: the statement
is not reached at the other edge, as under the `else` of the reset test, or
the block reaches it at every tick of its clock and keeps no value of its run
for it. An attempt then begins at that tick in any case, on the same sampled
values, and the other one adds nothing.

A statement in the reset branch is reached at the edge of the reset. With one
clock in the proof, the reset has one value in a cycle: the next tick finds
it on, the block reaches the statement again, and that attempt is the same
one.

```systemverilog
always_ff @(posedge clk or posedge rst)
  if (rst) begin
    q <= 1'b0;
    a_reset: assert property (!q);
  end else q <= d;
```

`a_reset` is proved: it is tried at the ticks where `rst` is 1, where `q`
reads as 0. With another condition around the statement, what the block
reads at the edge is not a value of a cycle. The edge is then an event of its
own, as a second clock is: its attempt waits for the next tick, and the reset
can rise in the very step of a tick, which samples the values from before it.

A block on a list of signals and an edge, `always @(a or posedge clk)`, has
that edge as its clock. A statement that it reaches at every tick is tried
at every tick: a change of `a` between two ticks only adds an attempt at a
tick that has one.

When the block has changed what a condition reads, or when the turns of a
loop depend on a signal, the block is run statement by statement on the
values of the tick, up to the assertion (IEEE 1800-2017, 16.14.6.1): an `if`
or a `case` keeps the values of both sides, a blocking assignment changes
the value that the next statements read, and a nonblocking one changes
nothing that the block reads, also with a delay in it, as `q <= #1 n;`
(9.4.5). A loop is unrolled turn by turn until its
condition is 0 whatever the signals are, as in bounded model checking of
programs (E. Clarke, D. Kroening, F. Lerda, "A Tool for Checking ANSI-C
Programs", TACAS 2004), up to 4096 turns.

```systemverilog
always_ff @(posedge clk) begin q <= d; q2 <= q; end
always @(posedge clk) begin
  en = a & b;
  if (en) a_en: assert property (a && b);
  for (int i = 0; i < n; i++)
    a_bits: assert property (##1 q[i] == $past(d[i]));
  a_kept: assert property (##2 q2 == const'(d));
  a_late_bad: assert property (##2 q2 == d);
end
```

| Statement | Checked as | Result |
| --- | --- | --- |
| `a_en` | `a & b \|-> a && b` | proved |
| `a_bits`, with `n` of two bits | `0 < n \|-> ##1 q[0] == $past(d[0])`, and the same for turns 1 and 2 | proved |
| `a_kept` | two ticks later, `q2` is what `d` was at the tick of the attempt | proved |
| `a_late_bad` | two ticks later, `q2` is what `d` is then | failed at cycle 2 |

An assertion can name another clock than the one of its block. The block
then only says that an attempt is due: it begins at the first tick of the
clock of the assertion, from the run of the block on (IEEE 1800-2017,
16.14.6). One register keeps, until that tick, that the block has reached the
statement. Runs of the block with no such tick between them give one attempt.
In a block on two edges of which no clock can be inferred, the assertion
needs a clock of its own or a default one.

```systemverilog
always_ff @(posedge clk) q <= a;
always_ff @(posedge clk) if (a) begin
  a_low: assert property (@(negedge clk) q == 1);
  a_low_bad: assert property (@(negedge clk) a == 1);
end
```

`a_low` is proved: at the falling edge, `q` has what `a` was when the block
ran. `a_low_bad` fails: by then `a` can have changed.

`always assert property (a |-> b);` is the module item
`assert property (a |-> b);`.

A block without a clock, `always_comb`, `always_latch`, `always @*` or
`always @(a or b)`, runs when one of its signals gets another value, and once
at the start (IEEE 1800-2017, 9.2.2.2 and 9.4.2). An assertion in it has an
attempt for each run that reaches it, not one at each tick (16.14.6). The
signals get their new values at a clock edge, so the block runs in the time
step of that edge and the attempt begins at its tick. The attempt reads the
values that the tick samples, which are those before the edge. A `const'`
cast and the conditions around the statement read the values that the block
ran on, which are those after it (16.14.6.1). When the clock of the assertion
does not tick in that step, the attempt waits for its next tick.

```systemverilog
always_ff @(posedge clk) begin started <= 1; qa <= a; end
always @(a) begin
  a_moved: assert property (started |=> (qa ^ a));
  a_moved_bad: assert property (1'b1 |=> (qa ^ a));
end
```

`a_moved` is proved: an attempt begins where `a` changes, so one tick later
`qa`, the old value, differs from `a`. `a_moved_bad` fails at cycle 1: the
run at the start also begins an attempt, and `a` can keep its value after it.

The signals of `always @*` are all the names of its statement, those of the
assertion too (9.4.2.2). Those of `always_comb` and `always_latch` are what
the block reads (9.2.2.2.1), with the operands of a `const'` cast.

A `disable` of an assertion of a clocked block, written in the block itself,
takes the attempt that this run of the block began off the queue of the block,
and so the report of a deferred assertion. The other assertions keep theirs. A
`disable` of the outermost block of the procedure takes all of them off; one
of a block inside it takes none (IEEE 1800-2017, 16.14.6.4 and 16.4.4).

```systemverilog
always @(posedge clk) begin : whole
  a_off: assert property (ready);
  a_kept_bad: assert property (ready);
  if (!ready) disable a_off;
end
```

`a_off` is proved: every attempt that would fail is taken off. `a_kept_bad`
fails. A simple immediate assertion has nothing on a queue, so a `disable`
leaves its result as it is.

A concurrent assertion of a block is `unsupported`, with the reason, when:

- its block is an `always_comb` or `always_latch` and one of its assertions
  names a signal that the block reads nowhere else and that is in no `const'`
  cast: the standard does not say whether a change of that signal runs the
  block;
- its block is on a list of signals that leaves out one that the block reads;
- its block is on a list with an edge and a signal without one, and the
  assertion is under a condition, has a `const'` cast or is on another clock
  than that edge;
- its block has no clock and the assertion is in a function there, or under a
  condition that the block computes with a blocking assignment, or it reads
  an `automatic` variable, or it has a `const'` cast and a clock that does
  not tick in every step;
- its block has no clock and holds a checker instance whose assertions name a
  variable of the checker, or another signal that is not an argument of the
  instance: the standard does not say whether a change of it runs the block;
- its block is an `always @*` and another assertion or checker instance of
  the block names a signal that this assertion and the other statements of
  the block do not read;
- its block waits for a clocking block, and the assertion is under a condition
  or has a kept value, which the block reads after the event, between two steps
  (16.14.6.1), or the event has an `iff` beside the name of the clocking block;
- no clock is written in it, its block has two edges and no statement that
  reads the signal of one of them, and there is no default clocking;
- it reads, outside a `const'` cast, a variable that counts the turns of a
  loop around it and is not declared in the header of the loop;
- a loop around it is not known to end within 4096 turns;
- its block has a statement that cannot be followed, when it has to be, as an
  assignment to a value of more than 4096 bits, a blocking assignment with
  a delay in it, or a nonblocking assignment whose right side calls a
  function that writes a variable of the block;
- its block also reaches it when another edge than its clock wakes the
  block, as a statement in the reset branch or before the reset test of a
  block with an asynchronous reset, and it reads a `const'` cast or an
  `automatic` variable, or the signal of that edge is not a variable of one
  bit, or the block reaches it at every tick and it is on another clock than
  its block;
- a `const'` cast or an `automatic` variable is read inside a sampled value
  function such as `$past`, in an assertion on another clock than the one of
  its block, or a `const'` cast is in the disable condition;
- it is in a `final` block.

Outside procedural code a `const'` cast is the value at the time it is read,
where the rest of the property has the sampled one (IEEE 1800-2017, 16.5.1).
It is `unsupported` there unless its operand is a constant.

An `expect` statement stops the run: its procedure waits for the end of the
property. So does a `while`, `do while`, `repeat` or `forever` loop in a block
that models latches: the frontend does not build such a block.

#### In an initial block

A concurrent assertion of an `initial` block has one attempt, where one
outside has an attempt at each tick (IEEE 1800-2017, 16.12.11). The block
runs once, before the first clock edge, and the attempt begins at the first
tick of the clock (16.14.6). The conditions around the statement are read on
the start state.

```systemverilog
logic r = 1'b0;
always_ff @(posedge clk) r <= 1'b1;
initial begin
  i_once: assert property (!r);
  i_next: assert property (!r ##1 r);
  i_late_bad: assert property (##1 !r);
end
o_every_bad: assert property (!r);
```

| Statement | Result, without a reset window |
| --- | --- |
| `i_once` | proved |
| `i_next` | proved |
| `i_late_bad` | failed at cycle 1 |
| `o_every_bad` | failed at cycle 1: tried at every tick |

A reset window begins with the start state, so the attempt begins at the
first tick of the window, as an immediate assertion of an `initial` block is
checked in its first step. A failure there is reported at a reset cycle.
The clocks of the design tick together in the window, so no clock ticks
before the first tick of another one. A property with a liveness part is
`unsupported` in an `initial` block of a run with a reset window. So is an
assertion with a `const'` cast on a clock that does not tick in every step.
An `initial` block that waits, or that holds an assignment beside the
assertion, stops the run.

#### Inferred clock and disable condition

`$inferred_clock` and `$inferred_disable` are default values of arguments
(IEEE 1800-2017, 16.14.7). In a property or a sequence they stand for the
clock and for the `default disable iff` condition in force where it is
instantiated: `$inferred_disable` is 0 without such a declaration. For an
instance that is the whole property of a statement, the clock is the one of
the block, or else the default clocking. For an instance inside a property
it is the clock written around the instance. In a checker they are read
where the checker is instantiated (17.4): the default clocking and the
`default disable iff` condition in force there, or the clock of the procedure
that holds the instance. A checker inside another checker gets them through
its own arguments (17.3). The procedures, the default clocking and the
default disable condition of the checker read them as its assertions do.

```systemverilog
default clocking cb @(posedge clk); endclocking
default disable iff (clr);
property follows(s, e, ck = $inferred_clock, r = $inferred_disable);
  @ck disable iff (r) s |=> e;
endproperty
k_item: assert property (follows(d == 4'd3, q == 4'd3));
```

`k_item` is checked as
`@(posedge clk) disable iff (clr) d == 4'd3 |=> q == 4'd3`. Where no clock
is in force the assertion is `unsupported`.

### Immediate assertions

An immediate assertion is a statement of an `always` block. It has no clock
and no sequence of its own: the block says when it is checked.

| Statement | Meaning | Implementation |
| --- | --- | --- |
| `assert (c)`, `assume (c)`, `cover (c)`, also deferred: `assert #0 (c)`, `assert final (c)` | Each time the block runs and reaches the statement, `c` is 1. For a cover: some run of the block reaches the statement with `c` at 1. | The property `reached \|-> c` on the clock of the block. `reached` is the AND of the conditions that lead to the statement: those of the `if` and `case` statements around it. No register, except for `$past` and its like. |

- `always begin @(posedge clk); s1; s2; end` is read as
  `always @(posedge clk) begin s1; s2; end`: the statements run at each event
  (IEEE 1800-2017, 9.2.2.1 and 9.4.2). A block that waits a second time, or
  that has a statement in front of its wait, is not read.
- In a clocked block, as `always_ff @(posedge clk)`, the clock is the edge of
  the block, rising or falling, and the values are those that the edge
  samples. A second edge in the event control is an asynchronous reset: the
  clock is the signal that the block does not test. Only the clock edges are
  checked, not the run of the block at the reset edge itself. A condition
  `iff` of the event control is one more condition to reach the statement. It
  belongs to one of the two edges only (9.4.2.3), so with one an assertion that
  the block also reaches at the other edge is `unsupported`: in
  `always_ff @(posedge clk iff en or posedge rst)`, one in the `else` of the
  reset test is checked, and one before that test is not.
- A block on both edges, `@(edge clk)`, `@(clk)` or
  `@(posedge clk or negedge clk)`, and a block on two edges that tests neither
  signal, is checked at each of its edges. A block that reads the signal of
  its edge sees the value after the edge: `if (clk)` selects the rising one.
- In a block without a clock, as `always_comb` or `always @*`, the statement
  is checked in every step, on the values of the step. What the signals do
  between two steps is not looked at. A deferred assertion written as a
  module item is such a block.
- A block on a list of signals, `always @(a or b)`, is checked in the first
  step and in each step where one of them has another value than in the step
  before (IEEE 1800-2017, 9.4.2).
- The statement reads a variable that its block assigns as the block has left
  it by then. The block is run statement by statement up to the assertion, as
  for a [concurrent one](#assertions-in-procedural-code), also through the
  functions that it calls. A variable of a clocked block begins with the value
  that the edge samples.
- `$past`, `$rose`, `$fell`, `$stable`, `$changed` and `$sampled` read the
  values that the clock of the block samples at its ticks (16.9.3), also of a
  variable that the block has assigned by then.
- In a loop there is one result for each turn, or one for all of them, by the
  rules for a concurrent assertion.
- In the action block of another immediate assertion the statement is reached
  when that one fails, after `else`, or when it holds.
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

Here `a` is a bit, `n` has two bits, and `d` and `sum` have four:

```systemverilog
always_ff @(posedge clk) begin
  sum = d;
  i_first: assert (sum == d);
  if (a) sum = sum + 4'd1;
  i_then: assert (sum == d + 4'(a));
  i_then_bad: assert (sum == d);
  if ($rose(a)) i_rose: assert (a);
  for (int i = 0; i < n; i++) begin
    i_turns: assert (i < 3);
    i_turns_bad: assert (d[i]);
    c_turns: cover (i == 2 && d[i]);
  end
  o_outer_bad: assert (a) else i_inner: assert (sum == d);
end
```

| Statement | Result |
| --- | --- |
| `i_first`, `i_then`, `i_rose`, `i_turns`, `i_inner` | proved |
| `i_then_bad` | failed at cycle 0: `a` can be 1 |
| `i_turns_bad` | failed at cycle 0: one of the turns fails |
| `c_turns` | covered at cycle 0 |
| `o_outer_bad` | failed at cycle 0 |

An immediate assertion is `unsupported`, with the reason, when its values or
its clock cannot be told from the block:

- In a block without a clock, it reads a variable that the block has not
  assigned by then and assigns later, or one that it assigns with a
  nonblocking assignment.
- The block has to be run up to it, and a statement of the block cannot be
  followed, as for a concurrent assertion, or the block is an `initial` one.
- It is inside a `fork`, in the action block of a concurrent assertion, or in
  a loop that is not known to end within 4096 turns.
- Its condition, or a condition that leads to it, uses `++` or `--`.
- It has a sampled value function such as `$past`, and its block has no clock
  or more than one, the function names another clock than the one of the block,
  or it stands in a function that the assertion calls.
- Its block runs on a list of signals that leaves out one that the assertion or
  a condition around it reads, has an `iff`, or has an edge too.
- Its block runs on the edges of two signals and tests both, or it has a delay
  or no event control.

An immediate assertion of a function has no block of its own. It is checked
for each statement of a block that calls the function, with the arguments of
that call: one property for each such statement. The first one has the label
as its name, the next ones `label_1`, `label_2` and so on, in the order of
the source, and each is reported at the line of its statement. It is reached
when the block reaches the statement and the call reaches the assertion. A
call on the right of `&&`, `||` or `->`, or in a branch of `?:`, counts only
where the operator evaluates that side. When the statement calls the function
more than once, the assertion must hold in each call that is reached, and a
cover is hit by any of them.

```systemverilog
function automatic logic [2:0] step(input logic [2:0] v);
  f_range: assert (v <= 3'd4);
  f_idle: assert (v != 3'd0);
  return v + 3'd1;
endfunction
logic [2:0] one, two;
always_ff @(posedge clk) begin
  if (run) one <= step(t);
  if (!rst && go) two <= step(t);
end
```

| Statement | Calling statement | Result |
| --- | --- | --- |
| `f_range` | `if (run) one <= step(t);` | proved |
| `f_idle` | the same | proved |
| `f_range_1` | `if (!rst && go) two <= step(t);` | proved |
| `f_idle_1` | the same | failed at cycle 0 |

The calls that are followed are those of a statement of a block: on the
right side of an assignment, as a statement, and in the condition of an `if`,
of a `case` or of another immediate assertion. The limits of an immediate
assertion above hold for the calling statement, and those of a
[function call](#class-1-atoms) for the function. An assertion of a function
that is only called from a continuous assignment or from a property, or of a
function or task that is not called, is left out with a warning. A task
without a statement that waits returns in the time step of its call (IEEE
1800-2017, 13.3): its statements run where it is called, as those of a
function. A call of a task that waits, or of one with an output argument,
stops the run.

An `initial` block runs once, before the first clock edge. Its immediate
assertions are checked in the first step of the proof, on the start state:
the initial values of the registers, any value for a register that has none,
and any value of the inputs. The conditions around the statement are read in
that step too. In a loop whose turns are given by constants, as
`for (int i = 0; i < 4; i++)`, the statement is checked once for each turn,
with the variable of the header as the constant of that turn.

```systemverilog
logic r = 1'b0;
always_ff @(posedge clk) r <= 1'b1;
initial begin
  s_ok: assert (r == 1'b0);
  s_bad: assert (go == 1'b0);
  if (go) s_cond: assert (!r);
  s_never: cover (r);
end
```

| Statement | Result, without a reset window |
| --- | --- |
| `s_ok` | proved |
| `s_bad` | failed at cycle 0: `go` is an input |
| `s_cond` | proved |
| `s_never` | unreachable |

A reset window begins with the start state: the block runs in its first
step (9.2.1), where the reset is active. A register with an asynchronous
reset shows its reset value there, one with an initial value shows it, and
any other register has any value. The other properties are not checked in
the window; this one is, and a failure is reported at a reset cycle:

```systemverilog
logic s, t;
always_ff @(negedge rst_n or posedge clk) if (!rst_n) s <= 1'b0; else s <= d;
always_ff @(posedge clk) if (!rst_n) t <= 1'b0; else t <= d;
initial w_async: assert (!s);
initial w_sync_bad: assert (!t);
```

| Statement | Result, with `rst_n` as the reset |
| --- | --- |
| `w_async` | proved |
| `w_sync_bad` | failed at reset cycle 0: the reset acts at the first clock edge |

An assertion of an `initial`
block whose condition is a constant, as `initial assert (WIDTH > 0);`, is
decided when the design is loaded. One that holds gets no result. One that
fails is a property that fails at cycle 0, and the other properties are
checked as usual; an equivalence check, which keeps no assertions, stops on
it.

An assertion action control task in an `initial` block, as
`initial $assertpassoff;` or `initial $assertcontrol(9);`, changes which
action blocks run and no result of a check (IEEE 1800-2017, 20.12): it is
passed over, with a warning. A task that switches the checks themselves, as
`$assertoff`, `$assertkill` or `$asserton`, is not supported: the design is
not loaded.

An assertion of a `final` block is checked when a simulation ends. No step of
a proof is that moment: the result is `unsupported`, with that reason.

### Checkers

A checker instance is built inside the module that holds it, like a generate
block of that module (IEEE 1800, clause 17):

| Part of the checker | In the model |
| --- | --- |
| An argument | Put in the place of the port, as for a named property: a signal, an expression, a sequence, a property or a clocking event. |
| A variable that an `always_ff` procedure assigns | A register of the module, with its initial value if it has one. A variable of two-state bits without one starts at 0 (IEEE 1800-2017, 6.8). |
| `s.triggered` in an `always_ff` procedure on one edge of a clock, for a named sequence `s` | The end point of `s` at the tick that the procedure waits for: a procedure of a checker runs after the sequences of the time step were evaluated (IEEE 1800-2017, 17.7.3 and 16.13.6). `done <= s.triggered` gives `done` the value 1 in the step after a match of `s` ends. A sequence without a clock of its own has the clock of the procedure. An immediate assertion of such a procedure reads the end point in the same way. |
| A variable or an output that the action blocks of an `assert property` statement assign with constants | A register on the clock of the assertion, when the property is one Boolean on one edge of a clock without a disable condition. It takes the constant of the pass statements after a tick where the Boolean holds and the one of the fail statements after a tick where it does not, and keeps its value where the statements that run do not assign it (IEEE 1800-2017, 16.14.1 and 17.7.1). The action blocks can also write messages. |
| A variable with `assign` or `always_comb` | Logic of the module. |
| A variable that an `always_latch` procedure assigns | A latch of the module (IEEE 1800-2017, 9.2.2.3 and 17.5). |
| A `rand` variable, a *free variable* | An input of the proof, like a free signal: any value in every step, within what the assumptions allow (IEEE 1800-2017, 17.7). |
| A `rand const` variable | A free variable with one more assumption: it keeps its value from each step to the next. Its line in the results is named after the variable, with `_constant`. With an initial value it is that constant. |
| A `rand` variable with an initial value that nothing assigns | A free variable with one more assumption: it has the value in the first step (IEEE 1800-2017, 17.7 and Annex F.3.4.6). Its line is named after the variable, with `_initial_value`. |
| An output port | A variable of the checker, with the initial value written at the port. It drives the signal connected to it, as a continuous assignment does (IEEE 1800-2017, 17.2 and 17.3). A signal of another width takes the low bits, or is filled with zeros, or with the sign bit of a signed port (10.7). |
| Assertions, `default clocking`, `default disable iff`, functions, `let`, a checker instance inside | As in a module. |
| An array of instances, as `ck u [1:0] (clk, x);` | One checker for each index, with its own results. A connection of the size of the port goes whole to each of them. A larger one is cut into parts, the lowest bits for the right hand index: `u[1]` gets `x[1]` and `u[0]` gets `x[0]`. An unpacked array gives one element to each, left index to left index. These are the rules for arrays of modules (IEEE 1800-2017, 23.3.3.5 and 28.3.6); that they hold for checkers is a reading of 17.3, which refers to modules for the connections. |

The name of a property of a checker is the path of the instance and the
label: `timer_u_chk_a_start` for `a_start` in the instance `u_chk` of the
module `timer`. In an array the index comes after the instance:
`timer_u_chk_1_a_start` for `u_chk[1]`.

```systemverilog
checker follows(logic start, logic busy, event clock, logic off);
  default clocking @clock; endclocking
  default disable iff off;
  logic [2:0] count = 3'd0;
  rand bit pick;
  always_ff @clock count <= busy ? count + 3'd1 : 3'd0;
  a_start: assert property (start |=> busy);
  a_count: assert property (count <= 3'd4);
  a_count_bad: assert property (count <= 3'd3);
  c_pick: cover property (pick ##1 !busy);
  a_pick_bad: assert property (pick |=> busy);
endchecker
```

With the instance `follows u_chk(launch, run, posedge clk, rst);` in the
timer:

| Statement | Result |
| --- | --- |
| `a_start` | proved |
| `a_count` | proved |
| `a_count_bad` | failed at cycle 5 |
| `c_pick` | covered at cycle 1 |
| `a_pick_bad` | failed at cycle 1 |

`count` is a register: it counts the steps of a run and reaches 4 in the step
after the last one. `pick` is free: the cover and the last assertion choose
it at 1 in a step that no run follows.

An assumption limits a free variable, a constant one keeps its value, and an
output is read in the module:

```systemverilog
checker window(logic start, logic busy, event clock,
               output logic [2:0] runs = 3'd0);
  default clocking @clock; endclocking
  rand const bit [2:0] k;
  rand bit pick;
  always_ff @clock if (start) runs <= runs + 3'd1;
  m_pick: assume property (pick |-> start);
  a_pick: assert property (pick |=> busy);
  a_same: assert property (##1 k == $past(k));
  c_k: cover property (k == 3'd5 ##1 k == 3'd5);
  c_k_bad: cover property (k == 3'd5 ##1 k == 3'd4);
endchecker
```

With `logic [2:0] n;` and the instance
`window u_win(launch, run, posedge clk, n);` in the timer, and the assertion
`a_n: assert property (launch |=> n == $past(n) + 3'd1);` in the timer itself:

| Statement | Result |
| --- | --- |
| `m_pick` | assumed |
| `a_pick` | proved: `pick` is 1 only in a step with a launch |
| `a_same` | proved |
| `c_k` | covered at cycle 1 |
| `c_k_bad` | unreachable |
| `a_n` | proved: `n` is the output `runs` |
| `timer_u_win_k_constant` | assumed |

A register of a checker takes the end point of a sequence, and an output
tells the design what an assertion found:

```systemverilog
checker ended(logic launch, logic [2:0] t, event clock,
              output logic done = 1'b0, output bit last);
  default clocking at_clock @clock; endclocking
  sequence whole; launch ##4 (t == 3'd4); endsequence
  always_ff @clock done <= whole.triggered;
  a_last: assert property (t != 3'd4) last = 1'b0; else last = 1'b1;
endchecker
```

With `logic d, l;` and the instance `ended u_end(launch, t, posedge clk, d, l);`
in the timer, and three statements in the timer itself:

| Statement | Result |
| --- | --- |
| `timer_u_end_a_last` | failed at cycle 4: `t` is 4 there |
| `a_done: assert property (d \|-> t == 3'd0)` | proved: `d` is 1 in the step after a run ends |
| `a_both: assert property (!(d ^ l))` | proved: `l` is 1 in the step after `a_last` fails |
| `c_done: cover property (d)` | covered at cycle 5 |

The sequence is followed by a match detector, as for `triggered` in a
property, and no line of the results stands for the read. When the end point
cannot be given, the signal that stands for it is a free input: the run names
it, with a line that is `unsupported` and the reason, and a failing trace
says that it may not be valid. This is so in a model of several clocks and
for a sequence that reads a value of the next tick of the global clock. In a
design on one clock, a property on a second clock is checked in the model of
several clocks, with the end point free, and a property on the first clock
keeps the result that it has with the end point defined.

#### A checker instance inside a procedure

What a checker instance holds exists in every step, inside a procedure as
outside one: its variables, its procedures, its outputs and the assertions
written inside its procedures. An assertion that the checker holds outside
its own procedures is as if it stood where the instance stands (IEEE
1800-2017, 17.3). It is tried each time the procedure reaches the instance:
under the conditions around the instance, with the values that the procedure
has there, once for each turn of a loop, and once in an `initial` block. The
rules are those of an
[assertion in procedural code](#assertions-in-procedural-code). An
argument whose default value is `$inferred_clock` is the clock of the
procedure (IEEE 1800-2017, 17.4). In a block without a clock, as
`always_comb`, the block runs when a signal that it reads changes: an
argument of the instance has to be read by another statement of the block
too.

```systemverilog
checker ends(logic busy, event clock);
  a_idle: assert property (@clock !busy);
  c_busy: cover property (@clock busy);
endchecker
```

In the timer, with one instance outside a procedure and one inside:

```systemverilog
ends u_all(run, posedge clk);
always_ff @(posedge clk) begin
  if (t == 3'd0) begin
    ends u_idle(run, posedge clk);
  end
end
```

| Statement | Result |
| --- | --- |
| `timer_u_all_a_idle` | failed at cycle 1 |
| `timer_u_all_c_busy` | covered at cycle 1 |
| `timer_u_idle_a_idle` | proved: tried only in a step with `t` at 0 |
| `timer_u_idle_c_busy` | unreachable |

Some parts of a checker have no such meaning in the model. These stop the
run, with the reason:

- an output port that an action block assigns in another way than the one
  of the table: with a value that is not a constant, in an `assume` or a
  `cover` statement, in an immediate assertion, with a disable condition, on
  a property that is more than one Boolean or on a clock that is not one
  edge, in a statement under a condition, beside another assignment of
  the same output, or in a design that calls an assertion control task such
  as `$assertpassoff`, which can stop the statements (IEEE 1800-2017,
  20.12). An action block runs in a simulation only;
- `s.triggered` in an `always_comb` procedure or in a continuous assignment:
  the end of the time step clears an end point without an event, so such
  logic would keep it (IEEE 1800-2017, 17.9). The same holds in a procedure
  with more than one event or with a condition on its edge;
- an output port connected to what is not a packed variable or net, or
  one element of an array of instances connected to a part of another width;
- a `rand const` variable that is not a packed value, or one with an initial
  value that is not a constant;
- an initial value at an output port that an `always_latch` procedure assigns;
- a clock or a latch enable that a checker makes, for what is outside of its
  registers: it changes after the registers of the design (17.7.3), and the
  model has it change with them. A clock that a latch of a checker makes stops
  the run everywhere;
- a signal that a checker computes from registers of the design, where the
  design reads it later than the edge of the clock input in the same time
  step: in a register or a memory on a clock that the design makes, in a
  latch, or as an asynchronous reset. It still has its value from before
  there (17.7.3 and 4.5), and the model would give the new one. A register on
  the clock input can read it, and so can a property;
- a latch whose enable can change later in a clock period than its data, or
  twice. The latch would close on data of another part of the period than the
  one that the model has. So an enable from the falling edge of the clock or
  from an input does not go with data from the rising edge. The clock itself,
  `clk` or `!clk`, also with a condition as in `clk && en`, can be an enable;
- an `always_latch` procedure that reads a variable that it assigns, as
  `if (en) q = !q;`. A branch that keeps the value, as `q = a ? d : q`, can be
  used;
- an `always_ff` procedure that reads a variable of its own event control
  where the event does not tell its value: a variable of the `iff` condition,
  another bit of the vector that holds the clock, a reset tested at the other
  level than the one of its edge. Such a read is of the current value (17.5),
  and the model has the sampled one. Where the event tells the value, the
  model uses it: in a block on `@(posedge clk)` the clock is 1, and in one on
  `@(posedge (clk & en))` both are. A block on a clock and one more edge can
  read the signal of that edge anywhere, as `local_sig <= rst` in the example
  of 17.5, where the register gets a constant while that signal is active;
- an `always_ff` procedure that assigns a variable of its own event control,
  as a register that its own output clears;
- a path into an instance of an array, as `u[0].q`: no name reaches into a
  checker (23.6);
- an array of checker instances with a connection that is neither of the size
  of the port nor of that size for each instance, with an unpacked array that
  is not named whole or has the size of one dimension of the instances only, or
  with an output that several instances would drive;
- a covergroup.

These are `unsupported`:

- an assertion of a checker instance inside a procedure, where an assertion
  written at the place of the instance is unsupported;
- an assertion written inside a procedure of a checker, when it names as
  its own clock an argument whose default value is `$inferred_clock` and the
  instance is inside a procedure;
- a procedure of a checker on such an argument, when the procedure that
  holds the instance waits for more than one event: the run stops;
- an assertion of a `final` block.

### Vacuity

An implication holds when its left side never matches, and so does an
immediate assertion that is never reached. Such a proof says nothing about the
right side. So for every proved `assert` with an implication or an `if`
inside, or an immediate assertion under a condition, a second check asks
whether some attempt is more than vacuous, on a trace that keeps the
assumptions:

| Answer | Result |
| --- | --- |
| One is. | `proved (k = n)` |
| None is, and the property is an implication with a sequence on the right. | `proved (k = n), vacuously: the left side of the implication never matches`. For an immediate assertion: `... the assertion is never reached`. |
| None is, in any other property. | ``proved (k = n), vacuously: no attempt meets the conditions inside the property (left sides of implications, `if` conditions)`` |
| Not decided within the bound of the engine, or within the count of solver queries that `pdr` gives this check (`--vacuity-query-limit`). | `proved (k = n): vacuity not decided`, with the reason. |

For an implication with a sequence on the right, the second check is a cover
of the left side, read by the match detector that the implication already
has. For the other properties, "the attempt is not vacuous" is built by the
rules of the table under [Statements](#statements), and the check is a cover of it:
`a |-> (b |-> c)` is checked for a match of `a` with `b` at its end, and
`always (a |-> b)` for a step with `a`. The verdict is `proved` in every case,
and the exit code is the same. An assumption is not checked.

The second check is a search for a step. When what makes an attempt not
vacuous can hold by lasting for ever, no step shows it: the check is not run
and the result is the plain `proved`. A part under a clock of its own is
read at the ticks of that clock, by the same rules. On a clock that may
stop, an attempt of `a |=> b` whose left side matches at the last tick is
vacuous as well: the tick that `|=>` reads never comes.

A proved `assert` with a `disable iff` condition, an implication or not, holds
for no better reason when that condition is true in every step. A check of the
same kind asks whether the property is ever enabled. When it is not, the result
is `proved (k = n), vacuously: the property is always disabled, so nothing was
checked`. Assertions that share a disable condition share this check.

| Assertion | Result | Registers |
| --- | --- | --- |
| `(t == 3'd4) \|=> !run` | proved | 1 |
| `(t == 3'd5) \|=> !run` | proved, vacuously: the left side of the implication never matches | 1 |
| `launch \|=> ((t == 3'd1) \|=> (t == 3'd2))` | proved | 2 |
| `launch \|=> ((t == 3'd5) \|-> go)` | proved, vacuously: no attempt meets the conditions inside the property | 1 |
| `((t == 3'd5) \|-> go) and ((t == 3'd6) \|-> go)` | proved, vacuously: no attempt meets the conditions inside the property | 0 |
| `((t == 3'd5) \|-> go) and (launch \|=> run)` | proved: one side is enough | 1 |
| `if (t == 3'd7) go` | proved, vacuously: no attempt meets the conditions inside the property | 0 |
| `always ((t == 3'd6) \|-> go)` | proved, vacuously: no attempt meets the conditions inside the property | 1 |
| `accept_on (run) (run \|=> go)` | proved, vacuously: no attempt meets the conditions inside the property (the abort comes with every match of the left side) | 0 |
| `accept_on (t == 3'd6) (launch \|=> run)` | proved | 1 |

## Class 7: Operators with a property on each side

The monitors of the classes before follow a property operator by operator:
each operator has its piece, and the failure of one piece is the failure of
the whole. The forms of this class do not work that way. `p1 or p2` fails
only when both sides have failed, which may be in different steps. `not p`
fails where `p` succeeds. For these forms one monitor follows what an attempt
still asks, as a whole. It reports the violations that a step shows. Where
an attempt can also be violated by waiting for ever, one attempt is followed
instead, and its violation is a loop
([An attempt that waits for ever](#an-attempt-that-waits-for-ever)).

| Form | Meaning |
| --- | --- |
| `p1 or p2` | `p1` holds from the `start` step, or `p2` does. |
| `p1 implies p2` | Same as `(not p1) or p2`. |
| `p1 iff p2` | Same as `(p1 implies p2) and (p2 implies p1)`: both hold from the `start` step, or neither does. |
| `not p` | `p` does not hold from the `start` step. `not` turns each form into its dual: a weak form into a strong one, `always` into `s_eventually`, `\|->` into `#-#`. So `not (always b)` is `s_eventually !b`, and `not (a \|=> b)` is `a #=# !b`. |
| `s #-# p`, `s #=# p` | Same as `not (s \|-> not p)` and `not (s \|=> not p)`: `s` has a match that begins in the `start` step, and `p` holds from the last step of that match. With `#=#`, from the step after it. |
| `p1 until p2`, `p1 until_with p2`, `p1 s_until p2`, `p1 s_until_with p2` | The forms of classes 2, 3 and 5 with any property on the right: `p1` holds from every step, from the `start` step on, that comes before the first step from which `p2` holds. With `_with`, from that step too. The strong forms add that there is such a step. |
| `eventually [M:N] p`, `s_eventually [M:N] p` | `p` holds from one of the steps `M` to `N` after the `start` step. |
| `accept_on (c) p`, `reject_on (c) p` and their `sync_` forms, around any of these | As in [class 6](#abort-operators). |

`p`, `p1` and `p2` are properties of the classes before, or of this table.
`always`, `nexttime`, `and`, `if`, `case` and the implications keep their
meaning around them.

### What an attempt still asks

The monitor is built in five steps.

1. **Negation goes inward.** Each `not` is moved to the operands of its
   operator, which is replaced by its dual, until `not` stands on Booleans
   and on sequences only.
2. **Open parts.** In a given step an attempt is following some *open parts*:
   a sequence that is being matched, with the places that its match can be
   at; a ranged form, with the number of steps gone; an `always` or an `until`
   that goes on. What the attempt still asks is a list of *alternatives* over
   them. Every alternative must be met, and an alternative is met by any one
   of its parts.
3. **One step.** Each open part reads the Booleans of the step. It is then
   met, or failed, or replaced by the parts that follow it. A met part removes
   its alternative. A failed part leaves its alternative. An alternative with
   no part left can no longer be met: that step is the violation.
4. **Registers.** The alternatives that an attempt can reach are found before
   the proof, by following the property from its `start` over every
   combination of values of its Booleans. Each one gets a register. As in
   every monitor it is shared by all attempts: it is 1 when some attempt asks
   for that alternative.
5. **Nothing owed.** A part *owes* when waiting on it for ever is a failure: a
   strong sequence whose match has not come, `s_eventually`, a strong `until`.
   A part that is a success when it goes on for ever owes nothing: `always`, a
   weak `until`, a weak sequence that can wait. A property with no part that
   owes is a safety property: every failure of it shows in a step, and the
   registers above are its whole monitor. A property with a part that owes
   is followed as the next section says.

For example, `(a |=> b) or (nexttime c)`. After a `start` step where `a` is 1,
the attempt has one alternative with two parts: `b` in this step, or `c` in
this step. It is a violation when both are 0. After a `start` step where `a`
is 0 it has no alternative: it is a success. The monitor has one register.

On a clock that may stop ([Clock and disable](#clock-and-disable)), an
alternative that would be a failure if the trace ended there also asks for a
tick, as the strong forms of class 5 do.

### An attempt that waits for ever

A violation by waiting for ever shows in no step. The registers above cannot
tell it either: they are shared, so "some attempt owes for ever" looks the
same as "attempts owe again and again, each for a while". For a property with
a part that owes, the monitor follows one attempt alone, and the proof looks
for that attempt.

1. **The violation is followed.** The property is negated, and negation goes
   inward as before. An attempt of the negated property holds when its open
   parts can go on for ever in the right way. That is the violation of the
   property itself.
2. **One attempt.** A free variable of the model picks the step where the
   followed attempt begins, once in a trace. Each open part has a register:
   it is 1 when the followed attempt is at that part.
3. **A choice is free.** Where the attempt goes on by any one of several
   parts, free variables pick that part. Where it goes on by all of them,
   all their registers are set. A part that fails ends the try: this choice
   of attempt and of parts shows no violation.
4. **What must be left.** A part of the negated property must be left when
   staying on it for ever is not a way to hold: a strong sequence,
   `s_eventually`, a strong `until`. Each such part has a second register.
   The parts that must be left are followed as a group until none of them is
   open any more. The group is then filled again with the parts of that kind
   that the attempt is at.
5. **The obligation.** The trigger is the beginning of the followed attempt.
   The target is the end of the try. The obligation is also met when the
   group stays filled from some step on: some part is then never left. So
   the property is violated on a trace where the attempt begins, the try
   never ends, and the group is emptied again and again. The second part of
   the check finds such a trace as a loop.

For example, `not (always !run)`. The negated property is `always !run`,
which has one open part and nothing that must be left. The assertion fails on
a trace where an attempt begins and `run` stays at 0 for ever. In
`launch |-> s_eventually (run ##[1:2] !run)` the negated property asks, from
a launch on, that no match begins in any step: every match under way must
fail, and none of them can stay open for ever.

The free variables are not inputs of the design, and a trace does not list
them. This monitor reports nothing in a step: its failure always comes with a
loop, also when a single step would be enough to show it. The automaton is
used as it is built: no two parts are joined, and whether a part must be left
follows from its operator alone.

**Clocks.** On a clock that may stop, and with parts on several clocks, the
registers of this monitor move in every step of the model, and each part
moves only at the ticks of its own clock. The standard gives a clock its
meaning that way: the property is rewritten into one without a clock, where
each part first waits for a tick of its clock (IEEE 1800-2017, Annex F.5.1).
A part that waits for a tick stays open. A weak part may stay there for
ever. A strong part, and a part under `not`, must be left. For example,
`@(posedge clk iff go) launch |-> s_eventually (run ##1 !run)` fails on a
trace where no `go` comes after the launch: no later step is read, and the
match cannot begin in the step of the launch.

### One attempt in an assumption and in a cover

**In an assumption.** A liveness assumption outside the two forms that the
[statements](#statements) name is not checked on its own. For each
obligation that is checked, one property is formed: "if every attempt of
every such assumption holds, the obligation is met". It begins once, in the
first checked step, and it is followed as the steps above say: the trace
that violates it keeps the assumptions and leaves the obligation unmet.

For example, with `assume property (s_eventually always !go)`, the assertion
`s_eventually (!run ##1 !run)` is proved: once `go` stays low, the run under
way ends and the timer stays idle. Without the assumption it fails, on a
loop with a `go` at the end of every run. Each checked obligation gets its
own property. An assumption that takes more registers than one attempt is
followed with is left out of that check, and a failure then says so.

An assumption on a clock begins an attempt at each tick of that clock, in a
design with several clocks and on a clock with a condition too. For example,
`assume property (@(posedge clk iff !run) go |=> s_eventually !go)` reads
the steps without a run only: after a launch, some later step without a run
has no `go`. With it `s_eventually (!run ##1 !run)` is proved as well.

**In a cover.** A property that can hold by lasting for ever, such as
`always p` or a weak `until`, is hit by a trace without an end. A free
variable picks the step where one attempt begins, and the attempt is then
followed like the attempts of an assertion. The hit is the trace on which it
begins and never fails. A side of an `and` that a step can show, such as
what makes the attempt not vacuous, must be seen on that trace too. For
example, `cover property (always (launch |=> run))` is covered by a loop
with a launch, and `cover property (always (launch |=> !run))` is
unreachable: it holds only where no launch comes, and such an attempt is
vacuous. A property that is not a safety property, such as
`(always p) or (s_eventually q)`, has its negation followed as above. On a
clock that may stop, the attempt goes on at the ticks of that clock, and
when the clock stops for good what is left of it holds if it is weak.

### What is not followed

In these uses the property is `unsupported`, and the reason names the form.
The strong forms of [class 5](#class-5-strong-forms) have their own
obligation and are checked as that class says.

- In an `assume` that reads the end point of a sequence.
- Where telling the vacuity of a proof would take a cover of a property
  that can hold by lasting for ever, the proof is reported without it.
- On the falling edge of the design clock, in a property that is read one
  step late for another of its clocks
  ([Several clocks](#several-clocks)).

A property of this class that no attempt can violate by waiting for ever is
followed with a part on another clock too
([Several clocks](#several-clocks)), one step of the model at a time: each
part waits for the ticks of its own clock.

### Examples

| Assertion | Result | Registers |
| --- | --- | --- |
| `(go \|=> run) or (nexttime (t == 3'd0))` | proved | 1 |
| `(go \|=> run) or (nexttime go)` | failed at cycle 5 | 1 |
| `(always [1:4] run) implies launch` | proved | 4 |
| `(always [1:3] run) implies launch` | failed at cycle 4 | 3 |
| `(nexttime run) iff (launch \|\| (run && t != 3'd4))` | proved | 2 |
| `(launch \|=> run) iff (go \|=> run)` | failed at cycle 5 | 6 |
| `launch \|-> not (nexttime [5] run)` | proved | 5 |
| `launch \|-> not (nexttime [4] run)` | failed at cycle 4 | 4 |
| `not (always run)` | proved | 2 |
| `not (always !run)` | failed at cycle 2 | 2 |
| `launch \|-> (##2 run) #-# (t == 3'd2)` | proved | 2 |
| `launch \|-> (##[1:$] !run) #=# (t <= 3'd1)` | proved | 6 |
| `launch \|-> (##[1:$] !run) #-# go` | failed at cycle 7 | 4 |
| `(t == 3'd0 && !go) \|=> ((t == 3'd0) until (launch ##1 run))` | proved | 4 |
| `(t == 3'd0 && !go) \|=> ((t == 3'd0) until (launch ##1 !run))` | failed at cycle 3 | 4 |
| `launch \|-> eventually [4:5] (!run until go)` | proved | 7 |
| `launch \|-> s_eventually [1:5] always !run` | failed at cycle 6 | 10 |
| `launch \|-> s_eventually (run ##[1:2] !run)` | proved | 6 |
| `launch \|=> strong(run[*1:$] ##1 !run)` | proved | 4 |
| `launch \|=> strong(run[->5])` | failed at cycle 7 | 11 |
| `reject_on (t == 3'd5) (launch \|-> s_eventually !run)` | proved | 2 |
| `not (launch ##[1:$] (t == 3'd5))` | failed at cycle 6 | 3 |
| `(always !run) or (s_eventually run)` | proved | 4 |
| `launch \|-> s_eventually (run until go)` | proved | 4 |
| `s_eventually (go until run)` | failed at cycle 2 | 4 |
| `@(posedge clk iff go) (always !run) or (s_eventually run)` | proved | 4 |

A `go` in the last step of a run starts nothing: the step after it has no run
and may have no `go`, which fails the second row and the sixth. Four steps
with `run` in a row are a whole run, so the step before them is a launch.
Three of them are also the last three steps of a run.

`s_eventually [1:5] always !run` fails in cycle 6: a launch in cycle 5 starts
a new run, after the last step of the range.

The rows with `not` of `always` or of a sequence that can wait, with a
strong form without a bound under `#-#`, `#=#`, `s_eventually` or
`reject_on`, with `strong` of a sequence that can wait, and with a strong
side of `or` can be violated by waiting for ever: one attempt is followed
([An attempt that waits for ever](#an-attempt-that-waits-for-ever)), and each
failure is a loop. `not (always run)` asks that every run ends, and
`not (always !run)` that a run comes: it fails where `go` stays at 0.
`(##[1:$] !run) #-# go` asks for a `go` in a step without a run, and
`strong(run[->5])` for a fifth step with `run`, which takes a second run: both
fail where no `go` comes after the launch. `not (launch ##[1:$] (t ==
3'd5))` fails with a launch: a match then stays possible for ever, as the
[forms that take a sequence](#forms-that-take-a-sequence) explain.
`run until go` holds in the step of the launch, where `go` is 1, and
`go until run` fails where neither comes. The last row is on a clock that may
stop: it reads `run` in the steps with `go` only.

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
| A property of [class 7](#class-7-operators-with-a-property-on-each-side) | 1024 alternatives. 10 Booleans in one step, the clocks among them when parts are on several clocks. A range `[M:N]` of `eventually`, `s_eventually`, `always` or `s_always`: `N - M` is at most 4096. For [an attempt that waits for ever](#an-attempt-that-waits-for-ever): 1024 open parts and 1024 free variables. |
| The copies of a property for its [local variables](#local-variables) | 4096, for all the variables of the property together. The rounds of a repetition without an upper bound that are written one value after the other, and the instances of a recursive property that local variables tell apart, count as copies. |
| The instances of a [recursive property](#recursive-properties) that local variables or the order of the arguments tell apart, inside one another | 128. |
| The steps between an assignment to a local variable and a read at a fixed distance | 4096. |
| A value | 4096 bits for a packed one, 65536 bits for an unpacked one, 128 characters for a string. |
| One `*`, `/`, `%` or `**` | 524288 one-bit adders. A multiplier takes its width for each bit of its right operand that is not a constant 0: two signals of 724 bits fit. A divider takes three for each bit of its quotient and each bit of its rest, which has one more bit than its operands: 417 bits fit. A power takes one multiplier for each bit of its exponent that is not a constant 0, and one more for each bit above the lowest. |
| A loop in a function | 4096 turns. |
| A loop around a concurrent assertion | 4096 turns, all loops around it counted together. |
| Calls of functions inside one another | 16. |

The length of a sequence is the number of steps from its first step to its
last: 1 for `a ##1 b`.

The reset window is at most 4096 steps too. A longer one stops the run.

## Other forms

A form that is not on this page is reported as `unsupported`, with the reason.
The list is in [Property Checking](property-checking.md#supported-properties).
