# State Signal Correspondence

SEC compares two designs on three-valued values: a register without a start
value is unknown, and two outputs differ only in a cycle where both are known
and unequal ([KH03], section 6.1). State signal correspondence is the first
proof step of such a run. It looks for registers and signals of the two
designs that always hold the same value, or opposite ones, proves that
relation by induction on the 0/1 functions of the designs, and closes every
output the relation makes equal. What it leaves open goes to the other passes
and to the engine of the run, unchanged.

Where every register of each design has a partner of the same name in the
other, as in two netlists of one flow, the pairs of those registers are tried
before the step: they are proved equal on the three-valued values, from the
boot state, and an output is closed when it becomes one formula over them
([vE00]). The step then runs for the outputs still open, or not at all. Take
two netlists that differ in the buffers a resizing tool added: every register
has its partner, every output is one formula, and the step has nothing to do.

This document says what a proof of this step means, how the step works on a
small example, and which published article each part comes from. References
are listed in full at the end and cited by a short name.

## 1. What a proof says

The step proves a statement about 0/1 runs and reports a statement about
three-valued runs. Two published facts connect them:

- **A known value is certain.** A signal that is 0 or 1 in the three-valued
  run from the boot state has that value in every 0/1 run that fills the
  unknown registers in. This is the monotonicity of a three-valued model
  ([BS90], section 1; [BBS95]).
- **Equal signals prove equal outputs.** A relation between signals that
  holds in a start state, and in the next cycle whenever it holds in the
  current one, holds in every cycle ([vE00], equations 4 and 5).

The step finds one start state, a choice of 0 or 1 for every register the
boot state leaves unknown, and a relation that holds from it and makes the
outputs equal. The conclusion below is ours, drawn from the two facts:

> Suppose a proved output were known 0 in one design and known 1 in the other
> in some cycle of some input sequence. By the first fact it has these values
> in the 0/1 run from the chosen start state too. By the second fact the two
> outputs are equal in that run. So there is no such cycle.

The chosen start state is a device of the proof. It is not an assumption on
how the designs power up: the conclusion holds for every power-up, because a
known value does not depend on it. The run says so in one warning line, and
its summary gives the number of registers that were given a value.

The proof covers every input sequence from the boot state on, the reset
sequence included, so the reset window needs no handling of its own.

What a proof does not say: that an output ever becomes known. An output that
stays unknown in one design is equal to anything under the rule above. This
is the same limit as in the three-valued verdict itself ([KH03], section
6.2).

## 2. A small example

Design 0 has one register `r` that loads the input `d` when `load` is set and
keeps its value otherwise; its output is `r`. Design 1 stores the inverse: a
register `s` loads `not d`, and the output is `not s`. Neither register has a
reset.

```text
design 0:  r' = load ? d : r          out = r
design 1:  s' = load ? not d : s      out = not s
```

Both outputs are unknown until the first load and equal after it. On
three-valued values nothing relates `r` and `s` before that load, and a
relation that only holds once both are known is not used here.

The step works in 0/1 instead:

1. It runs the two designs side by side from a start state and sees that `r`
   and `s` always have opposite values.
2. It proves it: if `r` is `not s` in one cycle, then for every input the
   next values are `not` each other again.
3. It asks for a start state: the boot state leaves both registers open, so
   `r = 0`, `s = 1` is allowed, and the relation holds there.
4. Under the relation the two outputs are the same function, so the output is
   proved.

By section 1 no input sequence gives a known 0 at one output against a known
1 at the other.

## 3. The steps

**The model.** The two designs stand side by side with common inputs, every
register as one 0/1 signal, and only the logic the open outputs depend on,
through any number of cycles ([BCRZ99], section 4). Equal functions of equal
operands are one gate ([KPKG02]; with a second operator next to the
conjunction, [ABE00], section 4).

**A value that is unknown for good.** Some values of a design never become
known: a high-impedance value that logic reads, an X written in the source, a
net without a driver. In the three-valued run such a value is unknown in
every cycle, as the output of a missing part is ([NS13], definition 9 and
theorem 4). A multiplexer that selects between it and a signal is known only
in the cycles where it selects the signal, and has the value of the signal
there. The model reads this multiplexer as the signal.

```text
design 0:  bus = enable ? q : Z      r' = bus
design 1:  bus = q                   r' = bus
```

Design 0 drives `bus` only when `enable` is set; design 1, after synthesis,
keeps `q` on it. On three-valued values `r` of design 0 is unknown after a
cycle without `enable` and equal to `r` of design 1 after any other, so a
known 0 never meets a known 1. In a 0/1 run with one fixed value in the place
of `Z`, the two registers differ after a cycle without `enable`, and nothing
could be proved. Read as `bus = q`, the two designs are the same.

This is the replacement of logic by logic that is at least as known. Logic
that agrees with other logic wherever that one is known, and reads no further
signal, may take its place in a design whose operators are monotonic: the
design then agrees with the first one wherever that one is known ([BBS95],
section 3.2, definition 4 and theorem 1; [BS90], sections 1.1 and 2, for the
operators). So the first fact of section 1 holds for the model that is read
this way too: a value known with the unknown part in place holds whatever
stands in for that part ([SB01], section 2.1). The two later articles state
this for logic between registers; that it holds over the cycles is ours, by
induction, as the next value of a register is such logic.

A register without a boot value that only stores such a value, or its
inverse, is unknown for good as well: it is unknown at boot and loads an
unknown value in every cycle ([BS90], sections 1.1 and 2, for the operators
on three values; the step from one cycle to the next is ours).

```text
design 0:  first' = undriven         second' = valid ? result : first
design 1:                            second' = result
```

The first stage of a pipeline of design 0 loads a net without a driver, and
the second stage selects between a result and the first stage. Synthesis
drops the first stage and keeps the result. With `first` unknown for good,
the multiplexer of design 0 is read as `result`.

The multiplexer is taken only in the form it has after the designs are read:
one data leg is the unknown value itself, the select and the other leg are
plain signals, and the logic may hold the product of the two legs as well.
The unknown leg may stand behind the complement of its select once more, as
in a multiplexer that ends in a constant: `select ? data : (not select ?
unknown : 0)`. The other leg is taken as it is written. Any other form is
left as it is. The reading is used inside this step only,
and only to prove outputs: no difference is reported from it, and the other
passes and the engine see the designs as they are.

**Registers that leave codes unused.** A named register of a few bits, the
state register of a controller for example, often holds only some of its
codes. The codes it holds are found by induction on its own next-state
functions, with every other signal free: every code is a candidate for a code
never held, and falls when a step leads to it ([FL00], section 3; [vE97],
section 6.3, for a register taken on its own). They are constraints of the
proof below, and are proved with it. The search is by solver alone and ends
at a counted work limit, narrow registers first.

**Registers that keep a 1.** A register without a boot value that only loads
a 1, the bit of a queue entry that is 1 in every message for example, is
unknown until its first load and 1 from then on: it is never a known 0. Logic
synthesis may put the constant 1 in its place, and the design with the
constant then behaves like the other one from a power-up state with that
register at 1 ([PSAB94], definitions 7 and 8). Such registers are looked for
before the search. Both constants are candidates for a register without a
boot value, and a candidate stands when one step keeps it, with no boot state
taking part ([LC06], section II). The registers that keep a 0 come first, in
the three-valued model with all else unknown ([BS90], section 1). Of the
others, a register keeps a 1 when no step takes it from 1 to 0 and some step
takes it from 0 to 1, with those registers at 0, the ones found before at 1
and all else free; a register that reads one just found is asked again. The
solver gives the answers; single steps from random states come first and show
most of the registers that leave a 1 ([vE00], section V; for a signal guessed
to be a constant, [LWCMH04], section 2.1; for a step from a random state,
[K04], sections 5.2 and 6.2), and a step the solver finds for
one register is tried on the others ([K04], section 5.2), together with steps
that differ from it in one place ([MCBE06], section 3.1). The search ends at
a counted work limit.

A flop with two outputs is one stored value and an inverter in the cell
([R11], section 2.3), and two registers in this model. In this search the two
have one value in every step: a state with the two apart is none of the flop,
and logic that reads both outputs may give any value there, so a register
behind such logic would seem to leave its 1 in one design and not in the
other.

What it finds is used at one place: the state below gives such a register 1
where it is unknown. Nothing is proved from it. The classes are proved as
before, and a register found here that can be 0 after all leaves its class
like any other.

**The state the search starts from.** The model runs from the boot state
under random inputs ([vE00], section V), with several distributions one after
another ([W88], section 1; [C09], section 2.3.3.2). The run is three-valued
first: a register without a boot value is unknown until the inputs give it a
value, a reset for example, and the state with the most known registers is
kept ([P04], section 2; [RPGN94], section III.B).

- When every register is known, that state is taken as it is. The 0/1 model
  reaches the same state under these inputs from any state ([BS90], section
  1).
- Otherwise a register still unknown gets 0 ([BMPKJ06], section II), or 1
  when it keeps a 1, a register with unused codes a code it holds, and the
  0/1 model runs on from there for as long again. Its last state is taken.

Any state is allowed here: the relation is only looked for at this point
([K04], section 5.2, algorithm 3; [vE97], section 4.4.2).

Why the run starts three-valued, from what we saw on a design: with 0 for
every unknown register at boot, design 0 held a state as the number 0, a
real state, while design 1 held it one-hot with no bit set, which is no
state. Before the reset design 0 loaded an address register and design 1 did
not. The reset never reaches that register, so the two copies differed from
then on and their equality was lost. Unknown at boot, the register stays
unknown in both designs and gets the same value.

**One class.** All registers and gates start in one class, each with the
value it has in that state, so that signals with opposite values are related
too ([vE00], equation 4; [K04], section 5.2, algorithm 3).

**What the relation holds.** The classes with a register in them, and the
class of the constant. Their registers take part, and their gates that read
registers only, at most six of them: the relation is one of signals, not of
registers alone ([vE98], section 3; [BC00], section 2, where the signals are
the logic over the registers and the two constants; [BMPKJ06], section IV.A
and table I). Which gates take part is our choice: a part of the signals of
these articles.

An example: design 0 holds the state of a controller as a number, design 1
one-hot. The one-hot bit of a state equals the logic of design 0 that
compares the number with that state. For a state that is not reached for a
long time, the bit and that logic are both 0, and both are in the class of
the constant.

These gates take part in every round, from the first one on. An equality
that a round does not assume can be broken by a state of that round, in which
design 0 is in a state and design 1 in none, and a class only ever splits.
Where one of the designs has no register in a class, its first few gates of
the class stand for it as well, whatever they read.

**Rounds.** In a round the relation is assumed in the current cycle and every
member of a class is asked against the first signal of its class for the next
cycle ([vE00], equation 5):

- A member that the solver shows to differ leaves its class, and the state
  the solver found splits the other classes as well: by its own values, by
  states that differ from it in one signal, and by the states that random
  inputs lead to from it ([BS98], section 5; [MCBE06], section 3.1;
  [MBMB09], section 4). A state that does not satisfy the relation is not
  used ([C09], section 2.5.2, algorithm 10). The
  inputs of these cycles come from one distribution per state. In most of
  them an input is 0 or 1 nearly all the time, and each of the runs
  simulated side by side has its own values ([W88], section 1; [C09],
  section 2.3.3.2): an input then mostly keeps its value ([PR00], section
  1, where an input of weight 0 or 1 is held), and a counter behind an
  enable or a reset gets to count. Example: a counter of 64 values that a
  reset input clears. With every input at a half it is cleared after a few
  steps ([BEM12], section 3), and each round shows a few more of its
  values; with inputs that keep their value a few rounds show all of them.
  The list of distributions is our choice.
- A question is asked in steps: the logic of the two signals alone, then
  with what the relation says about the registers that logic reads, then
  with what it says about everything those lead to. An equal answer of a
  step is final, because the step knew less than the relation ([KK97], as
  for a window below). Most questions end in the first two steps. The order
  of the steps is our arrangement.
- The state of a different answer covers the registers of the question. The
  others take their values from one state of the whole relation, found once
  at the start of the round ([BC00], section 2: a state that satisfies the
  correspondence condition). Where the two do not fit together, the
  question is asked once more with the whole relation and that state is
  used; nothing of the first one is.
- A member the solver does not decide within its limit is tried in a window
  of the logic next to it ([KK97]), a small one first and then a larger one
  ([BFFF24], section III; [BMPKJ06], section IV.B), and, for a window the
  solver leaves
  undecided, with decision diagrams ([KK97], section 3; [B86]; [BRB90]). A
  member that is still undecided leaves its class: the relation keeps only
  what was proved.
- Gates proved equal stand for each other for the rest of the round
  ([MCBE06], section 3.1). They may be equal only under the relation the
  round assumes, so the next round starts from the designs again ([LC06],
  section III.B, algorithm III.4; [K04], section 4.1). The designs
  themselves are never changed.
- A question that is the one of the round before keeps its equal answer, so
  a round asks only what may have changed ([NPMJ03], section 3.2.1).
  Registers that the relation ties together, through logic of a class,
  logic at the constant or unused codes, form a group. The question is the
  same when every register the logic reads has the first signal of its
  class it had in the round before, and nothing the round before said
  about its group was dropped or changed. What a round says in addition
  only takes states away, and an equal answer stands with fewer states.
  That groups can be judged one by one is our reading: two groups share no
  register.

The rounds end when one of them changes nothing.

**The start state.** The relation must hold in one state the boot state
allows. The registers known at boot keep their values, a solver gives the
others, and the relation and the codes are evaluated on that one state
([MBP07], section 4). What does not hold there leaves the relation and the
rounds go on.

**The outputs.** An output is proved when its two functions are equal under
the final relation.

All limits of the step are counted work: nodes, rounds, solver conflicts and
solver variables. There is no time limit, so a run gives the same result
every time.

## 4. What the step hands on

Only the proved outputs. Their obligations are closed before the other passes
and the engine start; no relation, start state or other fact of this step is
passed to them. With every output closed the engine has nothing left to
search, and it is not started for a group of outputs that are all closed.

The step runs when signal correspondence is switched on, which is the
default; see [sec-flags-spec.md](sec-flags-spec.md). The summary line of a
run gives the registers of the model, the rounds, whether a relation was
found, the registers given a start value, the registers that keep a 1 and
the outputs closed:

```text
SEC summary: state_signal_correspondence registers=... rounds=... relation_found=... chosen_start_values=... registers_keeping_one=... discharged_outputs=.../...
```

## 5. Outputs on unknown state in the binary encoding

The binary encoding has no unknown value. An output whose logic reads state
without a known start value cannot be compared there: equal outputs would
need equal power-up values, which SEC never assumes. Such outputs used to be
left out of a binary run.

They are now compared on three-valued values, in a part of their own:

- Which outputs go there is decided before any proof, from the designs alone
  ([EKRSWB15], sections IV and V-A): those that read state without a known
  start value. All others stay in 0/1.
- The part uses the engine of the run, state signal correspondence first, and
  the three-valued rule of section 1: a difference is a known 0 against a
  known 1 ([KH03], section 6.1).
- Every output is a proof of its own, so the proved outputs of the two parts
  add up ([MJTFAF99], section 2.1). Nothing one part proves is assumed in the
  other. A difference in either part is a difference.

The log gives the number of outputs proved this way in a line of its own. A
random three-valued simulation then looks for a cycle in which such an output
is known in both designs; the outputs it never saw known are named in a
warning, since section 1 says nothing about them.

## 6. Limits

- An output that is unknown in one design where the other is known is not
  told apart, here or in any three-valued proof of SEC.
- A register that no input gives a value gets 0 for the search, unless it
  keeps a 1 and not a 0. When its partner in the other design is known there
  and 1, the two are not seen as equal; such an output is left to the engine.
- Of the logic, only gates that read at most six registers and no input take
  part in the relation. An equality between a register and wider logic of
  the other design is used only when that design has no register in the
  class.
- A value that is unknown for good is read away only where a multiplexer
  selects between a signal and that value, or a register that only stores
  it. Behind other logic it stays a register that gets 0 for the search, as
  in the second item.
- A design over the node limit is left to the other passes and the engine.

## References

- [ABE00] P. A. Abdulla, P. Bjesse, N. Een, "Symbolic reachability analysis
  based on SAT solvers", TACAS 2000.
- [B86] R. E. Bryant, "Graph-based algorithms for Boolean function
  manipulation", IEEE Transactions on Computers 35(8), 1986.
- [BBS95] D. Brand, R. A. Bergamaschi, L. Stok, "Be careful with don't
  cares", ICCAD 1995.
- [BC00] P. Bjesse, K. Claessen, "SAT-based verification without state space
  traversal", FMCAD 2000.
- [BCRZ99] A. Biere, E. Clarke, R. Raimi, Y. Zhu, "Verifying safety
  properties of a PowerPC microprocessor using symbolic model checking
  without BDDs", CAV 1999.
- [BEM12] R. Brayton, N. Een, A. Mishchenko, "Using speculation for
  sequential equivalence checking", IWLS 2012.
- [BFFF24] A. Biere, K. Fazekas, M. Fleury, N. Froleyks, "Clausal
  equivalence sweeping", FMCAD 2024.
- [BMPKJ06] J. Baumgartner, H. Mony, V. Paruthi, R. Kanzelman, G. Janssen,
  "Scalable sequential equivalence checking across arbitrary design
  transformations", ICCD 2006.
- [BRB90] K. S. Brace, R. L. Rudell, R. E. Bryant, "Efficient implementation
  of a BDD package", DAC 1990.
- [BS90] R. E. Bryant, C.-J. H. Seger, "Formal verification of digital
  circuits using symbolic ternary system models", CAV 1990.
- [BS98] J. R. Burch, V. Singhal, "Robust latch mapping for combinational
  equivalence checking", ICCAD 1998.
- [C09] M. L. Case, "On invariants to characterize the state space for
  sequential logic synthesis and formal verification", PhD thesis, UC
  Berkeley, 2009.
- [EKRSWB15] D. Erb, M. A. Kochte, S. Reimer, M. Sauer, H.-J. Wunderlich,
  B. Becker, "Accurate QBF-based test pattern generation in presence of
  unknown values", IEEE Transactions on Computer-Aided Design 34(12), 2015.
- [FL00] C. Flanagan, K. R. M. Leino, "Houdini, an annotation assistant for
  ESC/Java", 2000.
- [K04] A. Kuehlmann, "Dynamic transition relation simplification for
  bounded property checking", ICCAD 2004.
- [KH03] Z. Khasidashvili, Z. Hanna, "SAT-based methods for sequential
  hardware equivalence verification without synchronization", Electronic
  Notes in Theoretical Computer Science 89(4), 2003.
- [KK97] A. Kuehlmann, F. Krohm, "Equivalence checking using cuts and
  heaps", DAC 1997.
- [KPKG02] A. Kuehlmann, V. Paruthi, F. Krohm, M. K. Ganai, "Robust Boolean
  reasoning for equivalence checking and functional property verification",
  IEEE Transactions on Computer-Aided Design 21(12), 2002.
- [LC06] F. Lu, K.-T. Cheng, "IChecker: an efficient checker for inductive
  invariants", HLDVT 2006.
- [LWCMH04] F. Lu, L.-C. Wang, K.-T. Cheng, J. Moondanos, Z. Hanna, "A signal
  correlation guided circuit-SAT solver", Journal of Universal Computer
  Science 10(12), 2004.
- [MBMB09] H. Mony, J. Baumgartner, A. Mishchenko, R. Brayton, "Speculative
  reduction-based scalable redundancy identification", DATE 2009.
- [MBP07] I.-H. Moon, P. Bjesse, C. Pixley, "A compositional approach to the
  combination of combinational and sequential equivalence checking of
  circuit designs", DATE 2007.
- [MCBE06] A. Mishchenko, S. Chatterjee, R. Brayton, N. Een, "Improvements
  to combinational equivalence checking", ICCAD 2006.
- [MJTFAF99] R. Mukherjee, J. Jain, K. Takayama, M. Fujita, J. A. Abraham,
  D. S. Fussell, "An efficient filter-based approach for combinational
  verification", DATE 1999.
- [NPMJ03] K. Ng, M. R. Prasad, R. Mukherjee, J. Jain, "Solving the latch
  mapping problem in an industrial setting", DAC 2003.
- [NS13] T. Nopper, C. Scholl, "Symbolic model checking for incomplete
  designs with flexible modeling of unknowns", IEEE Transactions on
  Computers 62(6), 2013.
- [P04] I. Pomeranz, "On the generation of scan-based test sets with
  reachable states for testing under functional operation conditions", DAC
  2004.
- [PR00] I. Pomeranz, S. M. Reddy, "Built-in generation of weighted test
  sequences for synchronous sequential circuits", DATE 2000.
- [PSAB94] C. Pixley, V. Singhal, A. Aziz, R. K. Brayton, "Multi-level
  synthesis for safe replaceability", ICCAD 1994.
- [R11] M. Raffelsieper, "Cell libraries and verification", PhD thesis,
  Eindhoven University of Technology, 2011.
- [RPGN94] E. M. Rudnick, J. H. Patel, G. S. Greenstein, T. M. Niermann,
  "Sequential circuit test generation in a genetic algorithm framework", DAC
  1994.
- [SB01] C. Scholl, B. Becker, "Checking equivalence for partial
  implementations", DAC 2001.
- [vE97] C. A. J. van Eijk, "Formal methods for the verification of digital
  circuits", PhD thesis, Eindhoven University of Technology, 1997.
- [vE98] C. A. J. van Eijk, "Sequential equivalence checking without state
  space traversal", DATE 1998.
- [vE00] C. A. J. van Eijk, "Sequential equivalence checking based on
  structural similarities", IEEE Transactions on Computer-Aided Design
  19(7), 2000.
- [W88] H.-J. Wunderlich, "Multiple distributions for biased random test
  patterns", ITC 1988.
