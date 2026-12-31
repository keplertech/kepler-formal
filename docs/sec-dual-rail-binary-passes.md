# Binary Passes of Dual-Rail SEC

Dual-rail SEC proves equivalence on rail values, where a register can be X.
Two passes work on the 0/1 functions of the designs instead: the binary round
and signal correspondence on the binary functions. This document says what
each part of them does, what it hands to the dual-rail proof, and which
published article each step comes from. The code is in
`src/sec/proof/InternalRelations.cpp` and
`src/sec/proof/SignalCorrespondence.cpp`.

Both passes are on by default and switched together by
`binary_relation_round` (`--binary-relation-round <bool>`). They need
internal relation learning and the dual-rail encoding, and run with every
engine: IMC reads every transition itself, so its transitions are built in
full once the passes are done. A design of more than 12 state bits is proved
by IMC output by output; when the passes prove every output of such a design,
nothing is left for IMC and the transitions are not built: equal signals then
prove the designs equal without a search of the state space [vE00].

The passes work on the outputs that state signal correspondence, the first
step of a run, leaves open; see
[sec-state-signal-correspondence.md](sec-state-signal-correspondence.md).

References are listed in full at the end and cited by a short name.

## 1. The model the passes serve

Every register is two rails, may-be-one and may-be-zero; X is both rails set
and the pair with no rail set is not a value. The proof starts from the boot
state, X where a design gives no value, and two outputs differ only in a
frame where both are known and unequal. This is the dual-rail model and the
steady-state equivalence of [KH03], sections 4 and 6.1.

Rail values are computed gate by gate. Two facts about that computation are
used below:

- **A known value is certain.** If a signal is 0 or 1 on the rails, it has
  that value for every 0/1 completion of the unknown registers. This is the
  monotonicity of three-valued simulation: a refined input gives a refined
  output ([HCC01], section 2.6, after [BBS95]).
- **An X can be false.** A signal can be X on the rails although it has one
  value for every completion, because the computation does not see that two
  X come from the same register. [HCC01] (appendix) separates such an X from
  a true one, and [vE00] notes that combinational synthesis does not preserve
  three-valued equivalence for this reason.

The second fact is why two registers that are equal in 0/1 can differ on the
rails, one X and the other known, and why the dual-rail engines alone can
fail on logic that synthesis reshaped.

## 2. Binary round: register pairs equal in 0/1

The candidate pairs of [sec-internal-relations.md](sec-internal-relations.md)
(section 1) that the rail check leaves unproved are tried again on the 0/1
next-state functions, which the lazy store keeps before lifting.

The proof is an induction over the pairs together ([vE00]): with every pair
assumed equal in one frame, each pair must be equal in the next, and a pair
that fails is dropped until nothing fails. The base case is the boot state: a
pair is kept when both registers have the same boot value or both are
unknown. Two unknown registers count as equal at the start in the
flip-flop-pair induction of [HCC01] (section 5.1, Lemma 5) too; [SBMB10]
(Theorem 1) states what such a proof gives, equality from every common
initial state. Section 6 says what rests on this start.

A pair proved here is used in two ways, sections 3 and 4.

## 3. What such a pair gives on the rails

A pair that is equal in 0/1 but not on the rails is **never merged**. In
three-valued logic a merge is only correct for signals that are equal X
included; merging two signals of which one can be X while the other is known
excludes that combination and "could lead to incorrect verification results"
([HCC01], section 5). [WLC21] (section V) gives the same rule for
equivalence checking with X values: such a pair cannot be merged unless the
relation holds in both directions, and is added as clauses instead.

An example. Register `r` is 1 after reset and 0 afterwards in both designs.
Design 1 computes that 0 from a register `m` that is never reset, in a shape
where `m` cancels out, so its rails show X; design 2 writes the 0 directly.
The two `r` are equal in 0/1. If design 2's `r` were given the logic of
design 1's, it would show X as well, and an output that is 1 in design 1 and
`r` in design 2 would compare 1 against X: a real difference would be lost.

For each such pair `proveRailRules` asks, on the rails, for the strongest
rule that holds:

| Rule | Meaning | Clauses, for registers L and M | Source |
|---|---|---|---|
| Covering | M is at least as known as L: whenever L is known, M has the same value | `M.one -> L.one`, `M.zero -> L.zero` | [HCC01] section 2.4; [BS98] section 8; [WLC21] Definition 1 |
| Compatible | L and M never show opposite known values | `L.zero or M.one`, `L.one or M.zero` | [HCC01] Definition 8 and [KH03] section 6.1, applied to the pair |

Covering is tried in both directions. A pair that is equal on the rails, X
included, needs none of this: the rail learner has already proved and merged
it (sections 4 to 8 of
[sec-internal-relations.md](sec-internal-relations.md)).

The rules are proved on the rails, not derived from the 0/1 proof: by
induction from the boot state, all rules together, with the certified rail
equalities as hypotheses ([vE00]; the proof obligation is changed from
equality to the rule, as [KH03] section 6.1 does for outputs). A rule that
fails, or that the solver budget cannot decide, is dropped, and the rest
counts only once a round drops nothing. A pair with no rule left gets
nothing. [BS98] (sections 3 and 8) keeps the covering relation between the
latches of two designs the same way: it starts from all pairs and drops the
failing ones until none fails. Each rule is a pair of two-rail clauses.
[LC06] proves clause candidates over the signals of two joined designs in
one such induction, with the failing ones removed until none fails; [BC00]
and [CMB06] do the same for implications between two signals of one model.

A proved rule is a constraint ([HCC01], section 5): its two clauses are
added to every frame of the k-induction and PDR queries and of the
signal-correspondence run on the rails. Each design keeps its own logic. A
clause is left out where a query does not hold both symbols; that only loses
pruning, because a rule removes states no run reaches. An output whose two
sides cannot be known and unequal in a state where every proved rule holds
is closed as well: the rules hold in every reachable state.

## 4. Outputs closed in 0/1

An output whose two 0/1 functions are equal once the registers of the proved
pairs are read as one is closed without the dual-rail engine
(`dischargeBinaryEqualOutputs`).

Deciding a three-valued verdict by looking for a 0-against-1 difference from
known states is the method of [HCC01] (Lemmas 2 and 4). The step to the
rails is the first fact of section 1: if both outputs were known and unequal
on the rails, they would be unequal for every completion, which the 0/1
proof excludes. The verdict of section 1 asks no more than that ([KH03],
section 6.1).

### Outputs that read a value unknown for good

An output is not one function in 0/1 when one design reads a value that
stays unknown, an `x` or `z` literal or an undriven net, where the other
design has logic: synthesis is free to choose there. Example: the source
drives `y` from a register when `c` is set and from `x` otherwise, the
netlist drives `c & q`. With `c` clear the source shows X, the netlist 0,
and X against a known value is no difference.

Each open output port is proved by itself, on the three-valued values:

1. Take a state of the two designs and give the two registers of every pair
   of section 2 one known value. Three-valued evaluation is monotonic
   ([BBS95], Definition 5 and Theorem 1): a value that was known stays what
   it was. A difference is a 0 against a 1 only ([SB01], section 2.1). So an
   output without a difference on the state with the known values has none
   on the state itself.
2. Such known values always exist: the proof of section 2 says the two
   registers of a pair never load opposite known values.
3. The output is then proved by one induction step over the states with the
   known values. It has no difference at the start, whatever known values
   the pairs take there. From a state without a difference, the next state
   has none: there each pair takes any known value that both its registers
   can load, and every other register loads what its logic gives. A register
   that only holds its value keeps the one it starts with, so a value
   unknown for good stays unknown.

What this shows is that no known 0 meets a known 1. SEC does not report such an
output as proved, as the value stays unknown in every cycle
([sec-reset-bootstrap.md](sec-reset-bootstrap.md)).

Only output ports are proved this way, each alone, and a proved output is
not used to prove another. The logic taken on is counted first, and the
outputs above about two million nodes are left to the engine.

## 5. Signal correspondence on the binary functions

Outputs still open are tried by signal correspondence ([vE00]), decided with
a SAT solver ([BC00]) and with induction over several frames ([SSS00]), on
the 0/1 functions. It relates signals and not only registers, which is what
a design needs that keeps in a register a value the other design recomputes.
The run starts at the boot state, goes through the reset window, and reports
outputs only; its register classes are not handed to the engines. The steps
are in section 11 of
[sec-internal-relations.md](sec-internal-relations.md). An output it proves
is closed for the reason of section 4.

## 6. The common start value of unknown registers

Sections 2 and 5 start the two registers of a candidate pair on one value
when both are unknown at boot. What rests on it:

- **The rules of section 3 do not.** They are proved on the rails, where
  every unknown register starts as X on its own.
- **Nor do the rules of section 7 and the outputs they close.**
- **Nor do the outputs of section 4 that read a value unknown for good.**
  Their proof takes from a pair only its induction step, that the two
  registers never load opposite known values, and it works on states that
  are more known than the real ones, never less.
- **The other closed outputs of sections 4 and 5 do**, in this sense: the 0/1
  proof covers the completions in which the paired registers agree. The
  verdict is still about the rails. A known rail value holds for every
  completion (section 1), one of the covered ones included, so two outputs
  that are both known on the rails are equal.

The start value only matters for state that is still unknown when the
comparison starts. SEC compares two designs from a state in which every register
behind the compared outputs is known
([sec-reset-bootstrap.md](sec-reset-bootstrap.md)), so there it plays no part. With
`binary_relation_round: false` none of this document runs.

## 7. Rules for the outputs still open

Outputs that are still open after the run of section 5 on the binary
functions get the rules of section 3 on more registers, those the open
outputs read:

- **Every candidate pair**, not only the pairs proved equal in 0/1: a pair
  that is not equal can still never show opposite known values. Each pair is
  tried as complements as well.
- **Registers of one name.** Synthesis often names a flip-flop after the
  register it holds: `ctrl/count[1]$_DFF_P_` holds `ctrl.count[1]`. That
  name, without the cell type after `$_` and with `/` read as `.`, is
  matched with the net names of the other design, and a match is a pair,
  plain and as complements, for a flip-flop that keeps the inverted value.
- **One register stored in another encoding.** A synthesis tool may store a
  state machine in fewer or more bits, for example in 2 bits in one design and
  in 3, one per state, in the other, under one register name. For a register
  of one name with another number of bits in the two designs, every clause
  of two or three of its rails is tried, such as "design 1's bit 0 is not
  known 0, or design 2's bit 2 is not known 0". These are the relations among
  flip-flops of two designs with different state encodings of [GHRZ10],
  proved together to a fixed point as there; [vEJ96] finds relations between
  the state variables of two differently encoded machines automatically and
  drops those whose next-state check fails. [JB04] computes which state
  variables are functions of others, to a fixed point, and [WSK04] uses
  implications between the state registers of two coupled machines to make
  an induction go through. Clauses of three signals that cross the two
  designs are mined in [WH06] for a bounded check, and clauses of several
  signals near the registers are proved by induction in [CMB08]. The number
  of clauses tried here grows with the cube
  of the bits, so they are tried only when the pairs leave outputs open,
  smallest registers first, and no more than 2000 in all: about 11 bits of
  one register in both designs together.

An example. Design 1 holds the state waiting, loading, ready in 2 bits,
design 2 in 3 bits, one per state, and the output "ready" is bit 1 in design
1 and bit 2 in design 2. No bit of one design is equal to a bit of the other,
and the output is not proved register by register. Clauses such as "bit 1 of
design 1 is not known 1, or bit 2 of design 2 is not known 0" hold from the
unknown boot state on, together with the others, and give the output.

The proof is the one of section 3: all rules and clauses together, by
induction from the boot state with every register unknown where a design
gives no value, dropping what fails until nothing does. The outputs are then
asked as in section 3. A proof that does not finish within its solver budget
changes nothing; the rules found before stay. The pairs are guesses, and a
wrong one ends without a rule. The logic of the open outputs is counted
first and the step is left out above about two million nodes.

## 8. Diagnostics

With `KEPLER_SEC_DIAG=1` or `KEPLER_SEC_SUMMARY_STATS=1`:

```text
SEC summary: binary_relation_round candidates=... binary_pairs=... covering_clauses=... compatible_clauses=... discharged_outputs=.../...
```

`candidates` are the pairs the rail check left unproved, `binary_pairs` the
ones proved in 0/1, the two clause counts what section 3 proved for them
(two clauses per rule), and `discharged_outputs` the outputs of section 4,
both kinds.
Signal correspondence prints its own line per run, with `semantics=binary`.
Each proof of rules, of section 3 and section 7, prints

```text
SEC summary: register_rules pairs=... state_facts=... proposed=... proved=... rounds=... ticks=... closed_outputs=...
```

with the register pairs and clauses of section 7 it was given, the rules
that held at boot and those proved, and the outputs it closed.

## References

- [BBS95] D. Brand, R. A. Bergamaschi, L. Stok, "Be careful with don't
  cares", ICCAD 1995.
- [BC00] P. Bjesse, K. Claessen, "SAT-based verification without state space
  traversal", FMCAD 2000.
- [BS98] J. R. Burch, V. Singhal, "Robust latch mapping for combinational
  equivalence checking", ICCAD 1998.
- [CMB06] M. L. Case, A. Mishchenko, R. K. Brayton, "Inductively finding a
  reachable state space over-approximation", IWLS 2006.
- [CMB08] M. Case, A. Mishchenko, R. Brayton, "Cut-based inductive invariant
  computation", IWLS 2008.
- [GHRZ10] N. Goel, M. S. Hsiao, N. Ramakrishnan, M. J. Zaki, "Mining
  complex Boolean expressions for sequential equivalence checking", Asian
  Test Symposium 2010.
- [HCC01] S.-Y. Huang, K.-T. Cheng, K.-C. Chen, "Verifying sequential
  equivalence using ATPG techniques", ACM Transactions on Design Automation
  of Electronic Systems 6(2), 2001.
- [JB04] J.-H. R. Jiang, R. K. Brayton, "Functional dependency for
  verification reduction", CAV 2004.
- [KH03] Z. Khasidashvili, Z. Hanna, "SAT-based methods for sequential
  hardware equivalence verification without synchronization", Electronic
  Notes in Theoretical Computer Science 89, 2003.
- [LC06] F. Lu, K.-T. Cheng, "IChecker: an efficient checker for inductive
  invariants", IEEE International High-Level Design Validation and Test
  Workshop 2006.
- [SB01] C. Scholl, B. Becker, "Checking equivalence for partial
  implementations", DAC 2001.
- [SBMB10] H. Savoj, D. Berthelot, A. Mishchenko, R. Brayton, "Combinational
  techniques for sequential equivalence checking", FMCAD 2010.
- [SSS00] M. Sheeran, S. Singh, G. Stålmarck, "Checking safety properties
  using induction and a SAT-solver", FMCAD 2000.
- [vE00] C. A. J. van Eijk, "Sequential equivalence checking based on
  structural similarities", IEEE Transactions on Computer-Aided Design
  19(7), 2000.
- [vEJ96] C. A. J. van Eijk, J. A. G. Jess, "Exploiting functional
  dependencies in finite state machine verification", European Design and
  Test Conference 1996.
- [WH06] W. Wu, M. S. Hsiao, "Mining global constraints for improving
  bounded sequential equivalence checking", DAC 2006.
- [WLC21] Y.-N. Wang, Y.-R. Luo, P.-C. Chien, P.-L. Wang, H.-R. Wang, W.-H.
  Lin, J.-H. R. Jiang, C.-Y. R. Huang, "Compatible equivalence checking of
  X-valued circuits", ICCAD 2021.
- [WSK04] M. Wedler, D. Stoffel, W. Kunz, "Exploiting state encoding for
  invariant generation in induction-based property checking", ASP-DAC 2004.
