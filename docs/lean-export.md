# Lean Export

KF can write a proof obligation, and the proof or counterexample it found, as a
project for the [Lean](https://lean-lang.org) theorem prover. Lean then checks
the result by itself: KF, its engines and its SAT solvers do not have to be
trusted for it. The export is off by default.

```text
Read the designs → prepare the obligation → write Model.lean
                                         ↘ run the selected KF engine
                                           → write Proof.lean or Counterexample.lean
```

## Use

```sh
kepler-formal -sv -v sec design0.sv design1.sv --export-lean lean
kepler-formal -sv -v fpv --top top design.sv --export-lean lean
```

In a config file the key is `export_lean: <dir>`. It works with sequential
equivalence checking and with property checking, not with LEC. Property checking
writes one folder per assertion and cover, named like the property.

| File | Content |
| --- | --- |
| `Model.lean` | The registers, inputs, start states and one clock step as gates, and the claim `Safe`: no checked output is ever wrong. Written before anything is proved. |
| `Proof.lean` | A proof of `Safe`. When only some outputs have a certificate, a proof for those, with their names in the file. |
| `Counterexample.lean` | A run that breaks `Safe`, replayed step by step. For a cover it is the run that reaches it. |
| `lakefile.toml`, `lean-toolchain` | The build files, with the Lean release the export was tried with. |

Check the result in the folder, on any machine with Lean and without KF:

```sh
lake build
```

A build without errors means that Lean accepts every theorem. The build also
prints what the main theorem rests on. A file of an earlier run that does not
belong to the new model is removed.

The log says what was written for each obligation, for example
`proof of 15 of 15 outputs, 292 facts` or `no certificate`. The verdict and the
exit code of the run stay those of the engine. An export that cannot be written
is an error.

## How the proof works

The proof is an inductive invariant: a list of facts about the registers such
that

1. they hold in the first checked step,
2. one clock step keeps them, whatever the inputs are,
3. no output is wrong where they hold.

Take a counter that runs from 0 to 5 against a shift register with a single 1
that moves through six positions. The facts say which counter value goes with
which position. They hold after reset, one step keeps them, and where they hold
both outputs agree. That covers every step of every run, without a bound.

KF does not trust its own engines for the list. It collects the register
relations and the facts that the engine reports, the values at the start and
after a reset, and pairs of registers that move alike in a random simulation. It
then drops every fact that one step does not keep, until the rest stands by
itself, and keeps only what the proof reads. This work happens on
a copy of the obligation taken before any pass changed it. It has a counted work
limit, and reaching it gives no certificate.

With a reset sequence, a short chain of facts leads from the start states through
the reset steps to the first checked step. Lean gets one small lemma per step of
this argument and decides each with a SAT solver whose proof it checks.

### Registers that start unknown

A register without a reset can start with any value. With the default encoding
it starts with "can be 1" and "can be 0" both true, and facts such as "these two
registers are equal" may then not hold at the start. When outputs stay open for
that reason, the proof uses a second run:

1. The second run is the same model with the same inputs, but each of these
   registers starts at 0.
2. In every step, the first run allows each value that the second run has.
3. A wrong output in the first run is a known value on both sides. The second run
   has the same known values, so its output would be wrong too.
4. The facts show that the second run never has a wrong output.

For example, one design keeps the top of a stack in an extra register, and
neither design resets the stack memory. The two memories are equal in the second
run, which is all the facts need. The claim in `Model.lean` does not change: it is
still about every run, and nothing is assumed about how the registers power up.
Lean checks steps 2 to 4 like the rest. The method behind it, with its articles,
is in sections 4 and 6 of
[sec-dual-rail-binary-passes.md](sec-dual-rail-binary-passes.md).

### Facts that need more than one step

Some facts follow only from several steps before. Say an output is a register
that is set when two signals are both 1, and these two are never 1 together.
No fact in the list says so about the two signals, but a second step before
shows it. When one step is not enough, the proof lets a fact rely on the 2 or 4
steps before it (M. Sheeran, S. Singh and G. Stålmarck, "Checking Safety
Properties Using Induction and a SAT-Solver", FMCAD 2000). Lean then checks the
first 2 or 4 steps as well. Each further step repeats the logic of the design once,
so this is only tried up to about 130,000 gates in all steps together.

### Facts that KF looks for

Outputs can still be open because nothing above offers the fact they need. Say
two registers hold values that are never both 1, and an output shows when they
are. If they can keep their values for any number of cycles, no fixed number of
steps shows the reason. KF then searches for the missing facts with one run of
property directed reachability (N. Eén, A. Mishchenko and R. Brayton, "Efficient
Implementation of Property Directed Reachability", FMCAD 2011):

1. The goal is that no output is ever wrong, with all outputs in this one goal.
   When registers start unknown, the search is about the second run.
2. The search ends with a list of facts that one step keeps and that rule out a
   wrong output.
3. These facts join the others and go through the same check. An error in the
   search can cost a proof, and it cannot give a wrong one.

The search has its own counted work limit and stops after 200 steps from the
start.

## What Lean checks, and what it does not

Lean checks that the claim in `Model.lean` is true, or that the counterexample
breaks it. It does not check that `Model.lean` is the design: reading the source
files and building the registers and gates from them is KF's work. The claim
covers the checked outputs only. Skipped outputs are not in it, and the coverage
in the log still applies.

The checked claim follows the selected encoding:

- With the default encoding, a register has two signals, "can be 1" and "can be
  0", and an output is wrong when both designs have a known value and the values
  differ.
- With the 0/1 encoding, when neither the start nor the reset gives every
  register a value, the claim assumes that all outputs agree in the first step
  after the reset, as the engines do.

Lean's kernel and the compiled checker for SAT proofs remain to be trusted.

## No certificate

`no certificate` is not a failed proof. It says that the export found no list of
facts about the registers that it could confirm. Some proofs of the engines give
no such list: signal correspondence with relations between internal signals or
over more than 4 clock cycles, k-induction over more than 4 steps, and
interpolation. The [search for facts](#facts-that-kf-looks-for) then has to find
one, and it can reach its limit. Its goal holds all outputs, so one output that is
too hard, or that can be wrong, also leaves open every other output that the
facts from before do not cover.

The liveness part of an assertion is not exported, and the log says so. The
Python API has no option for the export yet.

## Size

Measured on one Linux machine with Lean 4.37.1:

| Design pair | Gates | Outputs proved in Lean | Model | Proof | Memory |
| --- | --- | --- | --- | --- | --- |
| GCD | 2,396 | 18 of 18 | 0.8 s | 1.8 s | 0.6 GB |
| I2C | 3,396 | 15 of 15 | 1.4 s | 2.5 s | 0.7 GB |
| Stack of 32 entries of 4 bits, against one with a copy of its top | 7,615 | 4 of 4 | 3.4 s | 69 s | 2.8 GB |
| c4004 CPU, RTL 01 against RTL 02 | 14,987 | 12 of 12 | 7.5 s | 136 s | 5.6 GB |

The stack and the CPU use a second run, and KF looks for the facts of the CPU
itself. The counterexample of its broken variant, 19 steps long, takes 2 s. For
the CPU the export adds about 190 s to a run of 71 s, most of it for this search.
At its work limit the search takes about three times as long as here. In property
checking that is for each assertion or cover whose facts are missing.
