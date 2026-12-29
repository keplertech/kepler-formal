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
relations and the facts that the engine reports, and the values at the start and
after a reset. It then drops every fact that one step does not keep, until the
rest stands by itself, and keeps only what the proof reads. This work happens on
a copy of the obligation taken before any pass changed it. It has a counted work
limit, and reaching it gives no certificate.

With a reset sequence, a short chain of facts leads from the start states through
the reset steps to the first checked step. Lean gets one small lemma per step of
this argument and decides each with a SAT solver whose proof it checks.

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

`no certificate` is not a failed proof. It says that the engine's result has no
invariant over the registers that the export could confirm. This happens for

- outputs that KF closes with a proof on the 0/1 functions. The claim holds for
  them for any power-up values, for the reason in section 6 of
  [sec-dual-rail-binary-passes.md](sec-dual-rail-binary-passes.md), but the
  export does not write that argument yet,
- outputs that signal correspondence proves with relations between internal
  signals, or over several clock cycles,
- proofs by k-induction over more than one step, and by interpolation, when the
  register relations do not already carry the proof.

The liveness part of an assertion is not exported, and the log says so. The
Python API has no option for the export yet.

## Size

Measured on one Linux machine with Lean 4.37.1:

| Design pair | Gates | Outputs proved in Lean | Model | Proof |
| --- | --- | --- | --- | --- |
| GCD | 2,396 | 18 of 18 | 0.8 s | 2.0 s |
| I2C | 3,396 | 15 of 15 | 1.6 s | 2.9 s |
| c4004 CPU, RTL 01 against RTL 02 | 14,987 | 4 of 12 | 6.5 s | 25 s |

KF proves the other 8 outputs of the CPU pair in 0/1 logic over 4 and 16 clock
cycles, see [No certificate](#no-certificate). The counterexample of its broken
variant, 19 steps long, takes 2 s. The largest check used 1.1 GB of memory. For the CPU the
export added about 4 s to a run of 71 s.
