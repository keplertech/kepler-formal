# Property-checking regression on open-source designs

The regression checks the assertions of modules taken from two public
projects, [Ibex](https://github.com/lowRISC/ibex) and
[OpenTitan](https://github.com/lowRISC/opentitan), and compares the verdict
of every property with a recorded one. It runs in the `regress-fpv` workflow,
on every pull request and on demand.

Each project is fetched at a pinned commit; nothing of it is stored in this
repository. Each target is one module, or one of the project's own
property-checking testbenches, checked alone with the assertions written in
it or bound to it:

- The inputs of the module are free. An assertion that relies on the rest of
  the design can therefore fail. The recorded verdicts describe the checker,
  not the design.
- The reset is held for two steps, as in the property-checking examples. A
  module with two resets has both held.
- A property that the checker does not support is recorded as `unsupported`,
  for example in a module with two clocks. It stays in the list, so that a
  change of support shows.

## Run it

Build the tool, then from the repository root:

```bash
python3 regress/run_fpv_regress.py ibex opentitan --kepler-formal build/src/bin/kepler-formal
```

The script fetches the two projects into `build/fpv-regress`, runs every
target and prints the differences with the recorded verdicts. It ends with
exit code 1 when there is one. The log and the result file of each target
are in `build/fpv-regress/<project>/<target>`.

## Files

| File | Content |
| --- | --- |
| `regress/fpv/<project>.json` | The repository, the commit, the file list, the reset options and the targets. A path in the file list can be a pattern, and `!` leaves files out of the patterns. A target can have its own options, a second top that binds the checkers to it, and lines of its own for the file list, such as more files or a parameter value. A target can also name its top, so that one top can be checked with two settings. |
| `regress/fpv/<project>.expected` | One line per property: target, name, kind and verdict. |

## When a verdict changes

A change between `proved` and `failed` is a soundness question: find out
which of the two is right before anything else. A change to or from
`inconclusive` or `unsupported` is a change of what the checker can do.

When the new verdicts are the right ones, record them and commit the file:

```bash
python3 regress/run_fpv_regress.py ibex opentitan --kepler-formal build/src/bin/kepler-formal --update
```

Moving a project to a newer commit is the same step, after the commit is
changed in its `.json` file.
