# Bazel and the Bazel Central Registry (BCR)

kepler-formal's Bazel build is a plain bzlmod module, ready to be
published to the [Bazel Central Registry](https://registry.bazel.build/)
so that downstream projects like
[bazel-orfs](https://github.com/The-OpenROAD-Project/bazel-orfs) can
depend on it with a single `bazel_dep()`.

The Bazel build is independent of the CMake flow: it does not use the
`thirdparty/` git submodules, and it never runs cmake.

## Build

```bash
bazelisk build //src/bin:kepler-formal
bazelisk test //...
```

No host packages are needed on Linux: the C++ toolchain (hermetic-llvm),
every library, and every code generator (bison, flex, the capnp compiler,
slang's Python generators) come from Bazel modules.

## Dependencies

Every dependency is a `bazel_dep` from BCR: `naja`, `onetbb`, `spdlog`,
`yaml-cpp`, `cadical`, `kissat`, `glucose`, `googletest`, and, through naja,
`naja-if`, `naja-verilog`, `capnp-cpp`, `boost.*`, `fmt`, `bison`,
`flex`, `sv-lang`, `rules_python`, and others.

One exception, to be dropped once a naja with the Liberty statetable latch
model is published: `naja` comes from a `git_override` on the commit the CMake
submodule points at, with `naja-if` and `naja-verilog` pinned to the newest
registered versions. The registered `naja-verilog` is one commit older than the
one naja builds with and does not read gzip-compressed Verilog. A downstream
module has to repeat the override, as `.github/consumer-test` does, because
overrides only take effect in the root module.

The Bazel tests read the Naja IF snapshots checked in under
`examples/tinyrocket`, which the CMake jobs regenerate before testing. Naja
rejects a snapshot whose primitive interface differs from the one it builds
from the Liberty files, so the checked-in snapshots are regenerated with
`to_naja_if.py` and `edit.py` whenever the naja commit moves.

## Depending on kepler-formal

Until kepler-formal is on BCR, a downstream module pins it to a commit:

```
# .bazelrc
build --cxxopt=-std=c++20
```

```python
# MODULE.bazel
bazel_dep(name = "kepler-formal", version = "1.0.0")
git_override(
    module_name = "kepler-formal",
    remote = "https://github.com/keplertech/kepler-formal.git",
    commit = "<commit>",
)
```

`.github/consumer-test` is such a consumer and runs in CI.

## Publishing to BCR

1. Ensure the version in `MODULE.bazel` matches
   `src/bin/KeplerVersion.h.in`, and tag a release with
   `bazelisk run //:release` (see `docs/releasing.md`).
2. Submit kepler-formal with the
   [publish-to-bcr](https://github.com/bazel-contrib/publish-to-bcr)
   GitHub App, which uses the templates in `.bcr/`.

## Binary releases

`bazelisk run //:release` tags a version; CI builds an optimized binary
and publishes it as a GitHub Release. See `docs/releasing.md`.
