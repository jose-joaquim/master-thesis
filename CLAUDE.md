# CLAUDE.md

Master's thesis code: wireless link scheduling (VRBSP / MD-VRBSP) solved with
VNS, Gurobi integer programs, column generation and BRKGA. C++20, CMake,
macOS (zsh, Homebrew libomp). See README.md for the library layout and the
reproducibility (`--seed`) rules.

**Before changing a model, decoder or pricing routine, read
`docs/problem.md`**: the problems (VRBSP, MD-VRBSP, column generation) with
the code name of every symbol.

Project skills live in `.claude/skills/`: `build-check` (compile and report
project warnings) and `col-gen-experiment` (run and report the
column-generation comparison).

## Building

```sh
cmake --preset debug && cmake --build --preset debug      # or: release
```

- Debug builds have no `-DNDEBUG`, so `assert` and `DLOG` are active.
- Gurobi (`/Library/gurobi1400/...`) is found through `cmake/FindGUROBI.cmake`,
  which is git-ignored. There is no Gurobi license on the dev machine, so
  Gurobi solves fail at run time; compiling and linking still work.

## Working rules

- **Do only what was asked.** Don't add features, framework methods or
  "faithful extras" from reference code that weren't requested; propose them
  instead.
- **Headers hold declarations only.** No function or method bodies in `.h`
  files; definitions go in `.cc`. For a template used with a new type, add an
  explicit instantiation next to the existing ones (e.g. the
  `template class BRKGA<...>;` lines in `src/brkga/brkga.cc`) rather than
  moving template code into a header.
- **Keep diffs to existing framework code minimal** (the BRKGA framework in
  `src/brkga/brkga.cc`, `population.cc`, `MTRand`). Don't restructure it to fit
  new features.
- **Verify by compiling only.** Make sure every target builds without errors or
  warnings in project sources; don't run the solvers on instances — real
  experiments are run by the author.
- Every executable parses flags through `parse_run_options` (`--seed`), and all
  randomness must derive from that seed so runs are reproducible.
- Use absl logging (`LOG`, `DLOG`, `LOG(FATAL)`) in new code, not
  `printf`/`exit`.
- When writing python code, always use the Polars library to handle dataframes

## Conventions worth knowing

- Interference: `instance.AFF[sender][receiver]`; link `u` receives
  `AFF[v][u]` from link `v`. The m3sp repo (`../m3sp`) uses the transpose
  (`affectance[a][b] == AFF[b][a]`) — mind this when porting from it.
- BRKGA decoders draw random numbers only from `decoderRng()`, which is
  re-seeded per chromosome, so results don't depend on the thread count.
