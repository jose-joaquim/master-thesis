# master-thesis

## Building

One configure builds every executable:

```sh
cmake --preset release            # or: debug
cmake --build --preset release    # all executables
cmake --build --preset brkga      # a single one (see CMakePresets.json)
```

Targets that need Gurobi (`vrbsp_ip`, `vns_math_solver`, `mdvrbsp_ip`,
`mdvrbsp_col_gen`, `mdvrbsp_col_gen_brkga`) are skipped with a warning when
Gurobi is not found (set `GUROBI_HOME`), and `brkga_decoder` and
`mdvrbsp_col_gen_brkga` are skipped when OpenMP is not found. Turn
them off explicitly with `-DWITH_GUROBI=OFF` / `-DWITH_BRKGA=OFF`.

Each executable is linked from these libraries. No source file is compiled
differently per executable.

| Library           | Sources                         | Contents                                                                            |
|-------------------|---------------------------------|-------------------------------------------------------------------------------------|
| `wsched_core`     | `src/core/`                     | instance, solution model, channel ops, DP partitioning, heuristics, DP local search |
| `vns`             | `src/vns.cc`                    | VNS loop, parameterized by the local search                                         |
| `vrbsp_model`     | `src/ip/`                       | Gurobi VRBSP model and IP local search                                              |
| `brkga_decoders`  | `src/brkga/decoders.cc`         | BRKGA decoders, selected at run time with `--ACTIVE_DECODER`                        |
| `brkga`           | `src/brkga/`                    | BRKGA framework (OpenMP)                                                            |
| `col_gen`         | `src/colgen/master.cc`          | MD-VRBSP column-generation master loop, parameterized by the pricing                |
| `pricing_decoder` | `src/colgen/pricing_decoder.cc` | decoder of the pricing problem (link order → SINR-feasible slot)                    |
| `brkga_pricing`   | `src/colgen/brkga_pricing.cc`   | BRKGA pricing for `col_gen` (`mdvrbsp_col_gen_brkga`)                               |

`mdvrbsp_col_gen` prices exactly with Gurobi; `mdvrbsp_col_gen_brkga` prices
with a BRKGA (`--pricing_*` flags). Both append one CSV row with a header
to `--result_file` (default `col_gen_result.csv`) and log with absl; the
`pricing` column tells them apart.
Its loop stops when the BRKGA finds no improving column, so its final LP value
is not a proven lower bound.

## Reproducibility

Every executable accepts `--seed=<n>` (default 77). It seeds every random
number generator in the run: the heuristics' `gen`, and also the BRKGA
population and decoder RNGs in `brkga_decoder` and Gurobi's `Seed` parameter
in the Gurobi executables. BRKGA decoders draw from a per-thread generator
re-seeded from each chromosome, so with the same seed, parameters and binary,
results do not depend on the number of threads. VNS stops on wall-clock time,
so its runs are only reproducible up to where the time limit cuts them.

## Inputs

Solver inputs are JSON files (for example,
`instances/du/U_8/MD-VRBSP_U_8_1.json`). Pass the file path as the first
argument to `vns_pure`, `vrbsp_ip`, `mdvrbsp_col_gen`,
`mdvrbsp_col_gen_brkga`, or `brkga_decoder`.
The MD-VRBSP executable constructs the same `.json` path from its size,
instance index, and instance-directory arguments.

The loader uses nlohmann/json's `from_json` hook to parse `N`, `gamma`,
`noise`, `power_sender`, `receivers`, `senders`, `data_rates`, `SINR`, and
`overlap`. It derives distance, interference, bandwidth requirements and
channel sets. Missing `alfa` defaults to 3 and missing `T` defaults to `N`.
`to_json` serializes the input fields for round-tripping.
