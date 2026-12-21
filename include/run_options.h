#ifndef MASTER_RUN_OPTIONS_H_
#define MASTER_RUN_OPTIONS_H_

// Command-line options shared by every executable (library: run_options).

#include "absl/flags/declare.h"
#include <cstdint>
#include <vector>

// Seed for every random number generator a run uses. Same seed, same
// parameters and same binary => same results.
ABSL_DECLARE_FLAG(uint32_t, seed);

// Parses absl flags (e.g. --seed=3), seeds `gen` with --seed and returns the
// positional arguments, with the program name at [0] like argv.
std::vector<char *> parse_run_options(int argc, char **argv);

// --seed clamped to Gurobi's Seed parameter range [0, 2^31 - 1].
int gurobi_seed();

#endif
