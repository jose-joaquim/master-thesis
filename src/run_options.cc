#include "run_options.h"
#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "basic.h"

ABSL_FLAG(uint32_t, seed, ::seed,
          "Seed for all random number generators (BRKGA population, decoders, "
          "heuristics, Gurobi).");

std::vector<char *> parse_run_options(int argc, char **argv) {
  std::vector<char *> positional = absl::ParseCommandLine(argc, argv);
  set_seed(absl::GetFlag(FLAGS_seed));
  return positional;
}

int gurobi_seed() { return static_cast<int>(current_seed() & 0x7fffffffu); }
