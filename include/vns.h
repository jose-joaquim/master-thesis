#ifndef MASTER_VNS_H_
#define MASTER_VNS_H_

// Variable neighborhood search shared by vns_pure and vns_math_solver. The
// executables differ only in the local search and final reconstruction they
// pass in.

#include "basic.h"

struct VnsResult {
  Solution initial;    // constructive solution (CH_VRBSP), channels labelled
  Solution best_20mhz; // best solution found, in the 20 MHz representation
};

using LocalSearchFn = function<Solution(const Solution &)>;
using FinalizeFn = function<Solution(const VnsResult &)>;

VnsResult vns(const LocalSearchFn &local_search);

// Usage: <exe> <instance.json> <initial_out.json> <final_out.json>
// Runs vns, maps the result back with `finalize` and writes both solutions.
int vns_main(int argc, char **argv, const LocalSearchFn &local_search,
             const FinalizeFn &finalize);

#endif
