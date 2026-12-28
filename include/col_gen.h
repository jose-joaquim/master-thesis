// Column generation for the MD-VRBSP (minimum number of time slots).
//
// Master: one integer variable per column (a set of links that can share a
// time slot), minimise the number of columns used subject to every link
// being covered at least once. The relaxed master's covering duals pi are
// handed to a pricing routine, which returns columns with negative reduced
// cost (sum of pi over the column's links > 1). The loop stops when pricing
// returns no column, or when --time_limit runs out; the integer master is then
// solved over all columns collected (time-limited by --final_time_limit).
#ifndef COL_GEN_H
#define COL_GEN_H

#include "gurobi_c++.h"
#include <functional>
#include <string>
#include <vector>

// A column: the (sorted) links scheduled together in one time slot.
using Column = std::vector<int>;

// Pricing callback. `pi[l]` is the dual of link l's covering constraint;
// `iteration` is the 1-based column-generation loop count; `time_left` is the
// remaining --time_limit budget in seconds (GRB_INFINITY when unlimited).
// Returns the improving columns found (empty = stop).
using PricingFn = std::function<std::vector<Column>(
    const std::vector<double> &pi, int iteration, double time_left)>;

struct ColGenResult {
  int iterations = 0;    // pricing rounds
  int columns_added = 0; // columns added by pricing (excludes the initial N)
  double lp_bound = 0.0; // relaxed master objective at the last round
  double objective = 0.0; // integer master objective over all columns
  bool converged = false; // pricing found no improving column (false: the
                          // --time_limit ran out first)
  int master_status = 0;  // Gurobi status of the final integer master
};

// Runs the loop. It prints "column generation status: converged|time_limit"
// and "final master status: optimal|time_limit|..." to stdout. Every file it
// writes (`<prefix>master<k>.lp`, `<prefix>masterFinal.lp`, and the appended
// objective in `<prefix>obj`) is prefixed with `file_prefix`.
ColGenResult solve_column_generation(GRBEnv &env, const PricingFn &price,
                                     const std::string &file_prefix = "");

#endif
