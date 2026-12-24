// Column generation for the MD-VRBSP (minimum number of time slots).
//
// Master: one integer variable per column (a set of links that can share a
// time slot), minimise the number of columns used subject to every link
// being covered at least once. The relaxed master's covering duals pi are
// handed to a pricing routine, which returns columns with negative reduced
// cost (sum of pi over the column's links > 1). The loop stops when pricing
// returns no column; the integer master is then solved over all columns.
#ifndef COL_GEN_H
#define COL_GEN_H

#include "gurobi_c++.h"
#include <functional>
#include <string>
#include <vector>

// A column: the (sorted) links scheduled together in one time slot.
using Column = std::vector<int>;

// Pricing callback. `pi[l]` is the dual of link l's covering constraint;
// `iteration` is the 1-based column-generation loop count. Returns the
// improving columns found (empty = stop).
using PricingFn = std::function<std::vector<Column>(
    const std::vector<double> &pi, int iteration)>;

struct ColGenResult {
  int iterations = 0;    // pricing rounds
  int columns_added = 0; // columns added by pricing (excludes the initial N)
  double lp_bound = 0.0; // relaxed master objective at the last round
  double objective = 0.0; // integer master objective over all columns
};

// Runs the loop. Every file it writes (`<prefix>master<k>.lp`,
// `<prefix>masterFinal.lp`, and the appended objective in `<prefix>obj`) is
// prefixed with `file_prefix`.
ColGenResult solve_column_generation(GRBEnv &env, const PricingFn &price,
                                     const std::string &file_prefix = "");

#endif
