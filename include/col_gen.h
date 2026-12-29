// Column generation for the MD-VRBSP (minimum number of time slots).
//
// Master: one integer variable per column (a set of links that can share a
// time slot), minimise the number of columns used subject to every link
// being covered at least once. The relaxed master's covering duals pi are
// handed to a pricing routine, which returns columns with negative reduced
// cost (sum of pi over the column's links > 1). The loop stops when pricing
// returns no column, or when --time_limit runs out; the integer master is then
// solved over all columns collected with the time left of --time_limit,
// starting from the last LP solution rounded up.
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
  double objective = 0.0; // integer master objective (start value if warm_start)
  bool converged = false; // pricing found no improving column (false: the
                          // --time_limit ran out first)
  // "converged" or "time_limit"; a pricing may override it (the exact
  // pricing sets "unproven" when it could not repair an infeasible slot).
  std::string colgen_status;
  std::string master_status; // Gurobi status of the final integer master, or
                             // warm_start if it returned no solution
  int links_dropped = 0;     // links removed by the exact pricing's SINR check
  double loop_time_s = 0.0;  // master LPs + pricing
  double final_time_s = 0.0; // final integer master
};

// Runs the loop and solves the final integer master. Progress is logged with
// absl LOG; the result is returned, not written.
ColGenResult solve_column_generation(GRBEnv &env, const PricingFn &price);

// Appends `result` as one row to the CSV file given by --result_file (default
// col_gen_result.csv), writing the header first if the file is new. `pricing`
// labels the row ("exact" or "brkga").
void append_col_gen_result(const ColGenResult &result,
                           const std::string &instance_path,
                           const std::string &pricing);

#endif
