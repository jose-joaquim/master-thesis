#include "basic.h"
#include "col_gen.h"

#include "absl/flags/flag.h"
#include "absl/log/log.h"

#include <chrono>
#include <cmath>
#include <cstdio>

using namespace std;

ABSL_FLAG(double, time_limit, 0.0,
          "seconds for the whole run (master LPs, pricing and the final "
          "integer master); when it runs out during pricing, the integer "
          "master gets the time left over the columns collected so far "
          "(0 = no limit)");
ABSL_FLAG(string, result_file, "col_gen_result.csv",
          "CSV file the result row is appended to (header written if new)");

namespace {

string gurobi_status_name(int status) {
  switch (status) {
  case GRB_OPTIMAL:
    return "optimal";
  case GRB_TIME_LIMIT:
    return "time_limit";
  case GRB_INFEASIBLE:
    return "infeasible";
  case GRB_INTERRUPTED:
    return "interrupted";
  default:
    return "gurobi_status_" + to_string(status);
  }
}

} // namespace

ColGenResult solve_column_generation(GRBEnv &env, const PricingFn &price) {
  const auto start = chrono::steady_clock::now();
  const auto elapsed = [&start] {
    return chrono::duration<double>(chrono::steady_clock::now() - start)
        .count();
  };
  const double time_limit = absl::GetFlag(FLAGS_time_limit) > 0
                                ? absl::GetFlag(FLAGS_time_limit)
                                : GRB_INFINITY;

  ColGenResult result;
  GRBModel master(env);

  // L_0: |L| time slots, one per link.
  vector<GRBVar> vars;
  for (int l = 0; l < instance.N; ++l)
    vars.emplace_back(master.addVar(0.0, GRB_INFINITY, 1.0, GRB_INTEGER,
                                    "sol0_" + to_string(l)));

  vector<GRBConstr> masterConstrs;
  for (int l = 0; l < instance.N; ++l)
    masterConstrs.emplace_back(
        master.addConstr(vars[l] >= 1.0, "link" + to_string(l)));

  // Last LP solution, one value per master variable; rounded up, it is a
  // feasible start for the final integer master (a covering stays covered).
  vector<double> lp_x;

  int loops = 0;
  while (elapsed() < time_limit) {
    loops++;
    master.update();

    GRBModel relax = master.relax();
    relax.set(GRB_DoubleParam_IntFeasTol, 1e-5);
    relax.optimize();

    result.lp_bound = relax.get(GRB_DoubleAttr_ObjVal);
    LOG(INFO) << "round " << loops << ": relaxed master objective "
              << result.lp_bound;
    vector<double> pi;
    for (int l = 0; l < instance.N; ++l)
      pi.emplace_back(relax.getConstr(l).get(GRB_DoubleAttr_Pi));
    lp_x.clear();
    for (int k = 0; k < relax.get(GRB_IntAttr_NumVars); ++k)
      lp_x.push_back(relax.getVar(k).get(GRB_DoubleAttr_X));

    const vector<Column> columns = price(pi, loops, time_limit - elapsed());
    result.iterations = loops;
    if (columns.empty()) {
      result.converged = elapsed() < time_limit;
      break;
    }

    int k = 0;
    for (const Column &links : columns) {
      GRBColumn col;
      for (int l : links)
        col.addTerm(1.0, masterConstrs[l]);

      vars.emplace_back(
          master.addVar(0.0, GRB_INFINITY, 1.0, GRB_INTEGER, col,
                        "slot" + to_string(loops) + "_" + to_string(k++)));
    }
    result.columns_added += int(columns.size());
    LOG(INFO) << "round " << loops << ": added " << columns.size()
              << " column(s)";
  }

  result.loop_time_s = elapsed();
  result.colgen_status = result.converged ? "converged" : "time_limit";
  if (!result.converged)
    LOG(WARNING) << "--time_limit reached after " << result.loop_time_s
                 << " s: the LP value is not the LP optimum";
  LOG(INFO) << "column generation status: " << result.colgen_status;

  LOG(INFO) << "solving the final integer master";
  master.update();
  master.set(GRB_DoubleParam_IntFeasTol, 1e-5);
  if (time_limit < GRB_INFINITY)
    master.set(GRB_DoubleParam_TimeLimit, max(0.0, time_limit - elapsed()));
  // The time left may be ~0, so start from a known feasible solution: the
  // last LP solution rounded up (columns added after it start at 0), or one
  // slot per link if no LP was solved.
  double start_objective = 0.0;
  for (size_t k = 0; k < vars.size(); ++k) {
    double start_value = k < size_t(instance.N) ? 1.0 : 0.0;
    if (!lp_x.empty())
      start_value = k < lp_x.size() ? ceil(lp_x[k] - 1e-9) : 0.0;
    vars[k].set(GRB_DoubleAttr_Start, start_value);
    start_objective += start_value;
  }
  master.optimize();
  result.final_time_s = elapsed() - result.loop_time_s;

  result.master_status = gurobi_status_name(master.get(GRB_IntAttr_Status));
  LOG(INFO) << "final master status: " << result.master_status;

  // With no time left Gurobi may stop before reading the start, so it reports
  // no solution. The start is feasible by construction: report its value.
  if (master.get(GRB_IntAttr_SolCount) == 0) {
    LOG(WARNING) << "the final master stopped with status "
                 << result.master_status
                 << " and no solution; reporting the start solution, value "
                 << start_objective;
    result.master_status = "warm_start";
    result.objective = start_objective;
    return result;
  }

  result.objective = master.get(GRB_DoubleAttr_ObjVal);
  LOG(INFO) << "objective " << result.objective << ", LP value "
            << result.lp_bound;
  return result;
}

void append_col_gen_result(const ColGenResult &result,
                           const string &instance_path,
                           const string &pricing) {
  const string path = absl::GetFlag(FLAGS_result_file);
  FILE *probe = fopen(path.c_str(), "r");
  const bool new_file = probe == nullptr;
  if (probe != nullptr)
    fclose(probe);

  FILE *out = fopen(path.c_str(), "a");
  if (out == nullptr)
    LOG(FATAL) << "cannot open the result file " << path;
  if (new_file)
    fprintf(out, "instance,seed,pricing,colgen_status,master_status,objective,"
                 "lp_bound,iterations,columns_added,links_dropped,"
                 "loop_time_s,final_time_s\n");
  // A missing objective (no solution) is written as an empty field.
  const string objective =
      isnan(result.objective) ? "" : to_string(result.objective);
  fprintf(out, "%s,%u,%s,%s,%s,%s,%lf,%d,%d,%d,%lf,%lf\n",
          instance_path.c_str(), current_seed(), pricing.c_str(),
          result.colgen_status.c_str(), result.master_status.c_str(),
          objective.c_str(), result.lp_bound, result.iterations,
          result.columns_added, result.links_dropped, result.loop_time_s,
          result.final_time_s);
  fclose(out);
}
