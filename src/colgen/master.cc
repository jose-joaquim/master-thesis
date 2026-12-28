#include "basic.h"
#include "col_gen.h"

#include "absl/flags/flag.h"
#include "absl/log/log.h"

#include <chrono>
#include <cmath>

using namespace std;

ABSL_FLAG(double, time_limit, 0.0,
          "seconds for the pricing loop (master LPs + pricing); when it runs "
          "out, the integer master is solved over the columns collected so "
          "far (0 = no limit)");
ABSL_FLAG(double, final_time_limit, 0.0,
          "Gurobi time limit in seconds for the final integer master "
          "(0 = no limit)");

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

ColGenResult solve_column_generation(GRBEnv &env, const PricingFn &price,
                                     const string &file_prefix) {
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

  int loops = 0;
  while (elapsed() < time_limit) {
    loops++;
    master.update();

    GRBModel relax = master.relax();
    relax.set(GRB_DoubleParam_IntFeasTol, 1e-5);
    relax.optimize();

    result.lp_bound = relax.get(GRB_DoubleAttr_ObjVal);
    cout << "relaxed master solved! objective: " << result.lp_bound << endl;
    vector<double> pi;
    for (int l = 0; l < instance.N; ++l)
      pi.emplace_back(relax.getConstr(l).get(GRB_DoubleAttr_Pi));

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
    cout << "added " << columns.size() << " column(s)" << endl;
  }

  if (!result.converged)
    LOG(WARNING) << "--time_limit reached after " << elapsed()
                 << " s: the LP value is not the LP optimum";
  cout << "column generation status: "
       << (result.converged ? "converged" : "time_limit") << endl;

  cout << "======================" << endl;
  cout << "solving last model" << endl;
  master.update();
  // master.write(file_prefix + "masterFinal.lp");
  master.set(GRB_DoubleParam_IntFeasTol, 1e-5);
  if (absl::GetFlag(FLAGS_final_time_limit) > 0)
    master.set(GRB_DoubleParam_TimeLimit,
               absl::GetFlag(FLAGS_final_time_limit));
  master.optimize();

  result.master_status = master.get(GRB_IntAttr_Status);
  cout << "final master status: " << gurobi_status_name(result.master_status)
       << endl;

  if (master.get(GRB_IntAttr_SolCount) == 0) {
    LOG(ERROR) << "the final master has no solution";
    result.objective = NAN;
    return result;
  }

  result.objective = master.get(GRB_DoubleAttr_ObjVal);
  FILE *obj = fopen((file_prefix + "obj").c_str(), "a");
  if (obj != nullptr) {
    fprintf(obj, "%lf\n", result.objective);
    fclose(obj);
  }
  cout << result.objective << endl;
  return result;
}
