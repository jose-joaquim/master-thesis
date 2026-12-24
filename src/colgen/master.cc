#include "basic.h"
#include "col_gen.h"

using namespace std;

ColGenResult solve_column_generation(GRBEnv &env, const PricingFn &price,
                                     const string &file_prefix) {
  ColGenResult result;
  GRBModel master(env);

  // L_0: |L| time slots, one per link.
  vector<GRBVar> vars;
  for (int l = 0; l < instance.N; ++l)
    vars.emplace_back(master.addVar(0.0, GRB_INFINITY, 1.0, GRB_INTEGER,
                                    "sol0_" + to_string(l)));

  // every link is covered by at least one chosen column
  vector<GRBConstr> masterConstrs;
  for (int l = 0; l < instance.N; ++l)
    masterConstrs.emplace_back(
        master.addConstr(vars[l] >= 1.0, "link" + to_string(l)));

  int loops = 0;
  while (true) {
    loops++;
    master.update();
    // master.write(file_prefix + "master" + to_string(loops) + ".lp");

    GRBModel relax = master.relax();
    relax.set(GRB_DoubleParam_IntFeasTol, 1e-5);
    relax.set(GRB_IntParam_LogToConsole, 0);
    relax.optimize();

    result.lp_bound = relax.get(GRB_DoubleAttr_ObjVal);
    cout << "relaxed master solved! objective: " << result.lp_bound << endl;
    vector<double> pi;
    for (int l = 0; l < instance.N; ++l)
      pi.emplace_back(relax.getConstr(l).get(GRB_DoubleAttr_Pi));

    const vector<Column> columns = price(pi, loops);
    result.iterations = loops;
    if (columns.empty())
      break;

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

  cout << "======================" << endl;
  cout << "solving last model" << endl;
  master.update();
  // master.write(file_prefix + "masterFinal.lp");
  master.set(GRB_IntParam_LogToConsole, 0);
  master.set(GRB_DoubleParam_IntFeasTol, 1e-5);
  master.optimize();

  result.objective = master.get(GRB_DoubleAttr_ObjVal);
  FILE *obj = fopen((file_prefix + "obj").c_str(), "a");
  if (obj != nullptr) {
    fprintf(obj, "%lf\n", result.objective);
    fclose(obj);
  }
  cout << result.objective << endl;
  return result;
}
