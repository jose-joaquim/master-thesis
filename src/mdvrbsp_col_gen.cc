// MD-VRBSP column generation with exact (Gurobi) pricing.
#include "basic.h"
#include "col_gen.h"
#include "gurobi_c++.h"
#include "gurobi_c.h"
#include "run_options.h"

using namespace std;
using mt2 = map<pair<int, int>, GRBVar>;

bool canTransmitUsing(int i, int c) {
  return definitelyGreaterThan(instance.DR[11][cToBIdx(c)], instance.GMM[i]) ||
         approximatelyEqual(instance.DR[11][cToBIdx(c)], instance.GMM[i]);
}

void build_subproblem(GRBModel &model, mt2 &x, vector<GRBVar> &y,
                      vector<double> pi) {
  // variables
  printf("variables...\n");

  for (int i = 0; i < instance.N; ++i)
    y.push_back(model.addVar(0.0, 1.0, pi[i], GRB_BINARY, "y" + to_string(i)));

  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < C; ++c)
      if (canTransmitUsing(i, c))
        x[{i, c}] = model.addVar(0.0, 1.0, 0.0, GRB_BINARY,
                                 "x" + to_string(i) + "," + to_string(c));

  // constraints
  model.update();

  printf("constraints...\n");
  for (int i = 0; i < instance.N; ++i) {
    GRBLinExpr expr = 0;
    for (int c = 0; c < C; ++c)
      if (canTransmitUsing(i, c))
        expr += x[{i, c}];

    model.addConstr(expr == y[i], "y==sum(x)_" + to_string(i));
  }

  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < C; ++c)
      if (canTransmitUsing(i, c)) {
        GRBLinExpr noise = -instance.BM[i] * (1 - x[{i, c}]);

        for (int u = 0; u < instance.N; ++u)
          for (int c_ = 0; c_ < C; ++c_)
            if (canTransmitUsing(u, c_))
              if (u != i && instance.overlap[c][c_])
                noise += instance.AFF[u][i] * x[{u, c_}];

        double sinr_at_channel =
            instance.AFF[i][i] / instance.B[i][cToBIdx(c)] - instance.NOI;
        model.addConstr(x[{i, c}] * sinr_at_channel >= noise,
                        "sinr>=noise_" + to_string(i) + "_" + to_string(c));
      }

  model.set(GRB_IntAttr_ModelSense, GRB_MAXIMIZE);
}

// Solves the pricing sub-problem to optimality and returns its column when
// the reduced cost 1 - sum(pi y) is negative.
static vector<Column> exact_pricing(GRBEnv &env, const vector<double> &pi,
                                    int loops) {
  GRBModel sub(env);
  vector<GRBVar> y;
  mt2 x;
  build_subproblem(sub, x, y, pi);

  // sub.write("sub" + to_string(loops) + ".lp");
  sub.set(GRB_IntParam_LogToConsole, 0);
  sub.optimize();

  if (sub.get(GRB_IntAttr_Status) != GRB_OPTIMAL) {
    cerr << "pricing not optimal, status " << sub.get(GRB_IntAttr_Status)
         << endl;
    return {};
  }
  cout << "sub solved! objective: " << sub.get(GRB_DoubleAttr_ObjVal) << endl;

  double reducedCost = 1 - sub.get(GRB_DoubleAttr_ObjVal);
  if (approximatelyEqual(reducedCost, 0.0) ||
      definitelyGreaterThan(reducedCost, 0.0))
    return {};

  Column col;
  for (int l = 0; l < instance.N; ++l)
    if (y[l].get(GRB_DoubleAttr_X) > 0.5)
      col.push_back(l);
  return {col};
}

int main(int argc, char *argv[]) {
  vector<char *> args = parse_run_options(argc, argv);
  load_instance(args[1]);

  try {
    GRBEnv env;
    env.set(GRB_IntParam_Seed, gurobi_seed());
    solve_column_generation(env, [&](const vector<double> &pi, int loops) {
      return exact_pricing(env, pi, loops);
    });
  } catch (GRBException e) {
    cout << "Error code = " << e.getErrorCode() << endl;
    cout << e.getMessage() << endl;
  } catch (...) {
    cout << "Exception during optimization" << endl;
  }

  return 0;
}
