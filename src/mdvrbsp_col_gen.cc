// MD-VRBSP column generation with exact (Gurobi) pricing.
#include "basic.h"
#include "col_gen.h"
#include "gurobi_c++.h"
#include "gurobi_c.h"
#include "pricing_decoder.h"
#include "run_options.h"

#include "absl/log/log.h"

#include <algorithm>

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

constexpr double kImprovementTol = 1e-6;

static vector<Column> exact_pricing(GRBEnv &env, const vector<double> &pi,
                                    int loops, double time_left) {
  GRBModel sub(env);
  vector<GRBVar> y;
  mt2 x;
  build_subproblem(sub, x, y, pi);

  // sub.write("sub" + to_string(loops) + ".lp");
  sub.set(GRB_DoubleParam_FeasibilityTol, 1e-9);
  sub.set(GRB_DoubleParam_IntFeasTol, 1e-9);
  if (time_left < GRB_INFINITY)
    sub.set(GRB_DoubleParam_TimeLimit, max(0.0, time_left));
  sub.optimize();

  if (sub.get(GRB_IntAttr_Status) != GRB_OPTIMAL) {
    cerr << "pricing not optimal, status " << sub.get(GRB_IntAttr_Status)
         << endl;
    return {};
  }
  cout << "sub solved! objective: " << sub.get(GRB_DoubleAttr_ObjVal) << endl;

  if (sub.get(GRB_DoubleAttr_ObjVal) <= 1.0 + kImprovementTol)
    return {};

  vector<int> channel_of(instance.N, -1);
  for (const auto &[ic, var] : x)
    if (var.get(GRB_DoubleAttr_X) > 0.5)
      channel_of[ic.first] = ic.second;

  int dropped = 0;
  for (vector<int> bad = sinr_violations(channel_of); !bad.empty();
       bad = sinr_violations(channel_of)) {
    const int worst = *min_element(bad.begin(), bad.end(),
                                   [&](int a, int b) { return pi[a] < pi[b]; });
    LOG(WARNING) << "round " << loops << ": link " << worst
                 << " fails the SINR test outside Gurobi's tolerances; "
                    "dropped from the column";
    channel_of[worst] = -1;
    ++dropped;
  }

  Column col;
  double value = 0.0;
  for (int l = 0; l < instance.N; ++l)
    if (channel_of[l] >= 0) {
      col.push_back(l);
      value += pi[l];
    }
  cout << "column check: dropped " << dropped << " of " << col.size() + dropped
       << " link(s)" << endl;

  if (value <= 1.0 + kImprovementTol) {
    LOG(WARNING) << "round " << loops
                 << ": repaired column no longer improves (sum pi = " << value
                 << "); stopping, the LP value is not proven optimal";
    cout << "column check: unrepairable" << endl;
    return {};
  }
  return {col};
}

int main(int argc, char *argv[]) {
  vector<char *> args = parse_run_options(argc, argv);
  load_instance(args[1]);

  try {
    GRBEnv env;
    env.set(GRB_IntParam_Seed, gurobi_seed());
    solve_column_generation(
        env, [&](const vector<double> &pi, int loops, double time_left) {
          return exact_pricing(env, pi, loops, time_left);
        });
  } catch (GRBException e) {
    cout << "Error code = " << e.getErrorCode() << endl;
    cout << e.getMessage() << endl;
  } catch (...) {
    cout << "Exception during optimization" << endl;
  }

  return 0;
}
