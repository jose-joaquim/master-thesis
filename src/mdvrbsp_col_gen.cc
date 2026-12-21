#include "basic.h"
#include "gurobi_c++.h"
#include "gurobi_c.h"
#include "run_options.h"

using namespace std;
using mt3 = map<tuple<int, int, int>, GRBVar>;

bool canTransmitUsing(int i, int c) {
  return definitelyGreaterThan(instance.DR[11][cToBIdx(c)], instance.GMM[i]) ||
         approximatelyEqual(instance.DR[11][cToBIdx(c)], instance.GMM[i]);
}

void build_subproblem(GRBModel &model, mt3 &x, vector<GRBVar> &y,
                      vector<double> pi) {
  // variables
  printf("variables...\n");

  for (int i = 0; i < instance.N; ++i)
    y.push_back(model.addVar(0.0, 1.0, pi[i], GRB_BINARY, "y" + to_string(i)));

  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < C; ++c)
      for (int m = 0; m < M; ++m)
        if (canTransmitUsing(i, c))
          x[{i, c, m}] = model.addVar(0.0, 1.0, 0.0, GRB_BINARY,
                                      "x" + to_string(i) + "," + to_string(c) +
                                          "," + to_string(m));

  // constraints
  model.update();

  printf("constraints...\n");
  for (int i = 0; i < instance.N; ++i) {
    GRBLinExpr expr = 0;
    for (int c = 0; c < C; ++c)
      if (canTransmitUsing(i, c))
        for (int m = 0; m < M; ++m)
          expr += x[{i, c, m}];

    model.addConstr(expr == y[i], "y==sum(x)_" + to_string(i));
  }

  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < C; ++c)
      if (canTransmitUsing(i, c))
        for (int m = 0; m < M; ++m) {
          GRBLinExpr noise = -instance.BM[i] * (1 - x[{i, c, m}]);

          for (int u = 0; u < instance.N; ++u)
            for (int c_ = 0; c_ < C; ++c_)
              if (canTransmitUsing(u, c_))
                if (u != i && instance.overlap[c][c_]) {
                  for (int m_ = 0; m_ < M; ++m_)
                    noise += instance.AFF[u][i] * x[{u, c_, m_}];
                }

          double sinr_at_channel =
              instance.AFF[i][i] / instance.B[i][cToBIdx(c)] - instance.NOI;
          model.addConstr(x[{i, c, m}] * sinr_at_channel >= noise,
                          "sinr>=noise_" + to_string(i) + "_" + to_string(c) +
                              "_" + to_string(m));
        }

  model.set(GRB_IntAttr_ModelSense, GRB_MAXIMIZE);
}

int main(int argc, char *argv[]) {
  vector<char *> args = parse_run_options(argc, argv);
  load_instance(args[1]);

  try {
    GRBEnv env;
    env.set(GRB_IntParam_Seed, gurobi_seed());
    GRBModel master(env);

    // L_0: |L| time-slots, cada um com os links alocados no canal de 160 MHz
    vector<GRBVar> vars;
    for (int l = 0; l < instance.N; ++l)
      vars.emplace_back(master.addVar(0.0, GRB_INFINITY, 1.0, GRB_INTEGER,
                                      "sol0_" + to_string(l)));

    // sum_{l \in L} \sum_{c \in C} \sum_{t \in instance.T} x_{l}^{ct} >= 1
    vector<GRBConstr> masterConstrs;
    for (int l = 0; l < instance.N; ++l)
      masterConstrs.emplace_back(
          master.addConstr(vars[l] >= 1.0, "link" + to_string(l)));

    int loops = 0;
    while (true) {
      loops++;
      master.update();
      master.write("master" + to_string(loops) + ".lp");

      GRBModel relax = master.relax();
      relax.set(GRB_DoubleParam_IntFeasTol, 1e-5);
      relax.set(GRB_IntParam_LogToConsole, 0);
      relax.optimize();

      cout << "relaxed master solved! objective: "
           << relax.get(GRB_DoubleAttr_ObjVal) << endl;
      vector<double> pi;
      for (int l = 0; l < instance.N; ++l)
        pi.emplace_back(relax.getConstr(l).get(GRB_DoubleAttr_Pi));

      GRBModel sub(env);
      vector<GRBVar> y;
      mt3 x;
      build_subproblem(sub, x, y, pi);

      sub.write("sub" + to_string(loops) + ".lp");
      sub.set(GRB_IntParam_LogToConsole, 0);
      sub.optimize();

      if (sub.get(GRB_IntAttr_Status) != GRB_OPTIMAL) {
        cerr << "pricing not optimal, status " << sub.get(GRB_IntAttr_Status)
             << endl;
        break;
      }
      cout << "sub solved! objective: " << sub.get(GRB_DoubleAttr_ObjVal)
           << endl;

      double reducedCost = 1 - sub.get(GRB_DoubleAttr_ObjVal);
      if (approximatelyEqual(reducedCost, 0.0) ||
          definitelyGreaterThan(reducedCost, 0.0))
        break;

      GRBColumn col;
      for (int l = 0; l < instance.N; ++l)
        if (y[l].get(GRB_DoubleAttr_X) > 0.5)
          col.addTerm(1.0, masterConstrs[l]);

      vars.emplace_back(master.addVar(0.0, GRB_INFINITY, 1.0, GRB_INTEGER, col,
                                      "slot" + to_string(loops)));
    }

    cout << "======================" << endl;
    cout << "solving last model" << endl;
    master.update();
    master.write("masterFinal.lp");
    master.set(GRB_IntParam_LogToConsole, 0);
    master.set(GRB_DoubleParam_IntFeasTol, 1e-5);
    master.optimize();

    FILE *obj = fopen("obj", "a");
    fprintf(obj, "%lf\n", master.get(GRB_DoubleAttr_ObjVal));
    fclose(obj);
    cout << master.get(GRB_DoubleAttr_ObjVal) << endl;
  } catch (GRBException e) {
    cout << "Error code = " << e.getErrorCode() << endl;
    cout << e.getMessage() << endl;
  } catch (...) {
    cout << "Exception during optimization" << endl;
  }

  return 0;
}
