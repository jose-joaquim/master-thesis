// Gurobi VRBSP integer program and the VNS local search built on it.
#include "vrbsp_ip.h"
#include "run_options.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <numeric>
#include <random>
#include <set>
#include <string>

void couple(GRBModel *model, GRBVar y[][BAND][M], GRBVar x[][C]) {
  for (int i = 0; i < instance.N; ++i)
    for (int b = 0; b < 4; ++b) {
      GRBLinExpr expr1 = 0, expr2 = 0;

      for (int m = 0; m < 12; ++m)
        expr1 += y[i][b][m];

      for (const int c : instance.C_b[b])
        expr2 += x[i][c];

      model->addConstr(expr1 <= expr2,
                       "couple" + to_string(i) + "," + to_string(b));
    }
}

void unique(GRBModel *model, GRBVar x[][C]) {
  for (int i = 0; i < instance.N; ++i) {
    GRBLinExpr expr = 0;
    for (int c = 0; c < C; ++c)
      expr += x[i][c];

    model->addConstr(expr <= 1, "unique" + to_string(i));
  }
}

void ch_overlap(GRBModel *model, GRBVar z[][C], GRBVar x[][C]) {
  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < C; ++c) {
      GRBLinExpr expr = 0;

      for (int c1 = 0; c1 < C; ++c1)
        if (instance.overlap[c1][c])
          expr += x[i][c1];

      model->addConstr(z[i][c] == expr,
                       "over" + to_string(i) + "," + to_string(c));
    }
}

void interch(GRBModel *model, GRBVar z[][C], GRBVar Iij[][C]) {
  for (int i = 0; i < instance.N; ++i) {
    for (int c = 0; c < C; ++c) {
      GRBLinExpr expr = 0;

      for (int j = 0; j < instance.N; ++j) {
        if (i == j)
          continue;

        expr += instance.AFF[j][i] * z[j][c];
        // for (int c1 = 0; c1 < C; ++c1)
        //   if (instance.overlap[c][c1])
        //     expr += instance.AFF[j][i] * z[j][c1];
      }

      model->addConstr(Iij[i][c] == expr,
                       "interch" + to_string(i) + "," + to_string(c));
    }
  }
}

void bigG(GRBModel *model, GRBVar I[], GRBVar Iij[][C], GRBVar x[][C]) {
  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < C; ++c)
      model->addConstr(I[i] >= Iij[i][c] - instance.BM[i] * (1 - x[i][c]),
                       "bigG" + to_string(i) + "," + to_string(c));
}

void bigL(GRBModel *model, GRBVar I[], GRBVar Iij[][C], GRBVar x[][C]) {
  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < C; ++c)
      model->addConstr(I[i] <= Iij[i][c] + instance.BM[i] * (1 - x[i][c]),
                       "bigL" + to_string(i) + "," + to_string(c));
}

void interference(GRBModel *model, GRBVar I[], GRBVar x[][45]) {
  // try {
  //   for (const auto &[i, _] : I) {
  //     GRBQuadExpr expr = 0;
  //
  //     for (const auto &[j, _] : I) {
  //       if (i == j)
  //         continue;
  //
  //       for (const auto &[c, _] : x[i]) {
  //         for (const auto &[t1, _] : x[i][c]) {
  //
  //           for (const auto &[c2, _] : x[j]) {
  //             if (!instance.overlap[c][c2])
  //               continue;
  //
  //             for (const auto &[t2, _] : x[j][c2]) {
  //               if (t1 != t2)
  //                 continue;
  //
  //               expr += instance.AFF[j][i] * (x[i][c][t1] * x[j][c2][t1]);
  //             }
  //           }
  //         }
  //       }
  //     }
  //
  //     string name = "interference" + to_string(i);
  //     model->addQConstr(I[i] == expr, name);
  //   }
  // } catch (GRBException e) {
  //   cout << e.getErrorCode() << endl;
  //   exit(10);
  // }
}

void sinr(GRBModel *model, GRBVar I[], GRBVar y[][BAND][M]) {
  for (int i = 0; i < instance.N; ++i) {
    GRBLinExpr expr = 0;

    for (int b = 0; b < 4; ++b)
      for (int m = 0; m < 12; ++m)
        expr += (instance.AFF[i][i] / instance.SINR[m][b] - instance.NOI) *
                y[i][b][m];

    model->addConstr(I[i] <= expr, "sinr" + to_string(i));
  }
}

class mycallback : public GRBCallback {
public:
  map<pair<int, int>, GRBVar> x;
  map<pair<int, pair<int, int>>, GRBVar> y;
  mycallback(map<pair<int, int>, GRBVar> x_,
             map<pair<int, pair<int, int>>, GRBVar> y_)
      : x(x_), y(y_) {}

protected:
  void callback() {
    try {
      if (where == GRB_CB_MIPSOL) {
        // MIP solution callback
        vector<Channel> channels;
        for (int c = 0; c < C; ++c) {
          Channel ch(ChannelIdToBandwidth(c), {});
          ch.ix = c;

          for (int i = 0; i < instance.N; ++i) {
            double x_val = getSolution(x[{i, c}]);
            if (approximatelyEqual(x_val, 1.0))
              ch.connections.push_back(i);
          }

          if (!ch.connections.empty())
            channels.push_back(ch);
        }

        if (channels.empty())
          return;

        TimeSlot ts(channels);
        vector<TimeSlot> tss{ts};
        Solution sol(tss);
        computeThroughput(sol);
        Solution seila = convertTo20MhzSol(sol);
        Solution after_ls = local_search_dp(seila);

        Solution best_multiple = multipleRepresentation(after_ls);
        double dp_of = optimal_partitioning_global(best_multiple, false);
        Solution inc = best_multiple.get_optimal_solution();
        computeThroughput(inc);
        //
        double obj = getDoubleInfo(GRB_CB_MIPSOL_OBJ);
        if (definitelyGreaterThan(dp_of, obj)) {
          printf("aaaaa %lf %lf\n", dp_of, obj);

          assert(approximatelyEqual(dp_of, obj) ||
                 definitelyGreaterThan(dp_of, obj));

          for (int i = 0; i < instance.N; ++i) {
            for (int c = 0; c < C; ++c)
              setSolution(x[{i, c}], 0.0);

            for (int b = 0; b < BAND; ++b)
              for (int m = 0; m < M; ++m)
                setSolution(y[{i, {b, m}}], 0.0);
          }

          for (const Channel &ch : inc(0).channels) {
            for (const Connection &conn : ch.connections) {
              if (conn.mcs < 0)
                continue;
              printf("%d %d %d\n", conn.id, conn.mcs, ch.ix);
              assert(conn.mcs >= 0);
              setSolution(x[{conn.id, ch.ix}], 1.0);
              if (conn.mcs > 0)
                setSolution(y[{conn.id, {cToBIdx(ch.bandwidth), conn.mcs - 1}}],
                            1.0);
            }
          }

          double new_obj = useSolution();
          printf("new obj is %lf\n", new_obj);
        }
        // printf("%lf %lf %lf\n", dp_of, sol.throughput_, obj);
      }
    } catch (GRBException e) {
      cout << "Error number: " << e.getErrorCode() << endl;
      cout << e.getMessage() << endl;
    } catch (...) {
      cout << "Error during callback" << endl;
    }
  }
};

Solution vrbsp(misi &connections_channels) {
  GRBEnv env;
  env.set(GRB_IntParam_Seed, gurobi_seed());
  GRBModel *model = new GRBModel(env);

  GRBVar I[2048];
  GRBVar x[2048][C], z[2048][C], Iij[2048][C];
  GRBVar y[2048][BAND][M];

  vector<int> links;
  if (!connections_channels.empty())
    for (const auto &[l, _] : connections_channels)
      links.push_back(l);
  else
    for (int i = 0; i < instance.N; ++i) {
      links.push_back(i);

      for (int c = 0; c < 45; ++c)
        connections_channels[i].insert(c);
    }

  // variables
  // printf("variables...\n");
  var_x(model, x, connections_channels);
  var_y(model, y, connections_channels);
  var_z(model, z, connections_channels);
  var_Iij(model, Iij, connections_channels);
  var_I(model, I, connections_channels);
  // constraints
  model->update();
  // printf("constraints...\n");
  unique(model, x);
  couple(model, y, x);
  // // interference_non_linear(model, I, x);
  ch_overlap(model, z, x);
  interch(model, z, Iij);
  bigG(model, I, Iij, x);
  bigL(model, I, Iij, x);
  sinr(model, I, y);
  //
  model->update();
  model->set(GRB_IntAttr_ModelSense, GRB_MAXIMIZE);

  // map<pair<int, int>, GRBVar> x_map;
  // map<pair<int, pair<int, int>>, GRBVar> y_map;
  // for (int i = 0; i < instance.N; ++i) {
  //   for (int c = 0; c < C; ++c)
  //     x_map[{i, c}] = x[i][c];
  //
  //   for (int b = 0; b < BAND; ++b)
  //     for (int m = 0; m < M; ++m)
  //       y_map[{i, {b, m}}] = y[i][b][m];
  // }
  //
  // mycallback cb(x_map, y_map);
  // model->setCallback(&cb);
  GRBModel relaxed = model->relax();
  relaxed.set(GRB_IntAttr_ModelSense, GRB_MAXIMIZE);
  relaxed.write("model.lp");
  relaxed.optimize();

  return Solution();
  model->set(GRB_DoubleParam_TimeLimit, 100.0);
  model->optimize();

  if (model->get(GRB_IntAttr_Status) != GRB_INFEASIBLE) {
    // assert(model->get(GRB_IntAttr_SolCount) != 0);
    // model->write("sol.sol");
    //
    // vector<map<int, vector<int>>> grb_sol(instance.T);
    //
    // for (const auto &[j, channels] : x)
    //   for (const auto &[c, time_slots] : x[j])
    //     for (const auto &[t, _] : x[j][c])
    //       if (approximatelyEqual(x[j][c][t].get(GRB_DoubleAttr_X), 1.0))
    //         grb_sol[t][c].push_back(j);
    //
    // Solution ret;
    // for (const map<int, vector<int>> time_slot : grb_sol) {
    //   TimeSlot ts;
    //   for (const auto &[ch, connections] : time_slot) {
    //     Channel channel(ChannelIdToBandwidth(ch), {});
    //
    //     for (const int j : connections)
    //       channel.connections.push_back(Connection{j});
    //
    //     ts.channels.push_back(channel);
    //   }
    //
    //   ret.slots.push_back(ts);
    // }
    //
    // computeThroughput(ret);
    // return ret;
  }

  assert(false);
  return Solution();
};

// Build INTEGER PROGRAM
void var_y(GRBModel *model, GRBVar y[][BAND][M], misi &connection_channels) {
  int cnt = 0;
  for (int i = 0; i < instance.N; ++i)
    for (int b = 0; b < 4; ++b)
      for (int m = 0; m < 12; ++m, ++cnt)
        y[i][b][m] = model->addVar(0.0, 1.0, instance.DR[m][b], GRB_BINARY,
                                   "y" + to_string(i) + "," + to_string(b) +
                                       "," + to_string(m));
  printf("Created %d y_vars\n", cnt);
}

void var_x(GRBModel *model, GRBVar x[][C], misi &connection_channels) {
  int cnt = 0;
  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < C; ++c, ++cnt)
      x[i][c] = model->addVar(0.0, 1.0, 0.0, GRB_BINARY,
                              "x" + to_string(i) + "," + to_string(c));

  printf("Created %d x_vars\n", cnt);
}

void var_t(GRBModel *model, GRBVar *t, vector<int> &links,
           misi &mapping_i_channels) {
  t = new GRBVar[instance.T];
  for (int i = 0; i < instance.T; ++i) {
    string name = "t" + to_string(i);
    t[i] = model->addVar(0.0, 1.0, 1.0, GRB_BINARY, name);
  }
}

void var_I(GRBModel *model, GRBVar I[], misi &mapping_i_channels) {
  int cnt = 0;

  for (int i = 0; i < instance.N; ++i, ++cnt)
    I[i] = model->addVar(0.0, GRB_INFINITY, 0.0, GRB_CONTINUOUS,
                         "I" + to_string(i));

  printf("Created %d I_vars\n", cnt);
}

void var_Iij(GRBModel *model, GRBVar Iij[][C], misi &connection_channels) {
  int cnt = 0;

  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < 45; ++c, ++cnt)
      Iij[i][c] = model->addVar(0.0, GRB_INFINITY, 0.0, GRB_CONTINUOUS,
                                "Iij" + to_string(i) + "," + to_string(c));

  printf("Created %d Iij_vars\n", cnt);
}

void var_z(GRBModel *model, GRBVar z[][C], misi &connection_channels) {
  int cnt = 0;

  for (int i = 0; i < instance.N; i++)
    for (int c = 0; c < 45; ++c, ++cnt)
      z[i][c] = model->addVar(0.0, 1.0, 0.0, GRB_BINARY,
                              "z" + to_string(i) + "," + to_string(c));

  printf("Created %d z_vars\n", cnt);
}

Solution local_search_ip(const Solution &sol20) {
  Solution best_found = sol20;
  bool improved;
  do {
    improved = false;

    for (int i = 0; i < instance.N; ++i) {
      misi mapping;

      set<int> free_connections;
      for (int j = 0; j < instance.N; ++j)
        free_connections.insert(j);

      for (const TimeSlot &ts : sol20.slots)
        for (const Channel &ch : ts.channels)
          for (const Connection &conn : ch.connections)
            if (conn.id != i) {
              for (int o_c = 0; o_c < 45; ++o_c)
                if (instance.overlap[ch.ix][o_c])
                  mapping[conn.id].insert(o_c);

              free_connections.erase(conn.id);
            }

      for (const int j : free_connections)
        for (int c = 0; c < 45; ++c)
          mapping[j].insert(c);

      Solution opt = vrbsp(mapping);
      if (opt > best_found) {
        // need to revert opt back to 20MHz
        // best_found = revert(opt);
        improved = true;
      }
    }

    // Repeate while finding improvements
  } while (improved);

  return best_found;
}
