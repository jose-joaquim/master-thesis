#include "absl/flags/flag.h"
#include "absl/log/globals.h"
#include "absl/log/initialize.h"
#include "absl/log/log.h"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <string>
#include <tuple>

#include "basic.h"
#include "gurobi_c++.h"
#include "pricing_decoder.h"
#include "run_options.h"

using namespace std;

ABSL_FLAG(double, time_limit, 3600.0, "Gurobi time limit in seconds");
ABSL_FLAG(bool, pairwise, true,
          "add the pairwise conflict cuts (F2); false gives F1 plus slot "
          "symmetry breaking");
ABSL_FLAG(string, result_file, "mdvrbsp_ip_result.csv",
          "CSV file the result row is appended to (header written if new)");

using mt3 = map<tuple<int, int, int>, GRBVar>;

// -------------- variables --------------------

void wls_var_x(GRBModel *model, mt3 &x) {
  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < C; ++c)
      for (int t = 0; t < instance.T; ++t)
        x[{i, c, t}] = model->addVar(0.0, 1.0, 0.0, GRB_BINARY,
                                     "x" + to_string(i) + "," + to_string(c) +
                                         "," + to_string(t));
  LOG(INFO) << "created " << x.size() << " x vars";
}

void wls_var_z(GRBModel *model, mt3 &z) {
  for (int i = 0; i < instance.N; i++)
    for (int c = 0; c < C; ++c)
      for (int t = 0; t < instance.T; ++t)
        z[{i, c, t}] = model->addVar(0.0, 1.0, 0.0, GRB_BINARY,
                                     "z" + to_string(i) + "," + to_string(c) +
                                         "," + to_string(t));
  LOG(INFO) << "created " << z.size() << " z vars";
}

void wls_var_Iij(GRBModel *model, mt3 &Iij) {
  for (int i = 0; i < instance.N; ++i)
    for (int c = 0; c < C; ++c)
      for (int t = 0; t < instance.T; ++t)
        Iij[{i, c, t}] = model->addVar(0.0, GRB_INFINITY, 0.0, GRB_CONTINUOUS,
                                       "Iij" + to_string(i) + "," +
                                           to_string(c) + "," + to_string(t));
  LOG(INFO) << "created " << Iij.size() << " Iij vars";
}

void wls_var_I(GRBModel *model, GRBVar *&I) {
  I = new GRBVar[instance.N];
  for (int i = 0; i < instance.N; ++i)
    I[i] = model->addVar(0.0, GRB_INFINITY, 0.0, GRB_CONTINUOUS,
                         "I" + to_string(i));
  LOG(INFO) << "created " << instance.N << " I vars";
}

void wls_var_t(GRBModel *model, GRBVar *&t) {
  t = new GRBVar[instance.T];
  for (int i = 0; i < instance.T; ++i) {
    string name = "t" + to_string(i);
    t[i] = model->addVar(0.0, 1.0, 1.0, GRB_BINARY, name);
  }
  LOG(INFO) << "created " << instance.T << " t vars";
}

// -------------- constraints ------------------

inline void symmetry1(GRBModel *model, GRBVar *t) {
  int cnt = 0;
  for (int i = 0; i < instance.T - 1; ++i) {
    string name = "ts" + to_string(i);
    model->addConstr(t[i + 1] <= t[i], name);
    cnt++;
  }
  LOG(INFO) << __func__ << " " << cnt;
}

inline void symmetry2(GRBModel *model, mt3 &x) {
  int cnt = 0;
  for (int t = 0; t < instance.T; ++t) {
    for (int i = 0; i < instance.N; ++i) {
      if (i < t) {
        GRBLinExpr expr = 0;
        for (int c = 0; c < C; ++c) {
          if (canTransmitUsingChannel(i, c)) {
            expr += x[{i, c, t}];
          }
        }

        string name = "swap[" + to_string(t) + "," + to_string(i) + "]";
        model->addConstr(expr == 0, name);
        cnt++;
      }
    }
  }
  LOG(INFO) << __func__ << " " << cnt;
}

inline void unique(GRBModel *model, mt3 &x) {
  int cnt = 0;
  for (int i = 0; i < instance.N; ++i) {
    GRBLinExpr expr = 0;
    for (int c = 0; c < C; ++c) {
      if (!canTransmitUsingChannel(i, c))
        continue;

      for (int t = 0; t < instance.T; ++t)
        expr += x[{i, c, t}];
    }

    string name = "unique[" + to_string(i) + "]";
    model->addConstr(expr == 1, name);
    cnt++;
  }
  LOG(INFO) << __func__ << " " << cnt;
}

inline void waste(GRBModel *model, mt3 &x, GRBVar *t) {
  int cnt = 0;
  for (int i = 0; i < instance.N; ++i) {
    for (int _t = 0; _t < instance.T; ++_t) {
      GRBLinExpr expr = 0;
      for (int c = 0; c < C; ++c)
        if (canTransmitUsingChannel(i, c))
          expr += x[{i, c, _t}];

      string name = "waste[" + to_string(i) + "," + to_string(_t) + "]";
      model->addConstr(expr <= t[_t], name);
      cnt++;
    }
  }
  LOG(INFO) << __func__ << " " << cnt;
}

// z[i, c1, t] = 1 iff link i transmits in slot t on a channel overlapping c1.
// Defined for every c1, including channels i cannot use itself: a link on a
// wide channel interferes with links on the narrower channels inside it.
inline void ch_overlap(GRBModel *model, mt3 &z, mt3 &x) {
  int cnt = 0;
  for (int i = 0; i < instance.N; ++i) {
    for (int c1 = 0; c1 < C; ++c1) {
      for (int t = 0; t < instance.T; ++t) {
        GRBLinExpr expr = 0;
        for (int c2 = 0; c2 < C; ++c2) {
          if (instance.overlap[c1][c2] && canTransmitUsingChannel(i, c2))
            expr += x[{i, c2, t}];
        }

        string name = "over[" + to_string(i) + "," + to_string(c1) + "," +
                      to_string(t) + "]";
        model->addConstr(expr == z[{i, c1, t}], name);
        cnt++;
      }
    }
  }
  LOG(INFO) << __func__ << " " << cnt;
}

// Iij[i, c, t]: interference link i would receive on channel c in slot t, from
// every other link on an overlapping channel (whatever channels it can use).
inline void interch(GRBModel *model, mt3 &z, mt3 &Iij) {
  int cnt = 0;
  for (int i = 0; i < instance.N; ++i) {
    for (int t = 0; t < instance.T; ++t) {
      for (int c = 0; c < C; ++c) {
        if (!canTransmitUsingChannel(i, c))
          continue;

        GRBLinExpr expr = 0;
        for (int u = 0; u < instance.N; ++u) {
          if (u != i)
            expr += instance.AFF[u][i] * z[{u, c, t}];
        }

        string name = "interch[" + to_string(i) + "," + to_string(c) + "," +
                      to_string(t) + "]";
        model->addConstr(expr == Iij[{i, c, t}], name);
        cnt++;
      }
    }
  }
  LOG(INFO) << __func__ << " " << cnt;
}

inline void bigG(GRBModel *model, GRBVar *I, mt3 &Iij, mt3 &x) {
  int cnt = 0;
  for (int i = 0; i < instance.N; ++i) {
    for (int c = 0; c < C; ++c) {
      if (!canTransmitUsingChannel(i, c))
        continue;

      for (int t = 0; t < instance.T; ++t) {
        string name = "bigG[" + to_string(i) + "," + to_string(c) + "," +
                      to_string(t) + "]";
        model->addConstr(
            I[i] >= Iij[{i, c, t}] - instance.BM[i] * (1 - x[{i, c, t}]), name);
        cnt++;
      }
    }
  }
  LOG(INFO) << __func__ << " " << cnt;
}

inline void bigL(GRBModel *model, GRBVar *I, mt3 &Iij, mt3 &x) {
  int cnt = 0;
  for (int i = 0; i < instance.N; ++i) {
    for (int c = 0; c < C; ++c) {
      if (!canTransmitUsingChannel(i, c))
        continue;

      for (int t = 0; t < instance.T; ++t) {
        string name = "bigL[" + to_string(i) + "," + to_string(c) + "," +
                      to_string(t) + "]";
        model->addConstr(
            I[i] <= Iij[{i, c, t}] + instance.BM[i] * (1 - x[{i, c, t}]), name);
        cnt++;
      }
    }
  }
  LOG(INFO) << __func__ << " " << cnt;
}

inline void sinr(GRBModel *model, GRBVar *I, mt3 &x) {
  int cnt = 0;
  for (int i = 0; i < instance.N; ++i) {
    GRBLinExpr expr = 0;
    for (int c = 0; c < C; ++c) {
      if (!canTransmitUsingChannel(i, c))
        continue;

      for (int t = 0; t < instance.T; ++t) {
        expr +=
            (instance.AFF[i][i] / instance.B[i][cToBIdx(c)] - instance.NOI) *
            x[{i, c, t}];
      }
    }

    string name = "sinr[" + to_string(i) + "]";
    model->addConstr(I[i] <= expr, name);
    cnt++;
  }
  LOG(INFO) << __func__ << " " << cnt;
}

inline void pairwise(GRBModel *model, mt3 &x, mt3 &z) {
  int cnt = 0;
  using ptv = pair<tuple<int, int, int>, GRBVar>;
  vector<vector<ptv>> var_l(instance.N, vector<ptv>());

  for (const auto &[key_x, var_x] : x) {
    const auto &[l_x, c_x, t_x] = key_x;
    var_l[l_x].push_back(make_pair(key_x, var_x));
  }

  for (int i = 0; i < instance.N; ++i) {
    for (const auto &[key_i, var_i] : var_l[i]) {
      const auto &[_, c_i, t_i] = key_i;
      for (int j = 0; j < instance.N; ++j) {
        if (i == j)
          continue;

        int bw_idx = cToBIdx(c_i);
        double aff =
            instance.B[i][bw_idx] * instance.AFF[j][i] / instance.AFF[i][i];
        if (definitelyGreaterThan(aff, 1.0)) {
          GRBLinExpr expr = var_i;
          bool any = false;

          for (const auto &[key_j, var_j] : var_l[j]) {
            const auto &[l_j, c_j, t_j] = key_j;

            int bw_idx_2 = cToBIdx(c_j);
            if (!instance.overlap[c_i][c_j] || t_i != t_j || bw_idx != bw_idx_2)
              continue;

            any = true;
            expr += var_j;
          }

          if (any) {
            model->addConstr(expr <= 1);
            cnt++;
          }
        }
      }
    }
  }
  LOG(INFO) << __func__ << " " << cnt;
}

void fix_variables(GRBModel *model, mt3 &x, string file_name) {
  char name[100];
  double value = 0;
  FILE *file = fopen(file_name.c_str(), "r");
  fgets(name, 100, file);
  while (fscanf(file, "%s %lf\n", name, &value) != EOF) {
    if (name[0] != 'x')
      continue;
    GRBVar x = model->getVarByName(string(name));
    model->addConstr(x >= value);
  }

  fclose(file);
}

class LogCallback : public GRBCallback {
public:
  string path;
  vector<string> lines;
  double last_call = 0;

  LogCallback(string path) : path(path) {}
  ~LogCallback() {
    ofstream file{path};

    if (!file.is_open())
      LOG(FATAL) << "cannot open the callback log file " << path;

    for (string line : lines)
      file << line;
    file.close();
  }

protected:
  void callback() {
    try {
      if (where == GRB_CB_MIP) {
        double runtime = getDoubleInfo(GRB_CB_RUNTIME);

        if (approximatelyEqual(last_call, 0.0) ||
            definitelyGreaterThan(runtime - last_call, 5)) {
          last_call = runtime;
          double objbst = getDoubleInfo(GRB_CB_MIP_OBJBST);
          if (objbst == GRB_INFINITY)
            objbst = 0.0;
          double objbnd = getDoubleInfo(GRB_CB_MIP_OBJBND);
          if (objbnd == GRB_INFINITY)
            objbst = 0.0;

          double nodecnt = getDoubleInfo(GRB_CB_MIP_NODCNT);
          int solcnt = getIntInfo(GRB_CB_MIP_SOLCNT);

          char line[100];
          snprintf(line, 100, "%.3lf %.3lf %.3lf %.3lf %d\n", runtime, nodecnt,
                   objbst, objbnd, solcnt);
          lines.push_back(string(line));
        }
      }
    } catch (GRBException e) {
      LOG(ERROR) << "Gurobi error " << e.getErrorCode()
                 << " in callback: " << e.getMessage();
    } catch (...) {
      LOG(ERROR) << "error during callback";
    }
  }
};

// ---------------------------------------------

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

// Checks the incumbent outside Gurobi: every link scheduled exactly once, and
// every slot SINR-feasible under the same exact test the column-generation
// pricings use (sinr_violations). Returns the number of failing links.
int count_solution_violations(mt3 &x) {
  vector<vector<int>> channel_of(instance.T, vector<int>(instance.N, -1));
  vector<int> times_scheduled(instance.N, 0);
  for (auto &[key, var] : x) {
    const auto &[i, c, t] = key;
    if (canTransmitUsingChannel(i, c) && var.get(GRB_DoubleAttr_X) > 0.5) {
      channel_of[t][i] = c;
      ++times_scheduled[i];
    }
  }

  int violations = 0;
  for (int i = 0; i < instance.N; ++i)
    if (times_scheduled[i] != 1) {
      ++violations;
      LOG(WARNING) << "link " << i << " is scheduled " << times_scheduled[i]
                   << " times";
    }
  for (int t = 0; t < instance.T; ++t)
    for (int i : sinr_violations(channel_of[t])) {
      ++violations;
      LOG(WARNING) << "slot " << t << ": link " << i << " on channel "
                   << channel_of[t][i] << " fails the SINR test";
    }
  return violations;
}

void append_result(const string &instance_path, int ch_slots,
                   const string &status, double objective, double bound,
                   double gap, int violations, GRBModel &model,
                   double build_time) {
  const string path = absl::GetFlag(FLAGS_result_file);
  FILE *probe = fopen(path.c_str(), "r");
  const bool new_file = probe == nullptr;
  if (probe != nullptr)
    fclose(probe);

  FILE *result = fopen(path.c_str(), "a");
  if (result == nullptr)
    LOG(FATAL) << "cannot open the result file " << path;
  if (new_file)
    fprintf(result, "instance,seed,pairwise,ch_slots,status,objective,bound,"
                    "gap,sinr_violations,num_vars,num_constrs,num_nz,nodes,"
                    "build_time_s,solve_time_s\n");
  fprintf(result, "%s,%u,%d,%d,%s,%lf,%lf,%lf,%d,%d,%d,%.0lf,%.0lf,%lf,%lf\n",
          instance_path.c_str(), current_seed(),
          int(absl::GetFlag(FLAGS_pairwise)), ch_slots, status.c_str(),
          objective, bound, gap, violations, model.get(GRB_IntAttr_NumVars),
          model.get(GRB_IntAttr_NumConstrs), model.get(GRB_DoubleAttr_DNumNZs),
          model.get(GRB_DoubleAttr_NodeCount), build_time,
          model.get(GRB_DoubleAttr_Runtime));
  fclose(result);
}

} // namespace

double run(const string &instance_path, int ch_slots) {
  try {
    const auto start = chrono::steady_clock::now();
    GRBEnv env;
    env.set(GRB_IntParam_Seed, gurobi_seed());
    GRBModel model(env);
    GRBVar *I, *t;
    mt3 x, Iij, z;

    LOG(INFO) << "variables...";
    wls_var_x(&model, x);
    wls_var_z(&model, z);
    wls_var_Iij(&model, Iij);
    wls_var_I(&model, I);
    wls_var_t(&model, t);
    model.update();

    LOG(INFO) << "constraints...";
    symmetry1(&model, t);
    symmetry2(&model, x);
    unique(&model, x);
    waste(&model, x, t);
    ch_overlap(&model, z, x);
    interch(&model, z, Iij);
    bigG(&model, I, Iij, x);
    bigL(&model, I, Iij, x);
    sinr(&model, I, x);
    if (absl::GetFlag(FLAGS_pairwise))
      pairwise(&model, x, z);
    model.update();

    const double build_time =
        chrono::duration<double>(chrono::steady_clock::now() - start).count();
    LOG(INFO) << "model built in " << build_time << " s";

    model.set(GRB_DoubleParam_TimeLimit, absl::GetFlag(FLAGS_time_limit));
    model.set(GRB_DoubleParam_FeasibilityTol, 1e-9);
    model.set(GRB_DoubleParam_IntFeasTol, 1e-9);
    model.optimize();

    const int status = model.get(GRB_IntAttr_Status);
    if (status == GRB_INFEASIBLE) {
      model.set(GRB_IntParam_IISMethod, 1);
      model.computeIIS();
      model.write("xi.ilp");
      LOG(ERROR) << "model infeasible; IIS written to xi.ilp";
      return -1;
    }

    double objective = -1.0, gap = -1.0;
    int violations = -1;
    if (model.get(GRB_IntAttr_SolCount) > 0) {
      objective = model.get(GRB_DoubleAttr_ObjVal);
      gap = model.get(GRB_DoubleAttr_MIPGap);
      violations = count_solution_violations(x);
    }
    double bound = model.get(GRB_DoubleAttr_ObjBoundC);
    if (approximatelyEqual(bound, GRB_INFINITY * 1.0))
      bound = -1.0;

    LOG(INFO) << "CH slots " << ch_slots << ", status "
              << gurobi_status_name(status) << ", objective " << objective
              << ", bound " << bound << ", gap " << gap << ", vars "
              << model.get(GRB_IntAttr_NumVars) << ", constrs "
              << model.get(GRB_IntAttr_NumConstrs) << ", nonzeros "
              << model.get(GRB_DoubleAttr_DNumNZs) << ", nodes "
              << model.get(GRB_DoubleAttr_NodeCount) << ", runtime "
              << model.get(GRB_DoubleAttr_Runtime) << " s, SINR violations "
              << violations;
    append_result(instance_path, ch_slots, gurobi_status_name(status),
                  objective, bound, gap, violations, model, build_time);
    return objective;
  } catch (GRBException e) {
    LOG(ERROR) << "Gurobi error " << e.getErrorCode() << ": " << e.getMessage();
    return -1;
  }
}

int main(int argc, char **argv) {
  absl::SetStderrThreshold(absl::LogSeverityAtLeast::kInfo);
  absl::InitializeLog();
  vector<char *> args = parse_run_options(argc, argv);
  if (args.size() < 2)
    LOG(FATAL) << "usage: " << args[0] << " [flags] <instance.json>";
  load_instance(args[1]);

  const Solution sol = CH_MDVRBSP();
  instance.T = int(sol.slots.size());
  LOG(INFO) << "CH_MDVRBSP uses " << instance.T << " slots";

  run(args[1], instance.T);
  return 0;
}
