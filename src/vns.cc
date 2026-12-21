#include "vns.h"
#include "run_options.h"
#include <cstdio>
#include <fstream>

using namespace std;

inline double elapsed_time(hrc::time_point from) {
  return duration_cast<duration<double>>(hrc::now() - from).count();
}

VnsResult vns(const LocalSearchFn &local_search) {
  const int MAX_TIME = 300;
  auto start = high_resolution_clock::now();

  Solution start_sol = CH_VRBSP();
  label_channels(start_sol);
  Solution inc = start_sol;
  printf("%.4lf,%.4lf\n", inc.throughput_, elapsed_time(start));

  Solution inc_20 = convertTo20MhzSol(inc);

  int K_MUL = max(1, instance.N / 100);
  int K_MAX = instance.N;
  bool needs_update = false;
  Solution candidate = inc_20;
  while (!stop(start, MAX_TIME)) {
    int k = 1;
    if (needs_update) {
      candidate = inc_20;
      needs_update = false;
    }

    while (!stop(start, MAX_TIME) && k <= K_MAX) {
      candidate = perturbation(candidate, k * K_MUL);
      candidate = local_search(candidate);

      if (candidate > inc_20) {
        k = 1;
        inc_20 = candidate;
        needs_update = true;
        printf("%.4lf,%.4lf\n", inc_20.throughput_, elapsed_time(start));
      } else
        k += 1;
    }
  }

  return {start_sol, inc_20};
}

int vns_main(int argc, char **argv, const LocalSearchFn &local_search,
             const FinalizeFn &finalize) {
  vector<char *> args = parse_run_options(argc, argv);
  load_instance(args[1]);

  VnsResult result = vns(local_search);
  vector<Solution> ans{result.initial, finalize(result)};

  for (int i = 0; const auto path : {args[2], args[3]}) {
    std::ofstream o(path);
    json seila = json(ans[i++]);
    seila["seed"] = current_seed();
    o << seila.dump(4);
    o.close();
  }

  return 0;
}
