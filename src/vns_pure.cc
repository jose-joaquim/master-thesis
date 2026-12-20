// VNS with the DP-based local search.
#include "vns.h"

static Solution reconstruct_from_dp(const VnsResult &result) {
  Solution best_multiple = multipleRepresentation(result.best_20mhz);
  double of = optimal_partitioning_global(best_multiple);

  Solution inc = best_multiple.get_optimal_solution();
  assert(approximatelyEqual(of, result.best_20mhz.throughput_));
  return inc;
}

int main(int argc, char **argv) {
  return vns_main(argc, argv, local_search_dp, reconstruct_from_dp);
}
