// VNS with the Gurobi IP-based local search.
#include "vns.h"
#include "vrbsp_ip.h"

// TODO: the IP local search result cannot be mapped back from the 20 MHz
// representation yet. Debug builds abort here; release builds output the
// constructive solution as the final one.
static Solution reconstruct_from_ip(const VnsResult &result) {
  assert(false);
  return result.initial;
}

int main(int argc, char **argv) {
  // NOTE: this uses the DP local search, not local_search_ip. That is what the
  // old USE_VNS_MATH_SOLVER build actually compiled (CMake also defined
  // USE_VRBSP_IP, which selected the DP branch). Swap in local_search_ip to
  // run the Gurobi-based local search.
  return vns_main(argc, argv, local_search_dp, reconstruct_from_ip);
}
