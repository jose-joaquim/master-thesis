// VNS local search driven by the optimal-partitioning DP (no math solver).
#include "basic.h"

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

Solution local_search_dp(const Solution &sol20) {
  Solution best_multiple = multipleRepresentation(sol20);
  double start_of = optimal_partitioning_global(best_multiple, false);
  double best_found_before;
  do {
    best_found_before = best_multiple.throughput_;

    for (int i = 0; i < instance.N; ++i) {
      dii best_of_i = {best_multiple.throughput_, {-2, -2}};

      Solution baseline = best_multiple;
      baseline.remove_connection(i);
      double candidate = optimal_partitioning_global(baseline);

      if (candidate > best_of_i.first)
        best_of_i = {candidate, {-1, -1}};

      for (int ts = 0; ts < sol20.slots.size(); ++ts)
        for (int c = 0; c < sol20.slots[ts].channels.size(); ++c) {
          int highest = insert_connection_up_to_root(baseline, i, ts, c);

          if (highest == -1)
            highest = c;

          candidate = optimal_partitioning_global(baseline, false);
          if (candidate > best_of_i.first)
            best_of_i = {candidate, {ts, c}};

          erase_connection_up_to_root(baseline, i, ts, c);
        }

      if (definitelyGreaterThan(best_of_i.first, best_multiple.throughput_)) {
        int ans = best_multiple.remove_connection(i);

        auto &[slot, channel] = best_of_i.second;
        if (channel < 0)
          continue;

        insert_connection_up_to_root(best_multiple, i, slot, channel);
      }
    }

    // Repeate while finding improvements
  } while (best_found_before != best_multiple.throughput_);

  double aux = optimal_partitioning_global(best_multiple);

  Solution ret{vector<TimeSlot>{TimeSlot()}};
  ret.throughput_ = best_multiple.throughput_;
  for (int t = 0; t < instance.T; ++t)
    for (int c = 0; c < 25; ++c)
      ret(t).channels.push_back(best_multiple(t, c));

  return ret;
}
