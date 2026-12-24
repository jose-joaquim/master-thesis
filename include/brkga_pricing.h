// Heuristic (BRKGA) pricing for the MD-VRBSP column generation. The decoder
// is in pricing_decoder.h.
#ifndef BRKGA_PRICING_H
#define BRKGA_PRICING_H

#include <cstdint>
#include <vector>

struct BrkgaPricingParams {
  unsigned population = 100;
  unsigned generations = 200; // decoded populations, including the initial one
  double elite = 0.2;
  double mutant = 0.1;
  double rhoe = 0.7;
  unsigned threads = 1;     // parallel decoding (results don't depend on it)
  unsigned max_columns = 0; // keep only the best ones; 0 = no cap
  double eps = 1e-6;        // a column improves when sum pi > 1 + eps
};

// Runs a BRKGA over the pricing problem and returns the distinct improving
// columns (sorted link sets) in its final population, best sum pi first,
// capped at max_columns.
std::vector<std::vector<int>> brkga_pricing(const std::vector<double> &pi,
                                  const BrkgaPricingParams &params,
                                  uint32_t seed);

#endif
