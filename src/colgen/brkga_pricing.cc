#include "brkga_pricing.h"
#include "MTRand.h"
#include "basic.h"
#include "brkga.h"
#include "pricing_decoder.h"

#include "absl/log/log.h"

#include <algorithm>
#include <set>

using namespace std;

vector<vector<int>> brkga_pricing(const vector<double> &pi,
                                  const BrkgaPricingParams &params,
                                  uint32_t seed) {
  PricingDecoder decoder(pi);
  MTRand rng(MTRand::uint32{seed});

  BRKGA<PricingDecoder, MTRand> algorithm(
      unsigned(instance.N), params.population, params.elite, params.mutant,
      params.rhoe, decoder, rng, 1, max(1u, params.threads));

  if (params.generations > 1)
    algorithm.evolve(params.generations - 1);

  // Columns come from the final population only. It is sorted best first and
  // elitism keeps the best chromosome ever decoded, so the first column is the
  // best one found. Re-decode the improving individuals to get their links.
  const Population &population = algorithm.getPopulation();
  set<vector<int>> seen;
  vector<vector<int>> columns;
  for (unsigned i = 0; i < population.getP(); ++i) {
    if (-population.getFitness(i) <= 1.0 + params.eps)
      break; // the rest are not improving either
    if (params.max_columns > 0 && columns.size() >= params.max_columns)
      break;

    PricingSlot slot = decode_pricing_slot(population.getChromosome(i), pi);
    if (seen.insert(slot.links).second)
      columns.push_back(std::move(slot.links));
  }

  LOG(INFO) << "brkga pricing: best sum pi " << -algorithm.getBestFitness()
            << ", " << columns.size()
            << " improving column(s) in the final population";
  return columns;
}
