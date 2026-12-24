// BRKGA decoder for the MD-VRBSP column-generation pricing problem.
//
// Pricing problem: find a SINR-feasible set of links for one time slot (each
// link on one channel c) maximising sum_i pi_i y_i. A column has negative
// reduced cost iff that sum exceeds 1.
//
// Encoding (Costa et al. 2017 style): one random key per link gives the
// insertion order; the decoder greedily inserts each link on the first
// channel that keeps every scheduled link SINR-feasible. Constraints mirror
// the exact sub-problem in mdvrbsp_col_gen.cc. The MCS index m does not
// appear in them, so the decoder ignores it.
#ifndef PRICING_DECODER_H
#define PRICING_DECODER_H

#include <vector>

struct PricingSlot {
  std::vector<int> links; // scheduled links, sorted
  std::vector<int> chan;  // channel of each link (same order)
  double value = 0.0;     // sum of pi over the links
};

// Decodes one chromosome (keys.size() == instance.N). Links with pi ~ 0 are
// skipped since they add nothing to the objective.
PricingSlot decode_pricing_slot(const std::vector<double> &keys,
                                const std::vector<double> &pi);

// Decoder plugged into BRKGA<PricingDecoder, MTRand> (minimisation, so the
// fitness is -sum pi). Stateless, hence thread-safe.
class PricingDecoder {
public:
  explicit PricingDecoder(const std::vector<double> &pi);

  double decode(const std::vector<double> &keys) const;

private:
  const std::vector<double> &pi_;
};

#endif
