#ifndef PRICING_DECODER_H
#define PRICING_DECODER_H

#include <vector>

struct PricingSlot {
  std::vector<int> links; // scheduled links, sorted
  std::vector<int> chan;  // channel of each link (same order)
  double value = 0.0;     // sum of pi over the links
};

double interference_budget(int i, int c);

std::vector<int> sinr_violations(const std::vector<int> &channel_of);

PricingSlot decode_pricing_slot(const std::vector<double> &keys,
                                const std::vector<double> &pi);

class PricingDecoder {
public:
  explicit PricingDecoder(const std::vector<double> &pi);

  double decode(const std::vector<double> &keys) const;

private:
  const std::vector<double> &pi_;
};

#endif
