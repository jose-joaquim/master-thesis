// Per-thread decoder RNG, re-seeded from each chromosome (ported from m3sp).
//
// Solution::decode runs inside BRKGA's `omp parallel for`, and MTRand is not
// thread-safe. Each thread therefore owns a generator, re-seeded at the start
// of every decode from the chromosome itself (plus a base seed). The random
// stream is then a function of the chromosome, not of which thread decoded it
// or how many threads exist.
#include "brkga_decoders.h"

namespace {
// Written only outside parallel regions (by seedDecoderRng).
unsigned long decoder_seed_base = 0;

// FNV-1a over the chromosome's bytes.
unsigned long long chromosome_digest(const vector<double> &chromosome) {
  unsigned long long hash = 1469598103934665603ULL;

  const unsigned char *bytes =
      reinterpret_cast<const unsigned char *>(chromosome.data());
  const size_t total = chromosome.size() * sizeof(double);

  for (size_t i = 0; i < total; i++) {
    hash ^= bytes[i];
    hash *= 1099511628211ULL;
  }

  return hash;
}
} // namespace

MTRand &decoderRng() {
  // Fixed construction seed: it is always re-seeded before use, and this
  // avoids reading /dev/urandom once per thread.
  static thread_local MTRand generator(MTRand::uint32{0});
  return generator;
}

void seedDecoderRng(unsigned long base_seed) { decoder_seed_base = base_seed; }

void seedDecoderRngForChromosome(const vector<double> &chromosome) {
  const unsigned long long mixed =
      chromosome_digest(chromosome) * 6364136223846793005ULL +
      decoder_seed_base;

  decoderRng().seed(static_cast<MTRand::uint32>(mixed ^ (mixed >> 32)));
}
