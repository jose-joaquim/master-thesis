#ifndef MASTER_BRKGA_DECODERS_H_
#define MASTER_BRKGA_DECODERS_H_

// BRKGA chromosome decoders (library: brkga_decoders). The active decoder is
// chosen at run time with --ACTIVE_DECODER and dispatched by Solution::decode.

#include "MTRand.h"
#include "absl/flags/declare.h"
#include "absl/strings/string_view.h"
#include "basic.h"

// Values of --ACTIVE_DECODER. Parsing rejects any other name, so a run can
// only start with a decoder that exists.
enum class DecoderKind {
  kMic,
  kDp,
  kGcsid,
  kGcsidPlus,
  kGcsidGreedy,
  kLocalSearch
};

// Flag (de)serialization by name: "mic", "dp", "gcsid", "gcsid_plus",
// "gcsid_greedy", "local_search".
bool AbslParseFlag(absl::string_view text, DecoderKind *decoder,
                   std::string *error);
std::string AbslUnparseFlag(DecoderKind decoder);

ABSL_DECLARE_FLAG(DecoderKind, ACTIVE_DECODER);

// Per-thread RNG for decoders. Solution::decode re-seeds it from the chromosome
// before dispatching, so a decode is deterministic and thread-safe.
MTRand &decoderRng();

// Base seed mixed into every chromosome seed. Call outside parallel regions.
void seedDecoderRng(unsigned long base_seed);

void seedDecoderRngForChromosome(const vector<double> &chromosome);

double decoder_mic(const vector<double> &);
double decoder_dp(const vector<double> &);
double decoder_gcsid(const vector<double> &);
double decoder_gcsid_plus(const vector<double> &);
double decoder_gcsid_greedy(const vector<double> &);
double decoder_local_search(const vector<double> &);

// MIC construction + DP re-partitioning (the "dp" decoder). Returns minus the
// throughput; optionally writes the solution as JSON and/or returns it.
double buildVRBSPSolution(vector<double>, vector<int>,
                          optional<string> = std::nullopt,
                          Solution *built = nullptr);

#endif
