#ifndef MASTER_BRKGA_DECODERS_H_
#define MASTER_BRKGA_DECODERS_H_

// BRKGA chromosome decoders (library: brkga_decoders). The active decoder is
// chosen at run time with --ACTIVE_DECODER and dispatched by Solution::decode.

#include "absl/flags/declare.h"
#include "basic.h"

ABSL_DECLARE_FLAG(std::string, ACTIVE_DECODER);

double decoder_mic(const vector<double> &);
double decoder_dp(const vector<double> &);
double decoder_gcsid(const vector<double> &);
double decoder_gcsid_plus(const vector<double> &);
double decoder_gcsid_greedy(const vector<double> &);
double decoder_local_search(const vector<double> &);

double buildVRBSPSolution(vector<double>, vector<int>,
                          optional<string> = std::nullopt);

#endif
