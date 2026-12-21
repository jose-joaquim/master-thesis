#ifndef MASTER_BRKGA_DECODER_COMMON_H_
#define MASTER_BRKGA_DECODER_COMMON_H_

// Helpers shared by the BRKGA decoder implementations in src/brkga/.

#include "basic.h"

// A contiguous block of spectrum. Channels cannot span blocks, so decoders
// ported from m3sp place channels per block rather than in one 500 MHz pool.
struct Spectrum {
  int max_frequency;
  int used_frequency = 0;
  vector<Channel> channels;
};

// The 5 GHz band as three blocks of 160, 240 and 100 MHz. With 20/40/80/160
// MHz channels this allows at most 2x160, 6x80, 12x40 and 25x20, matching
// the channelization in instance.C_b.
inline vector<Spectrum> initial_spectrums() {
  return {Spectrum{160}, Spectrum{240}, Spectrum{100}};
}

// Widest channel that fits in `free_mhz` free MHz (20 MHz, the narrowest
// channel, is returned as is).
inline int widest_channel(int free_mhz) {
  if (free_mhz >= 160)
    return 160;
  if (free_mhz >= 80)
    return 80;
  if (free_mhz >= 40)
    return 40;
  return free_mhz;
}

// Rate link `id` gets on a `bandwidth` MHz channel under `interference`,
// without building a Channel. Interference convention: AFF[sender][receiver],
// so link `u` receives AFF[v][u] from link `v`.
inline double link_throughput(int id, double interference, int bandwidth) {
  Connection conn(id);
  conn.interference = interference;
  return computeConnectionThroughput(conn, bandwidth);
}

// Link insertion order: ranks the k1 genes (even positions) of a chromosome
// laid out as (k1_0, k2_0, k1_1, k2_1, ...). Returns gene indices, so the
// link id is `gene / 2` and its k2 gene is `gene + 1`.
vector<int> build_permutation(const vector<double> &variables);

#endif
