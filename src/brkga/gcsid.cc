// GCSID decoder, ported from m3sp (src/decoder/gcsid.cpp).
//
// Links are inserted in k1 order (k2 genes are unused). Each link goes to the
// placement that most increases total throughput, among:
//   - create: a new channel in a spectrum block's free space,
//   - join:   an existing channel,
//   - split:  halve an existing channel, randomly splitting its members
//             alternately between the halves, then join the better half.
// Ties keep the earlier candidate.
#include "brkga_decoders.h"
#include "decoder_common.h"

namespace {

enum class Move { None, Create, Join, Split };

void insert_in_best_channel(vector<Spectrum> &spectrums, double &throughput,
                            int id) {
  double best = throughput;
  Move move = Move::None;
  int best_s = -1, best_c = -1;
  Channel created, joined, left, right;

  for (int s = 0; s < (int)spectrums.size(); ++s) {
    Spectrum &spec = spectrums[s];

    int free_mhz = widest_channel(spec.max_frequency - spec.used_frequency);
    if (free_mhz != 0) {
      Channel candidate = *insertInChannel(Channel(free_mhz, {}), id, true);

      if (throughput + candidate.throughput > best) {
        best = throughput + candidate.throughput;
        move = Move::Create;
        created = candidate;
        best_s = s;
      }
    }

    for (int c = 0; c < (int)spec.channels.size(); ++c) {
      const Channel &current = spec.channels[c];
      const double without = throughput - current.throughput;

      Channel with_link = *insertInChannel(current, id, true);
      if (without + with_link.throughput > best) {
        best = without + with_link.throughput;
        move = Move::Join;
        joined = with_link;
        best_s = s, best_c = c;
      }

      if (current.bandwidth == 20)
        continue;

      // Split the current members first; the split does not depend on the
      // incoming link. Fisher-Yates shuffle, then alternate between halves.
      vector<int> ids;
      for (const Connection &conn : current.connections)
        ids.push_back(conn.id);

      MTRand &rng = decoderRng();
      for (int i = (int)ids.size() - 1; i > 0; --i)
        swap(ids[i], ids[rng.randInt(i)]);

      Channel half1(current.bandwidth / 2, {}),
          half2(current.bandwidth / 2, {});
      for (int i = 0; i < (int)ids.size(); ++i) {
        Channel &half = (i % 2 == 0) ? half1 : half2;
        half = *insertInChannel(half, ids[i], true);
      }

      // Only now try the incoming link in each half.
      Channel cand1 = *insertInChannel(half1, id, true);
      Channel cand2 = *insertInChannel(half2, id, true);
      const double opt1 = cand1.throughput + half2.throughput;
      const double opt2 = half1.throughput + cand2.throughput;

      if (without + max(opt1, opt2) > best) {
        best = without + max(opt1, opt2);
        move = Move::Split;
        if (opt1 >= opt2)
          left = cand1, right = half2;
        else
          left = half1, right = cand2;
        best_s = s, best_c = c;
      }
    }
  }

  if (move == Move::None)
    return;

  throughput = best;
  Spectrum &spec = spectrums[best_s];
  switch (move) {
  case Move::Create:
    spec.channels.push_back(created);
    spec.used_frequency += created.bandwidth;
    break;
  case Move::Join:
    spec.channels[best_c] = joined;
    break;
  case Move::Split:
    spec.channels.erase(spec.channels.begin() + best_c);
    spec.channels.push_back(left);
    spec.channels.push_back(right);
    break;
  case Move::None:
    break;
  }
}

} // namespace

double decoder_gcsid(const vector<double> &variables) {
  vector<Spectrum> spectrums = initial_spectrums();
  double throughput = 0.0;

  for (int gene : build_permutation(variables))
    insert_in_best_channel(spectrums, throughput, gene / 2);

  return -1.0 * throughput;
}
