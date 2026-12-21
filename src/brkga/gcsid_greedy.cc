// Greedy GCSID decoder, ported from m3sp (src/decoder/gcsid_greedy.cpp).
//
// Same scan as GCSID (create / join / split, k1 order, k2 unused, ties keep
// the earlier candidate). The only difference is how a split shares out the
// channel's existing members: they are shuffled and placed one at a time in
// whichever half gains more, instead of alternating between halves.
//
// Candidates are priced from running interference sums without copying
// channels; channels are only rebuilt for the move that wins.
#include "brkga_decoders.h"
#include "decoder_common.h"

namespace {

// A channel under construction: its members and the interference each one
// already receives from the others.
struct ChannelView {
  int bandwidth = 0;
  double throughput = 0.0;
  vector<int> ids;
  vector<double> interference; // interference[k] is what ids[k] receives
};

// Throughput `view` would have with `extra` added, without changing it.
double price_insertion(const ChannelView &view, int extra) {
  double total = 0.0, extra_interference = 0.0;

  for (size_t k = 0; k < view.ids.size(); ++k) {
    const int id = view.ids[k];
    total += link_throughput(id, view.interference[k] + instance.AFF[extra][id],
                             view.bandwidth);
    extra_interference += instance.AFF[id][extra];
  }

  return total + link_throughput(extra, extra_interference, view.bandwidth);
}

// Applies an insertion already priced by price_insertion.
void commit_insertion(ChannelView &view, int extra, double priced_throughput) {
  double extra_interference = 0.0;

  for (size_t k = 0; k < view.ids.size(); ++k) {
    const int id = view.ids[k];
    view.interference[k] += instance.AFF[extra][id];
    extra_interference += instance.AFF[id][extra];
  }

  view.ids.push_back(extra);
  view.interference.push_back(extra_interference);
  view.throughput = priced_throughput;
}

// Throughput `channel` would have with `extra` added, without copying it.
double price_insertion(const Channel &channel, int extra) {
  double total = 0.0, extra_interference = 0.0;

  for (const Connection &conn : channel.connections) {
    total += link_throughput(conn.id,
                             conn.interference + instance.AFF[extra][conn.id],
                             channel.bandwidth);
    extra_interference += instance.AFF[conn.id][extra];
  }

  return total + link_throughput(extra, extra_interference, channel.bandwidth);
}

Channel build_channel(const vector<int> &ids, int bandwidth) {
  Channel channel(bandwidth, {});
  for (int id : ids)
    channel = *insertInChannel(channel, id, true);
  return channel;
}

enum class Move { None, Create, Join, Split };

void insert_in_best_channel_greedy(vector<Spectrum> &spectrums,
                                   double &throughput, int id) {
  double best = throughput;
  Move move = Move::None;
  int best_s = -1, best_c = -1, create_band = 0;
  vector<int> split_left, split_right;

  for (int s = 0; s < (int)spectrums.size(); ++s) {
    const Spectrum &spec = spectrums[s];

    int free_mhz = widest_channel(spec.max_frequency - spec.used_frequency);
    if (free_mhz != 0) {
      const double candidate = throughput + link_throughput(id, 0.0, free_mhz);
      if (candidate > best) {
        best = candidate;
        move = Move::Create;
        best_s = s, create_band = free_mhz;
      }
    }

    for (int c = 0; c < (int)spec.channels.size(); ++c) {
      const Channel &channel = spec.channels[c];
      const double without = throughput - channel.throughput;

      const double joined = without + price_insertion(channel, id);
      if (joined > best) {
        best = joined;
        move = Move::Join;
        best_s = s, best_c = c;
      }

      if (channel.bandwidth == 20)
        continue;

      // Split the current members first; the split does not depend on the
      // incoming link.
      vector<int> ids;
      ids.reserve(channel.connections.size());
      for (const Connection &conn : channel.connections)
        ids.push_back(conn.id);

      MTRand &rng = decoderRng();
      for (int k = (int)ids.size() - 1; k > 0; --k)
        swap(ids[k], ids[rng.randInt(k)]);

      // Each member goes to the half where it gains more (ties go to `a`),
      // placed once and never reconsidered.
      ChannelView a, b;
      a.bandwidth = b.bandwidth = channel.bandwidth / 2;
      for (int member : ids) {
        const double priced_a = price_insertion(a, member);
        const double priced_b = price_insertion(b, member);

        if (priced_a - a.throughput >= priced_b - b.throughput)
          commit_insertion(a, member, priced_a);
        else
          commit_insertion(b, member, priced_b);
      }

      // Only now try the incoming link in each half.
      const double opt1 = price_insertion(a, id) + b.throughput;
      const double opt2 = a.throughput + price_insertion(b, id);

      const double halved = without + max(opt1, opt2);
      if (halved > best) {
        best = halved;
        move = Move::Split;
        best_s = s, best_c = c;

        split_left = a.ids;
        split_right = b.ids;
        if (opt1 >= opt2)
          split_left.push_back(id);
        else
          split_right.push_back(id);
      }
    }
  }

  if (move == Move::None)
    return;

  throughput = best;
  Spectrum &spec = spectrums[best_s];
  switch (move) {
  case Move::Create:
    spec.channels.push_back(
        *insertInChannel(Channel(create_band, {}), id, true));
    spec.used_frequency += create_band;
    break;
  case Move::Join:
    spec.channels[best_c] = *insertInChannel(spec.channels[best_c], id, true);
    break;
  case Move::Split: {
    const int half = spec.channels[best_c].bandwidth / 2;
    spec.channels.erase(spec.channels.begin() + best_c);
    spec.channels.push_back(build_channel(split_left, half));
    spec.channels.push_back(build_channel(split_right, half));
    break;
  }
  case Move::None:
    break;
  }
}

} // namespace

double decoder_gcsid_greedy(const vector<double> &variables) {
  vector<Spectrum> spectrums = initial_spectrums();
  double throughput = 0.0;

  for (int gene : build_permutation(variables))
    insert_in_best_channel_greedy(spectrums, throughput, gene / 2);

  return -1.0 * throughput;
}
