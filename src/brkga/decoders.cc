// BRKGA chromosome decoders and the Solution::decode dispatcher.
#include "absl/flags/flag.h"
#include "absl/log/log.h"
#include "brkga_decoders.h"
#include "decoder_common.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <numeric>
#include <random>
#include <set>
#include <string>

ABSL_FLAG(DecoderKind, ACTIVE_DECODER, DecoderKind::kMic,
          "Decoder used by Solution::decode: mic | dp | gcsid | gcsid_plus | "
          "gcsid_greedy | local_search");

int convertChromoBandwidth(double value) {
  if (value < .25)
    return 20;
  else if (value < .5)
    return 40;
  else if (value < .75)
    return 80;

  return 160;
}

// Read by every decoding thread: const, accessed with .at().
const unordered_map<int, int> ub_channels = {
    {160, 2}, {80, 6}, {40, 12}, {20, 25}};

int insertFreeChannel(Solution &sol, int conn, int band,
                      vector<double> &variables) {
  int alternative_bw = -1;
  int largest_free_bw = 0;
  for (TimeSlot &ts : sol.slots) {
    int free_bw = 500 - ts.used_bw;
    if (free_bw >= band &&
        sol(0).ub_channels[band] + 1 < ub_channels.at(band)) {
      Channel newChannel = Channel(band, {});
      newChannel = *insertInChannel(newChannel, conn, true);
      ts.channels.emplace_back(newChannel);
      ts.used_bw += band;

      sol(0).ub_channels[band] += 1;
      sol.throughput_ += newChannel.throughput;
      return band;
    } else if (free_bw >= largest_free_bw) {
      largest_free_bw = free_bw;

      if (largest_free_bw >= 80 &&
          sol(0).ub_channels[band] + 1 < ub_channels.at(80))
        alternative_bw = 80;
      else if (largest_free_bw >= 40 &&
               sol(0).ub_channels[band] + 1 < ub_channels.at(40))
        alternative_bw = 40;
      else if (largest_free_bw >= 20 &&
               sol(0).ub_channels[band] + 1 < ub_channels.at(20))
        alternative_bw = 20;
    }
  }

  assert(alternative_bw > 0);
  sol(0).channels.emplace_back(Channel(alternative_bw, {conn}));
  sol(0).used_bw += alternative_bw;
  sol(0).ub_channels[alternative_bw] += 1;
  computeThroughput(sol);

  if (alternative_bw != band) {
    switch (alternative_bw) {
    case 20:
      variables[(conn * 2) + 1] = (0 + 0.25) / 2.0;
      break;
    case 40:
      variables[(conn * 2) + 1] = (0.5 + 0.25) / 2.0;
      break;
    case 80:
      variables[(conn * 2) + 1] = (0.75 + 0.5) / 2.0;
      break;
    case 160:
      variables[(conn * 2) + 1] = (1.0 + 0.75) / 2.0;
      break;
    default:
      LOG(FATAL) << "unexpected bandwidth " << alternative_bw << " for link "
                 << conn;
    }
  }

  return alternative_bw;
}

void insertBestChannel(Solution &sol, int conn, int band,
                       vector<double> &variables) {
  pair<int, int> nCh = {-1, -1};
  double max_throughput = sol.throughput_;
  Channel seilaaaa;
  for (int t = 0; t < int(sol.slots.size()); t++) {
    for (int c = 0; c < sol(t).channels.size(); c++) {
      Channel tmp_channel = *insertInChannel(sol(t, c), conn, true);
      double update_throughput =
          sol.throughput_ - sol(t, c).throughput + tmp_channel.throughput;

      if (definitelyGreaterThan(update_throughput, max_throughput)) {
        max_throughput = update_throughput;
        seilaaaa = tmp_channel;
        nCh = {t, c};
      }
    }
  }

  if (nCh == make_pair(-1, -1))
    return;

  const auto &[ts, ch] = nCh;
  Channel old_channel = sol(ts, ch);
  sol(ts, ch) = seilaaaa;
  sol.throughput_ = max_throughput;

  if (seilaaaa.bandwidth != band) {
    switch (seilaaaa.bandwidth) {
    case 20:
      variables[(conn * 2) + 1] = (0 + 0.25) / 2.0;
      break;
    case 40:
      variables[(conn * 2) + 1] = (0.5 + 0.25) / 2.0;
      break;
    case 80:
      variables[(conn * 2) + 1] = (0.75 + 0.5) / 2.0;
      break;
    case 160:
      variables[(conn * 2) + 1] = (1.0 + 0.75) / 2.0;
      break;
    default:
      LOG(FATAL) << "unexpected bandwidth " << seilaaaa.bandwidth
                 << " for link " << conn;
    }
  }
}

double buildVRBSPSolution(vector<double> variables, vector<int> permutation,
                          optional<string> out_file, Solution *built) {
  int totalSpectrum = 500, used_bw = 0;

  // Channel c160(160, {}), c80(80, {}), c40(40, {}), c20(20, {});
  TimeSlot init(vector<Channel>{});
  init.used_bw = 0.0;
  Solution sol(vector<TimeSlot>{init});

  // First, insert in free channels
  int idx = 0;
  while (idx < permutation.size() && used_bw < totalSpectrum) {
    int connection = permutation[idx] / 2;
    int bandWidth = convertChromoBandwidth(variables[permutation[idx] + 1]);
    used_bw += insertFreeChannel(sol, connection, bandWidth, variables);
    idx += 1;
  }

  computeThroughput(sol);

  // Second, insert in the best channels
  while (idx < permutation.size()) {
    int connection = permutation[idx] / 2;
    int bandWidth = convertChromoBandwidth(variables[permutation[idx] + 1]);
    insertBestChannel(sol, connection, bandWidth, variables);
    idx += 1;
  }

  fix_channels(sol);

  label_channels(sol);
  Solution seila = convertTo20MhzSol(
      sol, [](int n) { return (int)decoderRng().randInt(n - 1); });
  Solution best_multiple = multipleRepresentation(seila);
  double dp_of = optimal_partitioning_global(best_multiple, false);
  assert(approximatelyEqual(dp_of, sol.throughput_) ||
         definitelyGreaterThan(dp_of, sol.throughput_));

  if (definitelyGreaterThan(dp_of, sol.throughput_))
    sol = best_multiple.get_optimal_solution();

  int cnt_160 = 0, cnt_80 = 0, cnt_40 = 0, cnt_20 = 0;

  for (const Channel &ch : sol(0).channels)
    if (ch.bandwidth == 160)
      cnt_160++;
    else if (ch.bandwidth == 80)
      cnt_80++;
    else if (ch.bandwidth == 40)
      cnt_40++;
    else
      cnt_20++;

  assert(cnt_160 <= 2);
  assert(cnt_80 <= 6);
  assert(cnt_40 <= 12);
  assert(cnt_20 <= 25);

  if (out_file.has_value()) {
    std::ofstream o(*out_file);
    json seila = json(sol);
    o << seila.dump(4);
    o.close();
  }

  if (built != nullptr)
    *built = sol;

  return -1.0 * sol.throughput_;
}

// =====================================================================
// Shared helpers
// =====================================================================

// Every decoder needs this; only MIC/DP additionally read the k2 genes.
vector<int> build_permutation(const vector<double> &variables) {
  vector<pair<double, int>> ranking;
  for (int i = 0; i < (int)variables.size(); i += 2)
    ranking.emplace_back(variables[i], i);
  sort(ranking.begin(), ranking.end());

  vector<int> permutation;
  permutation.reserve(ranking.size());
  for (auto &pr : ranking)
    permutation.push_back(pr.second);
  return permutation;
}

// Throughput a channel would have with `extra` inserted, without mutating it.
static double priceInsertion(const Channel &ch, int extra) {
  double total = 0.0, extraInterference = 0.0;
  for (const auto &conn : ch.connections) {
    Connection c = conn;
    c.interference += instance.AFF[conn.id][extra];
    total += computeConnectionThroughput(c, ch.bandwidth);
    extraInterference += instance.AFF[extra][conn.id];
  }
  Connection tmp(extra);
  tmp.interference = extraInterference;
  total += computeConnectionThroughput(tmp, ch.bandwidth);
  return total;
}

// =====================================================================
// decoder_mic : k1 (order) + k2 (bandwidth), classic MIC construction.
// =====================================================================

double decoder_mic(const vector<double> &variables) {
  vector<int> permutation = build_permutation(variables);
  vector<double> vars_copy = variables;

  TimeSlot init(vector<Channel>{});
  init.used_bw = 0.0;
  Solution sol(vector<TimeSlot>{init});

  int totalSpectrum = 500, used_bw = 0, idx = 0;
  while (idx < (int)permutation.size() && used_bw < totalSpectrum) {
    int connection = permutation[idx] / 2;
    int bandWidth = convertChromoBandwidth(vars_copy[permutation[idx] + 1]);
    used_bw += insertFreeChannel(sol, connection, bandWidth, vars_copy);
    idx += 1;
  }

  computeThroughput(sol);

  while (idx < (int)permutation.size()) {
    int connection = permutation[idx] / 2;
    int bandWidth = convertChromoBandwidth(vars_copy[permutation[idx] + 1]);
    insertBestChannel(sol, connection, bandWidth, vars_copy);
    idx += 1;
  }

  fix_channels(sol);
  return -1.0 * sol.throughput_;
}

// =====================================================================
// decoder_dp : MIC construction + exact DP re-partitioning (k1 + k2).
// =====================================================================

double decoder_dp(const vector<double> &variables) {
  vector<int> permutation = build_permutation(variables);
  return buildVRBSPSolution(variables, permutation, nullopt);
}

// =====================================================================
// GCSID variants : k1 (order) only. Bandwidth is decided procedurally via
// create/join/split comparison. GCSID and greedy GCSID are ported separately
// (gcsid.cc, gcsid_greedy.cc); the variants left here use a single 500 MHz
// pool instead of spectrum blocks.
// =====================================================================

enum class GcsidPlacement { None, Create, Join, Split };

template <class PartitionFn>
static void insertInBestChannelGcsidImpl(Solution &sol, int idConnection,
                                         PartitionFn partition) {
  TimeSlot &ts = sol(0);

  double usedBw = 0.0;
  for (const auto &ch : ts.channels)
    usedBw += ch.bandwidth;

  int freeSpec = 500 - (int)usedBw;
  if (freeSpec >= 160)
    freeSpec = 160;
  else if (freeSpec >= 80)
    freeSpec = 80;
  else if (freeSpec >= 40)
    freeSpec = 40;
  else if (freeSpec >= 20)
    freeSpec = 20;
  else
    freeSpec = 0;

  double currentThroughput = sol.throughput_, bestThroughput = sol.throughput_;
  GcsidPlacement best = GcsidPlacement::None;
  int bestC = -1, createBand = 0;
  Channel leftChannel, rightChannel;

  if (freeSpec != 0) {
    Connection tmp(idConnection);
    double thr = computeConnectionThroughput(tmp, freeSpec);
    if (currentThroughput + thr > bestThroughput) {
      best = GcsidPlacement::Create;
      bestThroughput = currentThroughput + thr;
      createBand = freeSpec;
    }
  }

  for (int c = 0; c < (int)ts.channels.size(); ++c) {
    Channel &ch = ts.channels[c];
    double without = currentThroughput - ch.throughput;

    double joinedThr = priceInsertion(ch, idConnection);
    if (without + joinedThr > bestThroughput) {
      best = GcsidPlacement::Join;
      bestThroughput = without + joinedThr;
      bestC = c;
    }

    if (ch.bandwidth == 20)
      continue;

    vector<int> ids;
    ids.reserve(ch.connections.size());
    for (const auto &conn : ch.connections)
      ids.push_back(conn.id);

    Channel a(ch.bandwidth / 2, {}), b(ch.bandwidth / 2, {});
    partition(ids, a, b);

    optional<Channel> cand1 = insertInChannel(a, idConnection, true);
    optional<Channel> cand2 = insertInChannel(b, idConnection, true);
    if (!cand1 || !cand2)
      continue;

    double opt1 = cand1->throughput + b.throughput;
    double opt2 = a.throughput + cand2->throughput;
    double newThr = without + max(opt1, opt2);

    if (newThr > bestThroughput) {
      best = GcsidPlacement::Split;
      bestThroughput = newThr;
      bestC = c;
      if (opt1 >= opt2) {
        leftChannel = *cand1;
        rightChannel = b;
      } else {
        leftChannel = a;
        rightChannel = *cand2;
      }
    }
  }

  if (best == GcsidPlacement::None)
    return;

  sol.throughput_ = bestThroughput;
  if (best == GcsidPlacement::Create) {
    Channel nc(createBand, {});
    nc = *insertInChannel(nc, idConnection, true);
    ts.channels.push_back(nc);
  } else if (best == GcsidPlacement::Join) {
    ts.channels[bestC] =
        *insertInChannel(ts.channels[bestC], idConnection, true);
  } else {
    ts.channels.erase(ts.channels.begin() + bestC);
    ts.channels.push_back(leftChannel);
    ts.channels.push_back(rightChannel);
  }
}

// Shuffle-and-alternate partition (classic GCSID / GCSID+).
static void alternatePartition(vector<int> &ids, Channel &a, Channel &b) {
  MTRand &rng = decoderRng();
  for (int i = (int)ids.size() - 1; i > 0; --i)
    swap(ids[i], ids[rng.randInt(i)]);
  for (int k = 0; k < (int)ids.size(); ++k) {
    Channel &dst = (k % 2 == 0) ? a : b;
    dst = *insertInChannel(dst, ids[k], true);
  }
}

static double runGcsidDecoder(const vector<double> &variables,
                              void (*partition)(vector<int> &, Channel &,
                                                Channel &)) {
  vector<int> permutation = build_permutation(variables);
  TimeSlot init(vector<Channel>{});
  Solution sol(vector<TimeSlot>{init});

  for (int idx : permutation)
    insertInBestChannelGcsidImpl(sol, idx / 2, partition);

  return -1.0 * sol.throughput_;
}

// GCSID+ is algorithmically identical to GCSID (the "+" in m3sp is only an
// incremental-bookkeeping optimization for speed, not a different result).
double decoder_gcsid_plus(const vector<double> &variables) {
  return runGcsidDecoder(variables, alternatePartition);
}

// =====================================================================
// decoder_local_search : same k1-only construction as GCSID, followed by
// a relocate-sweep local search until no improving single-link move
// remains. k2 genes are unused here too (matches runLocalSearch, which
// builds with insertInBestChannel and ignores the variables it's given).
// =====================================================================

static bool relocateSweep(Solution &sol) {
  bool any = false;
  TimeSlot &ts = sol(0);

  vector<int> ids;
  for (const auto &ch : ts.channels)
    for (const auto &c : ch.connections)
      ids.push_back(c.id);

  for (int id : ids) {
    int srcIdx = -1;
    for (int c = 0; c < (int)ts.channels.size() && srcIdx < 0; ++c)
      for (const auto &conn : ts.channels[c].connections)
        if (conn.id == id) {
          srcIdx = c;
          break;
        }

    if (srcIdx < 0 || ts.channels[srcIdx].connections.size() <= 1)
      continue;

    Channel &src = ts.channels[srcIdx];
    optional<Channel> newSrc = deleteFromChannel(src, id);
    if (!newSrc)
      continue;

    double bestDelta = EPS;
    int bestIdx = -1;
    Channel bestDst;

    for (int c = 0; c < (int)ts.channels.size(); ++c) {
      if (c == srcIdx)
        continue;

      optional<Channel> newDst = insertInChannel(ts.channels[c], id, true);
      if (!newDst)
        continue;

      double delta = (newSrc->throughput + newDst->throughput) -
                     (src.throughput + ts.channels[c].throughput);
      if (delta > bestDelta) {
        bestDelta = delta;
        bestIdx = c;
        bestDst = *newDst;
      }
    }

    if (bestIdx >= 0) {
      ts.channels[srcIdx] = *newSrc;
      ts.channels[bestIdx] = bestDst;
      any = true;
    }
  }

  return any;
}

double decoder_local_search(const vector<double> &variables) {
  vector<int> permutation = build_permutation(variables);

  TimeSlot init(vector<Channel>{});
  Solution sol(vector<TimeSlot>{init});

  // Same construction as the older flat-pool GCSID variants above: k1 only,
  // bandwidth decided internally via create/join/split comparison.
  for (int idx : permutation)
    insertInBestChannelGcsidImpl(sol, idx / 2, alternatePartition);

  while (relocateSweep(sol))
    computeThroughput(sol);

  return -1.0 * sol.throughput_;
}

// The one place that ties each decoder to its flag name and function.
namespace {
struct DecoderEntry {
  DecoderKind kind;
  const char *name;
  double (*decode)(const vector<double> &);
};

const DecoderEntry kDecoders[] = {
    {DecoderKind::kMic, "mic", decoder_mic},
    {DecoderKind::kDp, "dp", decoder_dp},
    {DecoderKind::kGcsid, "gcsid", decoder_gcsid},
    {DecoderKind::kGcsidPlus, "gcsid_plus", decoder_gcsid_plus},
    {DecoderKind::kGcsidGreedy, "gcsid_greedy", decoder_gcsid_greedy},
    {DecoderKind::kLocalSearch, "local_search", decoder_local_search},
};

const DecoderEntry &entry(DecoderKind kind) {
  for (const DecoderEntry &e : kDecoders)
    if (e.kind == kind)
      return e;
  LOG(FATAL) << "no decoder registered for DecoderKind "
             << static_cast<int>(kind);
}
} // namespace

bool AbslParseFlag(absl::string_view text, DecoderKind *decoder,
                   std::string *error) {
  for (const DecoderEntry &e : kDecoders)
    if (text == e.name) {
      *decoder = e.kind;
      return true;
    }

  *error = "unknown decoder; expected one of:";
  for (const DecoderEntry &e : kDecoders)
    *error += string(" ") + e.name;
  return false;
}

std::string AbslUnparseFlag(DecoderKind decoder) { return entry(decoder).name; }

double Solution::decode(std::vector<double> variables) const {
  // Must come before any decoder draws a random number.
  seedDecoderRngForChromosome(variables);

  return entry(absl::GetFlag(FLAGS_ACTIVE_DECODER)).decode(variables);
}
