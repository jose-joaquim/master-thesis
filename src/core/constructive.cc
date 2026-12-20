// Constructive heuristics for VRBSP and MD-VRBSP.
#include "basic.h"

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

optional<vector<Channel>> split2(Channel toSplit,
                                 vector<double> *GMA = nullptr) {
  if (toSplit.bandwidth <= 20)
    return nullopt;

  int new_bw = toSplit.bandwidth / 2;
  vector<Connection> conns = toSplit.connections;
  vector<Channel> ret(2, Channel(new_bw, {}));

  for (const auto &con : conns) {
    Channel best(new_bw, {});
    int it_best = -1;

    for (int c = 0; c < ret.size(); ++c) {
      Channel ans = *insertInChannel(ret[c], con.id, true);

      if (definitelyGreaterThan(ans.throughput, best.throughput)) {
        best = ans;
        it_best = c;
      }
    }

    assert(it_best >= 0);
    ret[it_best] = best;
  }

  if (GMA != nullptr)
    for (const auto &ch : ret)
      for (const auto &conn : ch.connections)
        if (definitelyLessThan(conn.throughput, (*GMA)[conn.id]))
          return nullopt;

  return ret;
}

Solution CH_VRBSP() {
  auto compare_sol = [](Solution *a, Solution *b) {
    return definitelyLessThan(a->throughput_, b->throughput_);
  };

  Channel c160(160, {}), c80(80, {}), c40(40, {}), c20(20, {});
  TimeSlot init(vector<Channel>{c160, c160, c80, c80, c20});
  Solution ret(vector<TimeSlot>{init});
  vector<int> links;
  for (int i = 0; i < instance.N; i++)
    links.emplace_back(i);

  shuffle(links.begin(), links.end(), gen);

  for (int i = 0; i < instance.N; ++i) {
    Solution tmp = ret;

    for (int c = 0; c < ret(0).channels.size(); ++c) {
      vector<Solution *> candidates{&tmp};
      optional<Channel> c1 = *insertInChannel(ret(0, c), links[i], true);

      Solution s1 = ret, s2 = ret, s3 = ret;
      if (c1.has_value()) {
        s1(0, c) = *c1;
        candidates.push_back(&s1);
      }

      optional<vector<Channel>> opt_channels = split2(ret(0, c));

      if (opt_channels.has_value()) {
        vector<Channel> &channels = *opt_channels;
        Channel c2 = *insertInChannel(channels[0], links[i], true);
        Channel c3 = *insertInChannel(channels[1], links[i], true);

        s2(0, c) = c2;
        s2(0).channels.emplace_back(channels[1]);

        s3(0, c) = c3;
        s3(0).channels.emplace_back(channels[0]);

        candidates.insert(candidates.end(), {&s2, &s3});
      }

      for (Solution *const candidate : candidates)
        computeThroughput(*candidate);

      if (!candidates.empty())
        tmp = **max_element(begin(candidates), end(candidates), compare_sol);
    }

    ret = tmp;
  }

  instance.T = 1;
  return ret;
}

Solution CH_MDVRBSP() {
  // TODO: need to fix because I included timeslots
  Channel ch160(160, {});
  Channel ch80(80, {});
  Channel ch20(20, {});
  vector<Channel> chs{ch160, ch160, ch80, ch80, ch20};
  TimeSlot dummy_ts(chs);
  Solution ret({dummy_ts});

  vector<int> links(instance.N);
  iota(links.begin(), links.end(), 0);
  shuffle(links.begin(), links.end(), gen);

  for (int conn : links) {
    for (int t = 0; t < ret.slots.size(); t++) {
      for (int c = 0; c < ret(t).channels.size(); c++) {
        auto rst = try_insert(conn, ret(t, c));

        if (rst) {
          ret(t, c) = *rst;

          goto NEXT_CONN;
        }

        if (can_split(ret(t, c))) {
          auto ch_split = split(ret(t, c), &instance.GMM);

          if (!ch_split)
            continue;

          for (int i = 0; i < ch_split->size(); ++i) {
            auto cp_channel = try_insert(conn, (*ch_split)[i]);

            if (cp_channel) {
              swap(ret(t, c), ret(t).channels.back());
              ret(t).channels.pop_back();
              ret(t).channels.emplace_back(*cp_channel);
              ret(t).channels.emplace_back((*ch_split)[i == 0]);
              goto NEXT_CONN;
            }
          }
        }
      }
    }

    {
      TimeSlot new_ts{dummy_ts};
      int bw = new_ts(0).bandwidth;
      assert(bw == 160);
      Connection new_conn{conn};

      new_conn.SINR = 1000000007;
      new_conn.throughput = instance.DR[11][bToIdx(bw)];
      new_ts(0).connections.emplace_back(new_conn);
      ret.slots.emplace_back(new_ts);
      goto NEXT_CONN;
    }

  NEXT_CONN:;
  }

  for (int t = 0; const TimeSlot &ts : ret.slots)
    for (const Channel &ch : ts.channels)
      for (const Connection &conn : ch.connections)
        assert(SINRfeas(conn, ch.bandwidth));

  return ret;
}
