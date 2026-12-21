// Connection / Channel / TimeSlot / Solution members and whole-solution
// helpers.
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

Connection::Connection(int id, double throughput, double interference,
                       double distanceSR)
    : id(id), throughput(throughput), interference(interference),
      distanceSR(distanceSR) {
  violation = 0.0;
  SINR = 0.0;
  mcs = -1;
}

Connection::Connection(int id) : id(id) {
  throughput = 0.0;
  interference = 0.0;
  SINR = 0.0;
  violation = 0.0;
  distanceSR = instance.DM[id][id];
  mcs = -1;
}

bool Connection::operator<(const Connection &other) const {
  return distanceSR < other.distanceSR;
}

bool Connection::operator>(const Connection &other) const {
  return !operator<(other);
}

bool Channel::operator<(const Channel &other) const {
  return bandwidth < other.bandwidth;
}

bool Channel::operator>(const Channel &other) const {
  return !operator<(other);
}

Channel::Channel(int bandwidth, const vector<Connection> &conns)
    : bandwidth(bandwidth), connections(conns) {
  throughput = 0.0;
  interference = 0.0;
  violation = 0.0;
  parent = -1;
  in_solution = false;
  memset(child, -1, sizeof child);
}

Channel::Channel() : Channel(0.0, {}) {}

Connection &Channel::operator()(int l) { return connections[l]; }

TimeSlot::TimeSlot() {
  interference = 0.0;
  throughput = 0.0;
  ub_channels = {{160, 0}, {80, 0}, {40, 0}, {20, 0}};
}

TimeSlot::TimeSlot(const vector<Channel> &chs) : channels(chs) {
  interference = 0.0;
  throughput = 0.0;

  ub_channels = {{160, 0}, {80, 0}, {40, 0}, {20, 0}};

  for (const Channel &ch : channels)
    ub_channels[ch.bandwidth] += 1;
}

Channel &TimeSlot::operator()(int c) { return channels[c]; }

Connection &TimeSlot::operator()(int c, int l) {
  return channels[c].connections[l];
}

vector<Connection> Solution::get_scheduled_connections() const {
  vector<Connection> ret;
  for (const TimeSlot &ts : slots)
    for (const Channel &ch : ts.channels)
      for (const Connection &conn : ch.connections)
        ret.push_back(conn);

  return ret;
}

void to_json(json &json, const Solution &sol) {
  vector<pair<int, vector<int>>> channels;

  for (const Channel &ch : sol.slots[0].channels) {
    vector<int> conns;
    for (const Connection &conn : ch.connections)
      if (definitelyGreaterThan(conn.throughput, 0.0))
        conns.push_back(conn.id);

    channels.push_back({ch.bandwidth, conns});
  }

  json["throughput"] = sol.throughput_;
  json["channels"] = channels;
}

Solution::Solution(const vector<TimeSlot> &ts) : slots(ts) {
  throughput_ = 0.0;
  violation = 0.0;
}

Solution::Solution() {
  slots = vector<TimeSlot>();
  throughput_ = 0.0;
  violation = 0.0;
}

bool Solution::operator<(const Solution &o1) const {
  double diff = throughput_ - o1.throughput_;
  return definitelyLessThan(diff, 0.0) && !approximatelyEqual(diff, 0.0);
}

bool Solution::operator>(const Solution &o1) const {
  return !Solution::operator<(o1) && !Solution::operator==(o1);
}

bool Solution::operator==(const Solution &o1) const {
  return approximatelyEqual(throughput_, o1.throughput_);
}

TimeSlot &Solution::operator()(int t) { return slots[t]; }

Channel &Solution::operator()(int t, int c) { return slots[t].channels[c]; }

Channel erase_connection_from_channel(Channel ch, int id) {
  Channel ch_new = ch;
  ch_new.connections.clear();
  ch_new.throughput = 0.0;
  for (const Connection &i : ch.connections)
    if (i.id != id)
      ch_new = *insertInChannel(ch_new, i.id, true);

  return ch_new;
}

int Solution::remove_connection(int i) {
  int found = -1;

  for (int ts = 0; ts < slots.size(); ++ts)
    for (int c = 0; c < slots[ts].channels.size(); ++c)
      for (const Connection &l : slots[ts].channels[c].connections)
        if (l.id == i) {
          (*this)(ts, c) = erase_connection_from_channel((*this)(ts, c), i);
          found = c;
        }

  return found;
}

double computeThroughput(Solution &curr, bool force) {
  curr.throughput_ = 0.0;

  for (TimeSlot &ts : curr.slots) {
    for (Channel &ch : ts.channels) {
      if (ch.bandwidth == 0)
        continue;

      ch.throughput = 0.0;
      for (Connection &u : ch.connections) {
        u.interference = 0.0;
        u.throughput = 0.0;
        for (Connection &v : ch.connections)
          u.interference += u.id == v.id ? 0.0 : instance.AFF[v.id][u.id];

        ch.throughput += computeConnectionThroughput(u, ch.bandwidth);
      }

      curr.throughput_ += ch.throughput;
    }
  }

  return curr.throughput_;
}

void label_channels(Solution &sol) {
  Solution old_sol = sol;
  auto cmp_channels = [](Channel &a, Channel &b) {
    return a.bandwidth < b.bandwidth;
  };
  sort(sol(0).channels.rbegin(), sol(0).channels.rend(), cmp_channels);

  vector<set<int>> available_channels_local;
  for (const auto &channels : instance.C_b)
    available_channels_local.emplace_back(channels.begin(), channels.end());

  for (Channel &ch : sol(0).channels) {
    int bw_ix = bToIdx(ch.bandwidth);
    int channel_ix = *available_channels_local[bw_ix].begin();

    available_channels_local[bw_ix].erase(channel_ix);
    ch.ix = channel_ix;

    for (int bw_ix2 = 0; bw_ix2 < 4; bw_ix2++) {
      vector<int> to_remove;
      for (int ix : available_channels_local[bw_ix2])
        if (instance.overlap[channel_ix][ix])
          to_remove.push_back(ix);

      for (int remove : to_remove)
        available_channels_local[bw_ix2].erase(remove);
    }
  }

  set<int> seen;
  for (const Channel &ch : sol(0).channels) {
    assert(!seen.contains(ch.ix));
    seen.insert(ch.ix);
  }
}

Solution convertTo20MhzSol(Solution &exps) {
  std::uniform_int_distribution<int> distribution(0, 45);
  return convertTo20MhzSol(exps, [&](int n) { return distribution(gen) % n; });
}

Solution convertTo20MhzSol(Solution &exps,
                           const function<int(int)> &random_below) {
  TimeSlot init(vector<Channel>{});
  Solution ret(vector<TimeSlot>{init});
  for (int i = 0; i < 25; ++i) {
    Channel ch(20, {});
    ch.ix = i;

    ret(0).channels.push_back(ch);
  }

  for (const Channel &ch : exps(0).channels) {
    const vector<int> &overlapping_20 = overlappings.at({ch.ix, 20});
    for (const Connection &conn : ch.connections) {
      int random_ch = random_below(overlapping_20.size());
      ret(0, overlapping_20[random_ch]).connections.push_back(conn);
    }
  }

  return ret;
}

vector<string> gurobi_sol(const Solution &sol) {
  vector<string> ans;
  for (int ts_ix = 0; const TimeSlot &ts : sol.slots) {
    for (const Channel &ch : ts.channels)
      for (const Connection &conn : ch.connections)
        ans.push_back("x" + to_string(conn.id) + "," + to_string(ch.ix) + "," +
                      to_string(ts_ix));

    ts_ix++;
  }

  return ans;
}
