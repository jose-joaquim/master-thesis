// Multiple-bandwidth representation and the optimal-partitioning DP.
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

Solution multipleRepresentation(Solution ret) {
  for (int ts_idx = 0; TimeSlot &ts : ret.slots) {
    vector<Channel> &chs = ts.channels;
    for (int ix = 0; Channel &ch : ts.channels) {
      ch.in_solution = false;
      ch.parent = -1;
      memset(ch.child, -1, sizeof ch.child);
    }

    int i = 0;
    while (i < chs.size() && chs.size() < 45) {
      if (i + 1 < chs.size() && chs[i].bandwidth < 160 &&
          chs[i].bandwidth == chs[i + 1].bandwidth) {
        Channel merged(2 * chs[i].bandwidth, chs[i].connections);
        for (const Connection &conn : chs[i + 1].connections)
          merged.connections.push_back(conn);

        int p = chs.size();
        chs[i].parent = p;
        chs[i + 1].parent = p;
        merged.child[0] = i;
        merged.child[1] = i + 1;
        merged.ix = p;

        chs.push_back(merged);
        i += 2;
      } else
        i += 1;
    }

    ts_idx++;
  }

  computeThroughput(ret);

  return ret;
}

double calcDP(Solution &sol, int t, int c, int depth) {
  sol(t, c).in_solution = true;
  double ret = sol(t, c).throughput;

  int child1 = sol(t, c).child[0];
  int child2 = sol(t, c).child[1];
  if (child1 != -1 && child2 != -1) {
    double a = calcDP(sol, t, child1, depth + 1);
    double b = calcDP(sol, t, child2, depth + 1);
    double candidate = a + b;

    if (definitelyGreaterThan(candidate, ret)) {
      ret = candidate;
      sol(t, c).in_solution = false;
    }
  }

  return ret;
}

Solution rebuild_solution(Solution to_rebuild) { return to_rebuild; }

double Solution::optimal_partitioning() {
  // 1. Create multiple representation
  Solution multiple = multipleRepresentation(*this);

  throughput_ = 0.0;
  // 2. Run DP for all maximal channels
  for (int t = 0; t < multiple.slots.size(); ++t)
    for (int c = 0; c < multiple.slots[t].channels.size(); ++c)
      if (multiple(t, c).parent == -1) {
        double ret = calcDP(multiple, t, c);
        throughput_ += ret;
      }

  return throughput_;
}

bool Solution::insert_connnection(int i, int t, int c) {
  optional<Channel> new_channel = *insertInChannel((*this)(t, c), i, true);

  if (!new_channel)
    return false;

  (*this)(t, c) = *new_channel;

  return true;
}

void Solution::get_optimal_solution(Solution &sol, int t, int c, bool remove) {
  if (remove)
    sol(t, c).in_solution = false;

  if (sol(t, c).in_solution)
    remove = true;

  int child1 = sol(t, c).child[0];
  int child2 = sol(t, c).child[1];
  if (child1 != -1 && child2 != -1) {
    get_optimal_solution(sol, t, child1, remove);
    get_optimal_solution(sol, t, child2, remove);
  }
}

Solution Solution::get_optimal_solution() {
  Solution ret;
  double of = 0.0;

  for (int t = 0; t < slots.size(); ++t)
    for (int c = 0; c < slots[t].channels.size(); ++c)
      if ((*this)(t, c).parent == -1)
        get_optimal_solution(*this, t, c, false);

  for (int t = 0; t < slots.size(); ++t) {
    ret.slots.emplace_back(TimeSlot{});
    double sum_bw = 0.0;

    for (int c = 0; c < slots[t].channels.size(); ++c)
      if ((*this)(t, c).in_solution) {
        ret.slots[t].channels.push_back((*this)(t, c));
        of += (*this)(t, c).throughput;
        sum_bw += (*this)(t, c).bandwidth;
      }

    assert(sum_bw == 500.0);
  }

  ret.throughput_ = of;

  return ret;
}

vector<int> chs_wo_parents{24, 41, 42, 43, 44};

double optimal_partitioning_global(Solution &multiple, bool compute_of) {
  if (compute_of)
    computeThroughput(multiple);

  multiple.throughput_ = 0.0;

  for (int t = 0; t < multiple.slots.size(); ++t) {
    for (const int c : chs_wo_parents) {
      double ret = calcDP(multiple, t, c);
      multiple.throughput_ += ret;
    }
    // for (int c = 0; c < multiple.slots[t].channels.size(); ++c)
    //   if (multiple(t, c).parent == -1) {
    //     printf("channel %d\n", c);
    //     double ret = calcDP(multiple, t, c);
    //     multiple.throughput_ += ret;
    //   }
  }

  return multiple.throughput_;
}

void computeChannelThroughput(Channel &ch) {
  ch.throughput = 0.0;
  for (Connection &u : ch.connections) {
    u.interference = 0.0;
    u.throughput = 0.0;
    for (Connection &v : ch.connections)
      u.interference += u.id == v.id ? 0.0 : instance.AFF[v.id][u.id];

    ch.throughput += computeConnectionThroughput(u, ch.bandwidth);
  }
}

int insert_connection_up_to_root(Solution &sol, int i, int ts, int channel) {
  double highest = -1;
  do {
    sol(ts, channel).connections.push_back(Connection(i));
    computeChannelThroughput(sol(ts, channel));
    channel = sol(ts, channel).parent;

    if (channel != -1)
      highest = channel;

  } while (channel != -1);

  return highest;
}

void erase_connection_up_to_root(Solution &sol, int i, int ts, int channel) {
  do {
    bool deletion_ok = false;
    vector<Connection> &conns = sol(ts, channel).connections;
    for (int l = 0; l < conns.size() && !deletion_ok; ++l)
      if (conns[l].id == i) {
        swap(conns[l], conns.back());
        conns.pop_back();
        deletion_ok = true;
      }

    assert(deletion_ok);
    computeChannelThroughput(sol(ts, channel));

    channel = sol(ts, channel).parent;
  } while (channel != -1);
}
