// Random perturbations used by VNS (K remove-and-insert, K add-drop).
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

void reinsert(Solution &sol, Connection conn, ii from, ii to) {
  if (from == to)
    return;

  const auto &[ft, fc] = from;
  const auto &[tt, tc] = to;

  if (from != make_pair(-1, -1)) {
    for (int j = 0; const Connection &connection : sol(ft, fc).connections)
      if (conn.id == connection.id) {
        swap(sol(ft, fc).connections[j], sol(ft, fc).connections.back());
        sol(ft, fc).connections.pop_back();
        break;
      } else {
        j++;
      }
  }

  if (to != make_pair(-1, -1))
    sol(tt, tc).connections.push_back(conn);
}

void reinsert(Solution &sol, vector<tuple<int, int, int>> conns, ii to) {
  for (const auto &[ft, fc, ix] : conns) {
    for (int j = 0; const Connection &connection : sol(ft, fc).connections)
      if (ix == connection.id) {
        swap(sol(ft, fc).connections[j], sol(ft, fc).connections.back());
        sol(ft, fc).connections.pop_back();
        break;
      } else {
        j++;
      }
  }
}

void K_RemoveAndInserts(Solution &sol, int K) {
  int k = 0;

  set<int> set_unscheduled;
  for (int i = 0; i < instance.N; ++i)
    set_unscheduled.insert(i);

  K = min(K, int(sol.get_scheduled_connections().size()));

  vector<tuple<int, int, int>> connections_to_remove;
  while (k < K) {
    int t = random_number(sol.slots.size());
    int a = random_number(sol(t).channels.size());

    if (sol(t, a).connections.empty())
      continue;

    Channel &ch = sol(t, a);
    int z = random_number(ch.connections.size());
    Connection conn = ch.connections[z];

    connections_to_remove.push_back({t, a, conn.id});
    // reinsert(sol, conn, {t, a}, {-1, -1});
    k++;
  }

  reinsert(sol, connections_to_remove, {-1, -1});

  K_AddDrop(sol, K);
}

void K_AddDrop(Solution &sol, int K) {
  set<pair<int, int>> set_unscheduled;
  for (int i = 0; i < instance.N; ++i)
    set_unscheduled.insert({i, false});

  for (const TimeSlot &st : sol.slots)
    for (const Channel &ch : st.channels)
      for (const Connection &conn : ch.connections) {
        assert(set_unscheduled.contains({conn.id, false}));
        set_unscheduled.erase({conn.id, false});
      }

  vector<pair<int, int>> unscheduled(set_unscheduled.begin(),
                                     set_unscheduled.end());
  K = min(K, int(unscheduled.size()));
  for (int i = 0; i < K; ++i) {
    int ix = random_number(unscheduled.size());
    if (unscheduled[ix].second)
      continue;

    int t = random_number(sol.slots.size());
    int a = random_number(sol(t).channels.size());
    pair<int, int> channelTo = {t, a};

    reinsert(sol, unscheduled[ix].first, {-1, -1}, channelTo);
    unscheduled[ix].second = true;
    // swap(unscheduled[ix], unscheduled.back());
    // unscheduled.pop_back();
  }
}

Solution perturbation(Solution &sol, int kkmul) {
  int rnd = dist(gen) % 2;
  if (rnd)
    K_AddDrop(sol, kkmul);
  else
    K_RemoveAndInserts(sol, kkmul);

  computeThroughput(sol);
  fix_channels(sol);

  return sol;
}
