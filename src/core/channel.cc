// Per-channel operations: throughput, SINR feasibility, insertion and removal.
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

void fix_channels(Solution &sol) {
  vector<int> infeas_conns;
  for (const Channel &ch : sol(0).channels)
    for (const Connection &conn : ch.connections)
      if (approximatelyEqual(0.0, conn.throughput))
        infeas_conns.push_back(conn.id);

  // if (!infeas_conns.empty())
  //   printf("removing %lu\n", infeas_conns.size());

  for (const int ix : infeas_conns)
    sol.remove_connection(ix);

  computeThroughput(sol);
}

bool SINRfeas(const Connection &con, int bw) {
  return GreaterOrEqual(con.SINR, instance.B[con.id][bToIdx(bw)]);
}

double computeConnectionThroughput(Connection &i, int bw) {
  if (bw == 0)
    return 0.0;

  if (approximatelyEqual(i.interference, 0.0, EPS)) {
    i.SINR = instance.SINR[11][bToIdx(bw)];
    i.throughput = instance.DR[11][bToIdx(bw)];
  } else {
    i.SINR = instance.AFF[i.id][i.id] / (i.interference + instance.NOI);

    int mcs = 11;
    while (mcs >= 0 &&
           definitelyLessThan(i.SINR, instance.SINR[mcs][bToIdx(bw)]))
      mcs--;

    if (mcs < 0) {
      i.throughput = 0.0;
      mcs = -1;
    } else {
      i.throughput = instance.DR[mcs][bToIdx(bw)];
      i.mcs = mcs;
    }
  }

  return i.throughput;
}

optional<Channel> deleteFromChannel(Channel channel, int idConn) {
  for (int j = 0; const Connection &conn : channel.connections)
    if (conn.id == idConn) {
      swap(channel.connections[j], channel.connections.back());
      channel.connections.pop_back();
      break;
    } else {
      j++;
    }

  channel.throughput = 0.0;
  channel.violation = 0.0;
  for (Connection &conn : channel.connections) {
    conn.interference -= instance.AFF[idConn][conn.id];

    computeConnectionThroughput(conn, channel.bandwidth);
    channel.throughput += conn.throughput;
  }

  return channel;
}

optional<Channel> insertInChannel(Channel new_c, int i_idx, bool force) {
  Connection new_conn(i_idx, 0.0, 0.0, instance.DM[i_idx][i_idx]);

  for (auto &j : new_c.connections) {
    j.interference += instance.AFF[i_idx][j.id];
    new_conn.interference += instance.AFF[j.id][i_idx];
  }

  new_c.throughput = 0.0;
  new_c.connections.emplace_back(new_conn);
  for (auto &connection : new_c.connections) {
    double ans = computeConnectionThroughput(connection, new_c.bandwidth);
    if (!force && !SINRfeas(connection, new_c.bandwidth))
      return nullopt;

    new_c.throughput += connection.throughput;
  }

  return new_c;
}

optional<vector<Channel>> split(Channel toSplit, vector<double> *GMA) {
  vector<Channel> ret(2, Channel(toSplit.bandwidth / 2, {}));

  vector<Connection> reinsert = toSplit.connections;
  sort(reinsert.rbegin(), reinsert.rend());

  for (int i = 0; i < reinsert.size(); i++) {
    optional<Channel> bestChannel;
    int best_c = -1;

    for (int c = 0; c < ret.size(); c++) {
      optional<Channel> inserted = insertInChannel(ret[c], reinsert[i].id);

      if (inserted && inserted->throughput > bestChannel->throughput) {
        bestChannel = inserted;
        best_c = c;
      }
    }

    if (!bestChannel)
      return nullopt;

    assert(best_c >= 0);
    ret[best_c] = *bestChannel;
  }

  if (GMA != nullptr)
    for (const auto &ch : ret)
      for (const auto &conn : ch.connections)
        if (definitelyLessThan(conn.throughput, (*GMA)[conn.id]))
          return nullopt;

  return ret;
}

optional<Channel> try_insert(int conn_id, optional<Channel> ch) {
  if (definitelyGreaterThan(instance.GMM[conn_id],
                            instance.DR[11][bToIdx(ch->bandwidth)]))
    return nullopt;

  ch = insertInChannel(*ch, conn_id);
  if (!ch)
    return nullopt;

  for (Connection &conn : ch->connections)
    if (definitelyLessThan(conn.SINR,
                           instance.B[conn.id][bToIdx(ch->bandwidth)]))
      return nullopt;

  return ch;
}

bool can_split(const Channel &ch) {
  if (ch.bandwidth <= 20)
    return false;

  for (const auto &conn : ch.connections)
    if (definitelyLessThan(instance.DR[11][bToIdx(ch.bandwidth / 2)],
                           instance.GMM[conn.id]))
      return false;

  return true;
}
