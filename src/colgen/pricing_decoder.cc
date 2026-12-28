#include "pricing_decoder.h"
#include "basic.h"

#include <algorithm>

using namespace std;

double interference_budget(int i, int c) {
  return instance.AFF[i][i] / instance.B[i][cToBIdx(c)] - instance.NOI;
}

vector<int> sinr_violations(const vector<int> &channel_of) {
  vector<int> violating;
  for (int i = 0; i < instance.N; ++i) {
    const int c = channel_of[i];
    if (c < 0)
      continue;

    double recv = 0.0;
    for (int u = 0; u < instance.N; ++u)
      if (u != i && channel_of[u] >= 0 && instance.overlap[c][channel_of[u]])
        recv += instance.AFF[u][i];
    if (interference_budget(i, c) < recv)
      violating.push_back(i);
  }
  return violating;
}

PricingDecoder::PricingDecoder(const vector<double> &pi) : pi_(pi) {}

double PricingDecoder::decode(const vector<double> &keys) const {
  return -decode_pricing_slot(keys, pi_).value;
}

PricingSlot decode_pricing_slot(const vector<double> &keys,
                                const vector<double> &pi) {
  const int N = instance.N;
  vector<int> order;
  for (int i = 0; i < N; ++i)
    if (pi[i] > 1e-9)
      order.push_back(i); // pi_i = 0 adds nothing
  sort(order.begin(), order.end(),
       [&](int a, int b) { return keys[a] > keys[b]; });

  vector<int> ch(N, -1);       // channel of link, -1 = off
  vector<double> interf(N, 0); // interference received by link
  vector<int> on;

  for (int i : order) {
    for (int c = 0; c < C; ++c) {
      if (!canTransmitUsingChannel(i, c))
        continue;

      double recv = 0.0;
      for (int u : on)
        if (instance.overlap[c][ch[u]])
          recv += instance.AFF[u][i];
      if (interference_budget(i, c) < recv)
        continue;

      bool ok = true;
      for (int u : on)
        if (instance.overlap[ch[u]][c] &&
            interference_budget(u, ch[u]) < interf[u] + instance.AFF[i][u]) {
          ok = false;
          break;
        }
      if (!ok)
        continue;

      for (int u : on)
        if (instance.overlap[ch[u]][c])
          interf[u] += instance.AFF[i][u];
      interf[i] = recv;
      ch[i] = c;
      on.push_back(i);
      break;
    }
  }

  PricingSlot s;
  sort(on.begin(), on.end());
  for (int i : on) {
    s.links.push_back(i);
    s.chan.push_back(ch[i]);
    s.value += pi[i];
  }
  return s;
}
