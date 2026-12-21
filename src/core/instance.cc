// Problem instance: global state, JSON (de)serialization and unit conversions.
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

FILE *progress_file;

const uint32_t seed = 77;

Instance instance;

mt19937 gen{seed};
uniform_int_distribution<> dist{0, MAX_CONN};

namespace {
uint32_t seeded_with = seed;
} // namespace

void set_seed(uint32_t s) {
  seeded_with = s;
  gen.seed(s);
  dist.reset();
}

uint32_t current_seed() { return seeded_with; }
map<pair<int, int>, vector<int>> overlappings;

void load_instance(const string &path) {
  std::ifstream input(path);
  if (!input)
    throw std::runtime_error("cannot open instance: " + path);
  instance = json::parse(input).get<Instance>();

  overlappings.clear();
  for (int i = 0; i < C; ++i)
    for (int b = 0; b < BAND; ++b) {
      vector<int> channels;
      for (int channel : instance.C_b[b])
        if (instance.overlap[i][channel])
          channels.push_back(channel);
      overlappings[{i, idxToB(b)}] = channels;
    }
}

double gammaToBeta(double gmm, int bw) {
  int mcs = 0;

  while (mcs < 12 && definitelyGreaterThan(gmm, instance.DR[mcs][bw]))
    mcs++;

  if (mcs < 12)
    return instance.SINR[mcs][bw];

  return instance.SINR[11][3] + 1.0;
}

double convertDBMToMW(double _value) {
  double result = 0.0, b;

  b = _value / 10.0;     // dBm dividido por 10
  result = pow(10.0, b); // Converte de DBm para mW

  return result;
}

void convertTableToMW(const vector<vector<double>> &_SINR,
                      vector<vector<double>> &__SINR) {
  double result, b;
  for (int i = 0; i < __SINR.size(); i++) {
    for (int j = 0; j < __SINR[i].size(); j++) {
      if (_SINR[i][j] != 0) {
        b = _SINR[i][j] / 10.0; // dBm divided by 10
        result = pow(10.0, b);  // Convert DBM to mW

        __SINR[i][j] = result;
      } else {
        __SINR[i][j] = 0;
      }
    }
  }
}

void from_json(const json &j, Instance &inst) {
  j.at("N").get_to(inst.N);
  inst.T = j.value("T", inst.N);
  inst.alfa = j.value("alfa", 3.0);
  inst.NOI = j.at("noise").get<double>();
  if (inst.NOI != 0.0)
    inst.NOI = convertDBMToMW(inst.NOI);
  inst.powerSender = j.at("power_sender").get<double>();
  j.at("receivers").get_to(inst.receivers);
  j.at("senders").get_to(inst.senders);
  j.at("data_rates").get_to(inst.DR);
  j.at("SINR").get_to(inst.SINR);
  j.at("gamma").get_to(inst.GMM);
  j.at("overlap").get_to(inst.overlap);

  if (inst.N <= 0 || inst.N > MAX_CONN || inst.receivers.size() != inst.N ||
      inst.senders.size() != inst.N || inst.GMM.size() != inst.N ||
      inst.DR.size() != M || inst.SINR.size() != M || inst.overlap.size() != C)
    throw std::invalid_argument("invalid instance dimensions");
  for (int i = 0; i < M; ++i)
    if (inst.DR[i].size() != BAND || inst.SINR[i].size() != BAND)
      throw std::invalid_argument("invalid rate table dimensions");
  for (const auto &row : inst.overlap)
    if (row.size() != C)
      throw std::invalid_argument("invalid overlap dimensions");

  inst.initialize_derived_data();
}

void Instance::initialize_derived_data() {
  C_b.assign(BAND, {});
  for (int c = 0; c < C; ++c)
    C_b[cToBIdx(c)].insert(c);

  DM.assign(N, vector<double>(N));
  AFF.assign(N, vector<double>(N));
  for (int i = 0; i < N; ++i)
    for (int k = 0; k < N; ++k) {
      DM[i][k] = distance(senders[i].first, senders[i].second,
                          receivers[k].first, receivers[k].second);
      if (DM[i][k] == 0.0)
        throw std::invalid_argument("sender and receiver coincide");
      AFF[i][k] = powerSender / pow(DM[i][k], alfa);
    }

  B.assign(N, vector<double>(BAND));
  BM.assign(N, 100.0);
  auto necessary_bw = [&](double rate) {
    for (int b = 0; b < BAND; ++b)
      if (definitelyGreaterThan(DR[M - 1][b], rate))
        return b;
    return -1;
  };
  for (int i = 0; i < N; ++i) {
    for (int k = 0; k < N; ++k) {
      if (i == k)
        continue;
      BM[i] += AFF[k][i];
      if (necessary_bw(GMM[k]) >= necessary_bw(GMM[i]))
        BM[i] += AFF[k][i] + 0.0005;
    }
    for (int b = 0; b < BAND; ++b) {
      int mcs = 0;
      while (mcs < M && definitelyGreaterThan(GMM[i], DR[mcs][b]))
        ++mcs;
      B[i][b] = mcs < M ? SINR[mcs][b] : SINR[M - 1][BAND - 1] + 1.0;
    }
  }
}

void to_json(json &j, const Instance &inst) {
  j = json{{"N", inst.N},
           {"alfa", inst.alfa},
           {"T", inst.T},
           {"noise", inst.NOI == 0.0 ? 0.0 : 10.0 * log10(inst.NOI)},
           {"power_sender", inst.powerSender},
           {"receivers", inst.receivers},
           {"senders", inst.senders},
           {"data_rates", inst.DR},
           {"SINR", inst.SINR},
           {"gamma", inst.GMM},
           {"overlap", inst.overlap}};
}
