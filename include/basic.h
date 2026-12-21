#ifndef MASTER_BASIC_H_
#define MASTER_BASIC_H_

#include <cassert>
#include <chrono>
#include <cstdio>
#include <functional>
#include <map>
#include <nlohmann/json.hpp>
#include <optional>
#include <random>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

const int C = 45, M = 12, BAND = 4;
const int MAX_CONN = 2048;
const int X_c = 0;
const int Y_c = 1;
const double EPS = 1e-6;

using namespace std;
using namespace std::chrono;
using json = nlohmann::json;
using hrc = std::chrono::high_resolution_clock;
using dii = pair<double, pair<int, int>>;
using misi = map<int, unordered_set<int>>;

struct Instance;
class Solution;

using ii = pair<int, int>;

extern FILE *progress_file;

extern const uint32_t seed; // default seed for `gen`
extern Instance instance;
extern mt19937 gen;
extern uniform_int_distribution<> dist;
// overlappings[{channel, bandwidth}]: channels of that bandwidth overlapping it
extern map<pair<int, int>, vector<int>> overlappings;

// Re-seeds `gen` (and resets `dist`). Call before any randomized work; the
// executables do this from --seed (see run_options.h).
void set_seed(uint32_t);

// The seed `gen` was last seeded with.
uint32_t current_seed();

struct Instance {
  int N = 0;
  int T = 0;
  double alfa = 3.0;
  double NOI = 0.0;
  double powerSender = 0.0;
  vector<pair<double, double>> receivers;
  vector<pair<double, double>> senders;
  vector<vector<double>> DR;
  vector<vector<double>> SINR;
  vector<vector<double>> B;
  vector<unordered_set<int>> C_b;
  vector<double> GMM;
  vector<vector<int>> overlap;

  vector<double> BM;
  vector<vector<double>> AFF;
  vector<vector<double>> DM;

  void initialize_derived_data();
};

struct Connection {
  int id;
  int mcs;
  double throughput;
  double interference;
  double SINR;
  double distanceSR;
  double violation;

  Connection(int, double, double, double);
  Connection(int);

  bool operator<(const Connection &) const;
  bool operator>(const Connection &) const;
};

struct Channel {
  int ix;
  double throughput;
  double interference;
  double violation;
  int bandwidth;
  int parent;
  int child[2];
  bool in_solution;

  vector<Connection> connections;

  Channel(int, const vector<Connection> &);
  Channel();

  Connection &operator()(int);
  bool operator<(const Channel &) const;
  bool operator>(const Channel &) const;
};

struct TimeSlot {
  vector<Channel> channels;
  double interference;
  double throughput;
  double used_bw;
  unordered_map<int, int> ub_channels;

  TimeSlot(const vector<Channel> &);
  TimeSlot();

  Channel &operator()(int);
  Connection &operator()(int, int);
};

class Solution {
public:
  unordered_set<int> links_not_inserted;
  vector<TimeSlot> slots;
  double throughput_;
  double violation;

  Solution(const vector<TimeSlot> &);
  Solution();

  bool insert_connnection(int, int, int);
  int remove_connection(int);

  double optimal_partitioning();

  Solution get_optimal_solution();
  void get_optimal_solution(Solution &, int, int, bool);

  vector<Connection> get_scheduled_connections() const;

  // BRKGA fitness. Defined in src/brkga_decoders.cc, so only executables
  // that link the brkga_decoders library may call it.
  double decode(std::vector<double>) const;

  bool operator<(const Solution &) const;
  bool operator>(const Solution &) const;
  bool operator==(const Solution &) const;

  TimeSlot &operator()(int t);
  Channel &operator()(int t, int c);
  Connection &operator()(int t, int c, int l);
};

void from_json(const json &, Instance &);

void to_json(json &, const Solution &);

void init(void);

bool is_feasible(const Solution &, bool);

int bwIdx(int);

int bToIdx(int);

bool approximatelyEqual(double, double, double = EPS);

bool essentiallyEqual(double, double, double = EPS);

bool definitelyGreaterThan(double, double, double = EPS);

bool definitelyLessThan(double, double, double = EPS);

bool GreaterOrEqual(double, double);

double computeThroughput(Solution &, bool = false);

void reinsert(Solution &, Connection, ii, ii);

optional<Channel> deleteFromChannel(Channel, int);

optional<Channel> insertInChannel(Channel, int, bool = false);

double computeConnectionThroughput(Connection &conn, int bandwidth);

void rmvUnusedTS(Solution &sol);

bool stop(high_resolution_clock::time_point, double);

double distance(double X_si, double Y_si, double X_ri, double Y_ri);

double gammaToBeta(double gmm, int bw);

double convertDBMToMW(double _value);

void convertTableToMW(const vector<vector<double>> &_SINR,
                      vector<vector<double>> &__SINR);

void load_instance(const string &path);

void initTimeSlot();

int random_number(int = MAX_CONN);

void print_objective_to_file(const Solution &sol, FILE *file = nullptr);

vector<string> gurobi_sol(const Solution &);

Solution reconstruct_sol(Solution &curr);

Solution multipleRepresentation(Solution ret);

// Moves every link to a random 20 MHz channel overlapping its current one.
// This overload draws from `gen`; use the other one where `gen` must not be
// touched (e.g. inside parallel BRKGA decodes). `random_below(n)` must
// return an index in [0, n).
Solution convertTo20MhzSol(Solution &);
Solution convertTo20MhzSol(Solution &, const function<int(int)> &random_below);

bool allChannels20MHz(const Solution &sol);

void K_RemoveAndInserts(Solution &sol, int K);

void K_AddDrop(Solution &sol, int K);

double calcDP(Solution &, int, int, int = 0);

int compareObjectives(const int lhs, const int rhs);

int compareObjectives(const Solution &lhs, const Solution &rhs);

void removeAllOccurrences(Solution &sol, int id);

double optimal_partitioning_global(Solution &, bool = true);

optional<vector<Channel>> split(Channel toSplit, vector<double> *GMA = nullptr);

void computeChannelThroughput(Channel &);

Solution perturbation(Solution &sol, int kkmul);

Solution CH_VRBSP();

Solution CH_MDVRBSP();

// VNS local search that re-partitions channels with the DP (no math solver).
Solution local_search_dp(const Solution &);

Solution rebuild_solution(Solution);

int necessaryBw(double);

bool canTransmitUsingChannel(int, int);

bool canTransmitUsingBandwidth(int, int, int);

int cToBIdx(int);

int idxToB(int);

int ChannelIdToBandwidth(int);

void fix_channels(Solution &);

void label_channels(Solution &);

bool SINRfeas(const Connection &, int);

optional<Channel> try_insert(int, optional<Channel>);

bool can_split(const Channel &);

int insert_connection_up_to_root(Solution &, int, int, int);

void erase_connection_up_to_root(Solution &, int, int, int);

#endif
