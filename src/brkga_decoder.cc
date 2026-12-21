#include "MTRand.h"
#include "absl/flags/flag.h"
#include "absl/log/globals.h"
#include "absl/log/initialize.h"
#include "absl/log/log.h"
#include "basic.h"
#include "brkga.h"
#include "brkga_decoders.h"
#include "decoder_common.h"
#include "run_options.h"
#include <filesystem>
#include <sstream>

namespace fs = std::filesystem;

ABSL_FLAG(double, maximum_time, 0.0,
          "Wall-clock time limit in seconds (0 = no limit). A time limit makes "
          "results depend on machine speed; use --max_gens for reproducible "
          "experiments.");

ABSL_FLAG(bool, first, false,
          "Whether this is the first run (controls one-time output "
          "directory cleanup).");

ABSL_FLAG(unsigned, p, 100, "Population size.");
ABSL_FLAG(double, pe, 0.05, "Elite population fraction.");
ABSL_FLAG(double, pm, 0.25, "Mutant (bottom) population fraction.");
ABSL_FLAG(double, rhoe, 0.70,
          "Probability of inheriting an allele from the elite parent.");
ABSL_FLAG(unsigned, k, 1, "Number of independent populations.");
ABSL_FLAG(unsigned, maxt, static_cast<unsigned>(omp_get_max_threads()),
          "Maximum number of threads.");
ABSL_FLAG(unsigned, x_intvl, 100, "Exchange interval (generations).");
ABSL_FLAG(unsigned, x_number, 2, "Number of individuals exchanged.");
ABSL_FLAG(unsigned, max_gens, 1000, "Maximum number of generations.");

// Kept so existing command lines keep working; no ported decoder uses it yet.
ABSL_FLAG(bool, use_elite_ls, true,
          "Currently unused (elite local search of m3sp's local-search "
          "decoder).");

namespace {

struct OutputFiles {
  FILE *solution;
  FILE *objectives;
  FILE *time;
  FILE *population;
  FILE *channels;
};

FILE *open_for_append(const string &path) {
  FILE *file = fopen(path.c_str(), "a");
  if (file == nullptr) {
    LOG(FATAL) << "cannot open " << path << " for writing";
  }
  return file;
}

// ../output/output_[<decoder>_]<pe * 100>/<N>. The "mic" decoder keeps the
// historical "output_" prefix; e.g. "dp" gives output_dp_5/<N> as before.
string output_dir(const string &decoder, double pe) {
  ostringstream pe_percent;
  pe_percent << (pe * 100);

  const string prefix =
      decoder == "mic" ? "output_" : "output_" + decoder + "_";
  return "../output/" + prefix + pe_percent.str() + '/' + to_string(instance.N);
}

OutputFiles open_outputs(const string &dir, bool first) {
  try {
    if (first && fs::exists(dir))
      fs::remove_all(dir);
    fs::create_directories(dir);
  } catch (const fs::filesystem_error &e) {
    LOG(FATAL) << "cannot prepare output directory " << dir << ": " << e.what();
  }

  return {open_for_append(dir + "/solution.txt"),
          open_for_append(dir + "/objectives.txt"),
          open_for_append(dir + "/time.txt"),
          open_for_append(dir + "/population.txt"),
          // One line per run: number of 20/40/80/160 MHz channels in the
          // final solution.
          open_for_append(dir + "/channels.txt")};
}

double seconds_since(steady_clock::time_point from) {
  return duration<double>(steady_clock::now() - from).count();
}

} // namespace

int main(int argc, char **argv) {
  absl::SetStderrThreshold(absl::LogSeverityAtLeast::kInfo);
  absl::InitializeLog();
  vector<char *> args = parse_run_options(argc, argv);
  if (args.size() != 2) {
    LOG(ERROR) << "usage: " << argv[0] << " <instance.json> [flags]";
    return 1;
  }

  const DecoderKind decoder_kind = absl::GetFlag(FLAGS_ACTIVE_DECODER);
  const string decoder_name = AbslUnparseFlag(decoder_kind);

  const uint32_t run_seed = absl::GetFlag(FLAGS_seed);
  const double maximum_time = absl::GetFlag(FLAGS_maximum_time);
  const unsigned p = absl::GetFlag(FLAGS_p);
  const double pe = absl::GetFlag(FLAGS_pe);
  const double pm = absl::GetFlag(FLAGS_pm);
  const double rhoe = absl::GetFlag(FLAGS_rhoe);
  const unsigned K = absl::GetFlag(FLAGS_k);
  const unsigned MAXT = absl::GetFlag(FLAGS_maxt);
  const unsigned X_INTVL = absl::GetFlag(FLAGS_x_intvl);
  const unsigned X_NUMBER = absl::GetFlag(FLAGS_x_number);
  const unsigned MAX_GENS = absl::GetFlag(FLAGS_max_gens);

  LOG(INFO) << "instance " << args[1] << ", decoder " << decoder_name
            << ", seed " << run_seed;
  load_instance(args[1]);

  const string dir = output_dir(decoder_name, pe);
  OutputFiles out = open_outputs(dir, absl::GetFlag(FLAGS_first));

  // Two keys per link: k1 (insertion order) and k2 (bandwidth).
  const unsigned n = 2 * instance.N;
  Solution decoder;

  // The BRKGA RNG (population, crossover, mutants) and the decoder base seed
  // both come from --seed. Seed the decoders before constructing BRKGA: the
  // constructor already decodes the initial population.
  MTRand rng(MTRand::uint32{run_seed});
  seedDecoderRng(run_seed);

  const auto start = steady_clock::now();
  BRKGA<Solution, MTRand> algorithm(n, p, pe, pm, rhoe, decoder, rng, K, MAXT);

  double best_fitness = algorithm.getBestFitness();
  unsigned best_generation = 0;
  double time_to_best = seconds_since(start);

  unsigned generation = 0;
  while (generation < MAX_GENS &&
         (maximum_time <= 0.0 || seconds_since(start) < maximum_time)) {
    algorithm.evolve();
    ++generation;

    if (generation % X_INTVL == 0)
      algorithm.exchangeElite(X_NUMBER);

    if (algorithm.getBestFitness() < best_fitness) {
      best_fitness = algorithm.getBestFitness();
      best_generation = generation;
      time_to_best = seconds_since(start);
    }

    if (generation % 50 == 0)
      LOG(INFO) << "generation " << generation << ", best throughput "
                << -best_fitness;
  }

  const double total_time = seconds_since(start);
  const vector<double> &best = algorithm.getBestChromosome();

  // Full precision, so the chromosome can be decoded again exactly (the
  // decoder RNG is seeded from the chromosome's bytes).
  for (double gene : best)
    fprintf(out.solution, "%.17g ", gene);
  fprintf(out.solution, "\n");

  // instance seed throughput best_generation time_to_best(s) generations
  fprintf(out.objectives, "%s %u %lf %u %lf %u\n", args[1], run_seed,
          -best_fitness, best_generation, time_to_best, generation);

  fprintf(out.time, "%lf\n", total_time);

  if (decoder_kind == DecoderKind::kDp) {
    // Re-seed exactly as Solution::decode does so the rebuilt solution
    // matches the fitness the BRKGA recorded.
    seedDecoderRngForChromosome(best);
    Solution sol;
    buildVRBSPSolution(best, build_permutation(best), nullopt, &sol);
    if (!approximatelyEqual(-sol.throughput_, best_fitness))
      LOG(WARNING) << "re-decoded best throughput " << sol.throughput_
                   << " differs from BRKGA's " << -best_fitness;

    map<int, long long> channel_count;
    for (const TimeSlot &ts : sol.slots)
      for (const Channel &ch : ts.channels)
        if (!ch.connections.empty())
          channel_count[ch.bandwidth]++;

    fprintf(out.channels, "%lld %lld %lld %lld\n", channel_count[20],
            channel_count[40], channel_count[80], channel_count[160]);
  } else {
    LOG(WARNING) << "channels.txt is only written for --ACTIVE_DECODER=dp";
  }

  LOG(INFO) << "best throughput " << -best_fitness << " at generation "
            << best_generation << " (" << time_to_best << " s), " << generation
            << " generations in " << total_time << " s";

  for (FILE *file :
       {out.solution, out.objectives, out.time, out.population, out.channels})
    fclose(file);

  return 0;
}
