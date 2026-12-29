// MD-VRBSP column generation with heuristic (BRKGA) pricing. Same master as
// mdvrbsp_col_gen; the loop stops when the BRKGA finds no improving column,
// so the final LP value is not a proven lower bound.
#include "absl/flags/flag.h"
#include "absl/log/globals.h"
#include "absl/log/initialize.h"
#include "absl/log/log.h"
#include "basic.h"
#include "brkga_pricing.h"
#include "col_gen.h"
#include "run_options.h"

#include <omp.h>

using namespace std;

ABSL_FLAG(unsigned, pricing_population, 100, "BRKGA pricing population size");
ABSL_FLAG(unsigned, pricing_generations, 200,
          "BRKGA pricing generations (decoded populations) per round");
ABSL_FLAG(double, pricing_elite, 0.2, "BRKGA pricing elite fraction");
ABSL_FLAG(double, pricing_mutant, 0.1, "BRKGA pricing mutant fraction");
ABSL_FLAG(double, pricing_rhoe, 0.7,
          "BRKGA pricing probability of inheriting the elite parent's key");
ABSL_FLAG(unsigned, pricing_threads, 0,
          "threads for parallel decoding (0 = all cores); results do not "
          "depend on it");
ABSL_FLAG(unsigned, pricing_max_columns, 0,
          "columns added per round, best first (0 = every distinct improving "
          "column in the final population)");

int main(int argc, char *argv[]) {
  absl::SetStderrThreshold(absl::LogSeverityAtLeast::kInfo);
  absl::InitializeLog();
  vector<char *> args = parse_run_options(argc, argv);
  if (args.size() < 2)
    LOG(FATAL) << "usage: " << args[0] << " [flags] <instance.json>";
  load_instance(args[1]);

  BrkgaPricingParams params;
  params.population = absl::GetFlag(FLAGS_pricing_population);
  params.generations = absl::GetFlag(FLAGS_pricing_generations);
  params.elite = absl::GetFlag(FLAGS_pricing_elite);
  params.mutant = absl::GetFlag(FLAGS_pricing_mutant);
  params.rhoe = absl::GetFlag(FLAGS_pricing_rhoe);
  params.threads = absl::GetFlag(FLAGS_pricing_threads);
  if (params.threads == 0)
    params.threads = unsigned(omp_get_max_threads());
  params.max_columns = absl::GetFlag(FLAGS_pricing_max_columns);

  const uint32_t run_seed = current_seed();

  try {
    GRBEnv env;
    env.set(GRB_IntParam_Seed, gurobi_seed());
    const ColGenResult result = solve_column_generation(
        env, [&](const vector<double> &pi, int loops, double /*time_left*/) {
          const uint32_t seed = run_seed + 0x9E3779B9u * uint32_t(loops);
          return brkga_pricing(pi, params, seed);
        });
    append_col_gen_result(result, args[1], "brkga");
  } catch (GRBException e) {
    LOG(ERROR) << "Gurobi error " << e.getErrorCode() << ": "
               << e.getMessage();
    return 1;
  }

  return 0;
}
