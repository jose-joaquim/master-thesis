#include "run_options.h"
#include "vrbsp_ip.h"

int main(int argc, char **argv) {
  vector<char *> args = parse_run_options(argc, argv);
  load_instance(args[1]);

  instance.T = 1;

  misi dummy;
  Solution ans = vrbsp(dummy);
  return 0;
}
