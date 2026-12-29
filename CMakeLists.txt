cmake_minimum_required(VERSION 3.31)
set(CMAKE_CXX_STANDARD 20)

project(WirelessScheduling)

# Every algorithm is its own executable, assembled at link time from the
# libraries below. No library is compiled differently per executable.
#
#   wsched_core     instance, solution model, DP partitioning, heuristics
#   vrbsp_model     Gurobi VRBSP model                  (needs WITH_GUROBI)
#   brkga_decoders  BRKGA chromosome decoders
#   brkga           BRKGA framework (OpenMP)            (needs WITH_BRKGA)
#   col_gen         column-generation master loop       (needs WITH_GUROBI)
#   pricing_decoder decoder of the column-generation pricing problem
#   brkga_pricing   BRKGA pricing for column generation (needs WITH_BRKGA)
#   vns             VNS loop shared by both VNS executables
option(WITH_GUROBI "Build the executables that need Gurobi" ON)
option(WITH_BRKGA "Build the BRKGA executable (needs OpenMP)" ON)

option(CXX "enable C++ compilation" ON)

if(CXX)
  enable_language(CXX)
endif()

include(FetchContent)

FetchContent_Declare(absl
                     GIT_REPOSITORY https://github.com/abseil/abseil-cpp.git)

FetchContent_Declare(
  json
  URL https://github.com/nlohmann/json/releases/download/v3.12.0/json.tar.xz)

FetchContent_MakeAvailable(json absl)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release")
endif()

message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")

# ---------------------------------------------------------------- core ----

add_library(
  wsched_core STATIC
  src/core/channel.cc
  src/core/constructive.cc
  src/core/instance.cc
  src/core/local_search_dp.cc
  src/core/neighborhoods.cc
  src/core/partitioning.cc
  src/core/solution.cc
  src/core/utils.cc)
target_include_directories(wsched_core PUBLIC include)
target_link_libraries(wsched_core PUBLIC nlohmann_json::nlohmann_json)

# --seed and flag parsing, shared by every executable.
add_library(run_options STATIC src/run_options.cc)
target_link_libraries(run_options PUBLIC wsched_core absl::flags
                                         absl::flags_parse)

add_library(vns STATIC src/vns.cc)
target_link_libraries(vns PUBLIC wsched_core run_options)

add_executable(vns_pure src/vns_pure.cc)
target_link_libraries(vns_pure vns)

# -------------------------------------------------------------- gurobi ----

if(WITH_GUROBI)
  find_package(GUROBI)
endif()

if(WITH_GUROBI AND GUROBI_FOUND)
  add_library(gurobi INTERFACE)
  target_include_directories(gurobi INTERFACE "${GUROBI_INCLUDE_DIRS}")
  target_link_libraries(gurobi INTERFACE ${GUROBI_CXX_LIBRARY}
                                         ${GUROBI_LIBRARY})

  add_library(vrbsp_model STATIC src/ip/vrbsp_model.cc)
  target_link_libraries(vrbsp_model PUBLIC wsched_core gurobi run_options)

  add_executable(vrbsp_ip src/vrbsp.cc)
  target_link_libraries(vrbsp_ip vrbsp_model)

  add_executable(vns_math_solver src/vns_math_solver.cc)
  target_link_libraries(vns_math_solver vns vrbsp_model)

  add_executable(mdvrbsp_ip src/mdvrbsp.cc)
  target_link_libraries(mdvrbsp_ip wsched_core gurobi pricing_decoder
                        run_options absl::flags absl::log
                        absl::log_initialize absl::log_globals)

  # Column-generation master loop, shared by the exact and BRKGA pricings.
  add_library(col_gen STATIC src/colgen/master.cc)
  target_link_libraries(col_gen PUBLIC wsched_core gurobi absl::flags
                                        absl::log)

  add_executable(mdvrbsp_col_gen src/mdvrbsp_col_gen.cc)
  target_link_libraries(mdvrbsp_col_gen col_gen pricing_decoder run_options
                        absl::log_initialize absl::log_globals)
elseif(WITH_GUROBI)
  message(WARNING "Gurobi not found: skipping vrbsp_ip, vns_math_solver, "
                  "mdvrbsp_ip and mdvrbsp_col_gen (set GUROBI_HOME).")
endif()

# --------------------------------------------------------------- brkga ----

add_library(mtrand STATIC src/brkga/MTRand.cc)
target_include_directories(mtrand PUBLIC include)

add_library(brkga_decoders STATIC src/brkga/decoders.cc src/brkga/decoder_rng.cc
                                  src/brkga/gcsid.cc src/brkga/gcsid_greedy.cc)
target_link_libraries(brkga_decoders PUBLIC wsched_core mtrand absl::flags
                                            absl::log absl::strings)

# Decoder of the column-generation pricing problem.
add_library(pricing_decoder STATIC src/colgen/pricing_decoder.cc)
target_link_libraries(pricing_decoder PUBLIC wsched_core)

if(WITH_BRKGA)
  if(APPLE)
    execute_process(
      COMMAND brew --prefix libomp
      OUTPUT_VARIABLE HOMEBREW_OMP_PREFIX
      OUTPUT_STRIP_TRAILING_WHITESPACE)
    if(HOMEBREW_OMP_PREFIX)
      set(OpenMP_ROOT "${HOMEBREW_OMP_PREFIX}")
    endif()
  endif()

  find_package(OpenMP)
endif()

if(WITH_BRKGA AND OpenMP_CXX_FOUND)
  # brkga.cc instantiates BRKGA<Solution, MTRand> (fitness Solution::decode)
  # and BRKGA<PricingDecoder, MTRand>, so the framework links both decoders.
  add_library(brkga STATIC src/brkga/brkga.cc src/brkga/population.cc)
  target_link_libraries(brkga PUBLIC OpenMP::OpenMP_CXX mtrand brkga_decoders
                                     pricing_decoder)

  add_executable(brkga_decoder src/brkga_decoder.cc)
  target_link_libraries(
    brkga_decoder brkga run_options absl::log absl::log_initialize
    absl::log_globals)

  # Heuristic pricing: runs BRKGA<PricingDecoder, MTRand>.
  add_library(brkga_pricing STATIC src/colgen/brkga_pricing.cc)
  target_link_libraries(brkga_pricing PUBLIC brkga absl::log)

  if(TARGET col_gen)
    add_executable(mdvrbsp_col_gen_brkga src/mdvrbsp_col_gen_brkga.cc)
    target_link_libraries(mdvrbsp_col_gen_brkga col_gen brkga_pricing
                          run_options absl::flags absl::log_initialize
                          absl::log_globals)
  endif()
elseif(WITH_BRKGA)
  message(WARNING "OpenMP not found: skipping brkga_decoder and "
                  "mdvrbsp_col_gen_brkga.")
endif()
