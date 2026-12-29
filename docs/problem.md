# About this project

This project contains algorithms to solve two combinatorial optimization problems: the Variable Rate Variable Bandwidth Schedule Problem (VRBSP) and the Wireless Link Schedule problem with Flexible Bandwidth and Adjustable Data Rate (WLS-BD, also denoted by the acronym MD-VRBSP in the code). The problems and algorithms are defined in the following section.

This project is structured as a CMake project. Each build preset inherits a base configuration preset and builds an algorithm to solve a determined problem. The construction rules are defined in the CMakeLists.txt file.

Sources: the VRBSP manuscript (`paper-vrbsp/main.tex`) and the WLS-BD
manuscript (`paper-wls-bd/manuscript.tex`), both symbolic links in the project
root.

# Common definitions

Both problems schedule wireless links on Wi-Fi 6 channels under the SINR
interference model.

- **Bandwidths** $B = \{20, 40, 80, 160\}$ MHz. **Channels** $C$, 45 in total,
  each with a bandwidth $B^c$. Wider channels contain narrower ones.
  $O^c \subseteq C$ is the set of channels overlapping $c$ (including $c$).
  The **split** $\xi(c) = (c_l, c_r)$ maps a channel with $B^c \ge 40$ to its two
  half-bandwidth sub-channels.
- **Links** $L = \{1, \dots, n\}$. Link $i$ is a sender/receiver pair, and
  $d_{ji}$ is the distance from the sender of $j$ to the receiver of $i$. Every
  sender transmits with the same power $P$.
- **SINR** of link $i$ on channel $c$:
  $SINR_i^c = \dfrac{P/d_{ii}^{\alpha}}{I_i^c + N}$, where
  $I_i^c = \sum P/d_{ji}^{\alpha}$ over the other links $j$ in the same slot
  whose channel is in $O^c$. Links on non-overlapping channels do not
  interfere.
- **MCS**: $M = \{0, \dots, 11\}$. MCS $m$ on bandwidth $b$ needs SINR
  $\ge \bar q_m^b$ (dB) and gives the rate $\bar r_m^b$ (Mbps), which is
  Table 1 of either paper. The rate of a link is the largest $\bar r_m^{B^c}$
  whose threshold its SINR reaches. If the SINR is below the MCS 0
  threshold, the link cannot be decoded.
- Benchmark instances: a 250 × 250 m plane, receivers placed uniformly at
  random, each sender within $6\sqrt2$ m of its receiver, $N = 0$, $\alpha = 3$,
  $P = 1000$ mW.

## Paper symbols to code

| Paper                | Code                         | Notes                                                                |
|----------------------|------------------------------|----------------------------------------------------------------------|
| $n = \|L\|$          | `instance.N`                 |                                                                      |
| $\|T\|$              | `instance.T`                 | maximum number of slots                                              |
| $P$, $\alpha$, $N$   | `powerSender`, `alfa`, `NOI` | `NOI` is converted from dBm to mW on load                            |
| $d_{ji}$             | `instance.DM[j][i]`          | from sender j to receiver i                                          |
| $P/d_{ji}^{\alpha}$  | `instance.AFF[j][i]`         | `AFF[sender][receiver]`; `AFF[i][i]` is i's own signal               |
| $r_i^{min}$          | `instance.GMM[i]`            | JSON `gamma`                                                         |
| $\bar r_m^b$         | `instance.DR[m][b]`          | b = 0..3 is 20..160 MHz (`BAND` = 4)                                 |
| $\bar q_m^b$         | `instance.SINR[m][b]`        | linear, not dB                                                       |
| $\beta_i^c$          | `instance.B[i][cToBIdx(c)]`  | depends only on c's bandwidth                                        |
| $O^c$                | `instance.overlap[c][c']`    | 0/1 matrix                                                           |
| $M_i$                | `instance.BM[i]`             | big-M, $\sum_{u \ne i} a_{ui}$ (all models)                          |
| channel $c$ (1..45)  | channel `c-1` (0..44)        | 0–24 are 20 MHz, 25–36 40 MHz, 37–42 80 MHz, 43–44 160 MHz; `C_b[b]` |

- The m3sp repository (`../m3sp`) stores interference as the transpose,
  `affectance[a][b] == AFF[b][a]`.
- `canTransmitUsingChannel(i, c)` holds when MCS 11 on c's bandwidth reaches
  $r_i^{min}$.
- Instances are in `instances/<set>/U_<N>/MD-VRBSP_U_<N>_<k>.json` (sets `du`
  and `dr`) and are loaded into the global `instance` by `load_instance`.
- The heuristics work on a `Solution` → `TimeSlot` → `Channel` →
  `Connection` tree (`include/basic.h`); VRBSP solutions have one slot.

# Problems and Algorithms

## VRBSP

A **schedule** is a set $S \subseteq L \times C$ ($(i, c) \in S$: link $i$
transmits on channel $c$), all in a single time slot. $S$ is **feasible** when
(i) every link is scheduled at most once and (ii) no two channels used in $S$
overlap. The network capacity is $f(S) = \sum_{(i,c) \in S} \hat r_i^c$, where
$\hat r_i^c = \max\{\bar r_m^{B^c} : q_i^c \ge \bar q_m^{B^c}\}$ is the rate
that the link's SINR $q_i^c$ (in dB) allows on bandwidth $B^c$. The goal is to
find $S^* \in \arg\max_{S \in \Delta} f(S)$.

There is no minimum rate. A link's MCS, and so its rate, follows from its SINR,
so the MCS is effectively part of the decision. Since links on
non-overlapping channels don't interfere, $f$ adds up over disjoint channel
groups (Claim 1 of the paper).

Shared notation for the heuristics: $L(S)$ and $C(S)$ are the scheduled links
and the used channels. $\Psi(S) \supseteq C(S)$ extends $C(S)$ with
non-overlapping channels, as wide as possible, that cover the rest of the
spectrum. For example, $\Psi(\emptyset) = \{44, 45, 42, 43, 25\}$ (paper
numbering): two 160 MHz, two 80 MHz and one 20 MHz channel.

### Algorithms

#### Constructive Heuristic

`CH_VRBSP()` in `src/core/constructive.cc`. It starts from $S = \emptyset$.
For each link $i$ and each $c \in \Psi(S)$ it builds three candidates:

- $S \cup \{(i, c)\}$;
- **Split**$(S, c)$: the links on $c$ are moved at random (probability 1/2
  each) to $c_l$ or $c_r$, where $(c_l, c_r) = \xi(c)$, and $i$ is placed on
  $c_l$;
- the same split with $i$ placed on $c_r$.

$S$ becomes the best of all the candidates, or stays unchanged if none is
better. The result is always feasible.

#### Variable Neighborhood Search

`vns()` in `src/vns.cc`; executables `vns_pure` and `vns_math_solver`. It
searches in the restricted space $\Delta_{20}$ of solutions that use only
20 MHz channels, and evaluates every restricted solution $\Gamma$ by
$f(\mathrm{Recover}(\Gamma))$.

- **Convert**: maps the CH solution to $\Delta_{20}$ by recursively splitting
  every wide channel (`convertTo20MhzSol`).
- **Recover**: a dynamic program (`optimal_partitioning_global` in
  `src/core/partitioning.cc`). For each $c \in \Psi(\emptyset)$,
  **RecursiveRecover**$(\Gamma, c)$ returns the better of two options:
  - "merged": all the links on channels inside $c$ move to $c$;
  - "split": each half $\xi(c)$ is solved recursively.

  The result satisfies $L(S) = L(\Gamma)$ and $f(S) \ge f(\Gamma)$, and it
  runs in $O(m^2 \log_2(\bar b/20))$ time.
- **Neighborhoods**, all in $\Delta_{20}$:
  - ADD inserts an unscheduled link on a 20 MHz channel;
  - DROP removes a scheduled link;
  - $k$-ADD and $k$-DROP apply ADD or DROP $k$ times;
  - RESCHEDULE$(\Gamma, i)$ removes link $i$ or moves it to another 20 MHz
    channel.
- **Main loop**:
  1. $\Gamma^* = \mathrm{Convert}(\mathrm{CH})$ and $k = 1$.
  2. Shaking: in the paper, half of the time a random $k$-DROP + $k$-ADD,
     otherwise only a $k$-ADD. The code (`perturbation` in
     `src/core/neighborhoods.cc`) picks `K_AddDrop` or `K_RemoveAndInserts`
     with probability 1/2 each.
  3. Local search: recursive best improvement over RESCHEDULE, evaluated
     with Recover (`local_search_dp` in `src/core/local_search_dp.cc`).
  4. If the result is better, accept it and reset $k = 1$. Otherwise
     increase $k$, up to $k_{max} = |L|$.
  5. Repeat until the time limit, then return $\mathrm{Recover}(\Gamma^*)$.
- **Code differs from the paper**:
  - `MAX_TIME` is 300 s in the code, 600 s in the paper.
  - The perturbation size is `k * max(1, N/100)`.
- `vns_math_solver` is meant to replace the local search with a Gurobi model
  (`local_search_ip`). It currently still runs the DP local search, because
  the IP result can't yet be mapped back from the 20 MHz representation.

#### Mixed-Integer Linear Programming formulations

The VRBSP manuscript has no formulation of its own; it cites the ILPs of
Costa et al. (2019). The formulation below is **F1**, indexed by link: link
$i \in L$ connects sender $s_i$ to receiver $r_i$, $d_{ui}$ is the distance
from $s_u$ to $r_i$, and $C^b = \{c \in C : B^c = b\}$.

**Variables**

- $x_i^{c} \in \{0,1\}$: $x_i^{c} = 1$ if link $i$ is scheduled on channel
  $c$.
- $y_i^{bm} \in \{0,1\}$: $y_i^{bm} = 1$ if the rate of link $i$ is
  $\bar r^b_m$ (bandwidth $b$, MCS $m$).
- $I_i \in \mathbb{R}$: interference at $r_i$.
- $z_u^{c}$: 1 if link $u$ is on a channel $\bar c \in O^c$, i.e. one that
  overlaps $c$.
- $I_i^{c} \in \mathbb{R}$: the value $I_i$ would take if link $i$ were on
  channel $c$.
- $M_i = \sum_{u \in L \setminus \{i\}} P/(d_{ui})^{\alpha}$: an upper bound
  on $I_i^{c}$.

**Model**

$$
\max \quad F(x) = \sum_{i\in L}\sum_{b\in B}\sum_{m\in M} \bar r^b_m \, y_i^{bm} \tag{1}
$$

$$
\sum_{c\in C} x_i^{c} \le 1, \quad \forall i \in L \tag{2}
$$

$$
\sum_{m\in M} y_i^{bm} \le \sum_{c\in C^{b}} x_i^{c}, \quad \forall i\in L,\ b\in B \tag{3}
$$

$$
y_i^{bm} \in \{0,1\}, \quad \forall i\in L,\ b\in B,\ m\in M \tag{6}
$$

$$
x_i^{c} \in \{0,1\}, \quad \forall i\in L,\ c\in C \tag{7}
$$

$$
\sum_{b\in B}\sum_{m\in M} \left( \frac{P/(d_{ii})^{\alpha}}{\beta^b_m} - N \right) y_i^{bm} \ge I_i, \quad \forall i\in L \tag{8}
$$

$$
z_u^{c} = \sum_{\bar c\in O^{c}} x_u^{\bar c}, \quad \forall u\in L,\ c\in C \tag{9}
$$

$$
I_i^{c} = \sum_{u\in L\setminus\{i\}} \frac{P}{(d_{ui})^{\alpha}} \, z_u^{c}, \quad \forall i\in L,\ c\in C \tag{10}
$$

$$
I_i \ge I_i^{c} - M_i (1 - x_i^{c}), \quad \forall i\in L,\ c\in C \tag{11}
$$

$$
I_i \le I_i^{c} + M_i (1 - x_i^{c}), \quad \forall i\in L,\ c\in C \tag{12}
$$

What each part does:

- (1) maximises the total rate.
- (2) puts each link on at most one channel.
- (3) allows a rate at bandwidth $b$ only if the link is on a channel of
  bandwidth $b$, and at most one MCS per link.
- (8) is the linearised SINR test for the chosen MCS. $\beta^b_m =
  10^{\bar q^b_m/10}$ is the linear threshold. With no rate chosen it forces
  $I_i \le -N$.
- (9)–(12) compute the interference on the channel actually used.
  (11)–(12) set $I_i = I_i^{c}$ for the chosen $c$ and are relaxed by $M_i$
  for the others.

Changes relative to the version given (the numbering, which skips (4) and
(5), is kept):

- Indices: link pairs $(i,j)$ became links $i$, and (2), which was written
  per device, is now per link.
- (8): $q^b_m$ became $\beta^b_m$. The threshold must be linear, not dB.
- (9): the stray MCS index in $x^{\bar c m}$ and the "$\forall m \in M$"
  were removed.
- (10): the quantifier was over $(u,v)$; it is now over $i$.

**Code** (`src/ip/vrbsp_model.cc`, executable `vrbsp_ip`):

| F1             | Code                                                        |
|----------------|-------------------------------------------------------------|
| $x_i^c$        | `x[i][c]`                                                   |
| $y_i^{bm}$     | `y[i][b][m]` (objective coefficient `DR[m][b]`)             |
| $z_u^c$        | `z[u][c]` (binary)                                          |
| $I_i^c$, $I_i$ | `Iij[i][c]`, `I[i]`                                         |
| $M_i$          | `instance.BM[i]`                                            |
| (2)            | `unique`                                                    |
| (3)            | `couple`                                                    |
| (8)            | `sinr`: `I[i] <= Σ (AFF[i][i]/SINR[m][b] − NOI) y[i][b][m]` |
| (11), (12)     | the two big-M constraints on `I[i]` and `Iij[i][c]`         |

#### BRKGA

BRKGA (`src/brkga_decoder.cc`, executable `brkga_decoder`), from Costa et
al. (2017), the baseline in the VRBSP paper:

- A chromosome has $2n$ random keys: one gives the link order and one the
  bandwidth.
- Decoders are selected with `--ACTIVE_DECODER` (`mic`, `dp`, `gcsid`,
  `gcsid_plus`, `gcsid_greedy`, `local_search`; `src/brkga/decoders.cc`).
- Paper set-up: population 100, TOP/MID/BOT = 25/70/5 %, 600 s.

## WLS-BD

Given $r_i^{min}$ for each link and time slots $T = \{1, \dots, m\}$, a
**schedule** is $S \subseteq L \times C \times T$. $S$ is **feasible** when
(i) every link is scheduled exactly once (one channel, one slot) and (ii)
$r_i^{ct} \ge r_i^{min}$ for every $\langle i, c, t\rangle \in S$, where the
interference comes only from links in the same slot on overlapping channels.
The goal is to minimise the number of slots, $\mathbb{T}(S) = \max t$.

Condition (ii) is equivalent to $SINR_i^{ct} \ge \beta_i^c$, where
$\beta_i^c = 10^{\bar q_i^c / 10}$ and
$\bar q_i^c = \min\{\bar q_m^{B^c} : \bar r_m^{B^c} \ge r_i^{min}\}$ is the
threshold of the lowest sufficient MCS. Because the objective doesn't reward
extra rate, the MCS is not a decision variable in any WLS-BD model.

### Algorithms

#### Constructive Heuristic

`CH_MDVRBSP()` in `src/core/constructive.cc`. It is a First-Fit strategy over
$\Psi(S) \subseteq C \times T$, with the links in random order:

1. For each link $i$ and each pair $(c, t) \in \Psi(S)$ in order, try
   $S \cup \{\langle i, c, t\rangle\}$.
2. If $B^c \ge 40$, also try the two **SplitInsert** candidates. The links on
   $(c, t)$ move at random to the two halves of $c$, and $i$ is placed on one
   half or the other.
3. Take the first candidate that satisfies (ii).
4. If no pair works, open a new slot with $\langle i, 44, \mathbb{T}(S)+1\rangle$
   (a 160 MHz channel alone in its slot is always feasible).

The result is feasible, the running time is $O(|C||L|^3)$, and its number of
slots is an upper bound on $|T|$ for the MILPs. The code has a
`TODO: need to fix because I included timeslots`.

#### Mixed-Integer Linear Programming formulations

**F1** uses binary $x_i^{ct}$ (link $i$ on channel $c$ in slot $t$),
binary $s_t$ (slot used), and $I_i, \hat I_i^{ct} \ge 0$:

- objective: $\min \sum_t s_t$;
- $\sum_{c,t} x_i^{ct} = 1$ for every $i$;
- $\sum_c x_i^{ct} \le s_t$ for every $i$ and $t$;
- $\sum_{c,t} \left(\frac{P/d_{ii}^\alpha}{\beta_i^c} - N\right) x_i^{ct} \ge I_i$
  (linearised SINR);
- $\hat I_i^{ct} = \sum_{j \ne i} \frac{P}{d_{ji}^\alpha} \sum_{\bar c \in O^c} x_j^{\bar c t}$;
- $I_i \ge \hat I_i^{ct} - M_i (1 - x_i^{ct})$, with
  $M_i = \sum_{j \ne i} P/d_{ji}^\alpha$.

**F2** is F1 plus:

- conflict cuts $x_i^{ct} + x_j^{ct} \le 1$ for the pairs $\{i, j\} \in \Theta^c$
  that cannot share $c$ even without other interferers;
- symmetry breaking $s_{t+1} \le s_t$.

Code: `src/mdvrbsp.cc`, executable `mdvrbsp_ip`.

- Variables: `x[i,c,t]`, slot variables `t[t]`, and `z`, `Iij`, `I` for the
  interference.
- Constraints: `unique`, `waste`, `ch_overlap`/`interch`/`bigG`/`bigL`/`sinr`,
  slot symmetry breaking, and pairwise conflicts.
- **Current state**: `main` runs `CH_MDVRBSP`, sets `instance.T` to its
  number of slots, logs it and `return 0`s before building the model. The
  model-building code below that is unreachable.

#### HWLS-BD

The paper's HWLS-BD is **not implemented in this repo**. It fills one slot at
a time:

1. Solve **F3** on the links not yet scheduled. F3 is F1 restricted to one
   slot: binary $x_i^c$, $\sum_c x_i^c \le 1$, the same SINR and interference
   constraints, and $\max \sum_{i,c} x_i^c$ (the number of links scheduled).
2. Put the selected links in a new slot.
3. If F3 returns nothing, give each remaining link its own slot on channel
   44.

Gurobi runs only its NoRel heuristic, for up to 120 s per call. HWLS-BD
solves F3 at most $|L|$ times. The exact column-generation pricing below is
F3 with the objective weighted by the duals.

#### Column Generation (Exact algorithms only)

Not in the manuscript; this is thesis work. A **column** is an SINR-feasible
set of links that can share one slot, each on some channel (an F3-feasible
set).

- **Master** (`src/colgen/master.cc`, library `col_gen`):
  - $\min \sum_k \lambda_k$ subject to
    $\sum_{k \ni l} \lambda_k \ge 1$ for every link $l$, with $\lambda_k$
    integer.
  - It starts with one column per link.
  - Each round solves the LP relaxation and reads the duals $\pi_l$.
- **Exact pricing** (`src/mdvrbsp_col_gen.cc`, executable `mdvrbsp_col_gen`):
  - Maximise $\sum_l \pi_l y_l$ over the F3 constraints, with binary `y[i]`,
    binary `x[i,c]` and $\sum_c x_{ic} = y_i$.
  - The SINR constraint per $(i, c)$ uses the big-M `BM[i]`. There is no MCS
    index.
  - A column improves the master when $\sum \pi > 1 + 10^{-6}$, i.e. its
    reduced cost $1 - \sum \pi$ is clearly negative. Each round adds one
    column.
  - **Same SINR precision as BRKGA**:
    - Gurobi runs with `FeasibilityTol` and `IntFeasTol` at 1e-9.
    - Each slot it returns is re-checked with the decoder's exact
      double-precision test (`sinr_violations` in `pricing_decoder.cc`).
    - A failing link is dropped, the one with the smallest $\pi$ first. This
      is needed because with the default tolerances the big-M rows accepted
      slots that broke SINR by up to 53% (on `du` U_32_26).
    - If the repaired slot no longer improves, pricing stops and the
      result row has `colgen_status = unproven`; `links_dropped` counts
      the links removed over the run.
- **Stopping rule**: stop when no improving column is found, or when the
  `--time_limit` budget runs out. It covers the whole run (master LPs,
  pricing and the final master; 0 = none). Then solve the integer master
  once over all the columns collected, with the time left, starting from
  the last LP solution rounded up, which is always feasible. This is
  price-and-branch, not branch-and-price.
  - The exact pricing MILP gets the remaining budget as its Gurobi
    `TimeLimit`.
  - The budget is checked between rounds, so the LP is never cut off.
- **Output**: each run appends one CSV row, with a header if the file is
  new, to `--result_file` (default `col_gen_result.csv`; written by
  `append_col_gen_result`): `instance, seed, pricing, colgen_status
  (converged|time_limit|unproven), master_status (optimal|time_limit|...|warm_start),
  objective, lp_bound, iterations, columns_added, links_dropped,
  loop_time_s, final_time_s`. Progress goes to the absl log (stderr); the
  Gurobi log goes to stdout. `mdvrbsp_ip` follows the same pattern.
- **Bounds**:
  - Only with `converged` is the final LP value the LP optimum, and so a
    valid lower bound. With `time_limit` it is an upper estimate of the LP
    optimum, not a bound.
  - The integer result is proven optimal when it equals
    $\lceil \text{LP} \rceil$ of a converged run. With
    `master_status = time_limit` it is only the best solution Gurobi found.
    With `master_status = warm_start` Gurobi stopped (no time left) before
    finding any solution, and the objective is the value of the start
    solution: the last LP solution rounded up.

#### Column Generation (BRKGA as the pricing algorithm)

Executable `mdvrbsp_col_gen_brkga`. The master is the same; pricing is a BRKGA
run each round.

- **Encoding**: one key per link.
- **Decoder** (`src/colgen/pricing_decoder.cc`):
  - Only links with $\pi > 10^{-9}$ are considered, in decreasing key order.
  - Each link goes on the first channel that passes `canTransmitUsingChannel`
    and its own SINR test, and that keeps every link already placed
    feasible.
  - Fitness is $-\sum \pi$.
- **Columns**: the distinct individuals in the final population with
  $\sum \pi > 1 + \varepsilon$, optionally capped by `--pricing_max_columns`
  (`src/colgen/brkga_pricing.cc`).
- **Flags**: `--pricing_population`, `--pricing_generations`,
  `--pricing_elite`, `--pricing_mutant`, `--pricing_rhoe` and
  `--pricing_threads`.
- **Seed**: each round uses `seed + 0x9E3779B9 * round`.
- **Time limit**: `--time_limit` behaves as in the exact version, except that a BRKGA round ignores the remaining budget. The
  budget is only checked between rounds, which are short.
- **Bounds**: the heuristic can miss improving columns, so the final LP value
  is only an upper estimate of the LP optimum, **not** a lower bound.
