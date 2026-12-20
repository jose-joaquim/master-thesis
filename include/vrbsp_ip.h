#ifndef MASTER_VRBSP_IP_H_
#define MASTER_VRBSP_IP_H_

// Gurobi-based VRBSP integer program (library: vrbsp_model, needs Gurobi).

#include "basic.h"
#include "gurobi_c++.h"

void var_Iij(GRBModel *, GRBVar[][C], misi &);

void var_z(GRBModel *, GRBVar[][C], misi &);

void var_I(GRBModel *, GRBVar[], misi &);

void var_t(GRBModel *, GRBVar *, vector<int> &, misi &);

void var_x(GRBModel *, GRBVar[][C], misi &);

void var_y(GRBModel *, GRBVar[][BAND][M], misi &);

void unique(GRBModel *, GRBVar[][C]);

void couple(GRBModel *, GRBVar[][BAND][M], GRBVar[][C]);

void ch_overlap(GRBModel *, GRBVar[][C], GRBVar[][C]);

void interch(GRBModel *, GRBVar[][C], GRBVar[][C]);

void bigG(GRBModel *, GRBVar[], GRBVar[][C], GRBVar[][C]);

void bigL(GRBModel *, GRBVar[], GRBVar[][C], GRBVar[][C]);

void sinr(GRBModel *, GRBVar[], GRBVar[][BAND][M]);

// Solves the VRBSP IP. Links absent from `connections_channels` (or all links,
// when it is empty) may use any channel.
Solution vrbsp(misi &connections_channels);

// VNS local search that re-optimizes each link's channels with the IP.
Solution local_search_ip(const Solution &);

#endif
