// Numeric comparisons, bandwidth/channel index mappings and misc helpers.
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

double distance(double X_si, double Y_si, double X_ri, double Y_ri) {
  return hypot((X_si - X_ri), (Y_si - Y_ri));
}

int random_number(int max_num) { return dist(gen) % max_num; }

bool stop(hrc::time_point from, double ub) {
  return duration_cast<duration<double>>(hrc::now() - from).count() >= ub;
}

int bToIdx(int b) {
  if (b == 20)
    return 0;
  else if (b == 40)
    return 1;
  else if (b == 80)
    return 2;

  return 3;
}

bool GreaterOrEqual(double a, double b) {
  return definitelyGreaterThan(a, b) || approximatelyEqual(a, b);
}

int necessaryBw(double dr) {
  for (int i = 0; i < 4; ++i) {
    if (definitelyGreaterThan(instance.DR[11][i], dr))
      return i;
  }

  return -1;
}

int cToBIdx(int c) {
  if (c <= 24)
    return 0;
  else if (c <= 36)
    return 1;
  else if (c <= 42)
    return 2;
  else
    return 3;
}

int idxToB(int idx) {
  if (idx == 0)
    return 20;
  else if (idx == 1)
    return 40;
  else if (idx == 2)
    return 80;

  return 160;
}

int ChannelIdToBandwidth(int c) {
  if (c <= 24)
    return 20;
  else if (c <= 36)
    return 40;
  else if (c <= 42)
    return 80;
  else
    return 160;
}

bool approximatelyEqual(double a, double b, double epsilon) {
  return fabs(a - b) <= ((fabs(a) < fabs(b) ? fabs(b) : fabs(a)) * epsilon);
}

bool essentiallyEqual(double a, double b, double epsilon) {
  return fabs(a - b) <= ((fabs(a) > fabs(b) ? fabs(b) : fabs(a)) * epsilon);
}

bool definitelyGreaterThan(double a, double b, double epsilon) {
  return (a - b) > ((fabs(a) < fabs(b) ? fabs(b) : fabs(a)) * epsilon);
}

bool definitelyLessThan(double a, double b, double epsilon) {
  return (b - a) > ((fabs(a) < fabs(b) ? fabs(b) : fabs(a)) * epsilon);
}

bool canTransmitUsingChannel(int i, int c) {
  return definitelyGreaterThan(instance.DR[11][cToBIdx(c)], instance.GMM[i]) ||
         approximatelyEqual(instance.DR[11][cToBIdx(c)], instance.GMM[i]);
}

bool canTransmitUsingBandwidth(int i, int b, int m) {
  return definitelyGreaterThan(instance.DR[m][b], instance.GMM[i]) ||
         approximatelyEqual(instance.DR[m][b], instance.GMM[i]);
}
