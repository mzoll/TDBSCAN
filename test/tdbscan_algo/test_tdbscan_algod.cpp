//
// Created by netsu on 03/10/2026.
//

#include "gtest/gtest.h"
#include "tdbscan_algo/common_blibs.h"
#include "tdbscan_algo/tdbscan_algod.h"
#include <random>

using namespace tdbscan;


// create a random double on
double rand_double() {
  double lower_bound = 0.;
  double upper_bound = 1.;
  static std::uniform_real_distribution<double> unif(lower_bound, upper_bound);
  static std::default_random_engine re;
  return unif(re);
}

/* ========================= Create the scenario =======================
 * For a demonstration and testing scenario Blibs need to be generated which stem from two distinguishable sources:
 * Signal and Noise.
 * In Our case of a 1d- grid, the signal will be a represented by a box of finite size moving sideways
 * with a given inertia generating blibs according to a brightness. Noise on the other hand will be random noise
 * uniformly generated on the fields of that grid.
 */
std::set<DiscreteBlib>
generate_noise(const double noise_freq, const double width_fields, const double time_duration) {
  std::set<DiscreteBlib> blibs;
  for (int time_step = 0; time_step < time_duration; time_step++) {
    for (int count_noise = 0; count_noise < noise_freq * width_fields; count_noise++) {
      const double pos = rand_double() * width_fields;
      const double t = rand_double() + time_step;
      blibs.insert(DiscreteBlib({pos}, t));
    }
  }
  return blibs;
}


class Connector_TRUE : public ConnectorSingle<DiscreteBlib> {
public:
  bool eval(const DiscreteBlib &h1, const DiscreteBlib &h2) const override { return true; };
  Connector_TRUE() : ConnectorSingle("True") {};
};

class Connector_FALSE : public ConnectorSingle<DiscreteBlib> {
public:
  bool eval(const DiscreteBlib &h1, const DiscreteBlib &h2) const override { return false; };
  Connector_FALSE() : ConnectorSingle("False") {};
};


/* ============================ Constructing the TDBscan algorithm instance ==================
 * the main algorithm is constructed by creating instances of the limiters defined in the previous set,
 * and providing a set of Algorithm parameters
 */
TDBScan_AlgoD<DiscreteBlib> construct_algo(const bool everything_connected) {

  auto con = everything_connected ?
    dynamic_cast<ConnectorSingle<DiscreteBlib>*>( new Connector_TRUE) :
    dynamic_cast<ConnectorSingle<DiscreteBlib>*>(new Connector_FALSE);

  TDBScan_AlgoD<DiscreteBlib>::TDBScan_ParameterSet params;

  params.multiplicity = 4;
  params.multiplicityTimeWindow = 2.;
  params.multiplicityCountIdentical = false;
  params.acceptAfterFirstTimeWindow = 0;
  params.rejectAfterFirstTimeWindow = 0;
  params.acceptAfterLastTimeWindow = 0;
  params.rejectAfterLastTimeWindow = 0;
  params.emergenceTimeWindow = 2.;
  params.earlyMergeMultiplicityRatio = 1.;
  params.lateMergeOverlapRatio = 1.;

  return TDBScan_AlgoD(params, con);
}



TEST(AlgoTest, HappyTest_TRUE) {
  const auto blibs = generate_noise(1., 10, 100);

  auto my_algo = construct_algo(true);

  const auto result = my_algo.Process(blibs);
}

TEST(AlgoTest, HappyTest_FALSE) {
  const auto blibs = generate_noise(1., 10, 100);

  auto my_algo = construct_algo(false);

  const auto result = my_algo.Process(blibs);
}
