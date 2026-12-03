//
// Created by mzoll on 01/08/2026.
//

#include <chrono>

#include "connector.h"
#include "generator.h"
#include "agents.h"

#include "tdbscan_algo/tdbscan_async.h"

using namespace std;
using namespace tdbscan;

using namespace std::chrono_literals;

using namespace exasync;



/* ============================ Constructing the TDBscan algorithm instance ==================
 * the main algorithm is constructed by creating instances of the limiters defined in the previous set,
 * and providing a set of Algorithm parameters
 */
TDBScan_AsyncMachine<ScalarBlib> construct_algo(const double distance_lim, const double time_lim) {
  auto limcon = new LimitingConnector(distance_lim, time_lim);

  TDBScan_Algo<ScalarBlib>::TDBScan_ParameterSet params;

  params.multiplicity = 4;
  params.multiplicityTimeWindow = 2.; //internally converted into SBlibWithTrace<..., tTime>::tTime::Time_t
  params.emergenceTimeWindow = 2.; //internally converted into SBlibWithTrace<..., tTime>::tTime::Time_t
  params.earlyMergeMultiplicityRatio = 1.; //ZeroOne: its a ratio
  params.lateMergeOverlapRatio = 1.; //ZeroOne: its a ratio

  return TDBScan_AsyncMachine<ScalarBlib>(params, limcon);
}



int main(int argc, char **argv) {
  auto machine = construct_algo(2., 0.5);

  LOG_INFO("Generate blibs");

  Generator gen(20., 10, 500);

  struct feeder_task {
    const Generator* gen_ptr_;
    TDBScan_AsyncMachine<ScalarBlib>* const machine_ptr_;

    feeder_task(const Generator* gen_ptr, TDBScan_AsyncMachine<ScalarBlib>* machine_ptr)
    : gen_ptr_(gen_ptr), machine_ptr_(machine_ptr) {};

    void operator()() const {machine_ptr_->FeedBlib(gen_ptr_->next());}
  } _feeder_task(&gen, &machine);

  Feeder feeder(_feeder_task);

  auto consumer_task = [&machine]() {
    machine.ObtainCluster();
  };
  // Consumer consumerA(consumer_task), consumerB(consumer_task);



  LOG_FATAL("Consume init");

  struct ExactConsumer : public Consumer {
    TDBScan_AsyncMachine<ScalarBlib>* const machine_ptr_;

    ExactConsumer(TDBScan_AsyncMachine<ScalarBlib>* const machine_ptr)
    : machine_ptr_(machine_ptr), Consumer([this](){this->machine_ptr_->ObtainCluster(); }) {};

    virtual ~ExactConsumer() {
      should_run_ = false;
      // FIXME: here a disruption for processing must be sent to the working thread
      //machine_ptr_->outlet.interrupt();
      Consumer::stop();
    }

  };


  std::this_thread::sleep_for(1s);

  // --- starting all parts of the machine
  machine.start();
  // consumerA.start();
  // consumerB.start();

  // --- staring the feeder and feeding blibs for 1s
  feeder.start();
  std::this_thread::sleep_for(1s);
  LOG_INFO("*** Feeder stopping");
  feeder.stop();

  std::this_thread::sleep_for(2s);
  LOG_INFO("*** Machine stopping");
  machine.stop();
  LOG_INFO("*** Finalizing Machine");
  machine.Finalize();
  LOG_INFO("*** Finalized Machine");
  //
  // consumerA.stop(); //does not surface!
  // consumerB.stop(); //does not surface!

  std::this_thread::sleep_for(1s);
  //LOG_INFO("Closing outlet")
  //machine.close_inlet(false);
  //machine.close_outlet(true);  //<<< dies here

  //shutdown of all parts by destructor
  // destruction is in inverse order of creation
  LOG_INFO("Destruction")
}
