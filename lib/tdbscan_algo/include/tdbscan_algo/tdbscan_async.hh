//
// Created by netsu on 05/10/2026.
//

#pragma once

#include "tdbscan_async.h"

namespace tdbscan {

template<class tBlib>
TDBScan_AsyncMachine<tBlib>::TDBScan_AsyncMachine(
  const TDBScan_Algo<tBlib>::TDBScan_ParameterSet &params,
  const TDBScan_Algo<tBlib>::Connector_t *connector) : algo_(params, connector) {};

template<class tBlib>
TDBScan_AsyncMachine<tBlib>::~TDBScan_AsyncMachine() {
  LOG_DEBUG("TDBScan-machine destruction");
  stop();
};

template<class tBlib>
void
TDBScan_AsyncMachine<tBlib>::start() noexcept {
  if (driving_tread_) {
    LOG_ERROR("TDBScan-machine already started");
    return;
  }
  LOG_INFO("Starting TDBScan-machine");
  stop_execution_ = false;
  input_queue_.reopen();
  output_queue_.reopen();
  driving_tread_ = new thread(&TDBScan_AsyncMachine::Crank, this);
  LOG_DEBUG("Started TDBScan-machine");
}

template<class tBlib>
void
TDBScan_AsyncMachine<tBlib>::stop() noexcept {
  LOG_DEBUG("Stop called for TDBScan-machine");
  stop_execution_ = true; // TODO: this stopping condition is not correctly propagated to the consume yet
  input_queue_.close_outlet();  //this should get the driving thread to resurface, by means of the 'cb_condition'
  if (driving_tread_) {
    LOG_DEBUG("TDBScan-machine still running; stoping");
    input_queue_.interrupt();  // causes interrupt on input_queue_'s outlet, consumers should resurface by catching IOletClosed
    driving_tread_->join();
    delete driving_tread_;
    driving_tread_ = nullptr;
    LOG_DEBUG("TDBScan-machine stopped");
  }
}

template<class tBlib>
void
TDBScan_AsyncMachine<tBlib>::FeedBlib(const tBlib &b) {
  if (finalize_requested_)
    throw std::logic_error("::FeedBlib() requested after ::Finalize() has been called;");
  input_queue_.push(b);
}

template<class tBlib>
void TDBScan_AsyncMachine<tBlib>::Crank() {
  while (!finalize_requested_) {
    LOG_TRACE("Next iter");
    try {
      //within here there is serialized access
      LOG_TRACE("Consume and work next blib");
      algo_.NextBlib(input_queue_.pop([this](){return this->finalize_requested_ || this->stop_execution_;}));  //this blocks until a blib actually becomes available on the queue
      ++telemetry_.n_blibs_;
    } catch (common_clib::threadsafe::Interruptable::cb_interrupt_set& i) {
      LOG_DEBUG("Resurfacing from interrupt");
      return; //resurfacing, ending thread
    } catch (typename common_clib::threading::InterruptableQueue<tBlib>::IOletClosed& c) {
      // consumption has been interrupted
      if (finalize_requested_) {
        LOG_INFO("Resurfacing as finalize has been requested");
      } else {
        LOG_INFO("Unexpected closure of Inlet queue's outlet");
      }
      break;
    }
    catch (...) {
      LOG_FATAL("some other throw");
      throw;
    }

    try {
      //within here there is serialized access
      while (!algo_.concluded_clusters_.empty()) {
        output_queue_.push(algo_.concluded_clusters_.front());
        algo_.concluded_clusters_.pop_front();
        ++telemetry_.n_output_clusters_;
      }
    } catch (typename common_clib::threading::InterruptableQueue<tBlib>::IOletClosed& i) {
      // consumption has been interrupted
      if (finalize_requested_)
        LOG_INFO("Input queue's outlet has closed");
      break;
    } catch (...) {
      // consumption has been interrupted by something unforeseen
      throw;
    }
  }
  LOG_ERROR("Ending driving thread execution");
}


template<class tBlib>
TDBScan_Algo<tBlib>::BlibSet
TDBScan_AsyncMachine<tBlib>::ObtainCluster() {
  return output_queue_.pop().getBlibs();
}

template<class tBlib>
void
TDBScan_AsyncMachine<tBlib>::Finalize(const bool consume_inputs) {
  finalize_requested_ = true;  //this will also make the `driving_thread` halt
  stop(); //sends an active stopping sign to the driving thread;

  //bleed the input-queue dry
  close_inlet(); //makes the driving thread resurface and stop

  if (consume_inputs) {
    if (input_queue_.outlet_closed())
      input_queue_.reopen_outlet();
    for (auto& b : input_queue_.exhaust()) {
      algo_.NextBlib(input_queue_.pop());  //this blocks until a blib actually becomes available on the queue
      ++telemetry_.n_blibs_;
    }
  }
  input_queue_.close_outlet(); //this

  algo_.Finalize();

  while (!algo_.concluded_clusters_.empty()) {

    output_queue_.push(algo_.concluded_clusters_.front());
    algo_.concluded_clusters_.pop_front();
    ++telemetry_.n_output_clusters_;
  }
}

} //namespace tdbscan;
