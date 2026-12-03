//
// Created by netsu on 08/10/2026.
//

#ifndef TDBSCAN__EXASYNC__AGENTS_H
#define TDBSCAN__EXASYNC__AGENTS_H

#include <functional>
#include <thread>
#include <utility>

#include "external/common_clib/Semaphore.h"

namespace exasync {

using namespace std;
using namespace exasync;
using namespace tdbscan;
using namespace common_clib;


/**
 * A prototype for threaded things
 *
 * Pass this class a work-task upon construction.
 */
class threaded {
  mutable std::thread* thread_{nullptr};

  mutable struct Telemetry {
    unsigned int n_processed{0};
    unsigned int n_paused{0};
  } telemetry_;

protected:
  //controls if execution should end
  bool should_run_{false};

  //needs to be overwritten
  virtual void worktask() const = 0;
private:
  void workflow_with_telemetry() const {
    while (should_run_) {
      try {
        this->worktask();  // potentially blocking
      } catch (const threadsafe::Interruptable::cb_interrupt_set& e) {
        if (not should_run_) //this is a legal exit
          return;
        throw;
      } catch (const threadsafe::Interruptable::block_set& e) {
        if (not should_run_) //this is a legal exit
          return;
        throw;
      }
      ++telemetry_.n_processed;
    }
  };

public:
  ~threaded() {
    LOG_ERROR("xxxx stopping");
    stop();
  }

  void start() {
    should_run_ = true;
    thread_ = new std::thread(&threaded::workflow_with_telemetry, this);
  };

  void stop() {
    should_run_ = false;
    if (thread_) {
      thread_->join();
      delete thread_;
      thread_=nullptr;
    }
  };
};

class Feeder : public threaded {
private:
  /// the task to perform
  const function<void()> task_;

public:
  Feeder(function<void()> task) : task_(std::move(task)) {};
protected:
  void worktask() const {task_();};
};

class Consumer : public threaded {
private:
  /// the task to perform
  function<void()> task_;

public:
  explicit Consumer(function<void()> task) : task_(std::move(task)) {};
protected:
  void worktask() const {(task_)();};
};

} // namespace exasync

#endif //TDBSCAN__EXASYNC__AGENTS_H
