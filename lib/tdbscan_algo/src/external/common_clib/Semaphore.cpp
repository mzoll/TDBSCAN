//
// Created by marcel on 16.04.21.
//

#include "external/common_clib/Semaphore.h"

#include <mutex>
#include <functional>

#include "external/common_clib/trivial_logging.h"

using namespace std;

namespace common_clib::threadsafe {

Semaphore::Semaphore() noexcept
    : counter(0L) {};

void Semaphore::post_one() {
  std::lock_guard lock(mutex);
  ++counter;
  std::cout << "note" << std::endl;
  cond.notify_one();  // never throws
}

void Semaphore::post_many(const int n_many) {
  std::lock_guard lock(mutex);
  for (int n=0; n<n_many; n++) {
    ++counter;
    cond.notify_one();
  }
}

int Semaphore::consume_one(const function<bool()>& fkt) {
  if (is_blocked())
    throw block_set("consumption is blocked");
  if (fkt())
    throw cb_interrupt_set("callback interrupt was set");
  std::unique_lock lock(mutex);
  if (counter.load() == 0) {
    //there is nothing to consume yet, enter blocking wait until something becomes available
    cond.wait(lock, [&] {
      LOG_TRACE("sem: eval pred condition");
      if (interrupt_set_) {
        throw intern_interrupt_set("interrupt was forced");
      }
      if (fkt()) {
        throw cb_interrupt_set("callback interrupt was set");
      }
      if (is_blocked()) {
        throw block_set("consumption is blocked");
      }
      LOG_TRACE("sem: counter : {}", counter.load());
      return counter.load() > 0;
    });
  }
  --counter;
  return 1;
}


int Semaphore::consume_all() {
  if (is_blocked())
    throw block_set("consumption is blocked");
  std::lock_guard lock(mutex); //this is blocking until lock can be acquired
  if (is_blocked())
    throw block_set("consumption is blocked");
  auto rslt = counter.load();
  counter = 0;
  return rslt;
}

unsigned long Semaphore::load() const noexcept {
  return counter.load();
}

void Semaphore::purge() noexcept {
  std::lock_guard lock(mutex);
  counter = 0;
}

void Semaphore::set_block() noexcept {
  set_internal_block();
};

void Semaphore::reset_block() noexcept {
  reset_internal_block();
};

void Semaphore::wake_all() noexcept {
  Interruptable::wake_all();
};

void Semaphore::interrupt() noexcept {
  interrupt_set_ =true;
  wake_all();
  //here must be a noticeable delay, so that all woke up thread got to eval the condition
  interrupt_set_ =false;
};

}  // namespace common_clib::threadsafe
