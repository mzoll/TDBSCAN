//
// Created by marcel on 23.02.21.
//


#include <gtest/gtest.h>

#include "external/common_clib/Semaphore.h"

#include <chrono>
#include <exception>
#include <future>
#include <thread>


using namespace std;
using namespace common_clib;
using namespace common_clib::threadsafe;

TEST(Semaphore, serial_access) {
  Semaphore s;

  EXPECT_FALSE(s.is_blocked());

  EXPECT_EQ(s.load(), 0);

  EXPECT_NO_THROW(s.post_one());
  EXPECT_EQ(s.load(), 1);

  // set the interrupt
  EXPECT_NO_THROW(s.set_block());
  EXPECT_TRUE(s.is_blocked());
  EXPECT_NO_THROW(s.post_one());
  EXPECT_EQ(s.load(), 2);

  // reset the interrupt
  EXPECT_NO_THROW(s.reset_block());
  EXPECT_FALSE(s.is_blocked());
  EXPECT_NO_THROW(s.post_one());
  EXPECT_EQ(s.load(), 3);

  // consume from here
  EXPECT_NO_THROW(s.consume_one({}));
  EXPECT_EQ(s.load(), 2);

  // set the interrupt
  EXPECT_NO_THROW(s.set_block());
  EXPECT_TRUE(s.is_blocked());
  EXPECT_ANY_THROW(s.consume_one({}));
  EXPECT_EQ(s.load(), 2);

  // reset the interrupt
  EXPECT_NO_THROW(s.reset_block());
  EXPECT_FALSE(s.is_blocked());
  EXPECT_NO_THROW(s.consume_one({}));
  EXPECT_EQ(s.load(), 1);
}

TEST(Semaphore, async_access__nominal) {
  //TODO find out if promise can be recycled

  Semaphore s;
  //nominal operation
  std::promise<bool> p0;

  const auto task0 = [&s, &p0]() {
    bool consumed = false;
    try {
      s.consume_one();  // blocks if there is nothing to consume
      consumed = true;
    } catch (const Interruptable::cb_interrupt_set& e) {
      p0.set_exception(std::current_exception());
      return;
    } catch (const Interruptable::block_set& e) {
      p0.set_exception(std::current_exception());
      return;
    }
    p0.set_value_at_thread_exit(consumed);
  };

  std::thread t0(task0);  //this is executes but, as there is nothing to consume, it will hang
  std::this_thread::sleep_for(std::chrono::milliseconds(50));
  auto f0 = p0.get_future();
  if (f0.wait_for(std::chrono::milliseconds(10)) == std::future_status::timeout) {
    // waits on the arrival of the result, but it wont come, unless...
  }
  s.post_one(); // something is actually pushed, waking up t0, and consuming one piece.
  t0.join(); // t0 has reached end of control in nominal state
  EXPECT_EQ(f0.get(), true);
  EXPECT_EQ(s.load(), 0);
}

TEST(Semaphore, async_access__with_block) {
  Semaphore s;

  // now lets, see if we can interrupt the waiting thread by blocking the semaphore
  std::promise<bool> p1;

  const auto task1 = [&s, &p1]() {
    bool consumed = false;
    try {
      s.consume_one();
      consumed = true;
    } catch (const Interruptable::cb_interrupt_set& e) {
      p1.set_exception(std::current_exception());
      return;
    } catch (const Interruptable::block_set& e) {
      p1.set_exception_at_thread_exit(std::current_exception());
      return;
    }
    p1.set_value_at_thread_exit(consumed);
  };

  std::thread t1(task1);
  auto f1 = p1.get_future();

  s.set_block(); // block-state set, next wake-up will cause a throw of 'block_set' within the 'consume_one'
  s.post_one(); //triggers a wake-up, before actual consumption happens, exception is raised to thread's main control
  t1.join(); // t0 has reached end of control having encountered and recycled the 'block_set' condition
  EXPECT_THROW(f1.get(), Interruptable::block_set);
  EXPECT_EQ(s.load(), 1);  //element was never consumed
}

TEST(Semaphore, async_access__with_interrupt_while_waiting) {
  Semaphore s;

  bool end_exec{false};

  // now lets, see if we can interrupt the waiting thread
  std::promise<bool> p1;
  const auto task1 = [&s, &p1, &end_exec]() {
    bool consumed = false;
    try {
      s.consume_one([&](){return end_exec;});  // <- this is callback that controls the eval-cond
      consumed = true;
    } catch (const Interruptable::cb_interrupt_set& e) {
      p1.set_exception(std::current_exception());
      return;
    } catch (const Interruptable::block_set& e) {
      p1.set_exception(std::current_exception());
      return;
    }
    p1.set_value_at_thread_exit(consumed);
  };

  std::thread t1(task1);
  std::this_thread::sleep_for(std::chrono::milliseconds(500));
  auto f1 = p1.get_future();

  end_exec = true;
  s.wake_all();
  t1.join();
  EXPECT_THROW(f1.get(), Interruptable::cb_interrupt_set);
  EXPECT_EQ(s.load(), 0);
}


TEST(Semaphore, async_access__nominal_many) {
  Semaphore s;
  //nominal operation
  std::promise<unsigned int> p0;

  bool end_exec{false};

  const auto task0 = [&s, &p0, &end_exec]() {
    unsigned int counter = 0;
    while (true) {
      try {
        s.consume_one([&](){return end_exec;});  // blocks if there is nothing to consume
        ++counter;
      } catch (const Interruptable::intern_interrupt_set& e) {
        p0.set_value_at_thread_exit(counter);
        return;
      } catch (const Interruptable::cb_interrupt_set& e) {
        p0.set_exception(std::current_exception());
        return;
      } catch (const Interruptable::block_set& e) {
        //p0.set_exception(std::current_exception());
        p0.set_value_at_thread_exit(counter);
        return;
      }
    }
  };

  std::thread t0(task0);  //this is executes but, as there is nothing to consume, it will hang

  auto f0 = p0.get_future();
  for (int i=0; i<5; i++) {
    s.post_one(); // something is actually pushed, waking up t0, and consuming one piece.
  }
  std::this_thread::sleep_for(std::chrono::milliseconds(50));

  s.set_block();
  s.wake_all();

  t0.join(); // t0 has reached end of control in nominal state
  EXPECT_EQ(f0.get(), 5);
  EXPECT_EQ(s.load(), 0);
}

TEST(Semaphore, async_access__nominal_many_alt) {
  Semaphore s;
  //nominal operation

  unsigned int counter = 0;

  bool end_exec{false};

  const auto task0 = [&s, &counter, &end_exec]() {
    while (! end_exec) {
      try {
        s.consume_one([&](){return end_exec;});  // blocks if there is nothing to consume
        ++counter;
      } catch (const Interruptable::intern_interrupt_set& e) {
        if (end_exec) //keep consuming except when execution indeed should end
          return;
      } catch (const Interruptable::cb_interrupt_set& e) {
        if (end_exec)
          return;
      } catch (const Interruptable::block_set& e) {
        if (end_exec)
          return;
      }
    }
  };

  std::thread t0(task0);  //this is executes but, as there is nothing to consume, it will hang

  s.post_one(); // something is actually pushed, waking up t0, and consuming one piece.
  std::this_thread::sleep_for(std::chrono::milliseconds(50));
  EXPECT_EQ(counter, 1);
  EXPECT_EQ(s.load(), 0);
  s.wake_all(); // a triggered wakeup; returns back to consume

  EXPECT_EQ(counter, 1);
  EXPECT_EQ(s.load(), 0);

  s.set_block(); // setting the block ...
  s.wake_all(); // ... and triggering a wakeup; thread returns back to consume

  s.post_one(); // something is actually pushed, waking up t0; no consumption as block-condition is active;
  EXPECT_EQ(counter, 1);
  EXPECT_EQ(s.load(), 1);

  s.reset_block(); // setting the block and triggering a wakeup; returns back to consume
  EXPECT_EQ(counter, 1);
  EXPECT_EQ(s.load(), 1);
  s.wake_all(); //consumption happens after wakeup with removed block
  std::this_thread::sleep_for(std::chrono::milliseconds(50));
  EXPECT_EQ(counter, 2);
  EXPECT_EQ(s.load(), 0);

  end_exec = true; // notifying that thread execution should end, without actually consuming!
  s.post_one(); // something is actually pushed, waking up t0; no consumption as cb-condition is active;
  t0.join();
  EXPECT_EQ(counter, 2);
  EXPECT_EQ(s.load(), 1);
}



TEST(Semaphore, interrupts) {
  Semaphore s;

  // interrupt-handles that might be distributed among external (otherwise inaccessible) tasks
  auto i0 = s.get_interrupt();
  auto i1 = s.get_interrupt();

  EXPECT_FALSE(s.is_blocked());

  // set the trigger on i0
  EXPECT_FALSE(i0.is_triggered());
  i0.block();
  EXPECT_TRUE(i0.is_triggered());
  EXPECT_TRUE(s.is_blocked());
  i0.block();  // triggering an already triggered Interrupt is inert

  // reset the i0 trigger
  i0.unblock();
  EXPECT_FALSE(i0.is_triggered());
  EXPECT_FALSE(s.is_blocked());

  i0.unblock();  // resetting an already reset Interrupt is inert

  // trigger interrupt from multiple sites
  EXPECT_FALSE(s.is_blocked());
  i0.block();
  i1.block();
  EXPECT_TRUE(s.is_blocked());
  i0.unblock();
  EXPECT_TRUE(s.is_blocked());
  i1.unblock();
  EXPECT_FALSE(s.is_blocked());
}