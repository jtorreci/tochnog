/*
    Copyright (C) 1998  Dennis Roddeman
    email: dennis.roddeman@feat.nl

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program; if not, write to the Free Software Foundation 
    59 Temple Place, Suite 330, Boston, MA, 02111-1307, USA
*/

#include "tochnog.h"
#include "tn_error.h"
#include "run_context.h"

#include <array>
#include <condition_variable>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>

thread_local bool data_locked = false;
thread_local bool in_worker = false;
thread_local int serial_depth = 0;

struct tn::WorkerState::Pool {
  std::mutex mutex;
  std::condition_variable work;
  std::condition_variable done;
  std::array<std::thread, MTHREAD> threads;
  void (*routine)() = nullptr;
  tn::RunContext *context = nullptr;
  long int size = 0;
  long int nrun = 0;
  long int remaining = 0;
  unsigned long generation = 0;
  bool stopping = false;
  std::exception_ptr failure;
};

namespace {

using Pool = tn::WorkerState::Pool;

Pool &pool_for(tn::WorkerState &worker)
{
  if (!worker.pool) worker.pool = new Pool;
  return *worker.pool;
}

void pool_worker(Pool &state, long int id, unsigned long seen)
{
  in_worker = true;
  std::unique_lock<std::mutex> lock(state.mutex);
  for (;;) {
    state.work.wait(lock, [&] { return state.stopping || seen != state.generation; });
    if (state.stopping) return;
    seen = state.generation;
    if (id >= state.nrun) continue;
    const auto routine = state.routine;
    auto *const context = state.context;
    lock.unlock();

    std::exception_ptr failure;
    // Keep the context installed through failure cleanup: unlocking the
    // legacy data mutex accesses this run's WorkerState.
    tn::RunScope scope(context);
    try {
      routine();
    }
    catch (...) {
      if (tn::get_error_mode() == tn::error_mode::exit_process) std::terminate();
      // Legacy callers may have thrown between lock and unlock. Release
      // only this worker's lock so the rest of the dispatch can finish.
      if (data_locked) parallel_sys_unlock();
      failure = std::current_exception();
    }

    lock.lock();
    if (failure && !state.failure) state.failure = failure;
    if (--state.remaining == 0) state.done.notify_one();
  }
}

void stop_pool(Pool &state) noexcept
{
  {
    std::lock_guard<std::mutex> lock(state.mutex);
    state.stopping = true;
  }
  state.work.notify_all();
  for (auto &worker : state.threads) {
    if (worker.joinable()) worker.join();
  }
}

} // namespace

namespace tn {

void stop_worker_pool(WorkerState &worker) noexcept
{
  if (!worker.pool) return;
  stop_pool(*worker.pool);
  delete worker.pool;
  worker.pool = nullptr;
}

void release_caller_data_lock() noexcept
{
  if (!data_locked) return;
  data_locked = false;
  if (RunContext *context = active_run()) context->worker.data_mutex.unlock();
}

} // namespace tn

void parallel_sys_initialize( void )
{
  // std::mutex is already initialized.
}

void parallel_sys_lock( void )
{
  tn::current_run().worker.data_mutex.lock();
  data_locked = true;
}

void parallel_sys_next_of_loop( long int next_of_loop[], long int max_loop,
  long int &nloop, long int &ithread )

{
  auto &ini = tn::current_run().init;
  long int i=0, nthread=0, ldum=0;

  // called directly, outside parallel_sys_routine (a routine that must
  // run serially, e.g. parallel_contact, F6 2026-12-07): the whole range
  if ( !ini.parallel_active || serial_depth>0 ) {
    nloop = max_loop + 1;
    for ( i=0; i<nloop; i++ ) next_of_loop[i] = i;
    ithread = 0;
    return;
  }

  db_get( OPTIONS_PROCESSORS, 0, &nthread, ldum );

  auto &inext = tn::current_run().worker.inext;
  parallel_sys_lock();

  inext++;

  nloop = 1 + max_loop/nthread;
  for ( i=0; i<nloop; i++ ) {
    assert( i<=max_loop );
    next_of_loop[i] = inext*nloop + i;
  }

  ithread = inext;

  parallel_sys_unlock();

}

void parallel_sys_routine( void (*routine)(void) )
{
  auto &ini = tn::current_run().init;
  if (in_worker) {
    // During legacy error reporting a nested dispatch must not wait for
    // itself. Give its loops the entire range in this worker instead.
    ++serial_depth;
    try {
      routine();
    }
    catch (...) {
      --serial_depth;
      throw;
    }
    --serial_depth;
    return;
  }

  auto &worker = tn::current_run().worker;
  auto &state = pool_for(worker);
  ini.parallel_active = 1;
  worker.inext = -1;
  try {
    long int nthread = 0, ldum = 0;
    db_get(OPTIONS_PROCESSORS, 0, &nthread, ldum);
    if (nthread < 1) nthread = 1;
    if (nthread > MTHREAD) nthread = MTHREAD;

    std::unique_lock<std::mutex> lock(state.mutex);
    for (; state.size < nthread; ++state.size) {
      try {
        state.threads[state.size] = std::thread(pool_worker, std::ref(state),
          state.size, state.generation);
      }
      catch (...) {
        tn::out() << "Error in creating threads.\n";
        tn::fatal(TN_EXIT_STATUS);
      }
    }

    state.routine = routine;
    state.context = tn::active_run();
    state.nrun = nthread;
    state.remaining = nthread;
    ++state.generation;
    state.work.notify_all();
    state.done.wait(lock, [&] { return state.remaining == 0; });
    if (state.failure) std::rethrow_exception(state.failure);
  }
  catch (...) {
    tn::stop_worker_pool(worker);
    ini.parallel_active = 0;
    throw;
  }
  ini.parallel_active = 0;
}

void parallel_sys_unlock( void )
{
  data_locked = false;
  tn::current_run().worker.data_mutex.unlock();
}
