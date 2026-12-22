// P3.5: per-run worker state, pool teardown, cache invalidation and recovery.
#include "tochnog.h"
#include "run_context.h"
#include "tn_error.h"

#include <atomic>
#include <cstdio>
#include <memory>

namespace {

long int n_fail = 0, n_pass = 0;

void check( bool ok, const char *what )
{
  if ( ok ) n_pass++;
  else {
    n_fail++;
    std::printf( "FAIL: %s\n", what );
  }
}

void initialize_current_run( long int processors )
{
  auto &ini = tn::current_run().init;
  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  ini.ndim = 3;
  db_initialize( dof_type, dof_label );
  db_put( OPTIONS_PROCESSORS, 0, &processors, 1 );
}

std::atomic<int> probe_calls{0};
std::atomic<int> worker_exits{0};
std::atomic<int> contamination{0};
thread_local unsigned long probe_generation = 0;

struct ExitMarker {
  ~ExitMarker() { ++worker_exits; }
};
thread_local std::unique_ptr<ExitMarker> exit_marker;

void pool_probe()
{
  const unsigned long generation = tn::current_run().worker.generation;
  if ( probe_generation!=0 && probe_generation!=generation ) ++contamination;
  probe_generation = generation;
  if ( !exit_marker ) exit_marker = std::make_unique<ExitMarker>();
  ++probe_calls;
}

void reset_probe()
{
  probe_calls = 0;
  worker_exits = 0;
  contamination = 0;
}

std::atomic<int> failure_calls{0};
std::atomic<int> other_finished{0};

void failing_worker()
{
  if ( failure_calls.fetch_add(1)==0 ) {
    parallel_sys_lock();
    tn::fatal( 31 );
  }
  ++other_finished;
}

void fresh_state_and_cache()
{
  tn::RunContext a, b;
  check( a.worker.generation!=0 && b.worker.generation!=0 &&
    a.worker.generation!=b.worker.generation, "fresh monotonic generations" );
  check( a.worker.pool==NULL && b.worker.pool==NULL,
    "a fresh context has no pool" );
  check( a.worker.inext==0 && b.worker.inext==0, "fresh loop counters" );
  check( a.worker.stress_recovery_absolute_value==1 &&
    b.worker.stress_recovery_absolute_value==1 &&
    a.worker.stress_recovery_post_pass_value==0 &&
    b.worker.stress_recovery_post_pass_value==0,
    "fresh stress recovery switches" );
  check( a.worker.materi_ip_stress_values==NULL &&
    a.worker.materi_ip_stress_npoint_values==NULL &&
    a.worker.materi_ip_stress_nelem_value==0 &&
    b.worker.materi_ip_stress_values==NULL &&
    b.worker.materi_ip_stress_npoint_values==NULL &&
    b.worker.materi_ip_stress_nelem_value==0,
    "fresh integration-point stress storage" );

  {
    tn::RunScope scope(a);
    stress_recovery_absolute = 0;
    stress_recovery_post_pass = 1;
    materi_ip_stress = new double[6];
    materi_ip_stress_npoint = new long int[1];
    materi_ip_stress_nelem = 1;
    a.worker.inext = 9;
  }
  check( a.worker.stress_recovery_absolute_value==0 &&
    a.worker.stress_recovery_post_pass_value==1 &&
    a.worker.materi_ip_stress_nelem_value==1 && a.worker.inext==9,
    "legacy names address the active run" );
  check( b.worker.stress_recovery_absolute_value==1 &&
    b.worker.stress_recovery_post_pass_value==0 &&
    b.worker.materi_ip_stress_values==NULL &&
    b.worker.materi_ip_stress_npoint_values==NULL &&
    b.worker.materi_ip_stress_nelem_value==0 && b.worker.inext==0,
    "two fresh contexts are independent" );

  tn::RunCache<int> cache;
  cache.current( a.worker.generation ) = 42;
  check( cache.current( a.worker.generation )==42,
    "a cache is served within its run" );
  check( cache.current( b.worker.generation )==0,
    "a cache from context one is not served under context two" );
}

void normal_pool_lifecycle()
{
  reset_probe();
  {
    tn::RunContext context;
    tn::RunScope scope(context);
    initialize_current_run( 4 );
    parallel_sys_routine( pool_probe );
    check( probe_calls==4 && worker_exits==0 && context.worker.pool!=NULL,
      "context one creates a live four-worker pool" );
  }
  check( worker_exits==4, "context destruction joins all four workers" );

  {
    tn::RunContext context;
    tn::RunScope scope(context);
    initialize_current_run( 4 );
    parallel_sys_routine( pool_probe );
    check( probe_calls==8 && contamination==0,
      "context two dispatches on fresh workers" );
  }
  check( worker_exits==8 && contamination==0,
    "the second pool is joined without thread-local contamination" );
}

void exceptional_pool_lifecycle()
{
  reset_probe();
  bool caught = false;
  try {
    tn::RunContext context;
    tn::RunScope scope(context);
    initialize_current_run( 4 );
    parallel_sys_routine( pool_probe );
    throw 17;
  }
  catch ( int error ) {
    caught = error==17;
  }
  check( caught && probe_calls==4 && worker_exits==4,
    "exception unwinding joins a live pool before context destruction returns" );
}

void failure_then_success()
{
  reset_probe();
  failure_calls = 0;
  other_finished = 0;
  bool caught = false;
  {
    tn::RunContext context;
    tn::RunScope scope(context);
    auto &ini = tn::current_run().init;
    initialize_current_run( 2 );
    try {
      parallel_sys_routine( failing_worker );
    }
    catch ( const tn::fatal_error &error ) {
      caught = error.status==31;
    }
    check( caught && other_finished==1 && ini.parallel_active==0 &&
      context.worker.pool==NULL,
      "context one finishes workers and stops its failed pool" );
    parallel_sys_lock();
    parallel_sys_unlock();
    check( true, "worker failure cleanup releases the shared data lock" );
  }

  {
    tn::RunContext context;
    tn::RunScope scope(context);
    auto &ini = tn::current_run().init;
    initialize_current_run( 4 );
    parallel_sys_routine( pool_probe );
    check( probe_calls==4 && contamination==0 && ini.parallel_active==0,
      "context two dispatches successfully after context one failed" );
  }
  check( worker_exits==4, "the successful context is joined after the failure" );
}

} // namespace

int main()
{
  tn::set_error_mode( tn::error_mode::throw_exception );
  fresh_state_and_cache();
  normal_pool_lifecycle();
  exceptional_pool_lifecycle();
  failure_then_success();
  tn::set_error_mode( tn::error_mode::exit_process );
  std::printf( "worker_state_test: %ld passed, %ld failed\n", n_pass, n_fail );
  return n_fail==0 ? 0 : 1;
}
