// P3.0 characterization of a worker failure inside a nested dispatch
// (stage P3.0 of ProjectDocs/manual-developer/p3_database_plan.md, wave 3
// team A). The worker pool of sysposix.cc is process-lifetime state today
// and P3.1/P3.5 move it into the run context with a per-run pool; the
// contract it must keep is (plan sections 3.3 and 6, "Exceptions and
// recursion guards"):
//   1. a worker that fails while it holds the shared data lock releases
//      it, so the other scheduled workers finish and the lock is free
//      after the dispatch;
//   2. the dispatch rethrows only after every scheduled worker finished,
//      with the status of the failed worker (also a zero status);
//   3. the diagnostics written before the failure (through the console
//      sink) are kept in call order and nothing else is added;
//   4. in the command-line mode the same failure exits the process with
//      the status of the failed worker and the bytes written before it;
//   5. a dispatch nested inside a worker runs in that worker's thread,
//      serially, with the whole loop range;
//   6. the pool is usable again after a failure.
// Reuses the patterns of tests/unit/error_path_test.cc.
#include "tochnog.h"
#include "run_context.h"
#include "tn_error.h"
#include "tn_output.h"

#include <sys/wait.h>
#include <unistd.h>

#include <atomic>
#include <csignal>
#include <cstdio>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {

long int n_fail = 0, n_pass = 0;

void check( bool ok, const std::string &what )
{
  if ( ok ) n_pass++;
  else {
    n_fail++;
    std::printf( "FAIL: %s\n", what.c_str() );
  }
}

std::atomic<int> nested_runs{0};
std::atomic<int> nested_range_runs{0};
std::atomic<int> other_done{0};
std::atomic<int> dispatches{0};
std::thread::id worker_thread, nested_thread;
std::vector<long int> nested_range;
long int nested_nloop = -1, nested_ithread = -1;

// The routine of the nested dispatch: runs in the worker that dispatched
// it, writes its diagnostic and fails with status 23 under the data lock.
void nested_fail()
{
  ++nested_runs;
  nested_thread = std::this_thread::get_id();
  parallel_sys_lock();
  tn::out() << "B-nested-before-fatal\n";
  tn::fatal( 23 );
}

void nested_zero()
{
  parallel_sys_lock();
  tn::fatal( 0 ); // some legacy errors use a zero status
}

void nested_range_only()
{
  ++nested_range_runs;
  nested_thread = std::this_thread::get_id();
  long int next_of_loop[16];
  parallel_sys_next_of_loop( next_of_loop, 5, nested_nloop, nested_ithread );
  nested_range.assign( next_of_loop, next_of_loop+nested_nloop );
}

void failing_worker()
{
  const int which = dispatches.fetch_add( 1 );
  if ( which==0 ) {
    worker_thread = std::this_thread::get_id();
    tn::out() << "A-worker-before-nested\n";
    parallel_sys_routine( nested_fail );
  } else {
    ++other_done; // no sink write: concurrent writes to the sink are not ordered
  }
}

void zero_worker()
{
  const int which = dispatches.fetch_add( 1 );
  if ( which==0 ) parallel_sys_routine( nested_zero );
}

void range_worker()
{
  if ( dispatches.fetch_add( 1 )==0 ) {
    worker_thread = std::this_thread::get_id();
    parallel_sys_routine( nested_range_only );
  }
}

void count_worker()
{
  ++other_done;
}

std::string sink_text( std::stringbuf &buffer )
{
  tn_out_flush();
  return buffer.str();
}

// The command-line mode: the child holds the default exit mode, the
// failure must end the process with the worker's status.
bool cli_nested_failure()
{
  int pipe_fds[2];
  if ( pipe(pipe_fds)!=0 ) return false;
  std::fflush( stdout );
  const pid_t child = fork();
  if ( child==0 ) {
    close( pipe_fds[0] );
    if ( dup2( pipe_fds[1], STDOUT_FILENO )<0 ) _exit( 125 );
    close( pipe_fds[1] );
    alarm( 60 ); // the child's own bound: it creates its own pool
    dispatches = 0;
    nested_runs = 0;
    other_done = 0;
    parallel_sys_routine( failing_worker );
    _exit( 126 );
  }
  close( pipe_fds[1] );
  std::string output;
  char bytes[256];
  ssize_t n;
  while ( (n=read( pipe_fds[0], bytes, sizeof(bytes) ))>0 )
    output.append( bytes, static_cast<size_t>(n) );
  close( pipe_fds[0] );
  int status = 0;
  const bool ok = child>0 && waitpid( child, &status, 0 )==child &&
    WIFEXITED(status) && WEXITSTATUS(status)==23 &&
    output.rfind( "A-worker-before-nested\nB-nested-before-fatal\n", 0 )==0;
  return ok;
}

} // namespace

int main()
{
  tn::RunContext context;
  tn::RunScope scope(context);
  auto &ini = tn::current_run().init;
  // a hang on the data mutex must fail the test, not the gate
  std::signal( SIGALRM, SIG_DFL );
  alarm( 90 );

  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  ini.ndim = 3;
  db_initialize( dof_type, dof_label );
  const long int processors = 2;
  db_put( OPTIONS_PROCESSORS, 0, &processors, 1 );

  // ---- 4: command-line mode. The child must be forked before the first
  // dispatch of this process: the worker pool of sysposix.cc is
  // process-lifetime state, and a forked child does not inherit the
  // worker threads, so a pool created before the fork would wait for
  // workers that do not exist in the child. Here the child starts without
  // a pool and creates its own, exactly as tn.cc does.
  check( cli_nested_failure(),
    "a CLI nested worker failure exits with status 23 and keeps the bytes written" );

  // ---- 1-3, 5, 6 in throw mode with a redirected console sink
  tn::set_error_mode( tn::error_mode::throw_exception );
  std::stringbuf buffer;
  tn::set_out_buffer( &buffer );

  dispatches = 0; nested_runs = 0; other_done = 0;
  bool caught = false;
  try {
    parallel_sys_routine( failing_worker );
  }
  catch ( const tn::fatal_error &error ) {
    caught = true;
    check( error.status==23, "the dispatch rethrows the status of the failed worker" );
  }
  const std::string text = sink_text( buffer );
  check( caught, "a nested worker failure is rethrown to the dispatching thread" );
  check( nested_runs==1, "the nested routine ran exactly once" );
  check( nested_thread==worker_thread,
    "the nested dispatch ran in the worker's own thread" );
  check( other_done==1, "the other scheduled worker finished before the rethrow" );
  check( ini.parallel_active==0, "no dispatch is active after the failure" );
  const size_t a = text.find( "A-worker-before-nested\n" );
  const size_t b = text.find( "B-nested-before-fatal\n" );
  check( a!=std::string::npos && b!=std::string::npos && a<b,
    "the diagnostics of the failing worker are kept in call order" );
  check( text=="A-worker-before-nested\nB-nested-before-fatal\n",
    "nothing else was written to the sink (got: " + text + ")" );

  // the data lock is free: the test thread can take it
  parallel_sys_lock();
  parallel_sys_unlock();
  check( true, "the shared data lock is free after the failure" );

  // ---- 2: a zero status survives the dispatch
  dispatches = 0;
  bool zero_caught = false;
  try {
    parallel_sys_routine( zero_worker );
  }
  catch ( const tn::fatal_error &error ) {
    zero_caught = error.status==0;
  }
  check( zero_caught, "a zero status of a nested worker failure is rethrown as zero" );
  parallel_sys_lock();
  parallel_sys_unlock();

  // ---- 5: a nested dispatch gives the whole loop range, serially. The
  // outer dispatch hands range_worker to every worker of the pool (two
  // here); only the first one dispatches the nested routine, and that one
  // runs it in its own thread: nothing of the nested dispatch reaches the
  // other worker.
  dispatches = 0; nested_range_runs = 0;
  parallel_sys_routine( range_worker );
  std::vector<long int> whole = { 0, 1, 2, 3, 4, 5 };
  check( nested_nloop==6 && nested_ithread==0 && nested_range==whole,
    "a loop inside a nested dispatch gets the whole range in the worker" );
  check( dispatches==2,
    "the outer dispatch ran its routine in both workers (got " +
    std::to_string( dispatches ) + ")" );
  check( nested_range_runs==1 && nested_thread==worker_thread,
    "the nested dispatch was not handed to other workers (ran " +
    std::to_string( nested_range_runs ) + " times)" );

  // ---- 6: usable again
  other_done = 0;
  parallel_sys_routine( count_worker );
  check( other_done==2 && ini.parallel_active==0,
    "the pool dispatches normally after a failure" );

  tn::reset_out();
  tn::set_error_mode( tn::error_mode::exit_process );

  alarm( 0 );
  std::printf( "p3_worker_failure_test: %ld passed, %ld failed\n", n_pass, n_fail );
  return n_fail==0 ? 0 : 1;
}
