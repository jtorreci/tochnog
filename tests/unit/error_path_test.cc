// Fatal status, default no-unwind termination and worker propagation.
#include "tochnog.h"
#include "tn_error.h"

#include <atomic>
#include <cstdio>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>

namespace {

struct unwind_marker {
  ~unwind_marker() { std::fputs("unwound\n", stdout); }
};

bool default_exit_preserves_termination()
{
  int pipe_fds[2];
  if (pipe(pipe_fds) != 0) return false;
  std::fflush(stdout);
  const auto child = fork();
  if (child == 0) {
    close(pipe_fds[0]);
    if (dup2(pipe_fds[1], STDOUT_FILENO) < 0) _exit(125);
    close(pipe_fds[1]);

    try {
      unwind_marker marker;
      std::fputs("before fatal", stdout); // No newline or explicit flush.
      tn::fatal(37);
    }
    catch (...) {
      _exit(126);
    }
  }

  close(pipe_fds[1]);
  std::string output;
  char bytes[128];
  ssize_t n;
  while ((n = read(pipe_fds[0], bytes, sizeof(bytes))) > 0)
    output.append(bytes, n);
  close(pipe_fds[0]);

  int status;
  return child > 0 && waitpid(child, &status, 0) == child &&
    WIFEXITED(status) && WEXITSTATUS(status) == 37 && output == "before fatal";
}

std::atomic<int> dispatched{0};
std::atomic<int> completed{0};
std::thread::id caller;

void nested_error()
{
  // Exercise an error while a legacy caller holds the shared data mutex.
  parallel_sys_lock();
  tn::fatal(23);
}

void failing_worker()
{
  if (std::this_thread::get_id() == caller) tn::fatal(125);
  if (dispatched.fetch_add(1) == 0) parallel_sys_routine(nested_error);

  parallel_sys_lock();
  ++completed;
  parallel_sys_unlock();
}

void count_worker()
{
  ++completed;
}

} // namespace

int main()
{
  if (!default_exit_preserves_termination()) {
    std::puts("FAIL: default fatal must exit without unwinding and flush stdout");
    return 1;
  }

  tn::set_error_mode(tn::error_mode::throw_exception);
  try {
    tn::fatal(0); // Some legacy errors use a zero status.
  }
  catch (const tn::fatal_error &error) {
    if (error.status != 0) {
      std::puts("FAIL: fatal must carry the original status");
      return 1;
    }
  }

  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  ndim = 3;
  db_initialize(dof_type, dof_label);
  const long int processors = 2;
  db_put(OPTIONS_PROCESSORS, 0, &processors, 1);
  caller = std::this_thread::get_id();

  bool caught = false;
  try {
    parallel_sys_routine(failing_worker);
  }
  catch (const tn::fatal_error &error) {
    caught = error.status == 23;
  }
  if (!caught || dispatched != 2 || completed != 1 || parallel_active != 0) {
    std::puts("FAIL: dispatch must finish before rethrowing the worker error");
    return 1;
  }

  parallel_sys_routine(count_worker);
  if (completed != 3 || parallel_active != 0) {
    std::puts("FAIL: dispatch must be usable after a worker failure");
    return 1;
  }

  tn::set_error_mode(tn::error_mode::exit_process);
  std::puts("error_path_test: passed");
}
