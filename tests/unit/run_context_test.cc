// P3.1 context lifetime, serialized entry and worker propagation.
#include "tochnog.h"
#include "run_context.h"
#include "tn_error.h"

#include <atomic>
#include <cstdio>
#include <initializer_list>
#include <string>
#include <thread>
#include <unistd.h>

namespace {
std::atomic<int> seen{0};
std::atomic<int> wrong{0};
tn::RunContext *expected = nullptr;

void worker()
{
  if (&tn::current_run() != expected) ++wrong;
  ++seen;
}

void nested_worker()
{
  parallel_sys_routine(worker);
  if (&tn::current_run() != expected) ++wrong;
  ++seen;
}

template<typename Check>
bool capture_stderr(Check check, std::string &output)
{
  int pipe_fds[2];
  if (pipe(pipe_fds) != 0) return false;
  const int saved = dup(STDERR_FILENO);
  if (saved < 0 || dup2(pipe_fds[1], STDERR_FILENO) < 0) {
    close(pipe_fds[0]);
    close(pipe_fds[1]);
    if (saved >= 0) close(saved);
    return false;
  }

  bool passed = false;
  try { passed = check(); }
  catch (...) { passed = false; }
  std::fflush(stderr);
  const bool restored = dup2(saved, STDERR_FILENO) >= 0;
  close(saved);
  close(pipe_fds[1]);

  char bytes[128];
  ssize_t size;
  while ((size = read(pipe_fds[0], bytes, sizeof(bytes))) > 0) {
    output.append(bytes, size);
  }
  close(pipe_fds[0]);
  return passed && restored;
}

bool missing_context_fails()
{
  std::string diagnostic;
  const bool passed = capture_stderr([] {
    try { (void)tn::current_run(); }
    catch (const tn::fatal_error &e) { return e.status == 1; }
    return false;
  }, diagnostic);
  return passed && diagnostic == "Tochnog programming error: no active run context.\n";
}

bool guard_refuses_concurrency()
{
  std::string diagnostic;
  const bool passed = capture_stderr([] {
    tn::RunGuard first;
    std::atomic<bool> rejected{false};
    std::thread second([&] {
      try { tn::RunGuard guard; }
      catch (const tn::fatal_error &e) { rejected = e.status == 1; }
    });
    second.join();
    return rejected.load();
  }, diagnostic);
  return passed && diagnostic == "Tochnog error: concurrent in-process runs are unsupported.\n";
}

bool guard_refuses_nesting()
{
  std::string diagnostic;
  const bool passed = capture_stderr([] {
    tn::RunGuard first;
    try { tn::RunGuard second; }
    catch (const tn::fatal_error &e) { return e.status == 1; }
    return false;
  }, diagnostic);
  return passed && diagnostic == "Tochnog error: concurrent in-process runs are unsupported.\n";
}

bool dispatch(long int processors, tn::RunContext &context,
  void (*routine)(), int expected_calls)
{
  db_put(OPTIONS_PROCESSORS, 0, &processors, 1);
  seen = 0;
  wrong = 0;
  expected = &context;
  parallel_sys_routine(routine);
  return seen == expected_calls && wrong == 0 && &tn::current_run() == &context;
}
}

int main()
{
  tn::set_error_mode(tn::error_mode::throw_exception);
  if (tn::active_run() != nullptr || !missing_context_fails()) {
    std::puts("FAIL: missing context"); return 1;
  }
  tn::RunContext a, b;
  {
    tn::RunScope outer(a);
    auto &ini = tn::current_run().init;
    if (&tn::current_run() != &a) { std::puts("FAIL: install"); return 1; }
    {
      tn::RunScope inner(b);
      if (&tn::current_run() != &b) { std::puts("FAIL: nesting"); return 1; }
    }
    if (&tn::current_run() != &a) { std::puts("FAIL: restore"); return 1; }
    try { tn::RunScope inner(b); throw 1; } catch (int) {}
    if (&tn::current_run() != &a) { std::puts("FAIL: exception restore"); return 1; }
    static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
    ini.ndim = 3;
    db_initialize(dof_type, dof_label);
    for (long int n : {1L, 4L}) {
      if (!dispatch(n, a, worker, n)) {
        std::puts("FAIL: worker propagation"); return 1;
      }
    }
    {
      tn::RunScope inner(b);
      if (!dispatch(4, b, worker, 4)) {
        std::puts("FAIL: worker context replacement"); return 1;
      }
    }
    if (!dispatch(1, a, worker, 1)) {
      std::puts("FAIL: pool reuse and shrinking"); return 1;
    }
    if (!dispatch(4, a, nested_worker, 8)) {
      std::puts("FAIL: nested worker propagation"); return 1;
    }
  }
  if (tn::active_run() != nullptr || !missing_context_fails()) {
    std::puts("FAIL: scope removal"); return 1;
  }
  if (!guard_refuses_concurrency()) { std::puts("FAIL: concurrent guard"); return 1; }
  { tn::RunGuard guard; }
  if (!guard_refuses_nesting()) { std::puts("FAIL: nested guard"); return 1; }
  { tn::RunGuard guard; }
  tn::set_error_mode(tn::error_mode::exit_process);
  std::puts("run_context_test: passed");
}
