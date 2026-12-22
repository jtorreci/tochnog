// P3.1 context lifetime, serialized entry and worker propagation.
#include "tochnog.h"
#include "run_context.h"
#include "tn_error.h"

#include <atomic>
#include <cstdio>
#include <initializer_list>
#include <thread>

namespace {
std::atomic<int> seen{0};
std::atomic<int> wrong{0};
tn::RunContext *expected = nullptr;

void worker()
{
  if (&tn::current_run() != expected) ++wrong;
  ++seen;
}

bool missing_context_fails()
{
  try { (void)tn::current_run(); }
  catch (const tn::fatal_error &e) { return e.status == 1; }
  return false;
}

bool guard_refuses_concurrency()
{
  tn::RunGuard first;
  std::atomic<bool> rejected{false};
  std::thread second([&] {
    try { tn::RunGuard guard; }
    catch (const tn::fatal_error &e) { rejected = e.status == 1; }
  });
  second.join();
  return rejected;
}
}

int main()
{
  tn::set_error_mode(tn::error_mode::throw_exception);
  if (!missing_context_fails()) { std::puts("FAIL: missing context"); return 1; }
  tn::RunContext a, b;
  {
    tn::RunScope outer(a);
    if (&tn::current_run() != &a) { std::puts("FAIL: install"); return 1; }
    {
      tn::RunScope inner(b);
      if (&tn::current_run() != &b) { std::puts("FAIL: nesting"); return 1; }
    }
    if (&tn::current_run() != &a) { std::puts("FAIL: restore"); return 1; }
    try { tn::RunScope inner(b); throw 1; } catch (int) {}
    if (&tn::current_run() != &a) { std::puts("FAIL: exception restore"); return 1; }
    static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
    ndim = 3;
    db_initialize(dof_type, dof_label);
    for (long int n : {1L, 4L}) {
      db_put(OPTIONS_PROCESSORS, 0, &n, 1);
      seen = 0;
      wrong = 0;
      expected = &a;
      parallel_sys_routine(worker);
      if (seen != n || wrong != 0 || &tn::current_run() != &a) {
        std::puts("FAIL: worker propagation"); return 1;
      }
    }
  }
  if (!missing_context_fails()) { std::puts("FAIL: scope removal"); return 1; }
  if (!guard_refuses_concurrency()) { std::puts("FAIL: concurrent guard"); return 1; }
  { tn::RunGuard guard; }
  tn::set_error_mode(tn::error_mode::exit_process);
  std::puts("run_context_test: passed");
}
