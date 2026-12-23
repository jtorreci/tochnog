// P3.8 embedded lifecycle (wave 6 team A): the tn::run_main entry, the
// former direct termination routes, the ordered teardown and the fresh
// 2D-to-3D continuation.
//
// Every case runs in a forked child inside its own mktemp directory, so a
// case that ends the process (the defect this stage removes) is reported as
// a failed case instead of killing the test binary. The rules the unit must
// keep (odd/factory/w6-team-a.md, items 4 and 5):
//   1. run_main returns the status the command line would return and never
//      ends the process: the child continues after every call;
//   2. the same input twice in one process gives the same status, the same
//      console bytes and the same files, with 1 and with 4 workers;
//   3. a failed run does not contaminate the next run (A/B/A);
//   4. the former direct exits (the database snapshot stop, the VTK error
//      stop, the hypoplasticity invalid-porosity stop) return their status
//      and keep the bytes the frozen C line wrote;
//   5. the 2D-to-3D continuation runs in a fresh context after the 2D
//      context is destroyed and returns the 3D status;
//   6. no worker thread and no RunScope survive a return;
//   7. a nested RunGuard is rejected, and an arbitrary exception unwinds the
//      same ordered teardown;
//   8. the embedded run matches the frozen C oracle (status, console bytes
//      and every file) whenever the oracle is available;
//   9. the release of the caller's shared data lock is idempotent, records
//      its owning context, and the console bytes are flushed before return;
//  10. the unlock releases the mutex of the context that took the lock, not
//      the mutex of the context that happens to be active.
#include "tochnog.h"
#include "tn_run.h"
#include "tn_error.h"
#include "tn_output.h"
#include "run_context.h"

#include <sys/wait.h>
#include <unistd.h>
#include <dirent.h>
#include <fcntl.h>

#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

namespace fs = std::filesystem;
std::string source_root;
long int failures = 0;

void check_child(bool condition, const std::string &what)
{
  if (!condition) {
    ++failures;
    std::cout << "FAIL: " << what << '\n' << std::flush;
  }
}

std::string slurp(const fs::path &path)
{
  std::ifstream input(path, std::ios::binary);
  std::ostringstream bytes;
  bytes << input.rdbuf();
  return bytes.str();
}

int task_count()
{
  int count = 0;
  DIR *tasks = opendir("/proc/self/task");
  if (!tasks) return -1;
  while (const dirent *entry = readdir(tasks)) {
    if (entry->d_name[0]!='.') ++count;
  }
  closedir(tasks);
  return count;
}

struct invoke_result {
  int status = 125;
  bool scope_cleared = false;
  bool mode_restored = false;
  int tasks_before = -1;
  int tasks_after = -1;
  // Console bytes that run_main had already written when it returned, before
  // the harness flushed stdio itself.
  unsigned long long stdout_before_flush = 0;
};

// Runs one calculation with tn::run_main in its own directory and captures
// the console in _stdout / _stderr.
invoke_result invoke(const fs::path &root, const std::string &directory,
  const std::string &base, const std::string &data,
  bool flush_console = true, const tn::RunContext *expected_scope = nullptr)
{
  invoke_result result;
  const fs::path work = root/directory;
  fs::create_directories(work);
  {
    std::ofstream input(work/(base+".dat"), std::ios::binary);
    input << data;
  }
  if (chdir(work.c_str())!=0) return result;

  std::fflush(stdout);
  std::fflush(stderr);
  tn_out_flush();
  const int saved_stdout = dup(STDOUT_FILENO);
  const int saved_stderr = dup(STDERR_FILENO);
  const int stdout_fd = open("_stdout", O_CREAT|O_TRUNC|O_WRONLY, 0600);
  const int stderr_fd = open("_stderr", O_CREAT|O_TRUNC|O_WRONLY, 0600);
  if (saved_stdout<0 || saved_stderr<0 || stdout_fd<0 || stderr_fd<0)
    std::abort();
  dup2(stdout_fd, STDOUT_FILENO);
  dup2(stderr_fd, STDERR_FILENO);
  close(stdout_fd);
  close(stderr_fd);

  std::string program = "tochnog";
  std::string input_name = base+".dat";
  char *argv[] = {program.data(), input_name.data(), NULL};
  result.tasks_before = task_count();
  try {
    result.status = tn::run_main(2, argv);
  }
  catch (...) {
    // An exception must not escape run_main: the CLI boundary never lets one
    // reach the caller.
    result.status = 124;
  }
  {
    std::error_code error;
    const auto size = fs::file_size(work/"_stdout", error);
    result.stdout_before_flush = error ? 0 : size;
  }
  if (flush_console) {
    tn_out_flush();
    std::fflush(stdout);
    std::fflush(stderr);
  }
  dup2(saved_stdout, STDOUT_FILENO);
  dup2(saved_stderr, STDERR_FILENO);
  close(saved_stdout);
  close(saved_stderr);
  if (!flush_console) {
    // Do not let the bytes still buffered leak into the harness output.
    std::fflush(stdout);
    std::fflush(stderr);
  }
  result.tasks_after = task_count();
  result.scope_cleared = tn::active_run()==expected_scope;
  result.mode_restored = tn::get_error_mode()==tn::error_mode::exit_process;
  chdir(root.c_str());
  return result;
}

std::string without_cpu_time(std::string text)
{
  // Time::CPUtime() reports whole elapsed seconds. All other bytes, including
  // every generated file, remain part of the raw equality comparison.
  std::istringstream lines(text);
  std::string line, normalized;
  while (std::getline(lines, line)) {
    if (line.rfind("CPU time: ", 0)==0) continue;
    normalized += line;
    normalized += '\n';
  }
  return normalized;
}

// The same filter the frozen-output gate applies to the console.
std::string without_run_dependent_lines(std::string text)
{
  std::istringstream lines(text);
  std::string line, normalized;
  while (std::getline(lines, line)) {
    if (line.rfind("Tochnog GNU executable: ", 0)==0) continue;
    if (line.rfind("CPU time: ", 0)==0) continue;
    normalized += line;
    normalized += '\n';
  }
  return normalized;
}

bool is_harness_file(const std::string &name)
{
  return name=="_stdout" || name=="_stderr";
}

// Every file of a case directory, without the harness files and without the
// input file of the case (the frozen oracle lists the files the run created
// or modified, not the input it read).
std::map<std::string,std::string> artifacts(const fs::path &directory,
  const std::string &input_name = std::string())
{
  std::map<std::string,std::string> files;
  for (const auto &entry : fs::recursive_directory_iterator(directory)) {
    if (!entry.is_regular_file()) continue;
    const std::string name = fs::relative(entry.path(), directory).generic_string();
    if (is_harness_file(name)) continue;
    if (!input_name.empty() && name==input_name) continue;
    files.emplace(name, name=="_stdout" ? without_cpu_time(slurp(entry.path())) :
      slurp(entry.path()));
  }
  return files;
}

// A thread that has been joined can still be listed in /proc/self/task for a
// short window: the kernel wakes the joiner before it removes the task
// entry. The count is therefore read again before the check gives up, so a
// live worker thread is still reported and a vanishing one is not.
bool thread_count_settled(int expected)
{
  for (int attempt = 0; attempt < 20; ++attempt) {
    if (task_count()==expected) return true;
    std::this_thread::sleep_for(std::chrono::milliseconds(5));
  }
  return task_count()==expected;
}

void check_return(const invoke_result &result, int status, const std::string &where)
{
  check_child(result.status==status, where+": returned status");
  check_child(result.scope_cleared, where+": RunScope released");
  check_child(result.mode_restored, where+": caller error mode restored");
  check_child(result.tasks_before>0 && thread_count_settled(result.tasks_before),
    where+": no worker thread survives return");
}

std::string make_bar_input(int processors, bool trailing_newline = true)
{
  std::string text =
    "echo -no\n"
    "number_of_space_dimensions 1\n"
    "materi_velocity\n"
    "materi_displacement\n"
    "materi_stress\n"
    "end_initia\n"
    "print_database_calculation -no\n"
    "print_gid_calculation -no\n"
    "node 1 0\n"
    "node 2 1\n"
    "element 1 -bar2 1 2\n"
    "group_type 0 -materi\n"
    "group_materi_elasti_young 0 1.\n"
    "bounda_dof 10 1 -velx\n"
    "bounda_dof 20 2 -velx\n"
    "bounda_time 20 1.\n"
    "control_timestep 0 0.5 1.\n"
    "options_processors " + std::to_string(processors) + "\n"
    "end_data";
  if (trailing_newline) text += '\n';
  return text;
}

const char unknown_keyword[] =
  "echo -no\n"
  "number_of_space_dimensions 1\n"
  "end_initia\n"
  "no_such_tochnog_keyword\n"
  "end_data\n";

// The same input twice, with 1 and with 4 workers.
void repeated_run(const fs::path &root)
{
  const std::string bar1 = make_bar_input(1);
  const invoke_result one_a = invoke(root, "one_a", "repeat1", bar1);
  const invoke_result one_b = invoke(root, "one_b", "repeat1", bar1);
  check_return(one_a, 0, "first one-worker run");
  check_return(one_b, 0, "second one-worker run");
  check_child(fs::exists(root/"one_a"/"tn.log"),
    "one-worker run writes the run log");
  check_child(artifacts(root/"one_a")==artifacts(root/"one_b"),
    "same 1-worker input twice: console and every output file are identical");

  const std::string bar4 = make_bar_input(4);
  const invoke_result four_a = invoke(root, "four_a", "repeat4", bar4);
  const invoke_result four_b = invoke(root, "four_b", "repeat4", bar4);
  check_return(four_a, 0, "first four-worker run");
  check_return(four_b, 0, "second four-worker run");
  check_child(artifacts(root/"four_a")==artifacts(root/"four_b"),
    "same 4-worker input twice: console and every output file are identical");
}

// A failing input, then a valid one; the valid run must be identical to the
// same valid run made before the failure (A/B/A).
void failure_then_success(const fs::path &root)
{
  const std::string bar4 = make_bar_input(4);

  const invoke_result before = invoke(root, "before", "repeat", bar4);
  check_return(before, 0, "valid run before the failure");

  const invoke_result failed = invoke(root, "failed", "bad", unknown_keyword);
  check_return(failed, TN_EXIT_STATUS, "unknown keyword");
  check_child(slurp(root/"failed"/"_stdout").find(
    "I do not know : no_such_tochnog_keyword")!=std::string::npos,
    "unknown keyword: original diagnostic text");
  check_child(slurp(root/"failed"/"_stderr").empty(),
    "unknown keyword: diagnostic stays on the legacy stdout sink");

  const invoke_result after = invoke(root, "after", "repeat", bar4);
  check_return(after, 0, "valid run after unknown keyword");
  check_child(artifacts(root/"before")==artifacts(root/"after"),
    "unknown keyword: the next run is not contaminated by the failed one");
}

// The database snapshot stop (exit_tn_on_error): the .dbs snapshot and the
// GiD error files are written at the boundary, with the CLI status.
void database_snapshot_stop(const fs::path &root)
{
  const std::string data = slurp(fs::path(source_root)/
    "validation-suite/test-2026/elasti_poisson_illegal1.dat");
  check_child(!data.empty(), "illegal poisson fixture is readable");
  if (data.empty()) return;

  const invoke_result before = invoke(root, "before", "poisson", data);
  check_return(before, TN_EXIT_STATUS, "illegal poisson stop");
  check_child(fs::exists(root/"before"/"poisson.dbs"),
    "database snapshot stop: the .dbs snapshot is written");
  check_child(slurp(root/"before"/"_stdout").find(
    "Error, illegal poisson ratio detected.")!=std::string::npos,
    "database snapshot stop: original diagnostic text");
#ifdef __GLIBC__
  check_child(fs::exists(root/"before"/"poisson_error_flavia.msh") &&
    fs::exists(root/"before"/"poisson_error_flavia.res"),
    "database snapshot stop: the GiD error files are written");
#endif

  // The same input again: the run context must be fresh, so the bytes are
  // the same as the ones of the first stop.
  const invoke_result after = invoke(root, "after", "poisson", data);
  check_return(after, TN_EXIT_STATUS, "illegal poisson stop repeated");
  check_child(artifacts(root/"before")==artifacts(root/"after"),
    "database snapshot stop: a repeated stop writes the same bytes");
}

// The print_vt error stop: the partial VTK file keeps the bytes the frozen
// C line left behind (the direct exit did not flush the stream).
void vtk_stop(const fs::path &root)
{
  const std::string data = slurp(fs::path(source_root)/
    "validation-suite/test-2026/quad6_interface_vtk_error1.dat");
  check_child(!data.empty(), "VTK fixture is readable");
  if (data.empty()) return;

  const invoke_result failed = invoke(root, "vtk", "quad6_interface_vtk_error1", data);
  check_return(failed, TN_EXIT_STATUS, "VTK illegal element stop");
  check_child(slurp(root/"vtk"/"_stdout").find(
    "Error: illegal element type detected for CONTROL_PRINT_VTK.")!=std::string::npos,
    "VTK stop: original diagnostic text");

  const fs::path vtk = root/"vtk"/"quad6_interface_vtk_error1.vtk";
  check_child(fs::exists(vtk) && fs::file_size(vtk)==0,
    "VTK stop: the partial file keeps the bytes of the frozen C line (0 bytes)");
#ifdef __GLIBC__
  const fs::path err_msh = root/"vtk"/"quad6_interface_vtk_error1_error_flavia.msh";
  const fs::path err_res = root/"vtk"/"quad6_interface_vtk_error1_error_flavia.res";
  check_child(fs::exists(err_msh) && fs::file_size(err_msh)==0 &&
    fs::exists(err_res) && fs::file_size(err_res)>0,
    "VTK stop: the boundary writes the GiD error files once");
#endif

  const invoke_result valid = invoke(root, "valid", "repeat", make_bar_input(4));
  check_return(valid, 0, "valid run after VTK stop");
}

// The hypo.c invalid-porosity stop: the C bridge returns the status and the
// worker guard keeps the GiD error print away, as the frozen C line did.
void hypo_stop(const fs::path &root)
{
  std::string data = slurp(fs::path(source_root)/
    "validation-suite/test-2026/group_materi_plasti_bounda_hypo1.dat");
  const std::string dof = "control_reset_dof                        2  -hyhis0\n";
  const std::string value = "control_reset_value_constant             2  0.6\n";
  const std::string steps = "control_timestep                        20  0.001 0.04\n";
  const auto dof_at = data.find(dof);
  const auto value_at = data.find(value);
  const auto steps_at = data.find(steps);
  check_child(dof_at!=std::string::npos && value_at!=std::string::npos &&
    steps_at!=std::string::npos, "hypoplasticity fixture edits are anchored");
  if (dof_at==std::string::npos || value_at==std::string::npos ||
      steps_at==std::string::npos) return;
  data.erase(dof_at, dof.size());
  data.erase(data.find(value), value.size());
  data.replace(data.find(steps), steps.size(),
    "options_processors 4\n"
    "control_timestep                        20  0.001 0.001\n");

  const invoke_result failed = invoke(root, "hypo", "invalid_porosity", data);
  check_return(failed, 1, "hypoplasticity invalid-porosity stop");
  const std::string output = slurp(root/"hypo"/"_stdout");
  check_child(output.find("Illegal porosity detected in hypoplasticity.")!=std::string::npos &&
    output.find("Remember to initialise node_dof records.")!=std::string::npos,
    "hypoplasticity stop: both original diagnostic lines");
  check_child(!fs::exists(root/"hypo"/"invalid_porosity_error_flavia.msh") &&
    !fs::exists(root/"hypo"/"invalid_porosity_error_flavia.res"),
    "hypoplasticity stop: the parallel guard suppresses the GiD error print");

  const invoke_result valid = invoke(root, "valid", "repeat", make_bar_input(4));
  check_return(valid, 0, "valid run after hypoplasticity stop");
}

// The 2D-to-3D continuation: the 3D calculation runs in a fresh context
// after the 2D context is destroyed, and its status is the returned one.
void rotate_run(const fs::path &root)
{
  const std::string data = slurp(fs::path(source_root)/
    "validation-suite/test-2026/mesh_rotate_sweep1.dat");
  check_child(!data.empty(), "rotation fixture is readable");
  if (data.empty()) return;

  const invoke_result rotated = invoke(root, "rotate", "mesh_rotate_sweep1", data);
  check_return(rotated, 0, "2D-to-3D continuation");
  check_child(slurp(root/"rotate"/"_stdout").find(
    "control_mesh_rotate: the calculation continues in 3D with data file "
    "mesh_rotate_sweep1_rotate3d.dat.")!=std::string::npos,
    "rotation: original continuation message");
  check_child(fs::exists(root/"rotate"/"mesh_rotate_sweep1_rotate3d.dat") &&
    fs::exists(root/"rotate"/"mesh_rotate_sweep1_rotate3d.dbs"),
    "rotation: generated input and completed 3D result exist");

  // A stop inside the rotation workflow returns the status instead of
  // ending the process.
  const std::string sweep_err = slurp(fs::path(source_root)/
    "validation-suite/test-2026/mesh_rotate_sweep_error1.dat");
  const invoke_result sweep = invoke(root, "sweep_err", "mesh_rotate_sweep_error1",
    sweep_err);
  check_return(sweep, TN_EXIT_STATUS, "mesh_rotate_sweep_error1 stop");
  check_child(fs::exists(root/"sweep_err"/"mesh_rotate_sweep_error1_rotate3d_mesh.dat"),
    "mesh_rotate_sweep_error1: the partially generated 3D mesh input exists");

  const std::string force_err = slurp(fs::path(source_root)/
    "validation-suite/test-2026/mesh_rotate_force_error1.dat");
  const invoke_result force = invoke(root, "force_err", "mesh_rotate_force_error1",
    force_err);
  check_return(force, TN_EXIT_STATUS, "mesh_rotate_force_error1 stop");
  check_child(fs::exists(root/"force_err"/"mesh_rotate_force_error1_rotate3d.dat"),
    "mesh_rotate_force_error1: the partially generated 3D input exists");

  // A failure of the 3D stage is the status of the whole call: the targets
  // are checked by the 3D run, not by the 2D one.
  std::string bad_target = data;
  const std::string want = "target_value 5  1.15 1.e-9";
  const auto want_at = bad_target.find(want);
  check_child(want_at!=std::string::npos, "rotation target edit is anchored");
  if (want_at!=std::string::npos) {
    bad_target.replace(want_at, want.size(), "target_value 5  999.0 1.e-9");
    const invoke_result failed_3d = invoke(root, "rotate_3d_fail",
      "mesh_rotate_sweep1", bad_target);
    check_return(failed_3d, TN_EXIT_STATUS,
      "the 3D continuation returns the status of the 3D run");
    check_child(!fs::exists(
      root/"rotate_3d_fail"/"mesh_rotate_sweep1_rotate3d_error_flavia.msh"),
      "the failed target check keeps the no-GiD-error-file behavior");
  }
}

// The nested RunGuard is rejected, the outer guard stays active, and a run
// works again after the outer guard is released.
void guard_rejection(const fs::path &root)
{
  {
    tn::RunGuard outer_guard;
    const invoke_result rejected = invoke(root, "rejected", "bar",
      make_bar_input(1));
    check_return(rejected, 1, "nested RunGuard rejects the inner run_main");
    check_child(slurp(root/"rejected"/"_stderr").find(
      "Tochnog error: concurrent in-process runs are unsupported.")!=
      std::string::npos,
      "nested RunGuard: the concurrency diagnostic reaches stderr");
    const invoke_result rejected_again = invoke(root, "rejected_again", "bar",
      make_bar_input(1));
    check_return(rejected_again, 1,
      "nested RunGuard: the outer guard stays active after the rejection");
  }
  const invoke_result after = invoke(root, "after", "bar", make_bar_input(1));
  check_return(after, 0, "run_main works again after the outer guard is released");
}

void noop_worker() {}

// An arbitrary exception that escapes a run with a live worker pool: the
// workers are joined, the scope is unwound and the exception reaches the
// caller; the next run is unaffected.
void exception_teardown(const fs::path &root)
{
  const int before = task_count();
  bool caught = false;
  try {
    std::unique_ptr<tn::RunScope> scope;
    std::unique_ptr<tn::RunContext> context = std::make_unique<tn::RunContext>();
    scope = std::make_unique<tn::RunScope>(*context);
    auto &ini = tn::current_run().init;
    static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
    ini.ndim = 1;
    db_initialize(dof_type, dof_label);
    const long int processors = 4;
    db_put(OPTIONS_PROCESSORS, 0, &processors, 1);
    parallel_sys_routine(noop_worker);
    check_child(task_count()>before, "the 4-worker pool created live threads");
    throw std::runtime_error("arbitrary escape");
  }
  catch (const std::runtime_error &) {
    caught = true;
  }
  check_child(caught, "an arbitrary exception reaches the caller");
  check_child(tn::active_run()==NULL, "the arbitrary exception unwound the RunScope");
  check_child(before>0 && task_count()==before,
    "the arbitrary exception joined every worker thread");

  const invoke_result after = invoke(root, "after", "bar", make_bar_input(4));
  check_return(after, 0, "run_main works again after an arbitrary exception");
}

// A fatal can escape a legacy routine while its calling thread owns the
// shared data mutex. The boundary cleanup releases only that thread's lock,
// before the RunContext destroys the mutex, and the next run remains usable.
void caller_lock_fatal(const fs::path &root)
{
  const tn::error_mode previous_mode = tn::get_error_mode();
  tn::set_error_mode(tn::error_mode::throw_exception);
  {
    tn::RunContext context;
    tn::RunScope scope(context);
    parallel_sys_lock();
    bool caught = false;
    try {
      tn::fatal(23);
    }
    catch (const tn::fatal_error &error) {
      caught = error.status==23;
    }
    check_child(caught, "fatal while holding the caller data lock reaches the boundary");

    tn::release_caller_data_lock();
    const bool lock_free = context.worker.data_mutex.try_lock();
    if (lock_free) context.worker.data_mutex.unlock();
    check_child(lock_free,
      "fatal boundary releases the calling thread's shared data lock");
  }
  tn::set_error_mode(previous_mode);

  const invoke_result after = invoke(root, "after", "bar", make_bar_input(4));
  check_return(after, 0, "run_main works again after a fatal under the caller data lock");
}

// True when a thread other than the caller can take the mutex, i.e. the
// calling thread does not hold it. A probe thread is used because the
// behaviour of try_lock on a mutex the caller owns is undefined.
bool free_for_other_threads(std::mutex &mutex)
{
  std::atomic<bool> free_for_others{false};
  std::thread probe([&]{
    if (mutex.try_lock()) {
      free_for_others = true;
      mutex.unlock();
    }
  });
  probe.join();
  return free_for_others;
}

// An embedding host may hold an outer context's legacy data lock across a
// run. The boundary must release that recorded owner's mutex, not the mutex
// of the fresh inner context, and must restore the outer scope on return.
void caller_lock_owner(const fs::path &root)
{
  tn::RunContext outer;
  tn::RunScope scope(outer);
  parallel_sys_lock();
  check_child(!free_for_other_threads(outer.worker.data_mutex),
    "the host holds the outer context's shared data lock");

  const invoke_result run = invoke(root, "owner", "bad", unknown_keyword,
    true, &outer);
  check_return(run, TN_EXIT_STATUS, "run_main with an outer caller data lock");
  check_child(free_for_other_threads(outer.worker.data_mutex),
    "the boundary releases the context that owned the caller data lock");
}

// The unlock path is owner-aware too: parallel_sys_unlock releases the mutex
// of the context that took the lock, not the mutex of the context that
// happens to be active. A host that locks an outer context and works inside
// a nested scope must keep the nested context's mutex untouched.
void caller_lock_owner_unlock(const fs::path &root)
{
  tn::RunContext outer;
  tn::RunScope outer_scope(outer);
  parallel_sys_lock();
  if (free_for_other_threads(outer.worker.data_mutex)) {
    // The serial backend takes no shared data lock: there is nothing to pin.
    std::cout << "SKIP: this backend does not take the shared data lock\n"
      << std::flush;
    return;
  }

  tn::RunContext inner;
  tn::RunScope inner_scope(inner);
  // The nested context's mutex is held by this thread, so an unlock of the
  // wrong context would leave the outer mutex locked and this one free.
  inner.worker.data_mutex.lock();

  parallel_sys_unlock();

  check_child(free_for_other_threads(outer.worker.data_mutex),
    "the unlock releases the mutex of the context that took the lock");
  check_child(!free_for_other_threads(inner.worker.data_mutex),
    "the unlock does not release the mutex of the active context");
  inner.worker.data_mutex.unlock();
}

// The release of the caller's shared data lock is idempotent: a repeated
// release must not unlock a lock the caller took again, and a release
// without a lock held must leave the mutex alone.
void caller_lock_idempotent(const fs::path &root)
{
  tn::RunContext context;
  tn::RunScope scope(context);
  parallel_sys_lock();
  check_child(!free_for_other_threads(context.worker.data_mutex),
    "the caller holds the shared data lock while it is locked");

  tn::release_caller_data_lock();
  check_child(free_for_other_threads(context.worker.data_mutex),
    "the release frees the caller's shared data lock");

  // The caller takes the lock again: a repeated release must not unlock it
  // behind the caller's back.
  context.worker.data_mutex.lock();
  tn::release_caller_data_lock();
  check_child(!free_for_other_threads(context.worker.data_mutex),
    "a repeated release does not unlock a lock the caller holds again");
  context.worker.data_mutex.unlock();

  // A release with no lock held must leave the mutex usable.
  tn::release_caller_data_lock();
  check_child(free_for_other_threads(context.worker.data_mutex),
    "a release without a held lock leaves the mutex usable");
}

// The console bytes of a run are visible when run_main returns.
void console_bytes(const fs::path &root)
{
  const invoke_result failed = invoke(root, "failed", "bad", unknown_keyword,
    false);
  check_return(failed, TN_EXIT_STATUS, "unknown keyword (no harness flush)");
  check_child(failed.stdout_before_flush>0,
    "the console bytes of a failed run are flushed before run_main returns");

  // The same promise for a successful run: the last message of the run
  // (the CPU time line) flushes the console before the boundary returns.
  const invoke_result ok = invoke(root, "ok", "bar", make_bar_input(1), false);
  check_return(ok, 0, "successful run (no harness flush)");
  check_child(ok.stdout_before_flush>0,
    "the console bytes of a successful run are flushed before run_main returns");
}

// The frozen C oracle: the embedded run must give the same status, the same
// console bytes and the same files as the frozen command line.
std::string oracle_root()
{
  const char *factory = getenv("TN_FACTORY_DIR");
  std::string base = factory!=nullptr ? factory : "";
  if (base.empty()) {
    const char *home = getenv("HOME");
    if (home==nullptr) return "";
    base = std::string(home)+"/dev/tochnog-factory";
  }
  const fs::path path = fs::path(base)/"oracle"/"out"/"test-2026";
  return fs::is_directory(path) ? path.string() : "";
}

void oracle_match(const fs::path &root)
{
  const std::string oracle = oracle_root();
  if (oracle.empty()) {
    std::cout << "SKIP: frozen C oracle not found (no TN_FACTORY_DIR/oracle)\n"
      << std::flush;
    return;
  }

  for (const std::string name : { "elasti_poisson_illegal1",
                                  "quad6_interface_vtk_error1" }) {
    const fs::path expected = fs::path(oracle)/name;
    const std::string data = slurp(fs::path(source_root)/
      ("validation-suite/test-2026/"+name+".dat"));
    check_child(!data.empty(), name+": fixture is readable");
    if (data.empty()) continue;

    const invoke_result run = invoke(root, name, name, data);
    const std::string rc = slurp(expected/"rc");
    check_child(rc.find(std::to_string(run.status))!=std::string::npos,
      name+": the status is the one of the frozen C line ("+rc+")");
    check_child(without_run_dependent_lines(slurp(expected/"stdout"))==
      without_run_dependent_lines(slurp(root/name/"_stdout")),
      name+": the console bytes are the ones of the frozen C line");

    std::map<std::string,std::string> expected_files;
    for (const auto &entry : fs::recursive_directory_iterator(expected/"files")) {
      if (!entry.is_regular_file()) continue;
      expected_files.emplace(
        fs::relative(entry.path(), expected/"files").generic_string(),
        slurp(entry.path()));
    }
    const std::map<std::string,std::string> got = artifacts(root/name, name+".dat");
    check_child(expected_files.size()==got.size(),
      name+": the embedded run writes the same files as the frozen C line ("+
      std::to_string(got.size())+" vs "+std::to_string(expected_files.size())+")");
    for (const auto &file : expected_files) {
      const auto found = got.find(file.first);
      if (found==got.end()) {
        check_child(false, name+": missing file "+file.first);
        continue;
      }
      check_child(found->second==file.second,
        name+": identical bytes in "+file.first);
    }
  }
}

bool run_case(const std::string &name, const std::function<void(const fs::path&)> &body)
{
  std::string pattern = "/tmp/p3_lifecycle_"+name+"_XXXXXX";
  std::vector<char> path(pattern.begin(), pattern.end());
  path.push_back('\0');
  const char *made = mkdtemp(path.data());
  if (!made) return false;

  fflush(stdout);
  const pid_t child = fork();
  if (child==0) {
    if (chdir(made)!=0) _exit(125);
    failures = 0;
    body(fs::path(made));
    const int status = failures==0 ? 0 : 1;
    chdir("/");
    fs::remove_all(made);
    _exit(status);
  }
  int status = 0;
  const bool ok = child>0 && waitpid(child, &status, 0)==child &&
    WIFEXITED(status) && WEXITSTATUS(status)==0;
  if (!ok) std::cout << "FAIL: lifecycle case " << name << " (status " << status << ")\n";
  return ok;
}

} // namespace

int main()
{
  source_root = fs::current_path().string();
  int passed = 0, total = 0;
  for (const auto &test : std::map<std::string,std::function<void(const fs::path&)>>{
      {"repeat", repeated_run},
      {"failure", failure_then_success},
      {"database", database_snapshot_stop},
      {"vtk", vtk_stop},
      {"hypo", hypo_stop},
      {"rotate", rotate_run},
      {"guard", guard_rejection},
      {"exception", exception_teardown},
      {"caller_lock", caller_lock_fatal},
      {"caller_lock_owner", caller_lock_owner},
      {"caller_lock_owner_unlock", caller_lock_owner_unlock},
      {"caller_lock_idempotent", caller_lock_idempotent},
      {"console", console_bytes},
      {"oracle", oracle_match}}) {
    ++total;
    if (run_case(test.first, test.second)) ++passed;
  }
  if (passed!=total) {
    std::cout << "p3_lifecycle_test: " << passed << "/" << total << " cases passed\n";
    return 1;
  }
  std::cout << "p3_lifecycle_test: passed (" << total << " forked cases)\n";
  return 0;
}
