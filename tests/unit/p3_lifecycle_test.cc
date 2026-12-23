// P3.8 embedded lifecycle: sequential runs, failure recovery, former direct
// termination routes, worker teardown and the fresh 3D rotation context.
// Every case runs in a forked child and its own mktemp directory.
#include "tochnog.h"
#include "tn_run.h"
#include "tn_error.h"
#include "tn_output.h"
#include "run_context.h"

#include <sys/wait.h>
#include <unistd.h>
#include <dirent.h>
#include <fcntl.h>

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;
std::string source_root;
long int failures = 0;

void check_child(bool condition, const std::string &what)
{
  if (!condition) {
    ++failures;
    std::cout << "FAIL: " << what << '\n';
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

struct run_result {
  int status = 125;
  bool scope_cleared = false;
  bool mode_restored = false;
  int tasks_before = -1;
  int tasks_after = -1;
};

run_result invoke(const fs::path &root, const std::string &directory,
  const std::string &base, const std::string &data)
{
  run_result result;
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
    result.status = 124;
  }
  tn_out_flush();
  std::fflush(stdout);
  std::fflush(stderr);
  dup2(saved_stdout, STDOUT_FILENO);
  dup2(saved_stderr, STDERR_FILENO);
  close(saved_stdout);
  close(saved_stderr);
  result.tasks_after = task_count();
  result.scope_cleared = tn::active_run()==NULL;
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

std::map<std::string,std::string> artifacts(const fs::path &directory)
{
  std::map<std::string,std::string> files;
  for (const auto &entry : fs::recursive_directory_iterator(directory)) {
    if (!entry.is_regular_file()) continue;
    const std::string name = fs::relative(entry.path(), directory).generic_string();
    files.emplace(name, name=="_stdout" ? without_cpu_time(slurp(entry.path())) :
      slurp(entry.path()));
  }
  return files;
}

void check_return(const run_result &result, int status, const std::string &where)
{
  check_child(result.status==status, where+": returned status");
  check_child(result.scope_cleared, where+": RunScope released");
  check_child(result.mode_restored, where+": caller error mode restored");
  check_child(result.tasks_before>0 && result.tasks_after==result.tasks_before,
    where+": no worker thread survives return");
}

const char valid_bar[] =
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
  "options_processors 4\n"
  "end_data\n";

const char unknown_keyword[] =
  "echo -no\n"
  "number_of_space_dimensions 1\n"
  "end_initia\n"
  "no_such_tochnog_keyword\n"
  "end_data\n";

void repeated_run(const fs::path &root)
{
  const run_result first = invoke(root, "first", "repeat", valid_bar);
  const run_result second = invoke(root, "second", "repeat", valid_bar);
  check_return(first, 0, "first four-worker run");
  check_return(second, 0, "second four-worker run");
  check_child(artifacts(root/"first")==artifacts(root/"second"),
    "same input twice: status text and every output file are identical");
}

void failure_then_success(const fs::path &root)
{
  const run_result failed = invoke(root, "failed", "bad", unknown_keyword);
  check_return(failed, TN_EXIT_STATUS, "unknown keyword");
  check_child(slurp(root/"failed"/"_stdout").find(
    "I do not know : no_such_tochnog_keyword")!=std::string::npos,
    "unknown keyword: original diagnostic text");
  check_child(slurp(root/"failed"/"_stderr").empty(),
    "unknown keyword: diagnostic stays on the legacy stdout sink");
  const run_result valid = invoke(root, "valid", "repeat", valid_bar);
  check_return(valid, 0, "valid run after unknown keyword");
}

void vtk_stop(const fs::path &root)
{
  const std::string data = slurp(fs::path(source_root)/
    "validation-suite/test-2026/quad6_interface_vtk_error1.dat");
  check_child(!data.empty(), "VTK fixture is readable");
  const run_result failed = invoke(root, "vtk", "quad6_interface_vtk_error1", data);
  check_return(failed, TN_EXIT_STATUS, "VTK illegal element stop");
  check_child(slurp(root/"vtk"/"_stdout").find(
    "Error: illegal element type detected for CONTROL_PRINT_VTK.")!=std::string::npos,
    "VTK stop: original diagnostic text");
  check_child(fs::exists(root/"vtk"/"quad6_interface_vtk_error1.vtk"),
    "VTK stop: partial output remains available");
  const run_result valid = invoke(root, "valid", "repeat", valid_bar);
  check_return(valid, 0, "valid run after VTK stop");
}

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
    "control_timestep                        20  0.001 0.001\n");

  const run_result failed = invoke(root, "hypo", "invalid_porosity", data);
  check_return(failed, 1, "hypoplasticity invalid-porosity stop");
  const std::string output = slurp(root/"hypo"/"_stdout");
  check_child(output.find("Illegal porosity detected in hypoplasticity.")!=std::string::npos &&
    output.find("Remember to initialise node_dof records.")!=std::string::npos,
    "hypoplasticity stop: both original diagnostic lines");
  const run_result valid = invoke(root, "valid", "repeat", valid_bar);
  check_return(valid, 0, "valid run after hypoplasticity stop");
}

void rotate_run(const fs::path &root)
{
  const std::string data = slurp(fs::path(source_root)/
    "validation-suite/test-2026/mesh_rotate_sweep1.dat");
  check_child(!data.empty(), "rotation fixture is readable");
  const run_result rotated = invoke(root, "rotate", "mesh_rotate_sweep1", data);
  check_return(rotated, 0, "2D-to-3D continuation");
  check_child(slurp(root/"rotate"/"_stdout").find(
    "control_mesh_rotate: the calculation continues in 3D with data file "
    "mesh_rotate_sweep1_rotate3d.dat.")!=std::string::npos,
    "rotation: original continuation message");
  check_child(fs::exists(root/"rotate"/"mesh_rotate_sweep1_rotate3d.dat") &&
    fs::exists(root/"rotate"/"mesh_rotate_sweep1_rotate3d.dbs"),
    "rotation: generated input and completed 3D result exist");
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
      {"repeat", repeated_run}, {"failure", failure_then_success},
      {"vtk", vtk_stop}, {"hypo", hypo_stop}, {"rotate", rotate_run}}) {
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
