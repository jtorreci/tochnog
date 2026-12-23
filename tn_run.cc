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
#include "tn_run.h"
#include "tn_error.h"
#include "tn_output.h"
#include "run_context.h"
#include "tn_format.h"

#include <filesystem>
#include <memory>
#include <string>
#include <system_error>

#if MPI_USE
#include <mpi.h>
#endif

#if PETSC_USE
static char help[] = "";
static char out[] = "";
extern "C"
  int PetscInitialize(int *argc,char ***argv,char *file_name,char *help_message);
extern "C"
  int PetscFinalize(void);
#endif

namespace {

struct run_result {
  int status = 0;
  bool rotate = false;
  std::string program;
  std::string data_file;
};

class error_mode_scope {
public:
  error_mode_scope() : previous_(tn::get_error_mode())
  {
    tn::set_error_mode(tn::error_mode::throw_exception);
  }
  ~error_mode_scope() { tn::set_error_mode(previous_); }
private:
  tn::error_mode previous_;
};

class caller_data_lock_guard {
public:
  ~caller_data_lock_guard() { tn::release_caller_data_lock(); }
};

void direct_error_handler(int status, bool parallel_active)
{
  if (status==0) return;
#ifdef __GLIBC__
  auto &ini = tn::current_run().init;
  const long int dispatch_state = ini.parallel_active;
  ini.parallel_active = parallel_active;
  exit_gid_error_handler(status, NULL);
  ini.parallel_active = dispatch_state;
#else
  (void) parallel_active;
#endif
}

void fatal_boundary(const tn::fatal_error &error)
{
  if (error.database_snapshot) {
    // exit_tn_on_error used to lock out other workers, print these files and
    // terminate. Throw-mode dispatch has already joined every worker here.
    auto &ini = tn::current_run().init;
    ini.parallel_active = 0;
    print_database(-1, VERSION_NORMAL, -EVERYTHING);
    exit_gid_error_print();
    tn::out() << flush;
  }
  else
    direct_error_handler(error.status, error.parallel_active);
}

run_result run_once(int argc, char *argv[])
{
  try {
    tn::RunGuard run_guard;
    // Reverse destruction is intentional: context (whose last member joins
    // the worker pool) dies first, then its scope, then the top-level guard.
    std::unique_ptr<tn::RunScope> run_scope;
    std::unique_ptr<tn::RunContext> run_context;
    run_context = std::make_unique<tn::RunContext>();
    run_scope = std::make_unique<tn::RunScope>(*run_context);
    // Declared after the context so an arbitrary exception releases this
    // thread's legacy data lock before the context destroys its mutex.
    caller_data_lock_guard caller_data_lock;
    auto &ini = tn::current_run().init;

    try {
      // added for CPU time
      Time CPU;
      CPU.firsttime=CPU.taketime();

      long int i=0, l=0, any_point=0;

      // program path, for the 3D run of control_mesh_rotate (rotate3d.cc)
      rotate3d_program_put(argv[0]);

      // initialise static variables
      initialize();

      // test arguments
#if MPI_USE
      {
        std::string data_file_str = tn::capped( std::string("tn.dat"),
          sizeof(ini.data_file) );
        array_move( data_file_str.data(), ini.data_file, data_file_str.size() );
        ini.data_file[data_file_str.size()] = '\0';
      }
#else
      if (argc==1) {
        std::string data_file_str = tn::capped( std::string("tn.dat"),
          sizeof(ini.data_file) );
        array_move( data_file_str.data(), ini.data_file, data_file_str.size() );
        ini.data_file[data_file_str.size()] = '\0';
      }
      else if (argc==2) {
        std::string data_file_str = tn::capped( std::string(argv[1]),
          sizeof(ini.data_file) );
        array_move( data_file_str.data(), ini.data_file, data_file_str.size() );
        ini.data_file[data_file_str.size()] = '\0';
      }
      else {
        pri("Usage: tochnog");
        pri("or:    tochnog file.dat");
        pri("or:    tochnog file.dat > file.out");
        tn::fatal(TN_EXIT_STATUS);
      }
#endif

      // append .dat to input file name
      std::string data_file_str( ini.data_file );
      size_t dot_pos = data_file_str.find('.');
      if ( dot_pos != std::string::npos ) {
        std::string base_str = tn::capped( data_file_str.substr(0, dot_pos),
          sizeof(ini.data_file_base) );
        array_move( base_str.data(), ini.data_file_base, base_str.size() );
        ini.data_file_base[base_str.size()] = '\0';
      } else {
        // No dot found: data_file_base is the full filename
        std::string base_str = tn::capped( data_file_str,
          sizeof(ini.data_file_base) );
        array_move( base_str.data(), ini.data_file_base, base_str.size() );
        ini.data_file_base[base_str.size()] = '\0';
        // Append .dat to data_file
        std::string full_str = tn::capped( data_file_str + ".dat",
          sizeof(ini.data_file) );
        array_move( full_str.data(), ini.data_file, full_str.size() );
        ini.data_file[full_str.size()] = '\0';
      }

      // empty the tn.dvd file at the start of calculation
      ofstream outdvd("tn.dvd");
      outdvd.close();

      // read input file
      input();

      // initialize petsc solver
#if PETSC_USE
      PetscInitialize(&argc,&argv,out,help);
#endif
      // initialize MPI
#if MPI_USE
      MPI_Init(&argc, &argv);
#endif

      // fe analysis
      top();

      // finalize petsc solver
#if PETSC_USE
      PetscFinalize();
#endif

      // finalize MPI
#if MPI_USE
      MPI_Finalize();
#endif

      // added for CPU time
      CPU.secondtime=CPU.taketime();
      CPU.CPUtime();

      // round up things; exit_tn stops through tn::fatal(0)
      exit_tn(-YES);
      return {};
    }
    catch (const tn::partial_file_error &error) {
      tn::release_caller_data_lock();
      // std::exit did not destroy the automatic ofstream. Exception
      // unwinding does, so discard only the bytes flushed by that unwind.
      std::error_code resize_error;
      std::filesystem::resize_file(error.filename, error.size, resize_error);
      if (resize_error) tn::fatal(error.status);
      direct_error_handler(error.status, error.parallel_active);
      return {error.status};
    }
    catch (const tn::fatal_error &error) {
      tn::release_caller_data_lock();
      fatal_boundary(error);
      return {error.status};
    }
    catch (const tn::rotate3d_request &request) {
      return {0, true, request.program, request.data_file};
    }
  }
  catch (const tn::fatal_error &error) {
    // A nested RunGuard, or a failure inside the one-shot error handler, has
    // no remaining context on which another error snapshot could operate.
    return {error.status};
  }
}

} // namespace

namespace tn {

int run_main(int argc, char *argv[])
{
  error_mode_scope error_mode;
  int current_argc = argc;
  char **current_argv = argv;
  std::string rotate_program, rotate_file;
  char *rotate_argv[3] = {NULL, NULL, NULL};

  for (;;) {
    const run_result result = run_once(current_argc, current_argv);
    if (!result.rotate) return result.status;

    // The 2D context, scope and guard no longer exist. Match the former
    // execv/_spawnv argument vector for the independent 3D calculation.
    rotate_program = result.program;
    rotate_file = result.data_file;
    rotate_argv[0] = rotate_program.data();
    rotate_argv[1] = rotate_file.data();
    rotate_argv[2] = NULL;
    current_argc = 2;
    current_argv = rotate_argv;
  }
}

} // namespace tn
