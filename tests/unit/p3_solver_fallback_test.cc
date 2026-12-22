// P3.0 characterization of the solver fallback announcements and the
// first in-process calculation (stage P3.0 of ProjectDocs/manual-developer/
// p3_database_plan.md, wave 3 team A).
//
//   1. -matrix_pardiso announces once per process which direct solver
//      stands in for PARDISO (SuperLU in a build with SuperLU, else the
//      Bi-CG fallback) and does not repeat it on the following solves;
//   2. when the SuperLU factorization fails, the fallback to the
//      iterative Bi-CG is announced once, with its text, and the run
//      goes on (the fallback decision lasts for the calculation);
//   3. the first run can be driven in-process (initialize, input, top,
//      exit_tn) exactly as tn.cc does, and the files it writes are
//      byte-identical to the ones of the command-line run of the same
//      binary (the binary is looked up in build/; when it is not there
//      the comparison is reported as skipped, not passed).
//
// The forced failure uses the block and the memory budget of the suite
// case pardiso_bicg_fallback1.dat (TN_PARDISO_SUPERLU_MB=16): SuperLU
// needs more than 16 MB for this block, so dgssv fails cleanly and the
// Bi-CG takes over. Every run is a forked child in a fresh temporary
// directory; the console sink goes to a pipe.
#include "tochnog.h"
#include "run_context.h"
#include "tn_error.h"
#include "tn_output.h"

#include <sys/wait.h>
#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dirent.h>
#include <fcntl.h>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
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

// ---- the models ------------------------------------------------------------

// A 1D bar solved with -matrix_pardiso: two steps, sequential database
// prints. SuperLU solves it; the announcement must appear once.
const char bar_dat[] =
  "echo -no\n"
  "number_of_space_dimensions 1\n"
  "materi_velocity\n"
  "materi_displacement\n"
  "materi_stress\n"
  "end_initia\n"
  "solver -matrix_pardiso\n"
  "node 1  0\n"
  "node 2  1\n"
  "element 1  -bar2 1 2\n"
  "group_type 0  -materi\n"
  "group_materi_elasti_young 0  1.\n"
  "bounda_dof 10  1 -velx\n"
  "bounda_dof 20  2 -velx\n"
  "bounda_time 20  1.\n"
  "control_timestep 0  0.5 1.\n"
  "control_print_database 0  -separate_sequential\n"
  "end_data\n";

// The suite block that forces the SuperLU failure (pardiso_bicg_fallback1).
const char fallback_dat[] =
  "echo -no\n"
  "number_of_space_dimensions 3\n"
  "materi_velocity\n"
  "materi_displacement\n"
  "materi_stress\n"
  "end_initia\n"
  "solver -matrix_pardiso\n"
  "start_define\n"
  "  x_start geometry_quadrilateral 1\n"
  "end_define\n"
  "x_start  0. 0. 0.   0. 6. 0.   0. 0. 6.   0. 6. 6.  1.e-4\n"
  "start_define\n"
  "  y_start geometry_quadrilateral 2\n"
  "end_define\n"
  "y_start  0. 0. 0.   12. 0. 0.   0. 0. 6.   12. 0. 6.  1.e-4\n"
  "start_define\n"
  "  z_start geometry_quadrilateral 3\n"
  "end_define\n"
  "z_start  0. 0. 0.   12. 0. 0.   0. 6. 0.   12. 6. 0.  1.e-4\n"
  "start_define\n"
  "  x_end geometry_quadrilateral 4\n"
  "end_define\n"
  "x_end  12. 0. 0.   12. 6. 0.   12. 0. 6.   12. 6. 6.  1.e-4\n"
  "bounda_dof  1  -x_start -velx\n"
  "bounda_time 1  0. 0. 100. 0.\n"
  "bounda_dof  2  -y_start -vely\n"
  "bounda_time 2  0. 0. 100. 0.\n"
  "bounda_dof  3  -z_start -velz\n"
  "bounda_time 3  0. 0. 100. 0.\n"
  "bounda_dof  4  -x_end -velx\n"
  "bounda_time 4  0. 0.012 100. 0.012\n"
  "group_type 0  -materi\n"
  "group_materi_elasti_young   0  1.e6\n"
  "group_materi_elasti_poisson 0  0.2\n"
  "group_materi_memory 0  -total_linear\n"
  "post_point 1  6. 3. 3.\n"
  "post_point 2  12. 6. 6.\n"
  "control_mesh_macro 0  -brick 0 25 13 13\n"
  "control_mesh_macro_parameters 0  6. 3. 3. 12. 6. 6.\n"
  "control_timestep 0  1. 1.\n"
  "target_item 1  -post_point_dof 1 -sigxx\n"
  "target_value 1  1000.0 1.e-3\n"
  "target_item 2  -post_point_dof 2 -disx\n"
  "target_value 2  0.012 1.e-8\n"
  "target_item 3  -post_point_dof 2 -disy\n"
  "target_value 3  -1.2e-3 1.e-8\n"
  "target_item 4  -post_point_dof 2 -disz\n"
  "target_value 4  -1.2e-3 1.e-8\n"
  "end_data\n";

const char announce_superlu[] =
  "Warning: -matrix_pardiso is not compiled in the GNU - solving with the "
  "SuperLU direct solver (Bi-CG if SuperLU fails)";
const char announce_bicg[] =
  "Warning: -matrix_pardiso is not compiled in the GNU - falling back to "
  "the iterative Bi-CG solver";
const char announce_fallback[] =
  "Warning: SuperLU failed for -matrix_pardiso - falling back to the "
  "iterative Bi-CG solver (for the rest of the calculation)";

// ---- the driver ------------------------------------------------------------

// Remove the plain files of a directory (no recursion) and the directory
// itself; used on the temporary directories of the runs only.
void purge_dir( const std::string &dir )
{
  DIR *d = opendir( dir.c_str() );
  if ( d ) {
    while ( const dirent *entry = readdir( d ) ) {
      const std::string name = entry->d_name;
      if ( name!="." && name!=".." )
        std::remove( ( dir+"/"+name ).c_str() );
    }
    closedir( d );
  }
  rmdir( dir.c_str() );
}

void purge_cwd()
{
  char here[512];
  if ( getcwd( here, sizeof(here) )!=NULL ) purge_dir( here );
}

// Runs one calculation as tn.cc does (initialize, data_file, empty tn.dvd,
// input, top, exit_tn) in a forked child inside a fresh temporary
// directory. Returns the exit status and the console output. When
// with_superlu_budget is set the child runs under
// TN_PARDISO_SUPERLU_MB=16 as the suite case does.
struct run_result { int status; std::string output; std::string dir; };

run_result run_in_process( const char *base, const char *dat_text,
  bool superlu_budget )
{
  char dir[] = "/tmp/p3_solver_XXXXXX";
  const char *made = mkdtemp( dir );
  if ( made==NULL ) return { 127, "mkdtemp failed", "" };

  int pipe_fds[2];
  if ( pipe(pipe_fds)!=0 ) return { 127, "pipe failed", made };
  std::fflush( stdout );
  const pid_t child = fork();
  if ( child==0 ) {
    close( pipe_fds[0] );
    if ( dup2( pipe_fds[1], STDOUT_FILENO )<0 ) _exit( 125 );
    if ( dup2( pipe_fds[1], STDERR_FILENO )<0 ) _exit( 125 );
    close( pipe_fds[1] );
    if ( chdir( made )!=0 ) _exit( 124 );
    if ( superlu_budget ) setenv( "TN_PARDISO_SUPERLU_MB", "16", 1 );

    std::string dat = std::string( base ) + ".dat";
    std::ofstream out( dat.c_str() );
    out << dat_text;
    out.close();
    if ( !out ) _exit( 123 );

    std::ofstream dvd( "tn.dvd" );
    dvd.close();
    tn::RunContext context;
    tn::RunScope scope(context);
    auto &ini = tn::current_run().init;
    initialize();
    std::strcpy( ini.data_file, dat.c_str() );
    std::strcpy( ini.data_file_base, base );
    input();
    top();
    exit_tn( -YES );
    tn_out_flush();
    std::fflush( stdout );
    purge_cwd();
    _exit( 0 );
  }
  close( pipe_fds[1] );
  std::string output;
  char bytes[4096];
  ssize_t n;
  while ( (n=read( pipe_fds[0], bytes, sizeof(bytes) ))>0 )
    output.append( bytes, static_cast<size_t>(n) );
  close( pipe_fds[0] );
  int status = 0;
  waitpid( child, &status, 0 );
  return { status, output, made };
}

// Runs the command-line binary of the build on the same input in its own
// temporary directory, which the caller purges; empty output and no
// directory when the binary is not there.
run_result run_cli( const std::string &binary, const char *base,
  const char *dat_text )
{
  if ( binary.empty() || access( binary.c_str(), X_OK )!=0 )
    return { -1, "", "" };
  char dir[] = "/tmp/p3_solver_cli_XXXXXX";
  const char *made = mkdtemp( dir );
  if ( made==NULL ) return { 127, "mkdtemp failed", "" };
  std::fflush( stdout );
  const pid_t child = fork();
  if ( child==0 ) {
    if ( chdir( made )!=0 ) _exit( 124 );
    std::ofstream out( ( std::string( base ) + ".dat" ).c_str() );
    out << dat_text;
    out.close();
    if ( !out ) _exit( 123 );
    std::string dat = std::string( base ) + ".dat";
    int nullfd = open( "/dev/null", O_RDWR );
    if ( nullfd>=0 ) {
      dup2( nullfd, 0 );
      dup2( nullfd, 1 );
      close( nullfd );
    }
    execl( binary.c_str(), binary.c_str(), dat.c_str(), static_cast<char *>(0) );
    _exit( 122 );
  }
  int status = 0;
  waitpid( child, &status, 0 );
  // the caller compares the files and removes the directory afterwards
  return { status, "", made };
}

int count( const std::string &text, const char *needle )
{
  int n = 0;
  for ( size_t at = text.find( needle ); at!=std::string::npos;
        at = text.find( needle, at+1 ) ) ++n;
  return n;
}

std::string slurp( const std::string &path )
{
  std::ifstream in( path.c_str(), std::ios::binary );
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

std::vector<std::string> listing( const std::string &dir,
  const std::string &suffix )
{
  std::vector<std::string> names;
  for ( long int i=0; i<100; i++ ) {
    std::ostringstream name;
    name << "p3_bar_" << std::setw(4) << std::setfill('0') << i << suffix;
    if ( access( ( dir+"/"+name.str() ).c_str(), R_OK )==0 )
      names.push_back( name.str() );
  }
  return names;
}

} // namespace

int main()
{
  std::string binary;
  if ( const char *env = std::getenv( "TN_BIN" ) ) {
    binary = "build/" + std::string( env );
  } else
    binary = "build/tochnog";
  // the CLI child changes directory before it execs the binary: resolve it
  // here, while the test still runs from the repository root
  if ( char *resolved = realpath( binary.c_str(), nullptr ) ) {
    binary = resolved;
    std::free( resolved );
  }

  // ---- 1 and 3: SuperLU (or the Bi-CG without SuperLU) solves the bar
  run_result bar = run_in_process( "p3_bar", bar_dat, false );
  check( WIFEXITED(bar.status) && WEXITSTATUS(bar.status)==0,
    "the in-process run of the bar ends with status 0 (status " +
    std::to_string(bar.status) + ", output: " + bar.output + ")" );
  const char *first = SUPERLU_USE ? announce_superlu : announce_bicg;
  check( count( bar.output, first )==1,
    "the -matrix_pardiso announcement appears exactly once (got " +
    std::to_string( count( bar.output, first ) ) + " times)" );
  check( count( bar.output, announce_fallback )==0,
    "no fallback is announced when the direct solver succeeds" );
  const std::vector<std::string> dbs = listing( bar.dir, ".dbs" );
  std::vector<std::string> expected;
  for ( size_t i=0; i<dbs.size(); i++ ) {
    std::ostringstream name;
    name << "p3_bar_" << std::setw(4) << std::setfill('0') << i << ".dbs";
    expected.push_back( name.str() );
  }
  check( dbs.size()>=2 && dbs==expected,
    "the sequential database files start at _0000 and are consecutive (got " +
    std::to_string( dbs.size() ) + " files)" );
  check( slurp( bar.dir+"/p3_bar.dbs" ).find( "node_dof " )!=std::string::npos,
    "the final p3_bar.dbs holds the node_dof record" );

  // ---- 3: the CLI run of the same binary writes the same files
  run_result cli = run_cli( binary, "p3_bar", bar_dat );
  if ( cli.dir.empty() ) {
    std::puts( "SKIP: no command-line binary to compare the in-process files with" );
  } else {
    bool same = WIFEXITED(cli.status) && WEXITSTATUS(cli.status)==0;
    const std::vector<std::string> cli_dbs = same ? listing( cli.dir, ".dbs" ) : std::vector<std::string>();
    same = same && cli_dbs==dbs;
    if ( same ) {
      for ( const std::string &name : dbs )
        same = same && slurp( bar.dir+"/"+name )==slurp( cli.dir+"/"+name );
      same = same && slurp( bar.dir+"/p3_bar.dbs" )==slurp( cli.dir+"/p3_bar.dbs" );
    }
    check( same, "the in-process run and the CLI run write byte-identical .dbs files (CLI status " +
      std::to_string( cli.status ) + ", " + std::to_string( cli_dbs.size() ) + " CLI files)" );
    purge_dir( cli.dir );
  }
  purge_dir( bar.dir );

  // ---- 2: forced SuperLU failure -> Bi-CG fallback announced once
  if ( SUPERLU_USE ) {
    run_result fb = run_in_process( "p3_fallback", fallback_dat, true );
    check( WIFEXITED(fb.status) && WEXITSTATUS(fb.status)==0,
      "the run with the forced SuperLU failure ends with status 0 (status " +
      std::to_string(fb.status) + ", output: " + fb.output + ")" );
    check( count( fb.output, announce_superlu )==1,
      "the -matrix_pardiso announcement appears once before the failure" );
    check( count( fb.output, announce_fallback )==1,
      "the fallback to the Bi-CG is announced exactly once (got " +
      std::to_string( count( fb.output, announce_fallback ) ) + " times)" );
    purge_dir( fb.dir );
  } else {
    std::puts( "SKIP: no SuperLU in this build; the forced fallback is not exercised" );
  }

  std::printf( "p3_solver_fallback_test: %ld passed, %ld failed\n", n_pass, n_fail );
  return n_fail==0 ? 0 : 1;
}
