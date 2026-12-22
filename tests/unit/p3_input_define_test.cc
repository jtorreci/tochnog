// P3.0 characterization of the input parser of input.cc (stage P3.0 of
// ProjectDocs/manual-developer/p3_database_plan.md, wave 3 team A): the
// define, arithmetic and conditional blocks of the data part, and the
// include file. The parser state (define_words, define_strings,
// arithmetic_words, arithmetic_values, using_if, include_reading, ...)
// moves into the run context in P3.3 ("Input and dof layout"); this test
// pins what the port must keep, through the public free API only:
//
//   1. a define word expands to its strings wherever it is read
//      (an integer record receives the defined value);
//   2. arithmetic blocks: an earlier arithmetic word can be used in a
//      later one (nested arithmetic), with plus / minus / multiply /
//      divide left to right; print_arithmetic echoes the values;
//   3. start_if ... end_if applies its records when the define is true
//      and skips them when it is false; start_if_not ... end_if_not does
//      the converse, without touching the database of a skipped block;
//   4. include reads the words of another file in place, and the main
//      input continues after its end_data;
//   5. print_define echoes the define blocks;
//   6. a define started inside a define block stops the run with its
//      message and the exit status.
//
// input() reads the data file named by data_file (as tn.cc does) and
// writes tn.log in the working directory, so every case runs in a forked
// child inside a fresh temporary directory. The child prints its checks
// to stdout (through the console sink) and exits with 1 on a failure;
// the parent adds the checks on the echoed text and the exit status.
#include "tochnog.h"
#include "run_context.h"
#include "tn_error.h"

#include <dirent.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cstdlib>
#include <cstdio>
#include <cstring>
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

// The data part under test. The initia part is the smallest the parser
// accepts; no mesh is needed since no calculation follows the input.
const char main_dat[] =
  "echo -no\n"
  "number_of_space_dimensions 2\n"
  "materi_velocity\n"
  "materi_displacement\n"
  "materi_stress\n"
  "end_initia\n"
  "print_define -yes\n"
  "print_arithmetic -yes\n"
  "start_define\n"
  "  flag true\n"
  "  extra\n"
  "end_define\n"
  "start_define\n"
  "  off false\n"
  "end_define\n"
  "start_define\n"
  "  nproc 2\n"
  "end_define\n"
  "start_arithmetic\n"
  "  dt 2\n"
  "  multiply 3\n"
  "end_arithmetic\n"
  "start_arithmetic\n"
  "  dt2 dt\n"
  "  divide 4\n"
  "  plus 0.5\n"
  "end_arithmetic\n"
  "start_arithmetic\n"
  "  dt3 dt2\n"
  "  minus dt\n"
  "  multiply -1\n"
  "  divide 2\n"
  "end_arithmetic\n"
  "control_timestep 0 dt2 dt3\n"
  "options_processors nproc\n"
  "start_if flag\n"
  "control_print 5 -node -yes\n"
  "end_if\n"
  "start_if_not flag\n"
  "control_print 6 -dof -yes\n"
  "end_if_not\n"
  "start_if off\n"
  "control_print 7 -node -yes\n"
  "end_if\n"
  "start_if_not off\n"
  "control_print 8 -dof -yes\n"
  "end_if_not\n"
  "include p3_input_case.inc\n"
  "end_data\n";

const char include_dat[] =
  "control_timestep 1 7. 7.\n"
  "end_data\n";

// Expected echoes of the parser (tn::out, default ostream formatting). Both
// are written at the end of input(), the arithmetic block before the define
// block whatever the order of the print_arithmetic / print_define records;
// every word is one line, the values of the arithmetic words as the parser
// computed them.
const char define_echo[] = "\nDefine:\nflag true extra \noff false \nnproc 2 \n\n";
const char arithmetic_echo[] = "\nArithmetic:\ndt 6\ndt2 2\ndt3 2\n\n";

// The error stop of a define started inside a define block, as pri() writes
// it: pri( "Error detected for define: ", word ) adds the ": " of the
// two-string form to a text that already ends with one.
const char nested_define_error[] =
  "\nError in data part.\n"
  "Error detected for define: : nproc\n"
  "You cannot start a define inside a define block.\n";

// Runs input() on the given data text in a child process; returns its
// exit status and collects its stdout.
struct run_result { int status; std::string output; };

// Remove the plain files of a directory (no recursion) and the directory
// itself; used on the temporary directories of the cases only.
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

run_result run_input( const char *dat_text, const char *include_text )
{
  char dir[] = "/tmp/p3_input_XXXXXX";
  const char *made = mkdtemp( dir );
  if ( made==NULL ) return { 127, "mkdtemp failed" };

  int pipe_fds[2];
  if ( pipe(pipe_fds)!=0 ) return { 127, "pipe failed" };
  std::fflush( stdout );
  std::fflush( stderr );
  const pid_t child = fork();
  if ( child==0 ) {
    close( pipe_fds[0] );
    if ( dup2( pipe_fds[1], STDOUT_FILENO )<0 ) _exit( 125 );
    if ( dup2( pipe_fds[1], STDERR_FILENO )<0 ) _exit( 125 );
    close( pipe_fds[1] );
    if ( chdir( made )!=0 ) _exit( 124 );

    FILE *f = std::fopen( "p3_input_case.dat", "w" );
    if ( !f ) _exit( 123 );
    std::fputs( dat_text, f );
    std::fclose( f );
    if ( include_text ) {
      f = std::fopen( "p3_input_case.inc", "w" );
      if ( !f ) _exit( 123 );
      std::fputs( include_text, f );
      std::fclose( f );
    }

    tn::RunContext context;
    tn::RunScope scope(context);
    auto &ini = tn::current_run().init;

    // as tn.cc: initialize(), data_file / data_file_base, empty tn.dvd
    std::remove( "tn.dvd" );
    FILE *dvd = std::fopen( "tn.dvd", "w" );
    if ( dvd ) std::fclose( dvd );
    initialize();
    std::strcpy( ini.data_file, "p3_input_case.dat" );
    std::strcpy( ini.data_file_base, "p3_input_case" );
    input();

    int fails = 0;
#define child_check( cond, text ) \
    do { if ( cond ) std::puts( "PASS: " text ); \
         else { std::puts( "FAIL: " text ); ++fails; } } while ( 0 )

    // 1. the define word expanded to its string in an integer record
    std::vector<long int> processors =
      db_get_vec_if_exists<long int>( OPTIONS_PROCESSORS, 0 );
    child_check( processors.size()==1 && processors[0]==2,
      "options_processors holds the defined value 2" );

    // 2. arithmetic: dt=6, dt2=6/4+0.5=2, dt3=(2-6)*-1/2=2
    std::vector<double> step =
      db_get_vec_if_exists<double>( CONTROL_TIMESTEP, 0 );
    child_check( step.size()==2 && step[0]==2. && step[1]==2.,
      "control_timestep 0 holds dt2 dt3 = 2 2" );

    // 3. conditionals: the start_if block applied (flag true) and the
    //    start_if_not block skipped
    child_check( db_active_index( CONTROL_PRINT, 5, VERSION_NORMAL ),
      "start_if flag applied its record (index 5)" );
    child_check( !db_active_index( CONTROL_PRINT, 6, VERSION_NORMAL ),
      "start_if_not flag skipped its record (index 6)" );
    child_check( !db_active_index( CONTROL_PRINT, 7, VERSION_NORMAL ),
      "start_if off skipped its record (index 7)" );
    child_check( db_active_index( CONTROL_PRINT, 8, VERSION_NORMAL ),
      "start_if_not off applied its record (index 8)" );

    // 4. include: the record of the included file, then the main end_data
    std::vector<double> included =
      db_get_vec_if_exists<double>( CONTROL_TIMESTEP, 1 );
    child_check( included.size()==2 && included[0]==7. && included[1]==7.,
      "the include file stored control_timestep 1 = 7 7" );

    tn_out_flush();
    std::fflush( stdout );
    purge_cwd();
    _exit( fails ? 1 : 0 );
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
  // an error stop (exit) leaves the files of the case: remove them too
  purge_dir( made );
  return { status, output };
}

} // namespace

int main()
{
  // ---- normal case: every block applied, run completes with status 0
  run_result good = run_input( main_dat, include_dat );
  check( WIFEXITED(good.status) && WEXITSTATUS(good.status)==0,
    "the input of the define/arithmetic/conditional case is accepted" );
  check( good.output.find( "FAIL" )==std::string::npos,
    "no child check failed (output: " + good.output + ")" );
  check( good.output.find( "PASS: options_processors holds" )!=std::string::npos,
    "the define word expanded in an integer record" );
  check( good.output.find( "PASS: control_timestep 0 holds" )!=std::string::npos,
    "the arithmetic words resolved to 2 2" );
  check( good.output.find( "PASS: start_if flag applied" )!=std::string::npos,
    "start_if applied its block" );
  check( good.output.find( "PASS: start_if_not flag skipped" )!=std::string::npos,
    "start_if_not skipped its true block" );
  check( good.output.find( "PASS: start_if off skipped" )!=std::string::npos,
    "start_if skipped its false block" );
  check( good.output.find( "PASS: start_if_not off applied" )!=std::string::npos,
    "start_if_not applied its false block" );
  check( good.output.find( "PASS: the include file stored" )!=std::string::npos,
    "the include file stored its record" );
  const size_t define_at = good.output.find( define_echo );
  const size_t arithmetic_at = good.output.find( arithmetic_echo );
  check( define_at!=std::string::npos,
    "print_define echoed the define blocks (got: " + good.output + ")" );
  check( arithmetic_at!=std::string::npos,
    "print_arithmetic echoed dt 6, dt2 2, dt3 2 (got: " + good.output + ")" );
  check( arithmetic_at<define_at,
    "the arithmetic echo precedes the define echo (got: " + good.output + ")" );

  // ---- error case: a define started inside a define block
  std::string bad = main_dat;
  const std::string marker = "  nproc 2\nend_define\n";
  const size_t at = bad.find( marker );
  check( at!=std::string::npos, "the error case is built from the main input" );
  if ( at!=std::string::npos ) {
    bad.replace( at, marker.length(), "  nproc 2\n  start_define\nend_define\n" );
    run_result fail_case = run_input( bad.c_str(), include_dat );
    check( WIFEXITED(fail_case.status) && WEXITSTATUS(fail_case.status)==1,
      "a define inside a define block exits with status 1" );
    check( fail_case.output.find( "You cannot start a define inside a define block.\n" )
        !=std::string::npos,
      "the nested define error message is printed" );
    check( fail_case.output.find( "Error detected for define: : nproc\n" )!=std::string::npos,
      "the nested define error names the define (got: " + fail_case.output + ")" );
    check( fail_case.output.find( nested_define_error )!=std::string::npos,
      "the nested define error is written in order, from 'Error in data part' (got: "
      + fail_case.output + ")" );
  }

  std::printf( "p3_input_define_test: %ld passed, %ld failed\n", n_pass, n_fail );
  return n_fail==0 ? 0 : 1;
}
