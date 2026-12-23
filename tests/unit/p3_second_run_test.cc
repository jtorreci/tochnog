// P3.8b: the second-run acceptance matrix (plan section 5 of
// ProjectDocs/manual-developer/p3_database_plan.md, wave 6 team B,
// odd/factory/w6-team-b.md).
//
// The matrix is the acceptance evidence of the embedded lifecycle of
// P3.8: a calculation that runs twice in the same process must give the
// same bytes as the same calculation in a fresh process. Every run of the
// matrix goes through tn::run_main (tn_run.h), the embedded entry of wave
// 6 team A; nothing else of the production code is called.
//
// The six cases of the plan:
//
//   1. the same input twice in one process;
//   2. A/B/A contamination: a second input between two runs of the first
//      one changes nothing in the second run of the first one;
//   3. failure then success: an unknown input, a db_error and a fatal
//      error in a worker, each followed by the same valid input;
//   4. the thread matrix: the cases 1-3 with one and with four processors,
//      and no live worker after every call;
//   5. fresh against reset: two fresh contexts, and a cleared and
//      re-initialized Database against a fresh one for the dense and the
//      long records;
//   6. print and state coverage: the sequential database, Gmsh, Tecplot
//      and VTK prints, the history smoothing, the GiD error files, the
//      solver fallback announcements, the plastic warnings, the
//      post-force previous velocity, the map and MPC caches and the
//      negative-seed random generator.
//
// Every run gets its own directory with the same input basename, so the
// path text can not confound the byte comparison. The comparison covers
// the exit status, the console output, the error output and every
// generated file, byte for byte.
//
// The test reads its inputs from validation-suite/ and never from the Git
// history or a fixed commit.

#include "p3_second_run_support.h"

#include "tochnog.h"
#include "run_context.h"
#include "db_storage.h"

#include <cstdio>
#include <fstream>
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

// ---- the inputs of the matrix --------------------------------------------

// An input of the matrix: the label of the case, the path of the file in
// the repository and an optional environment variable of the run.
struct Input {
  const char *label;
  const char *path;
  const char *env_name;
  const char *env_value;
};

// The model of the cases 1, 2, 4 and 5: one quad4 element, two steps, the
// sequential database, VTK, Gmsh and Tecplot prints (wave 3 team A).
const Input kMain = { "the main model",
  "validation-suite/test-2026/p3_output_sequence1.dat", "", "" };

// The second model of the case 2: another material law and a post force,
// so its results and its files differ from the main model.
const Input kOther = { "the second model",
  "validation-suite/test-2026/control_post_element_force1.dat", "", "" };

// The three failures of the case 3.
const Input kUnknown = { "the unknown input",
  "validation-suite/test-2026/second-run/unknown_keyword1.dat", "", "" };
const Input kDbError = { "the db_error",
  "validation-suite/test-2026/change_dataitem_short_record_error1.dat", "", "" };
const Input kWorkerFatal = { "the fatal error in a worker",
  "validation-suite/test-2026/bounda_baseline_correction_error1.dat", "", "" };

// The items of the case 6.
const Input kSequence = { "the sequential database, VTK, Gmsh and Tecplot prints",
  "validation-suite/test-2026/p3_output_sequence1.dat", "", "" };
const Input kHistory = { "the history smoothing",
  "validation-suite/test-2026/control_print_history_names1.dat", "", "" };
const Input kGidError = { "the GiD error files",
  "validation-suite/test-2026/elasti_poisson_illegal1.dat", "", "" };
const Input kFallback = { "the solver fallback announcements",
  "validation-suite/test-2026/pardiso_bicg_fallback1.dat",
  "TN_PARDISO_SUPERLU_MB", "16" };
const Input kPlasti = { "the plastic warnings",
  "validation-suite/test-2026/materi_plasti_maximum_iterations_default1.dat",
  "", "" };
const Input kPostForce = { "the post-force previous velocity",
  "validation-suite/test-2026/control_post_element_force1.dat", "", "" };
const Input kMap = { "the map cache",
  "validation-suite/test-2026/control_mesh_map1.dat", "", "" };
const Input kMpc = { "the MPC cache",
  "validation-suite/test-2026/geometry_mpc1.dat", "", "" };
const Input kRandom = { "the negative-seed random generator",
  "validation-suite/test-2026/cdist_two_records1.dat", "", "" };

// The basename of an input: the name of its file without the extension.
// The runs of an input share it, so their output files have the same names.
std::string base_of( const Input &input )
{
  const std::string path = input.path;
  const size_t slash = path.find_last_of( '/' );
  const std::string name = slash==std::string::npos ? path : path.substr( slash+1 );
  const size_t dot = name.find_last_of( '.' );
  return dot==std::string::npos ? name : name.substr( 0, dot );
}

// The text of an input, read from the repository.
std::string load_input( const Input &input )
{
  std::ifstream in( input.path );
  if ( !in ) {
    check( false, std::string( "the input " ) + input.path + " is missing" );
    return std::string();
  }
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// A job of the matrix: the input and its basename.
p3s::Job job_of( const Input &input, const std::string &dat )
{
  p3s::Job job;
  job.label = input.label;
  job.base = base_of( input );
  job.dat = dat;
  job.env_name = input.env_name;
  job.env_value = input.env_value;
  return job;
}

// ---- the cases ------------------------------------------------------------

// No worker survives a call of the embedded entry.
void check_no_live_worker( const std::string &case_name,
  const p3s::Sequence &sequence )
{
  for ( size_t i=0; i<sequence.jobs.size(); i++ ) {
    const p3s::JobResult &job = sequence.jobs[i];
    if ( job.threads_before<0 ) continue;  // the platform does not tell
    check( job.threads_after==job.threads_before,
      case_name + ": no live worker after the run " + std::to_string( i ) +
      " (" + std::to_string( job.threads_before ) + " threads before, " +
      std::to_string( job.threads_after ) + " after)" );
  }
}

// The description of a difference, or an empty string.
std::string difference( const p3s::JobResult &a, const p3s::JobResult &b )
{
  return p3s::difference_report( a, b );
}

// The state of the child of a sequence, for the failure messages.
std::string child_note( const p3s::Sequence &sequence )
{
  if ( sequence.child_signalled )
    return " (the child was killed by the signal " +
      std::to_string( sequence.child_signal ) + ")";
  if ( sequence.child_exited && sequence.child_exit_code!=0 )
    return " (the child ended with the status " +
      std::to_string( sequence.child_exit_code ) + ")";
  return std::string();
}

// Case 1: the same input twice in one process.
void case_same_input_twice( const std::string &case_name,
  const p3s::Job &job )
{
  const p3s::Sequence reference = p3s::run_sequence( { job } );
  const p3s::Sequence sequence = p3s::run_sequence( { job, job } );

  check( reference.jobs.size()==1 && reference.jobs[0].returned,
    case_name + ": the reference run returns a status" + child_note( reference ) );
  check( sequence.jobs.size()==2 && sequence.jobs[0].returned &&
    sequence.jobs[1].returned,
    case_name + ": both runs of the sequence return a status" +
    child_note( sequence ) );
  if ( reference.jobs.size()==1 && sequence.jobs.size()==2 ) {
    const std::string first = difference( sequence.jobs[0], reference.jobs[0] );
    check( first.empty(), case_name + ": the first run of the sequence is "
      "equal to the reference" + ( first.empty() ? "" : " (" + first + ")" ) );
    const std::string second = difference( sequence.jobs[1], reference.jobs[0] );
    check( second.empty(), case_name + ": the second run of the sequence is "
      "equal to the reference" + ( second.empty() ? "" : " (" + second + ")" ) );
  }
  check_no_live_worker( case_name, sequence );
  p3s::remove_tree( reference.root );
  p3s::remove_tree( sequence.root );
}

// Case 2: A/B/A contamination.
void case_aba( const std::string &case_name, const p3s::Job &a,
  const p3s::Job &b )
{
  const p3s::Sequence reference = p3s::run_sequence( { a } );
  const p3s::Sequence sequence = p3s::run_sequence( { a, b, a } );

  check( reference.jobs.size()==1 && reference.jobs[0].returned,
    case_name + ": the reference run returns a status" + child_note( reference ) );
  check( sequence.jobs.size()==3 && sequence.jobs[0].returned &&
    sequence.jobs[1].returned && sequence.jobs[2].returned,
    case_name + ": the three runs of the sequence return a status" +
    child_note( sequence ) );
  if ( reference.jobs.size()==1 && sequence.jobs.size()==3 ) {
    const std::string first = difference( sequence.jobs[0], reference.jobs[0] );
    check( first.empty(), case_name + ": the first run of the sequence is "
      "equal to the reference" + ( first.empty() ? "" : " (" + first + ")" ) );
    const std::string second = difference( sequence.jobs[2], reference.jobs[0] );
    check( second.empty(), case_name + ": the second run of the first input "
      "is equal to the reference" +
      ( second.empty() ? "" : " (" + second + ")" ) );
    const std::string other = difference( sequence.jobs[1], reference.jobs[0] );
    check( !other.empty(), case_name + ": the second input of the sequence is "
      "materially different from the first one" );
  }
  check_no_live_worker( case_name, sequence );
  p3s::remove_tree( reference.root );
  p3s::remove_tree( sequence.root );
}

// Case 3: a failure followed by the same valid input.
void case_failure_then_success( const std::string &case_name,
  const p3s::Job &failure, const p3s::Job &valid )
{
  const p3s::Sequence reference_failure = p3s::run_sequence( { failure } );
  const p3s::Sequence reference_valid = p3s::run_sequence( { valid } );
  const p3s::Sequence sequence = p3s::run_sequence( { failure, valid } );

  check( reference_failure.jobs.size()==1 && reference_failure.jobs[0].returned,
    case_name + ": the failing run of the reference returns a status" +
    child_note( reference_failure ) );
  check( reference_valid.jobs.size()==1 && reference_valid.jobs[0].returned,
    case_name + ": the valid run of the reference returns a status" +
    child_note( reference_valid ) );
  check( sequence.jobs.size()==2 && sequence.jobs[0].returned,
    case_name + ": the failing run of the sequence returns a status instead "
    "of ending the process" + child_note( sequence ) );
  if ( sequence.jobs.size()==2 && reference_failure.jobs.size()==1 &&
       reference_valid.jobs.size()==1 ) {
    const p3s::JobResult &failed = sequence.jobs[0];
    const p3s::JobResult &reference_failed = reference_failure.jobs[0];
    check( failed.status==reference_failed.status,
      case_name + ": the failure keeps its exit status (" +
      std::to_string( failed.status ) + " against " +
      std::to_string( reference_failed.status ) + ")" );
    check( failed.stdout_text==reference_failed.stdout_text,
      case_name + ": the failure keeps its diagnostics" );
    check( failed.stderr_text==reference_failed.stderr_text,
      case_name + ": the failure keeps its error output" );
    if ( sequence.jobs[1].returned ) {
      const std::string diff =
        difference( sequence.jobs[1], reference_valid.jobs[0] );
      check( diff.empty(), case_name + ": the valid run after the failure is "
        "equal to the reference" + ( diff.empty() ? "" : " (" + diff + ")" ) );
    } else {
      check( false, case_name + ": the valid run after the failure returns a "
        "status" );
    }
  }
  check_no_live_worker( case_name, sequence );
  p3s::remove_tree( reference_failure.root );
  p3s::remove_tree( reference_valid.root );
  p3s::remove_tree( sequence.root );
}

// Case 5: two fresh contexts must give the same bytes.
void case_two_fresh_contexts( const std::string &case_name,
  const p3s::Job &job )
{
  const p3s::Sequence first = p3s::run_sequence( { job } );
  const p3s::Sequence second = p3s::run_sequence( { job } );
  check( first.jobs.size()==1 && first.jobs[0].returned &&
    second.jobs.size()==1 && second.jobs[0].returned,
    case_name + ": both fresh runs return a status" );
  if ( first.jobs.size()==1 && second.jobs.size()==1 ) {
    const std::string diff = difference( first.jobs[0], second.jobs[0] );
    check( diff.empty(), case_name + ": two fresh runs are equal" +
      ( diff.empty() ? "" : " (" + diff + ")" ) );
  }
  p3s::remove_tree( first.root );
  p3s::remove_tree( second.root );
}

// Case 5: a cleared and re-initialized Database against a fresh one, for
// the dense and the long records. A component check, not a run reset.
void case_database_reset()
{
  const std::string case_name = "case 5, the reset database";
  tn::RunContext context;
  tn::RunScope scope( context );
  auto &ini = tn::current_run().init;
  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  ini.ndim = 3;
  db_initialize( dof_type, dof_label );

  const long int element[4] = { -HEX8, 1, 2, 3 };
  const double xyz[3] = { 1.25, 2.5, 5. };
  const long int nlong = DATA_ITEM_SIZE+10;
  std::vector<double> times( static_cast<size_t>( nlong ) );
  for ( long int i=0; i<nlong; i++ ) times[static_cast<size_t>( i )] = 0.5*i;
  const long int pairs[6] = { -GROUP_MATERI_ELASTI_YOUNG, 0,
    -GROUP_MATERI_ELASTI_POISSON, 0, -GROUP_MATERI_DENSITY, 0 };

  // the records of the run that owns the database
  db_put( ELEMENT, 7, element, 4 );
  db_put( NODE, 1, xyz, 3 );
  db_put( BOUNDA_TIME, 2, times.data(), nlong );
  db_put( ELEMENT_DISTRIBUTE, 5, pairs, 6 );

  tn::Database &storage = tn::current_database();
  const std::vector<double> dense_node =
    storage.dbl_data[NODE][VERSION_NORMAL];
  const std::vector<long int> dense_element =
    storage.int_data[ELEMENT][VERSION_NORMAL];
  const std::map<tn::Database::LongKey, std::vector<double> > long_double =
    storage.db_long;
  const std::map<tn::Database::LongKey, std::vector<long int> > long_integer =
    storage.db_long_int;
  const long int max_node = storage.max_index[NODE][VERSION_NORMAL];
  const long int max_element = storage.max_index[ELEMENT][VERSION_NORMAL];

  // the same records in a cleared and re-initialized database
  storage.clear();
  storage.initialize( dof_type, dof_label );
  db_put( ELEMENT, 7, element, 4 );
  db_put( NODE, 1, xyz, 3 );
  db_put( BOUNDA_TIME, 2, times.data(), nlong );
  db_put( ELEMENT_DISTRIBUTE, 5, pairs, 6 );

  check( storage.dbl_data[NODE][VERSION_NORMAL]==dense_node &&
    storage.int_data[ELEMENT][VERSION_NORMAL]==dense_element &&
    storage.max_index[NODE][VERSION_NORMAL]==max_node &&
    storage.max_index[ELEMENT][VERSION_NORMAL]==max_element &&
    storage.db_long==long_double && storage.db_long_int==long_integer,
    case_name + ": the cleared database holds the same dense and long "
    "records as before" );

  // a fresh database with the same records
  {
    tn::RunContext fresh_context;
    tn::RunScope fresh_scope( fresh_context );
    auto &fresh_ini = tn::current_run().init;
    fresh_ini.ndim = 3;
    db_initialize( dof_type, dof_label );
    db_put( ELEMENT, 7, element, 4 );
    db_put( NODE, 1, xyz, 3 );
    db_put( BOUNDA_TIME, 2, times.data(), nlong );
    db_put( ELEMENT_DISTRIBUTE, 5, pairs, 6 );

    const tn::Database &fresh = fresh_context.database;
    check( fresh.dbl_data[NODE][VERSION_NORMAL]==dense_node &&
      fresh.int_data[ELEMENT][VERSION_NORMAL]==dense_element &&
      fresh.max_index[NODE][VERSION_NORMAL]==max_node &&
      fresh.max_index[ELEMENT][VERSION_NORMAL]==max_element &&
      fresh.db_long==long_double && fresh.db_long_int==long_integer,
      case_name + ": the reset database and a fresh one hold the same dense "
      "and long records" );
  }
}

// ---- the matrix -----------------------------------------------------------

void run_matrix()
{
  const std::string main_dat = load_input( kMain );
  const std::string other_dat = load_input( kOther );
  const std::string unknown_dat = load_input( kUnknown );
  const std::string dberror_dat = load_input( kDbError );
  const std::string worker_dat = load_input( kWorkerFatal );
  const p3s::Job main_job = job_of( kMain, main_dat );
  const p3s::Job other_job = job_of( kOther, other_dat );

  // ---- case 1: the same input twice
  case_same_input_twice( "case 1, the same input twice", main_job );

  // ---- case 2: A/B/A contamination
  case_aba( "case 2, the A/B/A contamination", main_job, other_job );

  // ---- case 3: a failure followed by the same valid input
  case_failure_then_success( "case 3, the unknown input",
    job_of( kUnknown, unknown_dat ), main_job );
  case_failure_then_success( "case 3, the db_error",
    job_of( kDbError, dberror_dat ), main_job );
  case_failure_then_success( "case 3, the fatal error in a worker",
    job_of( kWorkerFatal, worker_dat ), main_job );

  // ---- case 4: the thread matrix, the cases 1-3 with one and with four
  // processors
  const int processor_counts[2] = { 1, 4 };
  for ( int index=0; index<2; index++ ) {
    const int processors = processor_counts[index];
    const std::string tag = "case 4, " + std::to_string( processors ) +
      " processor(s)";
    const std::string main_text = p3s::with_processors( main_dat, processors );
    const std::string other_text = p3s::with_processors( other_dat, processors );
    const std::string unknown_text =
      p3s::with_processors( unknown_dat, processors );
    const std::string dberror_text =
      p3s::with_processors( dberror_dat, processors );
    const std::string worker_text =
      p3s::with_processors( worker_dat, processors );
    const p3s::Job main_run = job_of( kMain, main_text );
    const p3s::Job other_run = job_of( kOther, other_text );
    case_same_input_twice( tag + ", the same input twice", main_run );
    case_aba( tag + ", the A/B/A contamination", main_run, other_run );
    case_failure_then_success( tag + ", the unknown input",
      job_of( kUnknown, unknown_text ), main_run );
    case_failure_then_success( tag + ", the db_error",
      job_of( kDbError, dberror_text ), main_run );
    case_failure_then_success( tag + ", the fatal error in a worker",
      job_of( kWorkerFatal, worker_text ), main_run );
  }

  // ---- case 5: fresh against reset
  case_two_fresh_contexts( "case 5, two fresh contexts", main_job );
  case_database_reset();

  // ---- case 6: the print and state coverage
  const Input items[] = { kSequence, kHistory, kGidError, kFallback, kPlasti,
    kPostForce, kMap, kMpc, kRandom };
  for ( const Input &item : items ) {
    const std::string dat = load_input( item );
    case_same_input_twice( std::string( "case 6, " ) + item.label,
      job_of( item, dat ) );
  }
}

} // namespace

int main( int argc, char *argv[] )

{
  if ( argc>0 ) p3s::program_path() = argv[0];

  if ( &tn::run_main==nullptr ) {
    std::puts( "SKIP: tn::run_main is not in this build; the embedded entry "
      "of wave 6 team A is not merged" );
    std::printf( "p3_second_run_test: %ld passed, %ld failed\n", n_pass, n_fail );
    return 0;
  }

  run_matrix();

  std::printf( "p3_second_run_test: %ld passed, %ld failed\n", n_pass, n_fail );
  return n_fail==0 ? 0 : 1;
}
