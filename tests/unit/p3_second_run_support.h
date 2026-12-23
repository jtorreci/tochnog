// Support code of the P3.8b second-run acceptance matrix (plan section 5
// of ProjectDocs/manual-developer/p3_database_plan.md, wave 6 team B,
// odd/factory/w6-team-b.md).
//
// The matrix runs a calculation through tn::run_main (tn_run.h), the
// embedded entry of wave 6 team A, and compares the result of a run in a
// fresh process with the result of the same run in a process that already
// ran other calculations.
//
// Every run gets its own directory under a fresh temporary root and the
// same input basename, so the path text can not confound the byte
// comparison. The console output of a run is captured in two files inside
// its own directory; the files the run writes are compared byte for byte.
//
// The header only depends on tn_run.h and the C library: it can be
// compiled and linked without the production objects.

#ifndef P3_SECOND_RUN_SUPPORT_H
#define P3_SECOND_RUN_SUPPORT_H

#include "tn_run.h"

#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <dirent.h>
#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace tn {

// The embedded entry of wave 6 team A. The weak attribute lets this test
// link in a build without tn_run.cc (the team A unit is not merged yet):
// the address of the entry is then null and the test skips every case
// instead of failing. With tn_run.cc in the build the weak reference binds
// to the strong definition.
int run_main( int argc, char* argv[] ) __attribute__((weak));

} // namespace tn

namespace p3s {

// The console capture files inside a run directory.
inline constexpr const char *kStdoutFile = "stdout.txt";
inline constexpr const char *kStderrFile = "stderr.txt";

// The program path handed to tn::run_main as argv[0].
inline std::string &program_path()
{
  static std::string path = "tochnog";
  return path;
}

// One calculation of the matrix.
struct Job {
  std::string label;     // the name of the case, for the reports
  std::string base;      // the basename of the input, e.g. "case_a"
  std::string dat;       // the text of the input
  std::string env_name;  // an optional environment variable of the run
  std::string env_value;
};

// The result of one job of a sequence.
struct JobResult {
  std::string label;
  std::string base;
  std::string dir;        // the directory of the run
  int status = -1;        // the status tn::run_main returned
  bool returned = false;  // false when the run did not return a status
  int threads_before = -1;
  int threads_after = -1;
  std::string stdout_text;
  std::string stderr_text;
};

// The result of a whole sequence: the runs and the state of the child that
// ran them.
struct Sequence {
  std::vector<JobResult> jobs;
  std::string root;
  bool child_exited = false;
  int child_exit_code = -1;
  bool child_signalled = false;
  int child_signal = 0;
  int child_status = 0;
};

// The number of threads of this process, or -1 when the platform does not
// tell (the check of the live workers of plan section 5, case 4).
inline int thread_count()
{
  DIR *d = opendir( "/proc/self/task" );
  if ( d==NULL ) return -1;
  int count = 0;
  while ( readdir( d )!=NULL ) count++;
  closedir( d );
  return count-2;  // "." and ".."
}

// A thread that has been joined can still be listed in /proc/self/task for
// a short window: the kernel wakes the joiner before it removes the task
// entry (wave 6 team A, finding F8). The count is therefore read again
// until it returns to the value before the run, so a live worker thread is
// still reported and a vanishing one is not.
inline int settled_thread_count( int expected )
{
  if ( expected<0 ) return thread_count();
  for ( int attempt=0; attempt<20; attempt++ ) {
    const int count = thread_count();
    if ( count==expected ) return count;
    usleep( 5000 );  // 5 ms
  }
  return thread_count();
}

inline std::string make_temp_root()
{
  char tmpl[] = "/tmp/p3_second_XXXXXX";
  const char *made = mkdtemp( tmpl );
  if ( made==NULL ) return std::string();
  return std::string( made );
}

inline void remove_tree( const std::string &dir )
{
  DIR *d = opendir( dir.c_str() );
  if ( d ) {
    while ( const dirent *entry = readdir( d ) ) {
      const std::string name = entry->d_name;
      if ( name=="." || name==".." ) continue;
      const std::string path = dir+"/"+name;
      struct stat info;
      if ( lstat( path.c_str(), &info )==0 && S_ISDIR( info.st_mode ) )
        remove_tree( path );
      else
        std::remove( path.c_str() );
    }
    closedir( d );
  }
  rmdir( dir.c_str() );
}

inline std::string read_file( const std::string &path )
{
  std::ifstream in( path.c_str(), std::ios::binary );
  if ( !in ) return std::string();
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// The files a run wrote in its directory: every regular file except the
// input of the harness and the two console captures.
inline std::vector<std::string> generated_files( const std::string &dir,
  const std::string &base )
{
  std::vector<std::string> names;
  DIR *d = opendir( dir.c_str() );
  if ( d==NULL ) return names;
  while ( const dirent *entry = readdir( d ) ) {
    const std::string name = entry->d_name;
    if ( name=="." || name==".." ) continue;
    if ( name==kStdoutFile || name==kStderrFile ) continue;
    if ( name==base+".dat" ) continue;
    struct stat info;
    const std::string path = dir+"/"+name;
    if ( stat( path.c_str(), &info )!=0 ) continue;
    if ( !S_ISREG( info.st_mode ) ) continue;
    names.push_back( name );
  }
  closedir( d );
  std::sort( names.begin(), names.end() );
  return names;
}

// The offset of the first byte in which two texts differ, or -1 when they
// are equal.
inline long long first_difference( const std::string &a, const std::string &b )
{
  const size_t same = std::min( a.size(), b.size() );
  for ( size_t i=0; i<same; i++ )
    if ( a[i]!=b[i] ) return static_cast<long long>( i );
  if ( a.size()!=b.size() ) return static_cast<long long>( same );
  return -1;
}

// The console lines the frozen-output gate strips before it compares the
// output of two runs (scripts/output_baseline.sh, filter_stdout): the
// executable path of the banner and the whole-seconds CPU time
// (Time::CPUtime() reports elapsed seconds, so its value changes from run
// to run of the same binary). The matrix mirrors that filter so the byte
// comparison is deterministic; every other console byte stays part of the
// comparison, as in the sibling lifecycle test of wave 6 team A.
inline std::string filter_stdout( const std::string &text )
{
  std::string out;
  out.reserve( text.size() );
  size_t start = 0;
  while ( start<text.size() ) {
    const size_t nl = text.find( '\n', start );
    const size_t end = nl==std::string::npos ? text.size() : nl;
    const std::string line = text.substr( start, end-start );
    const bool run_dependent =
      line.rfind( "Tochnog GNU executable: ", 0 )==0 ||
      line.rfind( "CPU time: ", 0 )==0;
    if ( !run_dependent ) out += line;
    if ( nl==std::string::npos ) break;
    if ( !run_dependent ) out += '\n';
    start = nl+1;
  }
  return out;
}

// The run-dependent content the frozen-output gate replaces inside written
// files (scripts/output_baseline.sh, normalize_text): the whole-seconds
// CPU time, the wall-clock start and the build version of a .dbs, and the
// date/time header of a .frd. Every other byte of the file stays part of
// the comparison.
inline std::string normalize_text( const std::string &name,
  const std::string &content )
{
  const bool is_dbs = name.size()>=4 &&
    name.compare( name.size()-4, 4, ".dbs" )==0;
  const bool is_frd = name.size()>=4 &&
    name.compare( name.size()-4, 4, ".frd" )==0;
  if ( !is_dbs && !is_frd ) return content;

  std::string out;
  out.reserve( content.size() );
  size_t start = 0;
  while ( start<content.size() ) {
    const size_t nl = content.find( '\n', start );
    const size_t end = nl==std::string::npos ? content.size() : nl;
    std::string line = content.substr( start, end-start );
    if ( is_dbs ) {
      size_t q = 0;
      while ( q<line.size() && line[q]!=' ' && line[q]!='\t' ) q++;
      const std::string token = line.substr( 0, q );
      if ( token=="time_at_start" || token=="time_calculation" ||
           token=="tochnog_version" )
        line = token + " <run-dependent>";
    } else {  // .frd
      size_t p = 0;
      while ( p<line.size() && line[p]==' ' ) p++;
      if ( ( line.compare( p, 6, "1UDATE" )==0 ||
             line.compare( p, 6, "1UTIME" )==0 ) &&
           p+6<line.size() && line[p+6]==' ' )
        line = line.substr( 0, p+6 ) + " <run-dependent>";
    }
    out += line;
    if ( nl==std::string::npos ) break;
    out += '\n';
    start = nl+1;
  }
  return out;
}

// The first differing byte of two files after the run-dependent content is
// normalized, or -1 when they are equal.
inline long long compare_normalized_files( const std::string &pa,
  const std::string &pb, const std::string &name )
{
  return first_difference( normalize_text( name, read_file( pa ) ),
    normalize_text( name, read_file( pb ) ) );
}

// The description of the first difference between two runs: the exit
// status, the console output and every generated file. Empty when the two
// runs are equal.
inline std::string difference_report( const JobResult &a, const JobResult &b )
{
  if ( a.returned!=b.returned ) {
    return std::string( "the run returned a status in one sequence and not "
      "in the other" );
  }
  if ( a.status!=b.status ) {
    std::ostringstream ss;
    ss << "the exit status differs (" << a.status << " against " << b.status
       << ")";
    return ss.str();
  }
  {
    const std::string af = filter_stdout( a.stdout_text );
    const std::string bf = filter_stdout( b.stdout_text );
    const long long at = first_difference( af, bf );
    if ( at>=0 ) {
      std::ostringstream ss;
      ss << "the console output differs, first difference at offset " << at
         << " (" << af.size() << " against " << bf.size() << " bytes)";
      return ss.str();
    }
  }
  {
    const long long at = first_difference( a.stderr_text, b.stderr_text );
    if ( at>=0 ) {
      std::ostringstream ss;
      ss << "the error output differs, first difference at offset " << at
         << " (" << a.stderr_text.size() << " against " << b.stderr_text.size()
         << " bytes)";
      return ss.str();
    }
  }
  const std::vector<std::string> fa = generated_files( a.dir, a.base );
  const std::vector<std::string> fb = generated_files( b.dir, b.base );
  if ( fa!=fb ) {
    std::ostringstream ss;
    ss << "the generated files differ (";
    bool first = true;
    for ( const std::string &name : fa ) {
      if ( std::find( fb.begin(), fb.end(), name )!=fb.end() ) continue;
      if ( !first ) ss << ", ";
      ss << "only in the first run: " << name;
      first = false;
    }
    for ( const std::string &name : fb ) {
      if ( std::find( fa.begin(), fa.end(), name )!=fa.end() ) continue;
      if ( !first ) ss << ", ";
      ss << "only in the second run: " << name;
      first = false;
    }
    ss << ")";
    return ss.str();
  }
  for ( const std::string &name : fa ) {
    const long long at = compare_normalized_files( a.dir+"/"+name,
      b.dir+"/"+name, name );
    if ( at>=0 ) {
      std::ostringstream ss;
      ss << "the file " << name << " differs, first difference at offset " << at;
      return ss.str();
    }
  }
  return std::string();
}

// Runs the jobs in one forked child, each in its own directory under a
// fresh temporary root. The child calls tn::run_main once per job and
// reports the status and the thread count of the process after every run.
// A run that ends the process stops the sequence: the remaining jobs are
// not run and the results of the jobs after it stay empty.
inline Sequence run_sequence( const std::vector<Job> &jobs )
{
  Sequence sequence;
  sequence.root = make_temp_root();
  if ( sequence.root.empty() ) return sequence;

  std::vector<std::string> dirs;
  for ( size_t i=0; i<jobs.size(); i++ ) {
    std::ostringstream name;
    name << sequence.root << "/run" << i;
    dirs.push_back( name.str() );
    if ( mkdir( dirs.back().c_str(), 0755 )!=0 ) return sequence;
  }

  int pipe_fds[2] = { -1, -1 };
  if ( pipe( pipe_fds )!=0 ) return sequence;

  std::cout.flush();
  std::fflush( stdout );
  const pid_t child = fork();
  if ( child==0 ) {
    close( pipe_fds[0] );
    alarm( 100 );  // a run that hangs must fail the test, not the gate
    for ( size_t i=0; i<jobs.size(); i++ ) {
      const Job &job = jobs[i];
      if ( chdir( dirs[i].c_str() )!=0 ) _exit( 124 );
      const std::string dat_name = job.base+".dat";
      {
        std::ofstream out( dat_name.c_str() );
        out << job.dat;
        out.close();
        if ( !out ) _exit( 123 );
      }
      const int out_fd = open( kStdoutFile, O_WRONLY|O_CREAT|O_TRUNC, 0644 );
      const int err_fd = open( kStderrFile, O_WRONLY|O_CREAT|O_TRUNC, 0644 );
      if ( out_fd<0 || err_fd<0 ) _exit( 122 );
      const int saved_out = dup( STDOUT_FILENO );
      const int saved_err = dup( STDERR_FILENO );
      if ( saved_out<0 || saved_err<0 ) _exit( 121 );
      if ( dup2( out_fd, STDOUT_FILENO )<0 ||
           dup2( err_fd, STDERR_FILENO )<0 ) _exit( 120 );
      close( out_fd );
      close( err_fd );
      if ( !job.env_name.empty() )
        setenv( job.env_name.c_str(), job.env_value.c_str(), 1 );

      const int threads_before = thread_count();
      char *argv[3];
      argv[0] = const_cast<char*>( program_path().c_str() );
      argv[1] = const_cast<char*>( dat_name.c_str() );
      argv[2] = nullptr;
      const int status = tn::run_main( 2, argv );

      std::cout.flush();
      std::fflush( nullptr );
      dup2( saved_out, STDOUT_FILENO );
      dup2( saved_err, STDERR_FILENO );
      close( saved_out );
      close( saved_err );
      if ( !job.env_name.empty() ) unsetenv( job.env_name.c_str() );
      const int threads_after = settled_thread_count( threads_before );

      std::ostringstream line;
      line << i << " " << status << " " << threads_before << " "
           << threads_after << "\n";
      const std::string text = line.str();
      if ( write( pipe_fds[1], text.c_str(), text.size() )<0 ) break;
    }
    close( pipe_fds[1] );
    _exit( 0 );
  }

  close( pipe_fds[1] );
  std::string report;
  char bytes[512];
  ssize_t n;
  while ( (n=read( pipe_fds[0], bytes, sizeof(bytes) ))>0 )
    report.append( bytes, static_cast<size_t>( n ) );
  close( pipe_fds[0] );
  sequence.child_status = 0;
  waitpid( child, &sequence.child_status, 0 );
  sequence.child_exited = WIFEXITED( sequence.child_status );
  sequence.child_exit_code = sequence.child_exited
    ? WEXITSTATUS( sequence.child_status ) : -1;
  sequence.child_signalled = WIFSIGNALED( sequence.child_status );
  sequence.child_signal = sequence.child_signalled
    ? WTERMSIG( sequence.child_status ) : 0;

  // the report of the child: one line per finished run
  std::vector<std::string> lines;
  {
    std::istringstream in( report );
    std::string line;
    while ( std::getline( in, line ) ) lines.push_back( line );
  }
  for ( size_t i=0; i<jobs.size(); i++ ) {
    JobResult result;
    result.label = jobs[i].label;
    result.base = jobs[i].base;
    result.dir = dirs[i];
    if ( i<lines.size() ) {
      std::istringstream in( lines[i] );
      int index = -1;
      in >> index >> result.status >> result.threads_before
         >> result.threads_after;
      result.returned = index==static_cast<int>( i );
    }
    result.stdout_text = read_file( result.dir+"/"+kStdoutFile );
    result.stderr_text = read_file( result.dir+"/"+kStderrFile );
    sequence.jobs.push_back( result );
  }
  return sequence;
}

// The text of an input with the number of processors set to n. A line with
// the processors keyword is replaced; an input without one gets the keyword
// after its initialization part. The comment block of the input is left
// alone.
inline std::string with_processors( const std::string &dat, int n )
{
  // the lines of the input and the ones outside the comment block
  std::vector<std::string> lines;
  std::vector<bool> code;
  {
    std::istringstream in( dat );
    std::string line;
    bool in_comment = false;
    while ( std::getline( in, line ) ) {
      const size_t first = line.find_first_not_of( " \t" );
      const std::string trimmed = first==std::string::npos
        ? std::string() : line.substr( first );
      if ( in_comment ) {
        lines.push_back( line );
        code.push_back( false );
        if ( trimmed.find( ')' )!=std::string::npos ) in_comment = false;
        continue;
      }
      if ( !trimmed.empty() && trimmed[0]=='(' ) {
        lines.push_back( line );
        code.push_back( false );
        if ( trimmed.find( ')' )==std::string::npos ) in_comment = true;
        continue;
      }
      lines.push_back( line );
      code.push_back( true );
    }
  }
  // the keyword of a line
  auto keyword = []( const std::string &line ) {
    const size_t first = line.find_first_not_of( " \t" );
    if ( first==std::string::npos ) return std::string();
    const size_t space = line.find_first_of( " \t", first );
    return line.substr( first, space==std::string::npos
      ? std::string::npos : space-first );
  };

  bool has_processors = false;
  for ( size_t i=0; i<lines.size(); i++ )
    if ( code[i] && ( keyword( lines[i] )=="options_processors" ||
                      keyword( lines[i] )=="processors" ) )
      has_processors = true;

  std::ostringstream out;
  bool inserted = has_processors;
  for ( size_t i=0; i<lines.size(); i++ ) {
    if ( code[i] && ( keyword( lines[i] )=="options_processors" ||
                      keyword( lines[i] )=="processors" ) ) {
      out << "options_processors " << n << "\n";
      continue;
    }
    out << lines[i] << "\n";
    if ( !inserted && code[i] && keyword( lines[i] )=="end_initia" ) {
      out << "options_processors " << n << "\n";
      inserted = true;
    }
  }
  return out.str();
}

// The description of a sequence whose child did not finish every run.
inline std::string sequence_report( const Sequence &sequence )
{
  if ( sequence.child_signalled )
    return std::string( "the child was killed by signal " ) +
      std::to_string( sequence.child_signal );
  if ( !sequence.child_exited )
    return std::string( "the child did not exit normally" );
  return std::string();
}

} // namespace p3s

#endif
