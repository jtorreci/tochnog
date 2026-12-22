// Unit test of the P6 console output sink (tn_output.h / tn_output.cc,
// wave 2 team B). It pins three things the port must keep:
//   1. default mode writes to the process stdout (captured here at the file
//      descriptor level, so it proves the bytes really reach fd 1);
//   2. the sink is redirectable to a caller buffer, and tn::out(), pri() and
//      the C bridge tn_out_printf all land in that buffer in call order
//      (the interleaving of C++ and C writes is preserved);
//   3. the sink can be restored, and re-redirected afterwards.
// The expected bytes are unchanged from the former direct cout / printf
// writes: ostream keeps its default formatting and printf keeps its format
// strings.

#include "tochnog.h"
#include <sstream>
#include <string>
#include <cstdio>
#include <unistd.h>

static long int n_fail = 0, n_pass = 0;

static void check( bool ok, const std::string &what )
{
  if ( ok ) n_pass++;
  else {
    n_fail++;
    std::cout << "FAIL: " << what << std::endl;
  }
}

static void expect( const std::string &got, const std::string &want,
  const std::string &what )
{
  check( got==want, what + " (got [" + got + "], want [" + want + "])" );
}

// Read a whole stdio FILE* back into a string.
static std::string slurp( FILE *f )
{
  fflush( f );
  long n = ftell( f );
  if ( n < 0 ) return "";
  rewind( f );
  std::string s( static_cast<size_t>( n ), '\0' );
  if ( n > 0 ) fread( &s[0], 1, static_cast<size_t>( n ), f );
  return s;
}

// Default mode must write to the process stdout. Redirect fd 1 to a temporary
// file, write through the sink in default mode, restore fd 1, read the file.
static void test_default_stdout()
{
  fflush( stdout );
  int saved = dup( 1 );
  check( saved >= 0, "dup(1) for default-stdout capture" );
  FILE *tf = tmpfile();
  check( tf != 0, "tmpfile for default-stdout capture" );
  if ( saved < 0 || tf == 0 ) { if ( tf ) fclose( tf ); if ( saved >= 0 ) close( saved ); return; }

  dup2( fileno( tf ), 1 );
  tn::out() << "default-cpp " << 1.5 << "\n";
  tn_out_printf( "default-c %d %s\n", 42, "x" );
  tn_out_flush();
  fflush( stdout );
  dup2( saved, 1 );
  close( saved );

  std::string got = slurp( tf );
  fclose( tf );
  expect( got, "default-cpp 1.5\ndefault-c 42 x\n",
    "default mode writes cpp and C output to stdout" );
}

// Redirection captures tn::out(), pri() and tn_out_printf in call order.
static void test_redirect_restore()
{
  std::streambuf *def = tn::out_buffer();

  std::ostringstream cap;
  std::streambuf *prev = tn::set_out_buffer( cap.rdbuf() );
  check( prev == def, "set_out_buffer returns the previous (default) buffer" );
  check( tn::out_buffer() == cap.rdbuf(), "sink now writes to the caller buffer" );

  tn::out() << "cpp " << 1.5 << "\n";
  pri( "pri-msg" );
  tn_out_printf( "c %d %s\n", 7, "x" );
  tn_out_printf( "%.3f", 1.23456 );
  tn::out() << " tail" << flush;

  tn::reset_out();
  check( tn::out_buffer() == def, "reset_out restores the default buffer" );

  expect( cap.str(), "cpp 1.5\npri-msg\nc 7 x\n1.235 tail",
    "redirected sink captures cpp, pri and C writes in order" );

  // After restoration the sink is redirectable again.
  std::ostringstream cap2;
  tn::set_out_buffer( cap2.rdbuf() );
  tn::out() << "again";
  tn_out_printf( "-%d", 9 );
  tn::reset_out();
  expect( cap2.str(), "again-9", "sink can be re-redirected after restore" );
}

int main()
{
  test_default_stdout();
  test_redirect_restore();
  std::cout << "output_sink_test: " << n_pass << " passed, " << n_fail
            << " failed" << std::endl;
  return n_fail ? 1 : 0;
}