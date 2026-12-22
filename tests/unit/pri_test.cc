// Unit test of the pri() printing overloads (C209 T9, pri.cc). The vector
// and matrix bodies share one template; this test pins the exact bytes
// every overload writes to cout: the label, ": " or ":\n", a negative
// integer printed as its database name, one trailing space per value and
// one newline per row.

#include "tochnog.h"
#include "run_context.h"
#include <sstream>
#include <string>

static long int n_fail = 0, n_pass = 0;

static void check( bool ok, const std::string &what )
{
  if ( ok ) n_pass++;
  else {
    n_fail++;
    std::cout << "FAIL: " << what << std::endl;
  }
}

static std::ostringstream captured;
static std::streambuf *saved = 0;

static void begin_capture( void )
{
  captured.str( "" );
  saved = std::cout.rdbuf( captured.rdbuf() );
}

static std::string end_capture( void )
{
  std::cout.rdbuf( saved );
  return captured.str();
}

static void expect( const std::string &got, const std::string &want,
  const std::string &what )
{
  check( got==want, what + " (got [" + got + "], want [" + want + "])" );
}

int main()
{
  tn::RunContext context;
  tn::RunScope scope(context);
  auto &ini = tn::current_run().init;
  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  ini.ndim = 3;
  db_initialize( dof_type, dof_label );
  const std::string hex8 = db_name( -HEX8 );
  const std::string node = db_name( -NODE );

  begin_capture(); pri( "msg" );
  expect( end_capture(), "msg\n", "pri(s)" );

  long int old_check_error = ini.check_error;
  ini.check_error = -NO;
  begin_capture(); pri( "Error: hidden" );
  expect( end_capture(), "", "pri(s) suppresses an error with check_error -no" );
  ini.check_error = old_check_error;

  begin_capture(); pri( "a", "b" );
  expect( end_capture(), "a: b\n", "pri(s, string)" );

  begin_capture(); pri( "i", (int) 3 );
  expect( end_capture(), "i: 3\n", "pri(s, int)" );
  begin_capture(); pri( "i", (int) -HEX8 );
  expect( end_capture(), "i: " + hex8 + "\n", "pri(s, negative int)" );
  begin_capture(); pri( "l", (long int) 12 );
  expect( end_capture(), "l: 12\n", "pri(s, long)" );
  begin_capture(); pri( "l", (long int) -NODE );
  expect( end_capture(), "l: " + node + "\n", "pri(s, negative long)" );
  begin_capture(); pri( "d", 1.5 );
  expect( end_capture(), "d: 1.5\n", "pri(s, double)" );

  int iv[3] = { 1, -HEX8, 0 };
  begin_capture(); pri( "iv", iv, 3 );
  expect( end_capture(), "iv:\n1 " + hex8 + " 0 \n", "pri(s, int vector)" );
  long int lv[3] = { -NODE, 5, 7 };
  begin_capture(); pri( "lv", lv, 3L );
  expect( end_capture(), "lv:\n" + node + " 5 7 \n", "pri(s, long vector)" );
  double dv[3] = { 0.1, -2., 1.e-20 };
  begin_capture(); pri( "dv", dv, 3L );
  expect( end_capture(), "dv:\n0.1 -2 1e-20 \n", "pri(s, double vector)" );
  begin_capture(); pri( "empty", dv, 0L );
  expect( end_capture(), "empty:\n\n", "pri(s, empty vector)" );

  long int lm[4] = { 1, -NODE, 3, 4 };
  begin_capture(); pri( "lm", lm, 2L, 2L );
  expect( end_capture(), "lm:\n1 " + node + " \n3 4 \n", "pri(s, long matrix)" );
  double dm[6] = { 1., 2., 3., 4.5, 5., 6. };
  begin_capture(); pri( "dm", dm, 3L, 2L );
  expect( end_capture(), "dm:\n1 2 \n3 4.5 \n5 6 \n", "pri(s, double matrix)" );
  begin_capture(); pri( "none", dm, 0L, 2L );
  expect( end_capture(), "none:\n", "pri(s, matrix without rows)" );

  std::cout << "pri_test: " << n_pass << " passed, " << n_fail << " failed"
            << std::endl;
  return n_fail ? 1 : 0;
}
