// P3.0 characterization of the random generator of math.cc (stage P3.0 of
// ProjectDocs/manual-developer/p3_database_plan.md, wave 3 team A).
//
// The generator is process-wide static state (ix1, ix2, ix3, r[98], iff of
// scalar_ran_uniform; iset, gset of scalar_ran_normal). The plan moves it
// into the run context in P3.4 (math.cc, "RNG stream changes" risk). This
// test pins, through the public free API, what the port must keep:
//   1. the uniform sequence of a fixed negative seed (a known sequence,
//      computed independently from the Numerical Recipes ran1 algorithm);
//   2. a negative seed reinitializes the sequence: the same seed repeats
//      the same numbers, a different seed gives other numbers, and a
//      positive idum continues the sequence;
//   3. the normal generator consumes the uniform one in pairs and caches
//      every second value; the cached value is NOT cleared by a negative
//      reseed (it is returned by the next call first), and a reseeded
//      stream reproduces the normal values after that.
// The expected values are plain numbers in this file: the test never reads
// Git history or a fixed commit.
#include "tochnog.h"
#include "run_context.h"

#include <cmath>
#include <cstdio>
#include <string>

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

// Exact comparison: both sides are the same IEEE double operations.
void expect( double got, double want, const std::string &what )
{
  const bool same = got==want;
  if ( !same )
    std::printf( "  got %.17g, want %.17g\n", got, want );
  check( same, what );
}

const double seed5[5] = {
  0.15150577636876206, 0.82954732153531152, 0.69596203961486869,
  0.66618922684308313, 0.99146436518403924 };

} // namespace

int main()
{
  // P3.4 moved the RNG sequence into tn::SerialState (serial_state.h),
  // reached through tn::current_run(). A fresh RunContext starts a fresh
  // sequence; the RunScope installs it for the free RNG functions below.
  tn::RunContext ctx;
  tn::RunScope scope( &ctx );

  // 1. known uniform sequence of seed -5
  int idum = -5;
  for ( int i=0; i<5; i++ )
    expect( scalar_ran_uniform( idum ), seed5[i],
      "uniform seed -5, value " + std::to_string( i ) );
  check( idum==1, "a negative seed is replaced by 1 after initialization" );

  // 2. negative reseed repeats, another seed differs, positive continues
  idum = -5;
  for ( int i=0; i<2; i++ )
    expect( scalar_ran_uniform( idum ), seed5[i],
      "uniform seed -5 repeated, value " + std::to_string( i ) );
  int other = -7;
  expect( scalar_ran_uniform( other ), 0.50989438588542801,
    "uniform seed -7, first value" );

  // continuing with a positive idum: it keeps the stream of the last
  // negative seed (-7); the third value of that stream (the two first were
  // drawn above)
  expect( scalar_ran_uniform( idum ), 0.96601690215147717,
    "a positive idum continues the stream of the last negative seed" );

  // 3. normal generator: pairs from the uniform generator, every second
  //    value cached
  int nid = -5;
  expect( scalar_ran_normal( nid ), 0.28021678577298614, "normal seed -5, value 0" );
  expect( scalar_ran_normal( nid ), -0.29632749175882456,
    "normal seed -5, value 1 (cached)" );
  expect( scalar_ran_normal( nid ), 1.0554832016125413, "normal seed -5, value 2" );
  // the next call returns the value cached by call 2, whatever the seed
  int nid9 = -9;
  expect( scalar_ran_normal( nid9 ), 1.2445730983664771,
    "a new negative seed does not clear the cached normal value" );
  expect( scalar_ran_normal( nid9 ), -0.63225363220386777,
    "normal seed -9, first drawn value" );
  // reseed -5: the cached value of the seed -9 stream comes first, then
  // the stream of seed -5 repeats its first drawn normal value
  int nid2 = -5;
  expect( scalar_ran_normal( nid2 ), -0.96074087573049005,
    "a negative reseed does not clear the cached normal value" );
  expect( scalar_ran_normal( nid2 ), 0.28021678577298614,
    "normal seed -5 repeated, value 0 (after the cache)" );

  // the uniform stream shared by the normal generator was re-seeded too:
  // the next uniforms are the ones after the pair drawn above
  int uid = 1;
  expect( scalar_ran_uniform( uid ), seed5[2],
    "the uniform stream of the reseeded -5 continues after the normal pair" );

  std::printf( "p3_math_rng_test: %ld passed, %ld failed\n", n_pass, n_fail );
  return n_fail==0 ? 0 : 1;
}
