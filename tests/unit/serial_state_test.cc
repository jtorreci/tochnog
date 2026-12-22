// P3.4 (wave 4 team C): the serial control and assembly state moved into
// tn::SerialState (serial_state.h), reached through tn::current_run().serial.
//
// This test pins, through the public members of the struct, what the port
// must keep:
//   1. a fresh tn::RunContext holds the documented defaults (the former
//      static zero / explicit non-zero initializers, copied verbatim);
//   2. two fresh contexts are independent: changing one member of one
//      context leaves the other at its default;
//   3. the RNG sequence is run-owned: a fresh context repeats the known
//      first values of a negative seed, and a second fresh context
//      restarts the sequence from the beginning.
// The expected RNG values are the same plain numbers as
// p3_math_rng_test.cc; this test never reads Git history or a fixed commit.
#include "tochnog.h"
#include "serial_state.h"
#include "run_context.h"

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

// known first uniform values of seed -5 (Numerical Recipes ran1)
const double seed5[5] = {
  0.15150577636876206, 0.82954732153531152, 0.69596203961486869,
  0.66618922684308313, 0.99146436518403924 };

} // namespace

int main()
{
  // 1. documented defaults of a fresh context
  {
    tn::RunContext ctx;
    const tn::SerialState &s = ctx.serial;

    check( s.top.bounda_rhside_snapshot_max_node==-1,
      "top.bounda_rhside_snapshot_max_node default -1" );
    check( s.top.first_step_last_icontrol==-1,
      "top.first_step_last_icontrol default -1" );
    check( s.top.bounda_rhside_snapshot.empty(),
      "top.bounda_rhside_snapshot starts empty" );

    check( s.calcul.calcul_modify_factor==1.,
      "calcul.calcul_modify_factor default 1" );
    check( s.calcul.calcul_modify_multiply==0 &&
           s.calcul.calcul_modify_limit==0 &&
           s.calcul.calcul_modify_absolute==0,
      "calcul.calcul_modify_* switches default 0" );

    check( s.area.sen_freeze_last_icontrol==-1 &&
           s.area.sen_freeze_max_node==-1 && s.area.sen_freeze_active==0,
      "area.sen_freeze_* defaults" );
    check( s.area.sen_freeze_dis.empty(),
      "area.sen_freeze_dis starts empty" );

    check( s.elem.node_nel.empty() && s.elem.node_lhside.empty() &&
           s.elem.node_rhside.empty() && s.elem.node_dof_tmp.empty(),
      "elem assembly workspaces start empty" );
    check( s.elem.inertia_summed_on==0 && s.elem.node_inertia_materi_filled==0,
      "elem inertia switches default 0" );

    check( s.nonloc.nonlocal_softvar_stride==1,
      "nonloc.nonlocal_softvar_stride default 1" );

    check( s.math.iset==0 && s.math.iff==0,
      "math RNG iset/iff default 0" );

    check( s.stress.plasti_uncon_pass==0 && s.stress.plasti_uncon_steps==0,
      "stress.plasti_uncon_* counters default 0" );

    check( s.post.post_found_element==LONG_MAX,
      "post.post_found_element default LONG_MAX" );
    check( s.post.post_point_search_group==-1,
      "post.post_point_search_group default -1" );
    check( s.post.post_point_search_coord==NODE_START_REFINED,
      "post.post_point_search_coord default NODE_START_REFINED" );
    check( s.post.post_point_search_eps==1.e-3,
      "post.post_point_search_eps default 1.e-3" );
  }

  // 2. independence: changing one context leaves another at its defaults
  {
    tn::RunContext a, b;
    a.serial.nonloc.nonlocal_softvar_stride = 7;
    a.serial.post.post_found_element = 42;
    a.serial.calcul.calcul_modify_factor = 3.;
    a.serial.elem.node_nel.assign( 5, 9L );
    check( b.serial.nonloc.nonlocal_softvar_stride==1,
      "independence: stride of the untouched context" );
    check( b.serial.post.post_found_element==LONG_MAX,
      "independence: post_found_element of the untouched context" );
    check( b.serial.calcul.calcul_modify_factor==1.,
      "independence: calcul_modify_factor of the untouched context" );
    check( b.serial.elem.node_nel.empty(),
      "independence: node_nel of the untouched context" );
  }

  // 3. RNG: one run-owned sequence, restarted by a fresh context
  {
    tn::RunContext a;
    tn::RunScope scope_a( &a );
    int idum = -5;
    for ( int i=0; i<5; i++ )
      check( scalar_ran_uniform( idum )==seed5[i],
        "RNG fresh context A, uniform seed -5 value " + std::to_string( i ) );
  }
  {
    tn::RunContext b;
    tn::RunScope scope_b( &b );
    int idum = -5;
    for ( int i=0; i<5; i++ )
      check( scalar_ran_uniform( idum )==seed5[i],
        "RNG fresh context B restarts, uniform seed -5 value " +
        std::to_string( i ) );
  }

  std::printf( "serial_state_test: %ld passed, %ld failed\n", n_pass, n_fail );
  return n_fail==0 ? 0 : 1;
}
