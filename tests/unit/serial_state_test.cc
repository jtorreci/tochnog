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
//      restarts the sequence from the beginning;
//   4. interleaved uniform and normal calls continue the stream and cached
//      normal value of the context installed by each RunScope.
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

template <typename Container>
bool all_zero( const Container &values )
{
  for ( const auto &value : values )
    if ( value!=0 ) return false;
  return true;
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
    check( s.top.step_history_skip==0 && s.top.step_start_control_entry==0 &&
           s.top.timestep_control_entry==0,
      "top control-entry flags default 0" );
    check( s.top.material_state_post_pass==0 && s.top.warned==0,
      "top material-pass and warning flags default 0" );

    check( s.calcul.calcul_modify_factor==1.,
      "calcul.calcul_modify_factor default 1" );
    check( s.calcul.calcul_modify_multiply==0 &&
           s.calcul.calcul_modify_limit==0 &&
           s.calcul.calcul_modify_absolute==0,
      "calcul.calcul_modify_* switches default 0" );
    check( s.calcul.calcul_modify_lower==0. && s.calcul.calcul_modify_upper==0.,
      "calcul.calcul_modify limits default 0" );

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
    check( all_zero( s.elem.inertia_summed_acc ) &&
           s.elem.node_inertia_materi.empty(),
      "elem inertia accumulators start zero and empty" );

    check( s.general.groundflow_apply_skip==0,
      "general.groundflow_apply_skip default 0" );
    check( s.general.disp_primary_reference==-NO,
      "general.disp_primary_reference default -NO" );

    check( s.calcul_force.msf_2d.warned_centroid==0 &&
           s.calcul_force.msf_2d.warned_ambiguous==0 &&
           s.calcul_force.msf_2d.warned_axisym==0 &&
           s.calcul_force.msf_2d.warned_edof==0,
      "calcul_force 2D warning flags default 0" );
    check( s.calcul_force.msf_3d.warned_4sides==0 &&
           s.calcul_force.msf_3d.warned_centroid==0 &&
           s.calcul_force.msf_3d.warned_ambiguous==0 &&
           s.calcul_force.msf_3d.warned_opposing==0 &&
           s.calcul_force.msf_3d.warned_length==0 &&
           s.calcul_force.msf_3d.warned_orient==0 &&
           s.calcul_force.msf_3d.warned_edof==0,
      "calcul_force 3D warning flags default 0" );
    check( s.calcul_force.pef_vel_prev.empty() &&
           s.calcul_force.pef_vel_prev_len==0 &&
           s.calcul_force.pef_vel_prev_init==0,
      "calcul_force previous-velocity snapshot starts empty" );

    check( s.data.clone_map.empty() && s.data.clone_map_len==0,
      "data.clone_map starts empty" );
    check( s.extrude.extruded==0, "extrude.extruded default 0" );
    check( s.nonloc.nonlocal_softvar_stride==1,
      "nonloc.nonlocal_softvar_stride default 1" );

    check( s.math.iset==0 && s.math.iff==0,
      "math RNG iset/iff default 0" );
    check( s.math.gset==0. && s.math.ix1==0 && s.math.ix2==0 && s.math.ix3==0 &&
           all_zero( s.math.r ),
      "math RNG cache and shuffle state default 0" );

    check( s.materi.sri_warning_done==0, "materi.sri_warning_done default 0" );
    check( s.stress.plasti_uncon_pass==0 && s.stress.plasti_uncon_steps==0 &&
           s.stress.plasti_uncon_pass_element==0 &&
           s.stress.plasti_uncon_points_max==0 &&
           s.stress.plasti_uncon_element==0 && s.stress.plasti_uncon_cap==0,
      "stress.plasti_uncon_* counters default 0" );
    check( s.stress.plasti_uncon_time==0., "stress.plasti_uncon_time default 0" );

    check( s.post.post_node_in_range.empty(), "post node range starts empty" );
    check( s.post.post_found_element==LONG_MAX,
      "post.post_found_element default LONG_MAX" );
    check( s.post.post_point_search_group==-1,
      "post.post_point_search_group default -1" );
    check( s.post.post_point_search_coord==NODE_START_REFINED,
      "post.post_point_search_coord default NODE_START_REFINED" );
    check( s.post.post_point_search_eps==1.e-3,
      "post.post_point_search_eps default 1.e-3" );
  }

  // 2. independence: changing every kind of storage in one context leaves
  // the other context at its defaults
  {
    tn::RunContext a, b;
    a.serial.top.step_history_skip = 1;
    a.serial.top.bounda_rhside_snapshot.assign( 3, 4. );
    a.serial.calcul.calcul_modify_factor = 3.;
    a.serial.area.sen_freeze_dis.assign( 4, 5. );
    a.serial.elem.node_nel.assign( 5, 9L );
    a.serial.elem.inertia_summed_acc[0] = 6.;
    a.serial.general.groundflow_apply_skip = 1;
    a.serial.general.disp_primary_reference = -YES;
    a.serial.calcul_force.msf_2d.warned_centroid = 1;
    a.serial.calcul_force.pef_vel_prev.assign( 2, 7. );
    a.serial.data.clone_map.assign( 2, 8L );
    a.serial.extrude.extruded = 1;
    a.serial.nonloc.nonlocal_softvar_stride = 7;
    a.serial.math.gset = 9.;
    a.serial.math.r[1] = 10.;
    a.serial.materi.sri_warning_done = 1;
    a.serial.stress.plasti_uncon_steps = 11;
    a.serial.post.post_found_element = 42;
    a.serial.post.post_node_in_range.assign( 2, 1L );

    check( b.serial.top.step_history_skip==0 &&
           b.serial.top.bounda_rhside_snapshot.empty(),
      "independence: top flags and snapshot" );
    check( b.serial.calcul.calcul_modify_factor==1.,
      "independence: calcul_modify_factor" );
    check( b.serial.area.sen_freeze_dis.empty(), "independence: support freeze" );
    check( b.serial.elem.node_nel.empty() && all_zero( b.serial.elem.inertia_summed_acc ),
      "independence: assembly workspace and inertia accumulator" );
    check( b.serial.general.groundflow_apply_skip==0,
      "independence: groundflow_apply_skip" );
    check( b.serial.general.disp_primary_reference==-NO,
      "independence: disp_primary_reference" );
    check( b.serial.calcul_force.msf_2d.warned_centroid==0 &&
           b.serial.calcul_force.pef_vel_prev.empty(),
      "independence: section-force warnings and velocity snapshot" );
    check( b.serial.data.clone_map.empty(), "independence: clone_map" );
    check( b.serial.extrude.extruded==0, "independence: extruded" );
    check( b.serial.nonloc.nonlocal_softvar_stride==1, "independence: stride" );
    check( b.serial.math.gset==0. && all_zero( b.serial.math.r ),
      "independence: RNG cache and shuffle state" );
    check( b.serial.materi.sri_warning_done==0, "independence: SRI warning" );
    check( b.serial.stress.plasti_uncon_steps==0,
      "independence: plastic non-convergence counters" );
    check( b.serial.post.post_found_element==LONG_MAX &&
           b.serial.post.post_node_in_range.empty(),
      "independence: post search state and range" );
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

  // 4. interleaving two active runs must not make either RNG stream or
  // cached normal value visible through the other run's scope
  {
    tn::RunContext a, b;
    tn::RunScope scope_a( a );
    int uniform_a = -5;
    check( scalar_ran_uniform( uniform_a )==seed5[0],
      "interleaved RNG: context A uniform seed -5 value 0" );
    int normal_a = -5;
    check( scalar_ran_normal( normal_a )==0.28021678577298614,
      "interleaved RNG: context A normal seed -5 value 0" );

    {
      tn::RunScope scope_b( b );
      int uniform_b = -7;
      check( scalar_ran_uniform( uniform_b )==0.50989438588542801,
        "interleaved RNG: context B uniform seed -7 value 0" );
      int normal_b = -9;
      check( scalar_ran_normal( normal_b )==-0.63225363220386777,
        "interleaved RNG: context B normal seed -9 value 0" );
    }

    // The negative normal seed reinitialized the shared stream, whose first
    // normal call consumed uniforms 0 and 1.
    check( scalar_ran_uniform( uniform_a )==seed5[2],
      "interleaved RNG: context A resumes its own stream after the normal pair" );
    check( scalar_ran_normal( normal_a )==-0.29632749175882456,
      "interleaved RNG: context A resumes its own cached normal value" );

    {
      tn::RunScope scope_b( b );
      int normal_b = 1;
      check( scalar_ran_normal( normal_b )==-0.96074087573049005,
        "interleaved RNG: context B retains its own cached normal value" );
    }
  }

  std::printf( "serial_state_test: %ld passed, %ld failed\n", n_pass, n_fail );
  return n_fail==0 ? 0 : 1;
}
