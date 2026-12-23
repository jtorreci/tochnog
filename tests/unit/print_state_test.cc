// P3.7 print-state defaults, fresh-context independence and guard lifetime.
#include "run_context.h"

#include <iostream>
#include <string>

namespace {

long int failures = 0;
long int passes = 0;

void check( bool condition, const std::string &what )
{
  if ( condition ) ++passes;
  else {
    ++failures;
    std::cout << "FAIL: " << what << '\n';
  }
}

void check_defaults( const tn::PrintState &st, const std::string &where )
{
  check( st.beam_force_moment_seq==0, where + ": beam sequence" );
  check( st.intpnt_set_active==0, where + ": integration-point guard" );
  check( st.dbs_sequential==0, where + ": database sequence" );
  check( st.dof_line_seq==0, where + ": dof-line sequence" );
  check( st.dof_point_seq==0, where + ": dof-point sequence" );

  check( st.frd_yes_started==0, where + ": FRD started" );
  check( st.frd_yes_counter==0, where + ": FRD counter" );
  check( st.frd_yes_last_icontrol==-2, where + ": FRD last control" );
  check( st.frd_yes_incr==0, where + ": FRD increment" );
  check( st.frd_yes_step==0, where + ": FRD step" );
  check( st.frd_yes_filename.empty(), where + ": FRD file name" );
  check( st.frd_sequential==0, where + ": FRD sequence" );

  check( st.gmsh_yes_prints==0, where + ": Gmsh prints" );
  check( st.gmsh_yes_time==0., where + ": Gmsh time" );
  check( st.gmsh_sequential==0, where + ": Gmsh sequence" );

  check( st.smooth_buf_init==0, where + ": smoothing initialization" );
  for ( long int k=0; k<DATA_ITEM_SIZE; ++k ) {
    check( st.smooth_buf[k].empty(), where + ": smoothing buffer" );
    check( st.smooth_count[k]==0, where + ": smoothing count" );
    check( st.smooth_n[k]==0, where + ": smoothing window" );
  }
  check( st.dof_seq==0, where + ": dof sequence" );
  check( st.interface_stress_seq==0, where + ": interface-stress sequence" );

  check( st.tecplot_printed==0, where + ": Tecplot printed" );
  check( st.tecplot_started==0, where + ": Tecplot started" );
  check( st.tecplot_time==0., where + ": Tecplot time" );
  check( st.tecplot_sequential==0, where + ": Tecplot sequence" );
  check( st.vtk_sequential==0, where + ": VTK sequence" );
  check( st.print_mesh_dof_done==0, where + ": mesh-dof print guard" );
  check( st.print_gid_error_file==0, where + ": GiD error-print guard" );
  check( st.print_gid_error_db_ready==0, where + ": GiD error-print db readiness" );

  const tn::PrintState::GiDOptions &gid = st.gid;
  check( gid.coord==-YES, where + ": GiD coord" );
  check( gid.group==-YES, where + ": GiD group" );
  check( gid.other==-YES, where + ": GiD other" );
  check( gid.node_type==-NODE_START_REFINED, where + ": GiD node type" );
  check( gid.spring2==1, where + ": GiD spring2" );
  check( gid.beam_vectors==-NO, where + ": GiD beam vectors" );
  check( gid.truss_vector==-NO, where + ": GiD truss vector" );
  check( gid.element_mpc==-YES, where + ": GiD element MPC" );
  check( gid.smooth_n==10, where + ": GiD smoothing passes" );
  check( gid.ndof==0, where + ": GiD dof count" );
  check( gid.ndof_calcul==0, where + ": GiD calculated-dof count" );
  check( gid.nelement_group==0, where + ": GiD element-group count" );
  check( gid.nsmooth_dof==0, where + ": GiD smoothed-dof count" );
  check( gid.max_node==-1, where + ": GiD maximum node" );
  check( gid.mesh_activate_gravity==-NO, where + ": GiD gravity filter" );
  check( gid.nold_element==0, where + ": GiD old-element count" );
  check( gid.old_element_numbers==NULL, where + ": GiD old-element pointer" );
  for ( long int k=0; k<DATA_ITEM_SIZE; ++k ) {
    check( gid.dof[k]==0, where + ": GiD dof" );
    check( gid.dof_calcul[k]==0, where + ": GiD calculated dof" );
    check( gid.element_group[k]==0, where + ": GiD element group" );
    check( gid.smooth_dof[k]==0, where + ": GiD smoothed dof" );
  }
  check( gid.mpc_node.empty(), where + ": GiD MPC nodes" );
  for ( long int k=0; k<MDIM; ++k ) {
    check( gid.beam_normal[k]==0., where + ": GiD beam normal" );
    check( gid.truss_normal[k]==0., where + ": GiD truss normal" );
  }
  check( gid.time_current==0., where + ": GiD time" );
}

bool return_early( tn::PrintState &st )
{
  tn::IntpntSetActiveGuard guard( st );
  if ( st.intpnt_set_active==1 ) return true;
  return false;
}

void test_guard()
{
  tn::PrintState st;
  check( return_early(st), "guard sets the flag before an early return" );
  check( st.intpnt_set_active==0, "guard restores the flag after an early return" );

  bool caught = false;
  try {
    tn::IntpntSetActiveGuard guard( st );
    throw 7;
  }
  catch ( int value ) { caught = value==7; }
  check( caught, "guard test propagates the original exception" );
  check( st.intpnt_set_active==0, "guard restores the flag during unwinding" );

  st.intpnt_set_active = 9;
  {
    tn::IntpntSetActiveGuard guard( st );
    check( st.intpnt_set_active==1, "guard overrides a pre-existing value" );
  }
  check( st.intpnt_set_active==9, "guard restores a pre-existing nonzero value" );
}

void test_exit_handler_without_context()
{
  check( tn::active_run()==NULL, "exit-handler test starts without a context" );
  exit_gid_error_handler( 0, NULL );
  exit_gid_error_handler( 1, NULL );
  check( tn::active_run()==NULL, "exit handler is a no-op without a context" );
}

void test_fresh_contexts()
{
  tn::RunContext a, b;
  check_defaults( a.print, "fresh context A" );
  check_defaults( b.print, "fresh context B" );

  a.print.beam_force_moment_seq = 1;
  a.print.intpnt_set_active = 1;
  a.print.dbs_sequential = 1;
  a.print.dof_line_seq = 1;
  a.print.dof_point_seq = 1;
  a.print.frd_yes_started = 1;
  a.print.frd_yes_counter = 1;
  a.print.frd_yes_last_icontrol = 1;
  a.print.frd_yes_incr = 1;
  a.print.frd_yes_step = 1;
  a.print.frd_yes_filename = "changed.frd";
  a.print.frd_sequential = 1;
  a.print.gmsh_yes_prints = 1;
  a.print.gmsh_yes_time = 1.;
  a.print.gmsh_sequential = 1;
  a.print.smooth_buf_init = 1;
  for ( long int k=0; k<DATA_ITEM_SIZE; ++k ) {
    a.print.smooth_buf[k].assign( 2, 1. );
    a.print.smooth_count[k] = 1;
    a.print.smooth_n[k] = 1;
  }
  a.print.dof_seq = 1;
  a.print.interface_stress_seq = 1;
  a.print.tecplot_printed = 1;
  a.print.tecplot_started = 1;
  a.print.tecplot_time = 1.;
  a.print.tecplot_sequential = 1;
  a.print.vtk_sequential = 1;
  a.print.print_mesh_dof_done = 1;
  a.print.print_gid_error_file = 1;
  a.print.print_gid_error_db_ready = 1;

  tn::PrintState::GiDOptions &gid = a.print.gid;
  gid.coord = -NO;
  gid.group = -NO;
  gid.other = -NO;
  gid.node_type = -NODE;
  gid.spring2 = 2;
  gid.beam_vectors = -YES;
  gid.truss_vector = -YES;
  gid.element_mpc = -NO;
  gid.smooth_n = 1;
  gid.ndof = 1;
  gid.ndof_calcul = 1;
  gid.nelement_group = 1;
  gid.nsmooth_dof = 1;
  gid.max_node = 1;
  gid.mesh_activate_gravity = -YES;
  gid.nold_element = 1;
  gid.old_element_numbers = &gid.nold_element;
  for ( long int k=0; k<DATA_ITEM_SIZE; ++k ) {
    gid.dof[k] = 1;
    gid.dof_calcul[k] = 1;
    gid.element_group[k] = 1;
    gid.smooth_dof[k] = 1;
  }
  gid.mpc_node.assign( 2, 1 );
  for ( long int k=0; k<MDIM; ++k ) {
    gid.beam_normal[k] = 1.;
    gid.truss_normal[k] = 1.;
  }
  gid.time_current = 1.;

  check_defaults( b.print, "context B after mutating context A" );
}

} // namespace

int main()
{
  test_fresh_contexts();
  test_guard();
  test_exit_handler_without_context();
  std::cout << "print_state_test: " << passes << " passed, " << failures
            << " failed\n";
  return failures==0 ? 0 : 1;
}
