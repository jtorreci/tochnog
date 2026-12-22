// P3.6: fresh solver state, independent contexts, and repeatable cache cleanup.
#include "tochnog.h"
#include "run_context.h"

#include <cstdio>

namespace {

long int n_fail = 0, n_pass = 0;

void check( bool ok, const char *what )
{
  if ( ok ) n_pass++;
  else {
    n_fail++;
    std::printf( "FAIL: %s\n", what );
  }
}

void check_fresh( const tn::SolverState &s, const char *which )
{
  (void)which;
  check( s.so.solve_solution==NULL, "fresh direct solution" );
  check( s.so.solve_zero_diagonal==EPS_MAT, "fresh zero diagonal" );
  check( s.so.solve_zero_diagonal_flag.empty() &&
    s.so.solve_zero_diagonal_capture_step==0 && s.so.solve_any_previous==0,
    "fresh zero-diagonal bookkeeping" );
  check( s.so.solve_pardiso_superlu_failed==0 &&
    s.so.solve_suitesparse_failed==0 && s.so.solve_amgcl_failed==0 &&
    s.so.solve_mkl_pardiso_failed==0 && s.so.solve_superlu_retry_failed==0,
    "fresh sticky solver fallbacks" );
  check( s.so.warned_pardiso==0 && s.so.warned_pardiso_bicg==0 &&
    s.so.warned_dense==0, "fresh direct-solver warnings" );

  check( s.bicg.d1==NULL && s.bicg.d2==NULL && s.bicg.p==NULL &&
    s.bicg.Ad1_thread==NULL && s.bicg.Ad2_thread==NULL &&
    s.bicg.p_thread==NULL && s.bicg.residue_thread==NULL,
    "fresh BiCG vector views" );
  check( s.bicg.solve_iterative_bicg_use_cg==0 &&
    s.bicg.solve_iterative_bicg_breakdown==0 &&
    s.bicg.bicg_breakdown_initial_error==0. &&
    s.bicg.bicg_breakdown_real_residual==0., "fresh BiCG diagnostics" );
  check( s.bicg.bicg_csr_on==0 && s.bicg.bicg_csr_rowptr==NULL &&
    s.bicg.bicg_csr_col==NULL && s.bicg.bicg_csr_val==NULL &&
    s.bicg.bicg_csr_lhside==NULL && s.bicg.bicg_csr_bfac==NULL,
    "fresh CSR owned arrays" );
  check( s.bicg.bicg_csr_Ad1==NULL && s.bicg.bicg_csr_Ad2==NULL &&
    s.bicg.bicg_csr_p_tmp==NULL && s.bicg.bicg_csr_residue==NULL &&
    s.bicg.bicg_csr_nblock==1 && s.bicg.bicg_csr_parallel==0,
    "fresh CSR views and blocking" );

  check( s.linear.suitesparse_announced[0]==0 &&
    s.linear.suitesparse_announced[1]==0 && s.linear.amgcl_announced==0 &&
    s.linear.mkl_pardiso_announced==0, "fresh backend announcements" );
#ifdef TN_SUITESPARSE
  check( s.linear.ss_state.n==-1 && s.linear.ss_state.Ap.empty() &&
    s.linear.ss_state.Ai.empty() && s.linear.ss_state.c_started==0 &&
    s.linear.ss_state.L==NULL && s.linear.ss_state.symbolic==NULL &&
    s.linear.ss_state.cholmod_rejected==0, "fresh SuiteSparse analysis" );
#endif

  check( s.mpc.mpc_tie_count==0 && s.mpc.mpc_tie_cap==0 &&
    s.mpc.mpc_tie_slave_ig==NULL && s.mpc.mpc_tie_off==NULL &&
    s.mpc.mpc_tie_nm==NULL && s.mpc.mpc_tie_master_cap==0 &&
    s.mpc.mpc_tie_master_ig==NULL && s.mpc.mpc_tie_master_fac==NULL &&
    s.mpc.mpc_tie_mark_size==0 && s.mpc.mpc_tie_mark==NULL,
    "fresh MPC tie storage" );
  check( s.mpc.mpc_tie_elim_lo==-1 && s.mpc.mpc_tie_elim_hi==-1 &&
    s.mpc.mpc_applied_n==0 && s.mpc.mpc_applied_cap==0 &&
    s.mpc.mpc_applied==NULL && s.mpc.mpc_value_applied.empty() &&
    s.mpc.mpc_tie_solve_nlocal==0 &&
    s.mpc.mesh_truss_distribute_mpc_done==0, "fresh MPC pass bookkeeping" );

  check( s.map.map_cache_max==-1 && s.map.map_cache_name==NULL &&
    s.map.map_cache_nnol==NULL && s.map.map_cache_offset==NULL &&
    s.map.map_cache_nodes==NULL && s.map.map_cache_coords==NULL &&
    s.map.map_cache_centroid==NULL && s.map.map_cache_radius==NULL &&
    s.map.conv_ip_rules.empty(), "fresh map caches" );

  check( s.group.control_input_birth_time==NULL &&
    s.group.control_input_birth_length==0 && s.group.dependency_time_set==0 &&
    s.group.dependency_time==0., "fresh group input and dependency time" );
  check( s.group.group_data_frozen==0 &&
    s.group.group_data_frozen_apply==-YES &&
    s.group.group_data_frozen_max_dep==-1, "fresh group freeze state" );

  check( s.rotate.rotate3d_given.empty() && s.rotate.r3_label.empty() &&
    s.rotate.r3_svm.empty() && s.rotate.rotate3d_file[0]=='\0' &&
    s.rotate.rotate3d_program[0]=='\0', "fresh rotate input state" );
  check( s.rotate.r3s.nel==0 && s.rotate.r3s.ncopy==0 &&
    s.rotate.r3s.full==0 && s.rotate.r3s.node_offset==0 &&
    s.rotate.r3s.dt==0. && s.rotate.r3s.angle==0. &&
    s.rotate.r3s.on_axis.empty() && s.rotate.r3_geometry_next==0,
    "fresh rotate sweep state" );
  check( s.safety_slip.safety_slip_nzone==0 &&
    s.safety_slip.safety_slip_zones==NULL, "fresh safety-slip zones" );
}

void populate_tie_map( tn::SolverState::MpcState &m )
{
  m.mpc_tie_count = 1;
  m.mpc_tie_cap = 1;
  m.mpc_tie_slave_ig = new long int[1];
  m.mpc_tie_off = new long int[1];
  m.mpc_tie_nm = new long int[1];
  m.mpc_tie_master_cap = 1;
  m.mpc_tie_master_ig = new long int[1];
  m.mpc_tie_master_fac = new double[1];
  m.mpc_tie_mark_size = 1;
  m.mpc_tie_mark = new long int[1];
  m.mpc_tie_elim_lo = 0;
  m.mpc_tie_elim_hi = 0;
}

void check_tie_map_clear( tn::RunContext &context )
{
  tn::RunScope scope(context);
  long int no = -NO;
  db_put( MPC_APPLY, 0, &no, 1 );
  for ( int pass=0; pass<2; pass++ ) {
    tn::SolverState::MpcState &m = context.solver.mpc;
    populate_tie_map( m );
    mpc_node_apply();
    check( m.mpc_tie_count==0 && m.mpc_tie_cap==0 &&
      m.mpc_tie_slave_ig==NULL && m.mpc_tie_off==NULL &&
      m.mpc_tie_nm==NULL && m.mpc_tie_master_cap==0 &&
      m.mpc_tie_master_ig==NULL && m.mpc_tie_master_fac==NULL &&
      m.mpc_tie_mark_size==0 && m.mpc_tie_mark==NULL &&
      m.mpc_tie_elim_lo==-1 && m.mpc_tie_elim_hi==-1,
      "public MPC apply clears the tie map repeatedly" );
  }
}

void check_map_cache( tn::RunContext &context )
{
  tn::RunScope scope(context);
  auto &ini = tn::current_run().init;
  ini.ndim = 2;
  ini.map_version_from = VERSION_NORMAL;
  const long int element[3] = { -BAR2, 0, 1 };
  const double node0[2] = { 0., 0. }, node1[2] = { 1., 0. };
  db_put( ELEMENT, 0, element, 3 );
  db_put( NODE, 0, node0, 2 );
  db_put( NODE, 1, node1, 2 );

  tn::SolverState::MapState &m = context.solver.map;
  map_cache_build();
  // db_put(ELEMENT, 0) allocates with the MAXIMAL heuristic, which bumps
  // max_index from 0 to 1; the extra slot is inactive (nnol -1).
  check( m.map_cache_max==1 && m.map_cache_name!=NULL &&
    m.map_cache_nnol!=NULL && m.map_cache_nodes!=NULL &&
    m.map_cache_coords!=NULL && m.map_cache_centroid!=NULL &&
    m.map_cache_radius!=NULL && m.map_cache_name[0]==-BAR2 &&
    m.map_cache_nnol[0]==2 && m.map_cache_nnol[1]==-1 &&
    m.map_cache_nodes[0]==0 &&
    m.map_cache_nodes[1]==1 && m.map_cache_centroid[0]==0.5 &&
    m.map_cache_radius[0]==0.5, "map cache builds" );

  map_cache_free();
  check( m.map_cache_max==-1 && m.map_cache_name==NULL &&
    m.map_cache_nnol==NULL && m.map_cache_offset==NULL &&
    m.map_cache_nodes==NULL && m.map_cache_coords==NULL &&
    m.map_cache_centroid==NULL && m.map_cache_radius==NULL,
    "map cache frees and invalidates" );

  map_cache_build();
  check( m.map_cache_max==1 && m.map_cache_name[0]==-BAR2 &&
    m.map_cache_nodes[1]==1 && m.map_cache_centroid[0]==0.5 &&
    m.map_cache_radius[0]==0.5, "map cache refills after free" );
  map_cache_free();
}

} // namespace

int main()
{
  tn::RunContext a, b;
  check_fresh( a.solver, "a" );
  check_fresh( b.solver, "b" );

  a.solver.so.solve_zero_diagonal = 0.25;
  a.solver.so.solve_zero_diagonal_flag.push_back( 1 );
  a.solver.so.solve_pardiso_superlu_failed = 1;
  a.solver.bicg.solve_iterative_bicg_use_cg = 1;
  a.solver.bicg.bicg_csr_nblock = 8;
  a.solver.linear.amgcl_announced = 1;
  a.solver.mpc.mpc_applied_cap = 2;
  a.solver.mpc.mpc_applied = new long int[2];
  a.solver.mpc.mpc_value_applied.push_back( 7 );
  a.solver.mpc.mesh_truss_distribute_mpc_done = 1;
  a.solver.map.map_cache_max = 4;
  a.solver.map.conv_ip_rules.push_back( {} );
  a.solver.group.dependency_time_set = 1;
  a.solver.group.group_data_frozen_apply = -NO;
  a.solver.rotate.rotate3d_given.push_back( 1 );
  a.solver.rotate.r3s.nel = 3;
  a.solver.safety_slip.safety_slip_nzone = 2;
  check_fresh( b.solver, "independent b" );

  // Since wave 4 team A the database lives in the run context: install one.
  tn::RunScope scope(a);
  auto &ini = tn::current_run().init;
  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  ini.ndim = 2;
  db_initialize( dof_type, dof_label );
  check_tie_map_clear( a );
  check_map_cache( a );

  if ( n_fail!=0 ) {
    std::printf( "solver_state_test: %ld checks failed\n", n_fail );
    return 1;
  }
  std::printf( "solver_state_test: passed (%ld checks)\n", n_pass );
  return 0;
}
