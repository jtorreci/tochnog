// P3.9: the selected per-element leaf routines receive their narrow run
// state explicitly.  These checks call the public functions with the active
// context's state and with a different state while the first context stays
// active, and they pin the P5 text building of set_swit().
//
// Tester round 1 (2026-12-23): the database setup was repaired (the record
// lengths follow the active state, so the dimensions are set before
// db_initialize(), and the run-time length of GROUP_MATRIX_UNKNOWNS is
// declared the way top.cc declares it), the element_volume_set() case checks
// the branch that the explicit state selects, and set_swit() was added.

#include "tochnog.h"
#include "run_context.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <string>

static long int checks = 0;
static long int failures = 0;

static void check( bool condition, const std::string &what )
{
  checks++;
  if ( !condition ) {
    failures++;
    std::cout << "FAIL: " << what << std::endl;
  }
}

int main()
{
  tn::RunContext context, other;
  tn::RunScope scope( context );
  static long int dof_type[MUKNWN+1], dof_label[MUKNWN+1];
  std::memset( dof_type, 0, sizeof(dof_type) );
  std::memset( dof_label, 0, sizeof(dof_label) );

  // The record lengths follow the active state (db_records_initialize() reads
  // ini.ndim and ini.npuknwn), so the dimensions are set before the database
  // is initialized.
  context.init.ndim = 2;
  context.init.npuknwn = 2;
  context.init.vel_indx = 0;
  context.init.dis_indx = -1;
  db_initialize( dof_type, dof_label );

  // polynom.cc: the dimension comes from the argument, not the active run.
  context.init.ndim = 1;
  other.init.ndim = 2;
  check( element_intpnt_supported( context.init, -BAR2, 2 )==1,
    "element_intpnt_supported with the active state" );
  check( element_intpnt_supported( other.init, -TRIA3, 3 )==1 &&
         element_intpnt_supported( other.init, -BAR2, 2 )==0,
    "element_intpnt_supported uses the explicit InitState" );
  check( element_intpnt_supported( other.init, -TET4, 4 )==0 &&
         element_intpnt_supported( other.init, -QUAD4, 4 )==1,
    "element_intpnt_supported keeps the two-dimensional classification" );

  // miscel.cc: the branch is selected by the explicit state.  With the
  // explicit state equal to the active one the value is the frozen C value
  // (the triangle area), and with another dimension the other branch runs.
  const double node0[2] = { 0., 0. };
  const double node1[2] = { 1., 0. };
  const double node2[2] = { 0., 1. };
  db_put( NODE, 0, node0, 2 );
  db_put( NODE, 1, node1, 2 );
  db_put( NODE, 2, node2, 2 );
  long int triangle[3] = { 0, 1, 2 };
  double explicit_volume = 0., active_volume = 0.;
  context.init.ndim = 2;
  other.init.ndim = 2;
  element_volume_set( context.init, -TRIA3, triangle, VERSION_NORMAL,
    active_volume );
  element_volume_set( other.init, -TRIA3, triangle, VERSION_NORMAL,
    explicit_volume );
  check( active_volume==0.5 && explicit_volume==active_volume,
    "element_volume_set keeps its value" );
  other.init.ndim = 1;
  double linear_volume = 0.;
  element_volume_set( other.init, -TRIA3, triangle, VERSION_NORMAL,
    linear_volume );
  check( linear_volume==1.,
    "element_volume_set selects the branch of the explicit InitState" );

  // The derived matrix indices depend on npuknwn from the explicit state.
  const long int element[3] = { -BAR2, 10, 11 };
  const long int element_group = 7;
  const long int matrix_unknowns[8] = { 0, 1, 1, 0, 1, 1, 0, 0 };
  db_put( ELEMENT, 4, element, 3 );
  db_put( ELEMENT_GROUP, 4, &element_group, 1 );
  // The length of this record is set at run time (top.cc).
  db_data_length_put( GROUP_MATRIX_UNKNOWNS, 8 );
  db_put( GROUP_MATRIX_UNKNOWNS, element_group, matrix_unknowns, 8 );
  long int active_indices[4] = { 0, 0, 0, 0 };
  long int explicit_indices[4] = { 0, 0, 0, 0 };
  context.init.npuknwn = 2;
  other.init.npuknwn = 2;
  get_element_matrix_unknowns( context.init, 4, active_indices );
  get_element_matrix_unknowns( other.init, 4, explicit_indices );
  check( std::equal( active_indices, active_indices+4, explicit_indices ) &&
         explicit_indices[0]==21 && explicit_indices[1]==22 &&
         explicit_indices[2]==23 && explicit_indices[3]==20,
    "get_element_matrix_unknowns keeps its indices" );
  other.init.npuknwn = 3;
  long int other_indices[4] = { 0, 0, 0, 0 };
  get_element_matrix_unknowns( other.init, 4, other_indices );
  check( other_indices[0]==31 && other_indices[1]==33 &&
         other_indices[2]==34 && other_indices[3]==30 &&
         !std::equal( other_indices, other_indices+4, explicit_indices ),
    "get_element_matrix_unknowns uses the explicit InitState" );
  context.init.npuknwn = 9;
  long int isolated_indices[4] = { 0, 0, 0, 0 };
  get_element_matrix_unknowns( other.init, 4, isolated_indices );
  check( std::equal( other_indices, other_indices+4, isolated_indices ),
    "get_element_matrix_unknowns ignores the active InitState" );

  // The wall classification uses the explicit dof layout and the active
  // database, exactly as the former context-based implementation did.
  const long int listed_boundary = 17;
  const long int bounded[2] = { 1, 0 };
  const long int bounded_index[2] = { listed_boundary, 0 };
  db_put( GROUP_MATERI_PLASTI_BOUNDARY, element_group, &listed_boundary, 1 );
  db_put( NODE_BOUNDED, 10, bounded, 2 );
  db_put( NODE_BOUNDED_INDEX, 10, bounded_index, 2 );
  long int wall_nodes[2] = { 10, 11 };
  context.init.npuknwn = 2;
  context.init.vel_indx = 0;
  context.init.dis_indx = -1;
  context.init.ndim = 2;
  other.init.npuknwn = 2;
  other.init.vel_indx = 0;
  other.init.dis_indx = -1;
  other.init.ndim = 2;
  long int active_wall = 0, explicit_wall = 0;
  group_materi_plasti_boundary_evaluate( context.init, wall_nodes, 2,
    element_group, active_wall );
  group_materi_plasti_boundary_evaluate( other.init, wall_nodes, 2,
    element_group, explicit_wall );
  check( active_wall==PLASTI_WALL_BOUNDA && explicit_wall==active_wall,
    "group_materi_plasti_boundary_evaluate keeps its classification" );
  context.init.vel_indx = -1;
  long int isolated_wall = 0;
  group_materi_plasti_boundary_evaluate( other.init, wall_nodes, 2,
    element_group, isolated_wall );
  check( isolated_wall==active_wall,
    "group_materi_plasti_boundary_evaluate ignores the active InitState" );

  // group.cc: birth storage is allocated in the supplied GroupState only.
  element_recovery_birth_control_input( other.solver, 2, 12.5 );
  check( context.solver.group.control_input_birth_length==0 &&
         context.solver.group.control_input_birth_time==NULL &&
         other.solver.group.control_input_birth_length>=3 &&
         other.solver.group.control_input_birth_time[2]==12.5,
    "element_recovery_birth_control_input uses the explicit GroupState" );
  element_recovery_birth_control_input( other.solver, 70, 8.5 );
  check( other.solver.group.control_input_birth_time[2]==12.5 &&
         other.solver.group.control_input_birth_time[70]==8.5 &&
         context.solver.group.control_input_birth_time==NULL,
    "birth storage growth preserves values without touching the active state" );

  // miscel.cc (P5): the routine name is stored with its terminating NUL and
  // the stack shifts exactly as the former strcpy() did.
  std::memset( swit_routine_stack, 0, sizeof(swit_routine_stack) );
  set_swit( 5, 7, "alpha" );
  check( std::strcmp( swit_routine_stack[0], "alpha" )==0 &&
         std::strcmp( swit_routine_stack[1], "" )==0 &&
         swit_element_stack==5 && swit_node_stack==7,
    "set_swit stores the routine name and the element and node" );
  set_swit( -1, -1, "beta" );
  check( std::strcmp( swit_routine_stack[0], "beta" )==0 &&
         std::strcmp( swit_routine_stack[1], "alpha" )==0 &&
         std::strcmp( swit_routine_stack[2], "" )==0 &&
         swit_element_stack==-1 && swit_node_stack==-1,
    "set_swit shifts the routine stack" );
  set_swit( -1, -1, "beta" );
  check( std::strcmp( swit_routine_stack[0], "beta" )==0 &&
         std::strcmp( swit_routine_stack[1], "alpha" )==0,
    "set_swit does not shift the stack when the routine did not change" );
  // A name of the maximum length is stored completely, with the same bytes
  // that the former strcpy() wrote.
  const std::string long_name( MCHAR-1, 'x' );
  char reference[MCHAR];
  std::memset( reference, 0, sizeof(reference) );
  std::strcpy( reference, long_name.c_str() );
  set_swit( -1, -1, long_name.c_str() );
  check( std::memcmp( swit_routine_stack[0], reference, MCHAR )==0,
    "set_swit writes the same bytes as the former strcpy" );

  if ( failures!=0 ) {
    std::cout << "p3_narrow_params_test: " << failures << " failures" << std::endl;
    return 1;
  }
  std::cout << "p3_narrow_params_test: " << checks << " checks passed" << std::endl;
  return 0;
}
