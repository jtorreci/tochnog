// P3.9: selected per-element leaf routines receive their narrow run state
// explicitly.  These checks call the public functions with both the active
// context's state and a different state while the first context stays active.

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
  context.init.ndim = 3;
  db_initialize( dof_type, dof_label );

  // polynom.cc: the dimension comes from the argument, not the active run.
  context.init.ndim = 1;
  other.init.ndim = 2;
  check( element_intpnt_supported( context.init, -BAR2, 2 )==1,
    "element_intpnt_supported with the active state" );
  check( element_intpnt_supported( other.init, -TRIA3, 3 )==1 &&
         element_intpnt_supported( other.init, -BAR2, 2 )==0,
    "element_intpnt_supported uses the explicit InitState" );

  // miscel.cc: a triangle area is still computed from the active database,
  // while its dimension is selected by the explicit state (the active state
  // deliberately says 3D).
  const double node0[MDIM] = { 0., 0., 0. };
  const double node1[MDIM] = { 1., 0., 0. };
  const double node2[MDIM] = { 0., 1., 0. };
  db_put( NODE, 0, node0, MDIM );
  db_put( NODE, 1, node1, MDIM );
  db_put( NODE, 2, node2, MDIM );
  long int triangle[3] = { 0, 1, 2 };
  double explicit_volume = 0., active_volume = 0.;
  element_volume_set( other.init, -TRIA3, triangle, VERSION_NORMAL,
    explicit_volume );
  context.init.ndim = 2;
  element_volume_set( context.init, -TRIA3, triangle, VERSION_NORMAL,
    active_volume );
  context.init.ndim = 3;
  check( explicit_volume==0.5 && active_volume==explicit_volume,
    "element_volume_set keeps its value and uses the explicit InitState" );

  // The derived matrix indices depend on npuknwn from the explicit state.
  const long int element[3] = { -BAR2, 10, 11 };
  const long int element_group = 7;
  const long int matrix_unknowns[8] = { 0, 1, 1, 0, 1, 1, 0, 0 };
  db_put( ELEMENT, 4, element, 3 );
  db_put( ELEMENT_GROUP, 4, &element_group, 1 );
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
  context.init.npuknwn = 9;
  long int isolated_indices[4] = { 0, 0, 0, 0 };
  get_element_matrix_unknowns( other.init, 4, isolated_indices );
  check( std::equal( explicit_indices, explicit_indices+4, isolated_indices ),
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
  other.init.npuknwn = 2;
  other.init.vel_indx = 0;
  other.init.dis_indx = -1;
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

  if ( failures!=0 ) {
    std::cout << "p3_narrow_params_test: " << failures << " failures" << std::endl;
    return 1;
  }
  std::cout << "p3_narrow_params_test: " << checks << " checks passed" << std::endl;
  return 0;
}
